-- cas.codec: 表达式 AST 的图编码/解码（纯 ASCII，自描述，DAG 共享子表达式去重）
--
-- 导出函数：
--   encode(expr_node) -> string
--       返回以 "LMCAS-GRAPH/1;" 开头的纯 ASCII 文本。
--       格式: LMCAS-GRAPH/1;N;rec1;rec2;...;recN;ROOT
--         N     : 记录（节点）个数（节点按孩子先于父亲的拓扑序排列）
--         rec_i : 逗号分隔的字段；子节点用 0 起始的记录下标引用（必须小于当前下标）
--         ROOT  : 根节点记录下标
--       支持全部核心节点: num,float,sym,inf,bool,add,mul,pow,call,rel,logic,
--         vector,matrix,finite_set,interval,interval_union,integral,limit,sum,product。
--       结构相同（含 float 的精确 64 位位模式与 prec）的子表达式会被去重为同一记录引用，
--       因此共享 DAG 不会指数膨胀；输出与 encode(decode(encode(e))) 规范一致。
--       字符串字段使用 %XX 转义（仅保留 ASCII 字母数字与 _ . + - * / ^ = ! < > | & ~ ? @），
--       因此分隔符 , ; % 不会出现在原始字段中。float 以 string.pack("d") 的 16 位十六进制存储。
--       未知节点种类或非法编码抛出 Lua error。
--   decode(text) -> node
--       解析 encode 的输出；严格还原为不可变节点表（不调用 simplify，不改变排序/字段）。
--       格式错误（错误前缀、计数不符、越界引用、非法转义等）抛出 Lua error。
local N = require("cas.numbers")
local R = N.R
local Nd = require("cas.node")

local M = {}

local PREFIX = "LMCAS-GRAPH/1"

------------------------------------------------------------------------------
-- 字符串转义 / 反转义
------------------------------------------------------------------------------

local ALLOWED = {}
do
    local chars = "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_.+-*/^=!<>|&~?@"
    for i = 1, #chars do ALLOWED[chars:byte(i)] = true end
end

-- 将任意字符串编码为仅含白名单字符的字段，其余字节写成 %XX（s: any -> string）
local function esc(s)
    if type(s) ~= "string" then s = tostring(s) end
    local out = {}
    for i = 1, #s do
        local b = s:byte(i)
        if ALLOWED[b] then
            out[i] = string.char(b)
        else
            out[i] = string.format("%%%02X", b)
        end
    end
    return table.concat(out)
end

-- 还原 esc 生成的 %XX 转义，同时拒绝字段中裸露的 , 与 ;（s: string -> string）
local function unesc(s)
    local out = {}
    local i = 1
    local n = #s
    while i <= n do
        local c = s:byte(i)
        if c == 37 then -- '%'
            local hex = s:sub(i + 1, i + 2)
            if #hex ~= 2 or not hex:match("^[0-9A-Fa-f][0-9A-Fa-f]$") then
                error("codec: invalid %-escape in string field")
            end
            out[#out + 1] = string.char(tonumber(hex, 16))
            i = i + 3
        else
            -- 原样保留（也应只含允许字符，宽松接受其它可打印字符）
            local b = c
            if b == 59 or b == 44 then error("codec: raw delimiter inside string field") end
            out[#out + 1] = string.char(b)
            i = i + 1
        end
    end
    return table.concat(out)
end

------------------------------------------------------------------------------
-- float 位模式
------------------------------------------------------------------------------

-- 将字节串转为大写十六进制文本（s: string -> string）
local function bytes_to_hex(s)
    -- 将单个字节格式化为两位大写十六进制（c: string -> string）
    return (s:gsub(".", function(c) return string.format("%02X", c:byte()) end))
end

-- 校验十六进制文本为偶数长度且字符合法，再还原为字节串（h: string -> string）
local function hex_to_bytes(h)
    if #h % 2 ~= 0 or h:find("[^0-9A-Fa-f]") then
        error("codec: invalid hex payload")
    end
    -- 按两个十六进制字符一组还原为单字节（x: string -> string）
    return (h:gsub("..", function(x) return string.char(tonumber(x, 16)) end))
end

-- 按 IEEE 754 双精度的原始字节编码浮点数，保留 -0、NaN 等精确位模式（v: number -> string）
local function float_bits(v)
    if type(v) ~= "number" then error("codec: float node value must be a number") end
    -- 用 string.pack 而非数值格式化，确保 NaN 载荷与负零等也能往返。
    local ok, packed = pcall(string.pack, "d", v)
    if not ok then error("codec: string.pack unavailable for float encoding") end
    return bytes_to_hex(packed)
end

-- 将 16 位十六进制双精度位模式解码为 Lua number（hex: string -> number）
local function bits_float(hex)
    if #hex ~= 16 then error("codec: float payload must be 16 hex digits") end
    local bytes = hex_to_bytes(hex)
    local ok, v = pcall(string.unpack, "d", bytes)
    if not ok then error("codec: invalid float payload") end
    return v
end

------------------------------------------------------------------------------
-- 图编码
------------------------------------------------------------------------------

-- 将 AST 节点编码为 LMCAS-GRAPH/1 图文本，按表身份去重共享子表达式
-- @param expr 根 AST 节点 (node)
-- @return 纯 ASCII 的图编码字符串 (string)
function M.encode(expr)
    if type(expr) ~= "table" or type(expr.k) ~= "string" then
        error("codec.encode: expected AST node")
    end
    local records = {}
    local id_of = {}    -- table identity -> index (DAG 共享去重)

    local emit
    -- 深度优先发射记录，已出现的同一节点表直接复用既有记录下标（e: node -> integer）
    emit = function(e)
        local existing = id_of[e]
        if existing ~= nil then return existing end
        if type(e) ~= "table" or type(e.k) ~= "string" then
            error("codec.encode: expected AST node")
        end
        local k = e.k
        local fields = {}
        -- 追加一个原始字段（f: string -> 无）
        local function add(f) fields[#fields + 1] = f end
        -- 递归发射子节点并追加其记录下标（n: node -> 无）
        local function addref(n) fields[#fields + 1] = tostring(emit(n)) end
        -- 将布尔值写成 0/1 字段（v: any -> 无）
        local function addbool(v) fields[#fields + 1] = v and "1" or "0" end

        if k == "num" then
            if type(e.r) ~= "table" or e.r.n == nil or e.r.d == nil then
                error("codec.encode: malformed num node")
            end
            add("N")
            add(N.I.tostring(e.r.n) .. "/" .. N.I.tostring(e.r.d))
        elseif k == "float" then
            add("F")
            add(float_bits(e.v))
            local p = e.prec
            if p == nil then
                add("-")
            elseif type(p) == "number" then
                if math.type(p) == "integer" then add("i" .. tostring(p))
                else add("f" .. float_bits(p)) end
            else
                add("s" .. esc(tostring(p)))
            end
        elseif k == "sym" then
            add("S"); add(esc(e.name))
        elseif k == "inf" then
            add("D"); add(tostring(e.s))
        elseif k == "bool" then
            add("B"); add(e.v and "T" or "F")
        elseif k == "add" then
            add("A")
            for i = 1, #e.args do addref(e.args[i]) end
        elseif k == "mul" then
            add("M")
            for i = 1, #e.args do addref(e.args[i]) end
        elseif k == "pow" then
            add("P"); addref(e.b); addref(e.e)
        elseif k == "call" then
            add("C"); add(esc(e.name))
            for i = 1, #e.args do addref(e.args[i]) end
        elseif k == "rel" then
            add("R"); add(esc(e.op)); addref(e.lhs); addref(e.rhs)
        elseif k == "logic" then
            add("L"); add(esc(e.op))
            for i = 1, #e.args do addref(e.args[i]) end
        elseif k == "vector" then
            add("V")
            for i = 1, #e.items do addref(e.items[i]) end
        elseif k == "matrix" then
            add("X"); add(tostring(e.rows)); add(tostring(e.cols))
            for i = 1, #e.items do addref(e.items[i]) end
        elseif k == "finite_set" then
            add("E")
            for i = 1, #e.items do addref(e.items[i]) end
        elseif k == "interval" then
            add("I"); addref(e.lo); addref(e.hi); addbool(e.lo_c); addbool(e.hi_c)
        elseif k == "interval_union" then
            add("W")
            for i = 1, #e.items do addref(e.items[i]) end
        elseif k == "integral" then
            add("G"); add(esc(e.var))
            if e.lower then addref(e.lower) else add("-") end
            if e.upper then addref(e.upper) else add("-") end
            addref(e.body)
        elseif k == "limit" then
            add("T"); addref(e.body); add(esc(e.var)); addref(e.point); add(esc(e.dir or "both"))
        elseif k == "sum" then
            add("J"); addref(e.body); add(esc(e.var)); addref(e.lower); addref(e.upper)
        elseif k == "product" then
            add("K"); addref(e.body); add(esc(e.var)); addref(e.lower); addref(e.upper)
        else
            error("codec.encode: unsupported node kind '" .. tostring(k) .. "'")
        end

        local idx = #records -- 0-based
        records[#records + 1] = table.concat(fields, ",")
        id_of[e] = idx
        return idx
    end

    local root = emit(expr)
    local out = { PREFIX, tostring(#records) }
    for i = 1, #records do out[#out + 1] = records[i] end
    out[#out + 1] = tostring(root)
    return table.concat(out, ";")
end

------------------------------------------------------------------------------
-- 图解码
------------------------------------------------------------------------------

-- 按字面分隔符切分字符串并保留空字段（s, sep -> string[]）
local function split_by(s, sep)
    local out = {}
    local start = 1
    local n = #s
    while true do
        local pos = s:find(sep, start, true)
        if not pos then
            out[#out + 1] = s:sub(start)
            break
        end
        out[#out + 1] = s:sub(start, pos - 1)
        start = pos + 1
        -- 结尾分隔符要额外产出一个空字段，才能让字段数与格式严格对应。
        if start > n then
            out[#out + 1] = ""
            break
        end
    end
    return out
end

-- 解析非负十进制整数字段，超过 2^53-1 时拒绝以免精度丢失（s: string, what: string|nil -> integer）
local function parse_uint(s, what)
    if type(s) ~= "string" or not s:match("^%d+$") then
        error("codec.decode: invalid " .. (what or "integer"))
    end
    local v = tonumber(s)
    -- 9007199254740991 = 2^53 - 1，是 IEEE 754 双精度可精确表示的最大连续整数。
    if not v or v > 9007199254740991 then error("codec.decode: integer overflow") end
    return math.tointeger(v)
end

-- 解析布尔字段，兼容 1/0、T/F 与 true/false（s: string -> boolean）
local function parse_bool(s)
    if s == "1" or s == "T" or s == "true" then return true end
    if s == "0" or s == "F" or s == "false" then return false end
    error("codec.decode: invalid boolean field")
end

-- 解码 LMCAS-GRAPH/1 图文本，严格还原子节点共享关系与字段顺序
-- @param text encode 生成的图编码字符串 (string)
-- @return 还原出的根 AST 节点，不触发化简 (node)
function M.decode(text)
    if type(text) ~= "string" then error("codec.decode: expected string") end
    local first_semi = text:find(";", 1, true)
    if not first_semi then error("codec.decode: missing prefix delimiter") end
    local prefix = text:sub(1, first_semi - 1)
    if prefix ~= PREFIX then error("codec.decode: bad prefix '" .. prefix .. "'") end
    local rest = text:sub(first_semi + 1)
    if rest == "" then error("codec.decode: empty payload") end

    local fields = split_by(rest, ";")
    -- expect: N; rec1; ...; recN; ROOT  -> #fields = N + 2
    local n = parse_uint(fields[1], "node count")
    if n < 1 then error("codec.decode: node count must be positive") end
    if #fields ~= n + 2 then
        error("codec.decode: record count mismatch (expected " .. n .. " records, got " .. (#fields - 2) .. " fields)")
    end

    local nodes = {}
    -- 解析子节点引用，只允许指向当前记录之前的节点（field: string, current_max: integer, what: string|nil -> node）
    local function ref(field, current_max, what)
        local idx = parse_uint(field, what or "node reference")
        if idx > current_max then
            error("codec.decode: node reference out of range in " .. (what or "record"))
        end
        local node = nodes[idx + 1]
        if node == nil then error("codec.decode: dangling reference") end
        return node
    end
    -- 校验记录字段个数（f: string[], count: integer, tag: string -> 无）
    local function expect_fields(f, count, tag)
        if #f ~= count then
            error("codec.decode: record '" .. tag .. "' expects " .. count .. " fields, got " .. #f)
        end
    end

    for i = 1, n do
        local f = split_by(fields[1 + i], ",")
        local tag = f[1]
        if tag == nil or tag == "" then error("codec.decode: empty record tag at record " .. (i - 1)) end
        local maxref = i - 2 -- indices strictly earlier than current record i-1 (0-based)
        local node
        if tag == "N" then
            expect_fields(f, 2, tag)
            local ns, ds = f[2]:match("^([^/]+)/([^/]+)$")
            if not ns or not ds then error("codec.decode: malformed rational payload") end
            local nbi, dbi = N.I.from_string(ns), N.I.from_string(ds)
            node = Nd.num(R.rat(nbi, dbi))
        elseif tag == "F" then
            expect_fields(f, 3, tag)
            local v = bits_float(f[2])
            local prec
            local ps = f[3]
            if ps == "-" then
                prec = nil
            elseif ps:sub(1, 1) == "i" then
                local iv = ps:sub(2)
                if not iv:match("^%-?%d+$") then error("codec.decode: invalid float prec") end
                prec = math.tointeger(tonumber(iv)) or tonumber(iv)
            elseif ps:sub(1, 1) == "f" then
                prec = bits_float(ps:sub(2))
            elseif ps:sub(1, 1) == "s" then
                prec = unesc(ps:sub(2))
            else
                error("codec.decode: invalid float prec field")
            end
            node = Nd.float(v, prec)
        elseif tag == "S" then
            expect_fields(f, 2, tag)
            node = Nd.sym(unesc(f[2]))
        elseif tag == "D" then
            expect_fields(f, 2, tag)
            local s = tonumber(f[2])
            if s ~= 1 and s ~= -1 then error("codec.decode: infinity sign must be 1 or -1") end
            node = Nd.inf(math.tointeger(s))
        elseif tag == "B" then
            expect_fields(f, 2, tag)
            node = Nd.bool(parse_bool(f[2]))
        elseif tag == "A" or tag == "M" then
            local args = {}
            for j = 2, #f do args[#args + 1] = ref(f[j], maxref, "add/mul child") end
            node = (tag == "A") and Nd.add_raw(args) or Nd.mul_raw(args)
        elseif tag == "P" then
            expect_fields(f, 3, tag)
            node = Nd.pow_raw(ref(f[2], maxref, "pow base"), ref(f[3], maxref, "pow exponent"))
        elseif tag == "C" then
            if #f < 2 then error("codec.decode: call record missing name") end
            local name = unesc(f[2])
            local args = {}
            for j = 3, #f do args[#args + 1] = ref(f[j], maxref, "call arg") end
            node = Nd.call_raw(name, args)
        elseif tag == "R" then
            expect_fields(f, 4, tag)
            node = Nd.rel(unesc(f[2]), ref(f[3], maxref, "rel lhs"), ref(f[4], maxref, "rel rhs"))
        elseif tag == "L" then
            if #f < 2 then error("codec.decode: logic record missing operator") end
            local args = {}
            for j = 3, #f do args[#args + 1] = ref(f[j], maxref, "logic arg") end
            node = Nd.logic(unesc(f[2]), args)
        elseif tag == "V" or tag == "E" or tag == "W" then
            local items = {}
            for j = 2, #f do items[#items + 1] = ref(f[j], maxref, "collection item") end
            if tag == "V" then node = Nd.vector(items)
            elseif tag == "E" then node = Nd.finite_set(items)
            else node = Nd.interval_union(items) end
        elseif tag == "X" then
            if #f < 3 then error("codec.decode: matrix record too short") end
            local rows = parse_uint(f[2], "matrix rows")
            local cols = parse_uint(f[3], "matrix cols")
            local items = {}
            for j = 4, #f do items[#items + 1] = ref(f[j], maxref, "matrix item") end
            if #items ~= rows * cols then
                error("codec.decode: matrix item count mismatch")
            end
            node = Nd.matrix(rows, cols, items)
        elseif tag == "I" then
            expect_fields(f, 5, tag)
            local lo = ref(f[2], maxref, "interval lower")
            local hi = ref(f[3], maxref, "interval upper")
            node = Nd.interval(lo, hi, parse_bool(f[4]), parse_bool(f[5]))
        elseif tag == "G" then
            expect_fields(f, 5, tag)
            local var = unesc(f[2])
            local lower, upper
            if f[3] == "-" then lower = nil else lower = ref(f[3], maxref, "integral lower") end
            if f[4] == "-" then upper = nil else upper = ref(f[4], maxref, "integral upper") end
            local body = ref(f[5], maxref, "integral body")
            node = Nd.integral(body, var, lower, upper)
        elseif tag == "T" then
            expect_fields(f, 5, tag)
            local body = ref(f[2], maxref, "limit body")
            local var = unesc(f[3])
            local point = ref(f[4], maxref, "limit point")
            local dir = unesc(f[5])
            node = Nd.limit(body, var, point, dir)
        elseif tag == "J" or tag == "K" then
            expect_fields(f, 5, tag)
            local body = ref(f[2], maxref, "sum body")
            local var = unesc(f[3])
            local lower = ref(f[4], maxref, "sum lower")
            local upper = ref(f[5], maxref, "sum upper")
            node = (tag == "J") and Nd.sum(body, var, lower, upper) or Nd.product(body, var, lower, upper)
        else
            error("codec.decode: unknown record tag '" .. tostring(tag) .. "'")
        end
        nodes[i] = node
    end

    local root_idx = parse_uint(fields[#fields], "root index")
    if root_idx > n - 1 then error("codec.decode: root index out of range") end
    return nodes[root_idx + 1]
end

return M
