-- cas.parser: 词法分析与递归下降语法分析
-- 用途: 将表达式字符串转为 cas.node 语法树, 支持隐式乘法、科学计数法,
--       以及 vector/matrix/interval/tensor 等构造器语法.
-- 主要导出: P.parse(src, E), P.tokenize(src)
local N = require("cas.numbers")
local R = N.R
local Nd = require("cas.node")

local P = {}

------------------------------------------------------------------------------
-- 词法分析
------------------------------------------------------------------------------

-- 是否为 ASCII 数字字符 (c -> boolean)
local function is_digit(c) return c >= "0" and c <= "9" end
-- 是否为标识符首字符: 字母或下划线 (c -> boolean)
local function is_alpha(c)
    return (c >= "a" and c <= "z") or (c >= "A" and c <= "Z") or c == "_"
end

-- 词法扫描: 将源码切分为 token 列表, 末尾追加 eof 哨兵
-- token 形如 { t = "num"|"id"|"op"|"eof", v = 文本, pos = 起始位置 }
-- @param src 表达式源码 (string)
-- @return token 列表 (table[])
local function tokenize(src)
    local toks = {}
    local i, n = 1, #src
    while i <= n do
        local c = src:sub(i, i)
        if c:match("%s") then
            i = i + 1
        -- 数字字面量: 数字开头, 或小数点后紧跟数字 (如 .5)
        elseif is_digit(c) or (c == "." and i < n and is_digit(src:sub(i + 1, i + 1))) then
            local start = i
            while i <= n and is_digit(src:sub(i, i)) do i = i + 1 end
            if i <= n and src:sub(i, i) == "." then
                i = i + 1
                while i <= n and is_digit(src:sub(i, i)) do i = i + 1 end
            end
            -- 科学计数法: 仅当 e/E 后能构成 [+-]?数字 时才并入当前数字, 否则 e 留给后续标识符
            local j = i
            if j <= n and (src:sub(j, j) == "e" or src:sub(j, j) == "E") then
                local k = j + 1
                if k <= n and (src:sub(k, k) == "+" or src:sub(k, k) == "-") then k = k + 1 end
                if k <= n and is_digit(src:sub(k, k)) then
                    while k <= n and is_digit(src:sub(k, k)) do k = k + 1 end
                    i = k
                end
            end
            toks[#toks + 1] = { t = "num", v = src:sub(start, i - 1), pos = start }
        elseif is_alpha(c) then
            local start = i
            i = i + 1
            while i <= n and (is_alpha(src:sub(i, i)) or is_digit(src:sub(i, i))) do i = i + 1 end
            toks[#toks + 1] = { t = "id", v = src:sub(start, i - 1), pos = start }
        else
            -- 双字符运算符优先匹配, 避免被拆成两个单字符
            local two = src:sub(i, i + 1)
            if two == "<=" or two == ">=" or two == "==" or two == "!=" or two == "&&" or two == "||" then
                toks[#toks + 1] = { t = "op", v = two, pos = i }
                i = i + 2
            else
                local singles = "+-*/^(),=<>[]!;:"
                if singles:find(c, 1, true) then
                    toks[#toks + 1] = { t = "op", v = c, pos = i }
                    i = i + 1
                else
                    error("parse error at " .. i .. ": unexpected character '" .. c .. "'")
                end
            end
        end
    end
    toks[#toks + 1] = { t = "eof", v = "<eof>", pos = n + 1 }
    return toks
end

-- 将数字字面量文本解析为有理数或浮点数
-- @param text 数字字面量文本 (string)
-- @return 有理数对象; 超出 64 位整数范围时退化为 number (R 有理数|number)
local function parse_number(text)
    -- 科学计数法拆成尾数与十进制指数, 用有理数精确计算以避免浮点误差
    local mant, exp = text:match("^(.-)[eE]([+-]?%d+)$")
    local ok, val
    if mant then
        ok, val = pcall(function()
            local r = R.from_string(mant)
            local e = math.tointeger(tonumber(exp))
            if not e then error("bad exponent") end
            return R.mul(r, R.pow(R.rat(10, 1), e))
        end)
    else
        ok, val = pcall(R.from_string, text)
    end
    if ok then return val end
    -- 超出 64 位整数范围的数字字面量: 退化为浮点数 (不再提供任意精度整数)
    local v = tonumber(text)
    if v == nil then error("invalid number literal: " .. text) end
    if math.type(v) == "integer" then return v end
    return v + 0.0
end

------------------------------------------------------------------------------
-- 关键字、解析上下文与 token 访问
------------------------------------------------------------------------------

-- 布尔字面量关键字表, 用查表代替逐次字符串比较
local KEYWORDS_TRUE = { ["true"] = true }
local KEYWORDS_FALSE = { ["false"] = true }

-- 解析器实例: 持有 token 列表 toks、当前位置 i 与构造器门面 E
local Parse = {}
Parse.__index = Parse

local parse_expr -- 前向声明: 表达式入口，供参数列表与括号分组递归调用

-- 构造解析上下文，当前直接透传构造器门面并保留为扩展点
-- @param E 构造器门面，通常为 cas.expr (table)
-- @return 解析上下文 (table)
local function make_ctx(E)
    return E
end

-- 查看当前 token 但不前进（self: Parse -> token）
function Parse:peek() return self.toks[self.i] end
-- 取出当前 token 并前进一位
-- @param self 解析器状态 (Parse)
-- @return 被取出的 token (token)
function Parse:next()
    local t = self.toks[self.i]
    self.i = self.i + 1
    return t
end
-- 当前 token 是否为指定运算符
-- @param self 解析器状态 (Parse)
-- @param v 运算符文本 (string)
-- @return 是否匹配 (boolean)
function Parse:is_op(v)
    local t = self.toks[self.i]
    return t.t == "op" and t.v == v
end
-- 当前 token 匹配则消费并返回 true, 否则不动
-- @param self 解析器状态 (Parse)
-- @param v 期望的运算符文本 (string)
-- @return 是否消费成功 (boolean)
function Parse:accept(v)
    if self:is_op(v) then self.i = self.i + 1; return true end
    return false
end
-- 断言当前 token 为指定运算符并消费, 否则抛出解析错误
-- @param self 解析器状态 (Parse)
-- @param v 期望的运算符文本 (string)
-- @return 被消费的 token (token)
function Parse:expect(v)
    local t = self:peek()
    if t.t == "op" and t.v == v then self.i = self.i + 1; return t end
    error("parse error at " .. t.pos .. ": expected '" .. v .. "' but found '" .. tostring(t.v) .. "'")
end
-- 以当前 token 位置抛出解析错误
-- @param self 解析器状态 (Parse)
-- @param msg 错误说明 (string)
-- @return 不返回，始终抛错
function Parse:error(msg)
    local t = self:peek()
    error("parse error at " .. t.pos .. ": " .. msg)
end

------------------------------------------------------------------------------
-- 节点辅助与实参解析
------------------------------------------------------------------------------

-- 标识符转节点: e 展开为 exp(1), pi/phi/I 保留为符号
-- @param name 标识符名 (string)
-- @return 符号节点或 exp(1) 调用节点 (node)
local function sym_node(name)
    if name == "pi" then return Nd.sym("pi") end
    if name == "e" then return Nd.call_raw("exp", { Nd.num(R.one) }) end
    if name == "phi" then return Nd.sym("phi") end
    if name == "I" then return Nd.sym("I") end
    return Nd.sym(name)
end

-- 取参数列表中第一个符号参数的名称, 用作积分变量
-- @param args 实参数组 (node[])
-- @return 符号名; 首参不是符号时为 nil (string|nil)
local function first_free_name(args)
    if #args >= 1 and args[1].k == "sym" then return args[1].name end
    return nil
end

-- 解析函数调用的实参列表, 假定 '(' 已被消费
-- @param self 解析器状态 (Parse)
-- @return 实参数组 (node[])
function Parse:parse_call_args()
    -- 已消费 '(' ; 解析参数直到 ')'
    local args = {}
    if self:accept(")") then return args end
    while true do
        args[#args + 1] = parse_expr(self)
        if self:accept(",") then
            -- 继续
        elseif self:accept(")") then
            break
        else
            self:error("expected ',' or ')' in argument list")
        end
    end
    return args
end

------------------------------------------------------------------------------
-- 表达式解析
------------------------------------------------------------------------------

-- 解析原子表达式: 数字、标识符/调用/布尔字面量、括号分组与方括号列表
-- @param self 解析器状态 (Parse)
-- @return 原子对应的节点 (node)
function Parse:primary()
    local t = self:peek()
    local E = self.E
    if t.t == "num" then
        self:next()
        -- 有理数解析失败退化为 Lua number: 整数转有理数, 否则保留为浮点节点
        local r = parse_number(t.v)
        if type(r) == "number" then
            if math.type(r) == "integer" then return Nd.num(R.rat(r, 1)) end
            return Nd.float(r)
        end
        return Nd.num(r)
    elseif t.t == "id" then
        self:next()
        local name = t.v
        -- 标识符后紧跟 '(' 时优先按构造器或函数调用解析
        if self:is_op("(") then
            self:next()
            local args = self:parse_call_args()
            return self:constructor(name, args)
        end
        if KEYWORDS_TRUE[name] then return Nd.bool(true) end
        if KEYWORDS_FALSE[name] then return Nd.bool(false) end
        return sym_node(name)
    elseif t.t == "op" and t.v == "(" then
        self:next()
        local e = parse_expr(self)
        self:expect(")")
        return e
    elseif t.t == "op" and t.v == "[" then
        -- 列表语法糖: [a, b, c] 等价于 vector(a,b,c)
        self:next()
        local args = {}
        if not self:accept("]") then
            while true do
                args[#args + 1] = parse_expr(self)
                if self:accept(",") then
                elseif self:accept("]") then break
                else self:error("expected ',' or ']'") end
            end
        end
        return E.vector(args)
    end
    self:error("unexpected token '" .. tostring(t.v) .. "'")
end

-- 按名称分派构造器语法 (vector/finite_set/matrix/tensor/interval/...), 其余退化为函数调用
-- @param self 解析器状态 (Parse)
-- @param name 调用名 (string)
-- @param args 已解析的实参列表 (node[])
-- @return 构造出的节点 (node)
function Parse:constructor(name, args)
    local E = self.E
    if name == "vector" then
        return Nd.vector(args)
    elseif name == "finite_set" then
        return E.finite_set(args)
    elseif name == "matrix" then
        if #args < 2 then self:error("matrix requires rows and columns") end
        local r, c = args[1], args[2]
        if r.k ~= "num" or c.k ~= "num" then self:error("matrix dimensions must be integers") end
        -- 行列数须为数值节点, 转为 Lua 整数后传给矩阵构造
        local rows = N.I.to_int(R.num(r.r))
        local cols = N.I.to_int(R.num(c.r))
        local items = {}
        for i = 3, #args do items[#items + 1] = args[i] end
        return E.matrix(rows, cols, items)
    elseif name == "tensor" then
        -- tensor(shape, e1, e2, ...) -> 嵌套 vector 张量
        if #args < 1 then self:error("tensor requires a shape") end
        local vals = {}
        for i = 2, #args do vals[#vals + 1] = args[i] end
        local T = require("cas.tensor")
        local ok, res = pcall(T.tensor_from_flat, Nd.vector(vals), args[1])
        if not ok then self:error(tostring(res)) end
        return res
    elseif name == "interval" then
        if #args ~= 4 then self:error("interval requires 4 arguments") end
        -- 第 3/4 个参数为非零数值表示闭端点
        local lc = args[3].k == "num" and not R.is_zero(args[3].r)
        local hc = args[4].k == "num" and not R.is_zero(args[4].r)
        return E.interval(args[1], args[2], lc, hc)
    elseif name == "interval_union" then
        return E.interval_union(args)
    elseif name == "rational" then
        if #args ~= 2 or args[1].k ~= "num" or args[2].k ~= "num" then
            self:error("rational(numerator, denominator) requires numeric arguments")
        end
        return Nd.num(R.div(args[1].r, args[2].r))
    elseif name == "complex" then
        if #args ~= 2 then self:error("complex requires 2 arguments") end
        return E.call("complex", args[1], args[2])
    elseif name == "infinity" then
        -- 可选首参为数值时, 其符号决定正负无穷; 省略则为正无穷
        local s = 1
        if args[1] and args[1].k == "num" then
            s = R.cmp(args[1].r, R.zero) < 0 and -1 or 1
        end
        return Nd.inf(s)
    elseif name == "integral" then
        if #args == 2 then
            local v = first_free_name(args)
            if not v then self:error("integral variable must be a symbol") end
            return Nd.integral(args[2], v, nil, nil)
        elseif #args == 4 then
            local v = first_free_name(args)
            if not v then self:error("integral variable must be a symbol") end
            return Nd.integral(args[4], v, args[2], args[3])
        else
            self:error("integral expects 2 or 4 arguments")
        end
    elseif name == "derivative" or name == "primitive" then
        -- derivative(domain, variable, point, body)
        if #args ~= 4 then self:error(name .. " expects 4 arguments") end
        local v = args[2]
        if v.k ~= "sym" then self:error("variable must be a symbol") end
        return E.call(name, args[1], args[2], args[3], args[4])
    elseif name == "approximate" then
        -- 保留为调用, 由数值层解释
        return E.call("approximate", table.unpack(args))
    elseif name == "number_domain" then
        if #args ~= 1 or args[1].k ~= "sym" then self:error("number_domain expects a symbol argument") end
        return E.call("number_domain", args[1])
    end
    return E.call(name, table.unpack(args))
end

-- 后缀运算: 处理阶乘 '!', 可多次后缀
-- @param self 解析器状态 (Parse)
-- @return 结果节点 (node)
function Parse:postfix()
    local e = self:primary()
    while self:is_op("!") do
        self:next()
        e = self.E.call("factorial", e)
    end
    return e
end

-- 幂运算: 右结合, 指数递归调用 unary 使 2^-1 与 2^3^2 正确结合
-- @param self 解析器状态 (Parse)
-- @return 结果节点 (node)
function Parse:power()
    local base = self:postfix()
    if self:is_op("^") then
        self:next()
        local ex = self:unary()
        return self.E.pow(base, ex)
    end
    return base
end

-- 一元正负号: 递归解析以支持 --x 等连续前缀
-- @param self 解析器状态 (Parse)
-- @return 结果节点 (node)
function Parse:unary()
    local t = self:peek()
    if t.t == "op" and t.v == "-" then
        self:next()
        return self.E.neg(self:unary())
    elseif t.t == "op" and t.v == "+" then
        self:next()
        return self:unary()
    end
    return self:power()
end

-- 乘除链, 左结合; 同时识别隐式乘法 (如 2x、2 sin(x)、2(x+1))
-- @param self 解析器状态 (Parse)
-- @return 结果节点 (node)
function Parse:mul()
    local lhs = self:unary()
    while true do
        local t = self:peek()
        if t.t == "op" and t.v == "*" then
            self:next()
            lhs = self.E.mul(lhs, self:unary())
        elseif t.t == "op" and t.v == "/" then
            self:next()
            lhs = self.E.div(lhs, self:unary())
        elseif t.t == "id" then
            -- 隐式乘法: 2x, 2 sin(x), x y, 2(x+1)
            lhs = self.E.mul(lhs, self:power())
        elseif t.t == "op" and t.v == "(" then
            lhs = self.E.mul(lhs, self:power())
        else
            break
        end
    end
    return lhs
end

-- 加减链, 左结合
-- @param self 解析器状态 (Parse)
-- @return 结果节点 (node)
function Parse:add()
    local lhs = self:mul()
    while true do
        local t = self:peek()
        if t.t == "op" and t.v == "+" then
            self:next()
            lhs = self.E.add(lhs, self:mul())
        elseif t.t == "op" and t.v == "-" then
            self:next()
            lhs = self.E.sub(lhs, self:mul())
        else
            break
        end
    end
    return lhs
end

-- 关系运算符归一化: == 视为 =, 其余保持原义
local REL_MAP = { ["="] = "=", ["=="] = "=", ["!="] = "!=", ["<"] = "<", ["<="] = "<=", [">"] = ">", [">="] = ">=" }

-- 关系与逻辑运算: 按出现顺序从左到右结合
-- @param self 解析器状态 (Parse)
-- @return 结果节点 (node)
function Parse:relation()
    local lhs = self:add()
    while true do
        local t = self:peek()
        if t.t == "op" and REL_MAP[t.v] then
            self:next()
            local rhs = self:add()
            lhs = self.E.rel(REL_MAP[t.v], lhs, rhs)
        elseif t.t == "op" and (t.v == "&&" or t.v == "and") then
            self:next()
            lhs = self.E.logic("and", lhs, self:add())
        elseif t.t == "op" and (t.v == "||" or t.v == "or") then
            self:next()
            lhs = self.E.logic("or", lhs, self:add())
        else
            break
        end
    end
    return lhs
end

-- 表达式入口，从最低优先级的关系与逻辑层开始解析（self: Parse -> node）
parse_expr = function(self)
    return self:relation()
end

------------------------------------------------------------------------------
-- 导出入口
------------------------------------------------------------------------------

-- 解析表达式字符串为语法树
-- @param src 表达式源码 (string)
-- @param E 构造器门面, 传入 cas.expr (table)
-- @return 解析得到的节点, 此时尚未化简 (node)
function P.parse(src, E)
    local toks = tokenize(src)
    local st = setmetatable({ toks = toks, i = 1, E = E }, Parse)
    local e = parse_expr(st)
    local t = st:peek()
    -- 必须恰好消费完所有 token, 否则说明存在多余内容
    if t.t ~= "eof" then
        error("parse error at " .. t.pos .. ": unexpected trailing token '" .. tostring(t.v) .. "'")
    end
    return e
end

-- 导出词法分析供调试与测试使用（src: string -> token[]）
P.tokenize = tokenize
return P
