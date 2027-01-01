-- cas.assumptions: 语义假设 / 条件系统
--
-- 本模块维护一个动态作用域的"假设栈" (可嵌套), 并基于假设提供谓词查询、
-- 符号判定与条件包装 (conditional)。无活跃假设时所有查询返回 nil (未知),
-- 不会臆断任何性质, 因此不改变既有化简/极限行为。
--
-- 谓词 (均为 1 个参数的 call 节点):
--   real(x) complex(x) positive(x) negative(x) nonnegative(x) nonpositive(x)
--   nonzero(x) zero(x) integer(x)
--   (别名: pos->positive, neg->negative, nonneg->nonnegative, nonpos->nonpositive,
--    non_zero/notzero/ne0->nonzero, int->integer, 大小写/下划线/连字符不敏感)
--
-- 推导闭包 (假定 p 则自动成立下列性质):
--   positive    -> real, nonnegative, nonzero, complex;  且 not negative/nonpositive/zero
--   negative    -> real, nonpositive, nonzero, complex;  且 not positive/nonnegative/zero
--   nonnegative -> real, complex;                        且 not negative
--   nonpositive -> real, complex;                        且 not positive
--   nonzero     -> (不推出 real);                        且 not zero
--   zero        -> real, nonnegative, nonpositive, complex; 且 not nonzero/positive/negative
--   integer     -> real, complex
--   real        -> complex
-- 矛盾: 若同一表达式同时推出 p 与 not p (如 positive(x) 与 negative(x)),
--   该表达式被标记为矛盾; 对它的所有 holds 查询返回 false, 矛盾记录在
--   A.contradictions() 中, 不抛错、不崩溃。
--
-- API:
--   A.parse_conditions(src) -> 事实记录列表 { {pred=, arg=, key=, node=}, ... }
--       接受 "positive(x), real(a)" 字符串 / 节点列表 / 单个 call 节点 /
--       conditional 节点 / 关系式 (x>0, x>=0, x<0, x<=0, x!=0, x=0 及反向)。
--   A.with(facts, fn)  压入作用域执行 fn(...) 并恢复 (异常也会恢复, 返回值透传)
--   A.push(facts)      压入新作用域 (可多次嵌套); 返回当前深度
--   A.pop()            弹出最内层作用域 (下溢报错); 返回当前深度
--   A.depth()          当前作用域层数
--   A.current()        返回当前全部活跃事实节点列表 (由外到内, 新表)
--   A.active()         是否存在任何活跃假设
--   A.contradictions() 返回矛盾描述列表 { {key=, pred=}, ... }
--   A.contradiction()  是否存在矛盾
--   A.holds(pred_or_string) -> true | false | nil
--       字符串 "positive(x)" / call 节点 / 节点或字符串列表 (合取)。
--       true=蕴含, false=被否定 (或被标记矛盾), nil=未知。
--   A.sign_of(expr) -> 1 | -1 | 0 | nil
--       数值直接; 整体假设 (如 positive(a-b)); 符号假设; mul 逐因子;
--       pow 底/指数; add 仅当所有项同号; 其余 nil。用 R.cmp。
--   A.is_real/is_positive/is_negative/is_nonnegative/is_nonpositive/
--     is_nonzero/is_integer/is_complex/is_zero(x) -> true|false|nil
--   A.conditional(value, conds) -> call("conditional", {value, cond...})
--   A.conditions_of(value) -> 条件节点列表 (非 conditional 返回 {})
--   A.pred(x) 构造器: real/positive/negative/nonnegative/nonpositive/nonzero/zero/integer/complex
--   A.continuous(expr, var) -> true|false|nil
--       初等函数在自然定义域内连续; sign/floor/ceil/round/factorial 等显式不连续 -> false;
--       未知函数或无法判断 -> nil。
--   A.periodic(expr, var) -> 周期节点|true|false|nil
--       true=常值(任意周期); 节点=基本周期表达式 (sin/cos->2*pi, tan->pi,
--       sin(2*x)->pi, abs(sin(x))->pi); false=非周期 (非常数多项式/有理函数、
--       exp/ln/abs/sqrt 的非周期复合); nil=未知。
--   A.monotonic(expr, var) -> 1(递增)|-1(递减)|0(常数)|nil(未知)
--   A.reset() 清空整个作用域栈 (测试/异常恢复用)
--
-- 已知限制: 无假设时不做任何推断; 不处理量词/函数性质; 不自动从 relation 之外
-- 的符号运算 (如 positive(x-y) 与 positive(y-x)) 交叉推理; 不检测实数域以外
-- 的复分析分支; 语义查询仅覆盖基本初等函数与其四则/复合规则。
-- conditional 由公共化简边界 (E.simplify / E.parse_conditional / CLI simplify)
-- 在约去因子或约分引入定义域条件时生成; E.parse 与内部模块直接调用保持裸表达式。
--
-- 模块主要导出:
--   A.parse_conditions / A.push(assume) / A.pop / A.reset / A.with
--   A.depth / A.current / A.active / A.contradictions / A.contradiction
--   A.holds / A.holds_fact / A.is_* / A.sign_of / A.canon_pred
--   A.conditional / A.conditions_of
--   A.continuous / A.periodic / A.monotonic
--   A.real / A.complex / A.positive / A.negative / A.nonnegative / A.nonpositive /
--   A.nonzero(non_zero) / A.zero / A.integer 谓词节点构造器
local N = require("cas.numbers")
local R = N.R
local Nd = require("cas.node")

local A = {}

------------------------------------------------------------------------------
-- 谓词表与闭包
------------------------------------------------------------------------------

local PREDICATES = { "real", "complex", "positive", "negative", "nonnegative",
    "nonpositive", "nonzero", "zero", "integer" }
local PRED_SET = {}
for _, p in ipairs(PREDICATES) do PRED_SET[p] = true end

local ALIASES = {
    real = "real",
    complex = "complex",
    positive = "positive", pos = "positive", gt0 = "positive",
    negative = "negative", neg = "negative", lt0 = "negative",
    nonnegative = "nonnegative", nonneg = "nonnegative", ge0 = "nonnegative",
    nonpositive = "nonpositive", nonpos = "nonpositive", le0 = "nonpositive",
    nonzero = "nonzero", notzero = "nonzero", ne0 = "nonzero",
    zero = "zero", eq0 = "zero",
    integer = "integer", int = "integer",
}

-- p 成立时蕴含的所有性质
local IMPLIES = {
    positive = { "positive", "real", "nonnegative", "nonzero", "complex" },
    negative = { "negative", "real", "nonpositive", "nonzero", "complex" },
    nonnegative = { "nonnegative", "real", "complex" },
    nonpositive = { "nonpositive", "real", "complex" },
    nonzero = { "nonzero" },
    zero = { "zero", "real", "nonnegative", "nonpositive", "complex" },
    integer = { "integer", "real", "complex" },
    real = { "real", "complex" },
    complex = { "complex" },
}

-- p 成立时被否定的性质 (对称)
local NEGATES = {
    positive = { "negative", "nonpositive", "zero" },
    negative = { "positive", "nonnegative", "zero" },
    nonnegative = { "negative" },
    nonpositive = { "positive" },
    nonzero = { "zero" },
    zero = { "nonzero", "positive", "negative" },
}

-- 把谓词名称规范化为标准名，忽略大小写/下划线/连字符（名称 -> 标准名或 nil）
local function canon_pred(name)
    if type(name) ~= "string" then return nil end
    local key = name:lower():gsub("[_%-%s]", "")
    return ALIASES[key]
end
A.canon_pred = canon_pred

------------------------------------------------------------------------------
-- 作用域栈与状态
------------------------------------------------------------------------------

local scopes = {}     -- { { facts = { fact, ... } }, ... }
local dirty = true
local state = { pos = {}, neg = {}, bad = {}, contradictions = {}, count = 0 }

-- 标记索引缓存已失效（-> nil）
local function invalidate()
    dirty = true
end

-- 按当前作用域栈重建正向/否定事实索引与矛盾列表，惰性执行（-> nil）
local function rebuild()
    if not dirty then return end
    dirty = false
    local pos, neg, bad, contradictions = {}, {}, {}, {}
    local count = 0
    for si = 1, #scopes do
        local facts = scopes[si].facts
        for fi = 1, #facts do
            local f = facts[fi]
            count = count + 1
            local key = f.key
            for _, q in ipairs(IMPLIES[f.pred] or { f.pred }) do
                local pk = pos[q]
                if not pk then pk = {}; pos[q] = pk end
                pk[key] = true
                local nq = NEGATES[q]
                if nq then
                    for _, n in ipairs(nq) do
                        local nk = neg[n]
                        if not nk then nk = {}; neg[n] = nk end
                        nk[key] = true
                    end
                end
            end
        end
    end
    -- 矛盾检测: 同一表达式同时推出 p 与 not p
    for pred, keys in pairs(pos) do
        local nk = neg[pred]
        if nk then
            for key in pairs(keys) do
                if nk[key] then
                    bad[key] = true
                    contradictions[#contradictions + 1] = { key = key, pred = pred }
                end
            end
        end
    end
    state = { pos = pos, neg = neg, bad = bad, contradictions = contradictions, count = count }
end

------------------------------------------------------------------------------
-- 构造 / 解析
------------------------------------------------------------------------------

-- 判断值是否为表达式节点（任意 -> boolean）
local function is_node(x)
    return type(x) == "table" and type(x.k) == "string"
end

-- 把节点、数、字符串或有理数表转为表达式节点（值 -> 节点）
-- 惰性引用 expr, 避免模块加载环
local function coerce(x)
    if is_node(x) then return x end
    if type(x) == "number" then return Nd.num(R.rat(x, 1)) end
    if type(x) == "string" then
        local E = require("cas.expr")
        return E.parse(x)
    end
    if type(x) == "table" and x.n and x.d then return Nd.num(x) end
    error("assumptions: cannot coerce value of type " .. type(x))
end

-- 由谓词名与参数节点构造事实记录（谓词名, 参数节点 -> 事实表）
local function make_fact(pred, argnode)
    return { pred = pred, arg = argnode, key = Nd.key(argnode), node = Nd.call_raw(pred, { argnode }) }
end

-- 为单位谓词生成节点构造器（谓词名 -> 函数，参数 -> call 节点）
-- 谓词构造器
local function pred_ctor(pred)
    return function(x)
        return Nd.call_raw(pred, { coerce(x) })
    end
end
for _, p in ipairs(PREDICATES) do A[p] = pred_ctor(p) end
-- 额外常用别名构造器
A.non_zero = A.nonzero

-- 关系式 -> 谓词 (x > 0 等)
-- 把与 0 比较的关系节点转成事实列表（关系节点 -> 事实数组）
local function rel_to_facts(e)
    local op, l, r = e.op, e.lhs, e.rhs
    local flip = { [">"] = "<", ["<"] = ">", [">="] = "<=", ["<="] = ">=", ["="] = "=", ["!="] = "!=" }
    -- 统一成 `表达式 op 0` 的方向，必要时交换左右并翻转运算符
    if l.k == "num" and R.is_zero(l.r) then
        l, r = r, l
        op = flip[op] or op
    end
    if not (r.k == "num" and R.is_zero(r.r)) then
        error("assumptions: only comparisons against 0 are supported, got " .. tostring(op))
    end
    local pred
    if op == ">" then pred = "positive"
    elseif op == ">=" then pred = "nonnegative"
    elseif op == "<" then pred = "negative"
    elseif op == "<=" then pred = "nonpositive"
    elseif op == "!=" then pred = "nonzero"
    elseif op == "=" then pred = "zero"
    else error("assumptions: unsupported relation operator '" .. tostring(op) .. "'") end
    return { make_fact(pred, l) }
end

-- 分割顶层逗号 (忽略括号内的逗号)
-- 按顶层逗号切分条件字符串，括号内的逗号不切（字符串 -> 子串数组）
local function split_top_commas(s)
    local out, depth, start = {}, 0, 1
    local i, n = 1, #s
    while i <= n do
        local ch = s:sub(i, i)
        if ch == "(" or ch == "[" or ch == "{" then depth = depth + 1
        elseif ch == ")" or ch == "]" or ch == "}" then depth = depth - 1
        elseif ch == "," and depth == 0 then
            out[#out + 1] = s:sub(start, i - 1)
            start = i + 1
        end
        i = i + 1
    end
    local tail = s:sub(start)
    if tail:match("%S") then out[#out + 1] = tail end
    return out
end

local parse_node_into

-- 解析逗号分隔的条件字符串并追加事实（字符串, 输出数组 -> nil）
local function parse_string_into(s, out)
    for _, chunk in ipairs(split_top_commas(s)) do
        local src = chunk:match("^%s*(.-)%s*$")
        if src ~= "" then
            -- parser 把 complex(a,b) 当作二元复数字面量; 谓词 complex(x) 单独处理
            local inner = src:match("^[Cc][Oo][Mm][Pp][Ll][Ee][Xx]%s*%((.*)%)$")
            if inner and not src:match("[%+%-%*/%^]%s*%(") then
                local parts = split_top_commas(inner)
                if #parts == 1 then
                    local E = require("cas.expr")
                    local a = E.parse(parts[1])
                    out[#out + 1] = make_fact("complex", a)
                    goto continue
                end
            end
            local E = require("cas.expr")
            local ok, node = pcall(E.parse, src)
            if not ok then
                error("assumptions: failed to parse condition '" .. src .. "': " .. tostring(node))
            end
            parse_node_into(node, out, src)
        end
        ::continue::
    end
end

-- 把单个条件节点（关系式/谓词/conditional/and）展开追加为事实（节点, 输出数组[, 原文] -> nil）
parse_node_into = function(e, out, src)
    if type(e) == "string" then
        parse_string_into(e, out)
        return
    end
    if not is_node(e) then error("assumptions: invalid condition") end
    if e.k == "rel" then
        local fs = rel_to_facts(e)
        for i = 1, #fs do out[#out + 1] = fs[i] end
        return
    elseif e.k == "call" then
        if e.name == "conditional" then
            -- conditional 的第 1 个参数是被包装的值，其余才是条件
            for i = 2, #e.args do parse_node_into(e.args[i], out) end
            return
        end
        local pred = canon_pred(e.name)
        if pred then
            if #e.args ~= 1 then
                error("assumptions: predicate '" .. e.name .. "' expects exactly 1 argument")
            end
            out[#out + 1] = make_fact(pred, e.args[1])
            return
        end
    elseif e.k == "logic" and e.op == "and" then
        for i = 1, #e.args do parse_node_into(e.args[i], out) end
        return
    end
    error("assumptions: invalid condition '" .. (src or (require("cas.format").tostring(e))) .. "'")
end

-- 解析任意形式的条件输入为事实列表（字符串/节点/节点表 -> 事实数组）
function A.parse_conditions(input)
    local out = {}
    if input == nil or input == false then return out end
    if type(input) == "string" then
        parse_string_into(input, out)
    elseif is_node(input) then
        parse_node_into(input, out)
    elseif type(input) == "table" then
        for i = 1, #input do
            local item = input[i]
            if type(item) == "string" then
                parse_string_into(item, out)
            elseif is_node(item) then
                parse_node_into(item, out)
            elseif item ~= nil then
                error("assumptions: invalid condition in list at index " .. tostring(i))
            end
        end
    else
        error("assumptions: invalid conditions of type " .. type(input))
    end
    return out
end

------------------------------------------------------------------------------
-- 作用域栈 API
------------------------------------------------------------------------------

-- 返回当前作用域层数（-> integer）
function A.depth() return #scopes end

-- 压入新的假设作用域并返回当前深度（条件 -> integer）
function A.push(facts)
    local parsed = A.parse_conditions(facts)
    scopes[#scopes + 1] = { facts = parsed }
    invalidate()
    return #scopes
end
A.assume = A.push

-- 弹出最内层作用域并返回剩余深度，栈空时报错（-> integer）
function A.pop()
    if #scopes == 0 then error("assumptions: scope stack underflow") end
    scopes[#scopes] = nil
    invalidate()
    return #scopes
end

-- 清空整个作用域栈（-> nil）
function A.reset()
    scopes = {}
    invalidate()
end

-- 在临时假设作用域中执行函数，结束后恢复栈并透传返回值（条件, 函数 -> 函数返回值）
function A.with(facts, fn)
    if type(facts) == "function" and fn == nil then
        -- 允许 A.with(fn) 等价于无新假设地执行
        fn = facts; facts = nil
    end
    if type(fn) ~= "function" then error("assumptions.with: fn must be a function") end
    A.push(facts)
    local res = table.pack(pcall(fn))
    -- 无论 fn 是否抛错都弹栈，保证作用域不泄漏
    A.pop()
    if not res[1] then error(res[2], 0) end
    return table.unpack(res, 2, res.n)
end

-- 返回当前全部活跃事实节点列表，由外到内（-> 节点数组，新表）
function A.current()
    local out = {}
    for si = 1, #scopes do
        local facts = scopes[si].facts
        for fi = 1, #facts do
            local f = facts[fi]
            out[#out + 1] = f.node
        end
    end
    return out
end

-- 判断是否存在任何活跃假设（-> boolean）
function A.active()
    for si = 1, #scopes do
        if #scopes[si].facts > 0 then return true end
    end
    return false
end

-- 返回当前矛盾描述列表（-> { {key=, pred=}, ... }）
function A.contradictions()
    rebuild()
    return state.contradictions
end

-- 判断当前假设是否自相矛盾（-> boolean）
function A.contradiction()
    rebuild()
    return #state.contradictions > 0
end

------------------------------------------------------------------------------
-- 查询
------------------------------------------------------------------------------

-- 查询单个谓词对某节点是否成立（规范谓词名, 节点 -> true | false | nil）
local function holds_node(pred, arg)
    rebuild()
    local key = Nd.key(arg)
    -- 该表达式已被标记矛盾时，任何性质都判为不成立
    if state.bad[key] then return false end
    local pk = state.pos[pred]
    if pk and pk[key] then return true end
    local nk = state.neg[pred]
    if nk and nk[key] then return false end
    return nil
end

-- 单条事实查询: pred 为规范化名, arg 为节点
-- 按谓词名查询某表达式是否成立，谓词名非法时报错（谓词名, 节点 -> true | false | nil）
function A.holds_fact(pred, arg)
    local p = canon_pred(pred)
    if not p then error("assumptions: unknown predicate '" .. tostring(pred) .. "'") end
    return holds_node(p, arg)
end

-- 查询一组条件的合取是否被当前假设蕴含（条件 -> true | false | nil）
function A.holds(input)
    local facts = A.parse_conditions(input)
    if #facts == 0 then return nil end
    local best = true
    for i = 1, #facts do
        local f = facts[i]
        local v = holds_node(f.pred, f.arg)
        -- 合取中任一条被否定即整体为假；有未知项则整体未知
        if v == false then return false end
        if v == nil then best = nil end
    end
    return best
end

-- 把参数转成节点后查询指定谓词（规范谓词名, 任意值 -> true | false | nil）
local function holds_pred(pred, x)
    return holds_node(pred, coerce(x))
end
-- 查询 real(x) 是否成立（表达式 -> true | false | nil）
function A.is_real(x) return holds_pred("real", x) end
-- 查询 complex(x) 是否成立（表达式 -> true | false | nil）
function A.is_complex(x) return holds_pred("complex", x) end
-- 查询 positive(x) 是否成立（表达式 -> true | false | nil）
function A.is_positive(x) return holds_pred("positive", x) end
-- 查询 negative(x) 是否成立（表达式 -> true | false | nil）
function A.is_negative(x) return holds_pred("negative", x) end
-- 查询 nonnegative(x) 是否成立（表达式 -> true | false | nil）
function A.is_nonnegative(x) return holds_pred("nonnegative", x) end
-- 查询 nonpositive(x) 是否成立（表达式 -> true | false | nil）
function A.is_nonpositive(x) return holds_pred("nonpositive", x) end
-- 查询 nonzero(x) 是否成立（表达式 -> true | false | nil）
function A.is_nonzero(x) return holds_pred("nonzero", x) end
-- 查询 zero(x) 是否成立（表达式 -> true | false | nil）
function A.is_zero(x) return holds_pred("zero", x) end
-- 查询 integer(x) 是否成立（表达式 -> true | false | nil）
function A.is_integer(x) return holds_pred("integer", x) end

------------------------------------------------------------------------------
-- 符号判定
------------------------------------------------------------------------------

local sign_of

-- 直接由假设给出的符号; 无则 nil
-- 仅依据当前假设栈推断节点符号（节点 -> 1 | -1 | 0 | nil）
local function assumed_sign(e)
    if not A.active() then return nil end
    if holds_node("positive", e) == true then return 1 end
    if holds_node("negative", e) == true then return -1 end
    if holds_node("zero", e) == true then return 0 end
    -- 非零且非负/非正时才能确定正负，仅有 nonnegative 不够
    local nn = holds_node("nonnegative", e)
    local np = holds_node("nonpositive", e)
    local nz = holds_node("nonzero", e)
    if nz == true then
        if nn == true then return 1 end
        if np == true then return -1 end
    end
    return nil
end

-- 负底数有理指数幂的符号判定（幂节点, 有理指数 -> 1 | -1 | nil）
local function sign_of_rat_pow(e, er)
    -- 负底数的有理数幂: 仅当分母为奇数时符号可判
    local p = N.I.to_int(R.num(er))
    local q = N.I.to_int(R.den(er))
    if p and q and q % 2 == 1 then
        if p % 2 == 0 then return 1 end
        return -1
    end
    return nil
end

-- 推断任意表达式节点的实符号，未知时返回 nil（表达式 -> 1 | -1 | 0 | nil）
sign_of = function(e)
    if e == nil then return nil end
    if type(e) ~= "table" then
        local ok, v = pcall(coerce, e)
        if not ok then return nil end
        e = v
    end
    local s = assumed_sign(e)
    if s ~= nil then return s end
    local k = e.k
    if k == "num" then return R.cmp(e.r, R.zero) end
    if k == "float" then
        if e.v ~= e.v then return nil end
        if e.v > 0 then return 1 elseif e.v < 0 then return -1 else return 0 end
    end
    if k == "inf" then
        if (e.s or 0) > 0 then return 1 elseif (e.s or 0) < 0 then return -1 end
        return nil
    end
    if k == "sym" then
        if e.name == "pi" or e.name == "e" or e.name == "phi"
            or e.name == "I" or e.name == "tau" then return 1 end
        return nil
    end
    if k == "mul" then
        local acc = 1
        for i = 1, #e.args do
            local t = sign_of(e.args[i])
            if t == nil then return nil end
            if t == 0 then return 0 end
            acc = acc * t
        end
        return acc
    end
    if k == "add" then
        -- 只有所有非零项同号时和才有确定符号
        local acc = nil
        for i = 1, #e.args do
            local t = sign_of(e.args[i])
            if t == nil then return nil end
            if t ~= 0 then
                if acc == nil then acc = t
                elseif acc ~= t then return nil end
            end
        end
        if acc == nil then return 0 end
        return acc
    end
    if k == "pow" then
        local bs = sign_of(e.b)
        if bs == nil then return nil end
        if bs > 0 then return 1 end
        if bs == 0 then
            local es = sign_of(e.e)
            if es == 1 then return 0 end
            return nil
        end
        -- bs < 0
        local ex = e.e
        if ex.k == "num" then return sign_of_rat_pow(e, ex.r) end
        if ex.k == "float" then
            local x = ex.v
            if x == math.floor(x) then return (math.abs(x) % 2 == 0) and 1 or -1 end
            return nil
        end
        if A.active() then
            if holds_node("integer", ex) == true then
                -- 整数但奇偶未知: 不能判定
                return nil
            end
        end
        return nil
    end
    if k == "call" then
        local n = e.name
        if n == "abs" or n == "exp" or n == "sqrt" then return 1 end
        if n == "sign" then
            local s2 = sign_of(e.args[1])
            if s2 == 1 then return 1 elseif s2 == -1 then return -1 end
            return nil
        end
        return nil
    end
    return nil
end

A.sign_of = sign_of

------------------------------------------------------------------------------
-- 条件包装
------------------------------------------------------------------------------

-- 把值转为表达式节点，无法识别时原样返回（任意 -> 节点或原值）
local function coerce_value(v)
    if is_node(v) then return v end
    if type(v) == "string" then return require("cas.expr").parse(v) end
    if type(v) == "number" then return Nd.num(R.rat(v, 1)) end
    return v
end

-- 构造 conditional 节点，无条件时直接返回原值（值, 条件 -> 节点）
function A.conditional(value, conds)
    local v = coerce_value(value)
    local facts = A.parse_conditions(conds)
    if #facts == 0 then return v end
    local args = { v }
    for i = 1, #facts do args[#args + 1] = facts[i].node end
    return Nd.call_raw("conditional", args)
end

-- 取出 conditional 节点的条件部分，非 conditional 返回空表（节点 -> 节点数组）
function A.conditions_of(value)
    if is_node(value) and value.k == "call" and value.name == "conditional" then
        local out = {}
        for i = 2, #value.args do out[#out + 1] = value.args[i] end
        return out
    end
    return {}
end

------------------------------------------------------------------------------
-- 语义查询: 连续性 / 周期性 / 单调性
------------------------------------------------------------------------------
-- A.continuous(expr, var) -> true | false | nil
--   初等函数在其自然定义域内连续 (多项式/有理函数/三角/反三角/双曲/exp/ln/
--   abs/sqrt 及四则、复合); 显式不连续函数 (sign/floor/ceil/round/factorial)
--   返回 false; 未知函数或无法判断返回 nil。
-- A.periodic(expr, var) -> 周期节点 | true | false | nil
--   true 表示常值 (任意正周期); 周期节点为最小基本周期的表达式 (如 sin -> 2*pi,
--   tan -> pi, sin(2*x) -> pi); false 表示 (在基本规则下) 非周期 (非常数多项式/
--   有理函数、exp(x)、ln(x)、abs(x)、sqrt(x) 等); nil 表示未知。
-- A.monotonic(expr, var) -> 1 (递增) | -1 (递减) | 0 (常数) | nil (未知)

-- 惰性获取 simplify 模块，避免加载期循环依赖（-> simplify 模块）
local function getS() return require("cas.simplify") end
-- 构造常数 0 的有理节点（-> 节点）
local function znode() return Nd.num(R.zero) end
-- 构造常数 1 的有理节点（-> 节点）
local function onode() return Nd.num(R.one) end

-- 确定语义查询所用的变量名：未给定时要求表达式恰有一个自由符号（表达式[, 变量] -> 符号名或 nil）
local function resolve_var(e, var)
    if var == nil then
        local fs = Nd.free_symbols(e)
        local names = {}
        for n in pairs(fs) do names[#names + 1] = n end
        if #names == 1 then return names[1] end
        return nil
    end
    if is_node(var) then
        if var.k == "sym" then return var.name end
        return nil
    end
    return tostring(var)
end

-- 提取关于 var 的仿射形式 a*var + b (a,b 为不含 var 的节点); 非线性返回 nil
-- （表达式, 变量名 -> 系数节点 a, 常数节点 b；非线性时返回 nil）
local function lin_parts(e, var)
    if not Nd.depends(e, var) then return znode(), e end
    local k = e.k
    if k == "sym" then return onode(), znode() end
    if k == "num" or k == "float" then return znode(), e end
    local S = getS()
    if k == "add" then
        local coeff, rest = znode(), znode()
        for i = 1, #e.args do
            local a, b = lin_parts(e.args[i], var)
            if not a then return nil end
            coeff = S.add(coeff, a)
            rest = S.add(rest, b)
        end
        return coeff, rest
    elseif k == "mul" then
        -- 乘积中至多允许一个因子依赖 var，其余整体作为系数乘入
        local dep_i
        local free = {}
        for i = 1, #e.args do
            local f = e.args[i]
            if Nd.depends(f, var) then
                if dep_i then return nil end
                dep_i = i
            else
                free[#free + 1] = f
            end
        end
        if not dep_i then return znode(), e end
        local a, b = lin_parts(e.args[dep_i], var)
        if not a then return nil end
        local mult = nil
        for i = 1, #free do
            if mult == nil then mult = free[i] else mult = S.mul(mult, free[i]) end
        end
        if mult == nil then mult = onode() end
        return S.mul(a, mult), S.mul(b, mult)
    elseif k == "pow" then
        -- 仅一次幂保持线性，高次幂一律视为非线性
        if not Nd.depends(e.e, var) and e.e.k == "num" and R.is_one(e.e.r) then
            return lin_parts(e.b, var)
        end
        return nil
    end
    return nil
end

-- 连续性
local CONT_CALLS = {
    sin = true, cos = true, tan = true, cot = true, sec = true, csc = true,
    asin = true, acos = true, atan = true, atan2 = true,
    sinh = true, cosh = true, tanh = true, asinh = true, acosh = true, atanh = true,
    exp = true, ln = true, log = true, log10 = true, log2 = true,
    abs = true, sqrt = true, cbrt = true, gamma = true, beta = true,
}
local DISC_CALLS = {
    sign = true, floor = true, ceil = true, round = true, factorial = true,
    mod = true, rem = true, binomial = true,
}

local continuous_node

-- 递归判断表达式关于 var 的连续性，三值逻辑（节点, 变量名 -> true | false | nil）
continuous_node = function(e, var)
    if not Nd.depends(e, var) then return true end
    local k = e.k
    if k == "num" or k == "float" or k == "sym" then return true end
    if k == "add" or k == "mul" then
        local res = true
        for i = 1, #e.args do
            local v = continuous_node(e.args[i], var)
            if v == false then return false end
            if v == nil then res = nil end
        end
        return res
    elseif k == "pow" then
        local bv = continuous_node(e.b, var)
        local ev = continuous_node(e.e, var)
        if bv == false or ev == false then return false end
        if bv == nil or ev == nil then return nil end
        return true
    elseif k == "call" then
        local nm = e.name
        if nm == "conditional" then return continuous_node(e.args[1], var) end
        if DISC_CALLS[nm] then return false end
        if not CONT_CALLS[nm] then return nil end
        local res = true
        for i = 1, #e.args do
            local v = continuous_node(e.args[i], var)
            if v == false then return false end
            if v == nil then res = nil end
        end
        return res
    end
    return nil
end

-- 周期性辅助
-- 欧几里得算法求最大公约数（整数, 整数 -> 非负整数）
local function igcd(a, b)
    a, b = math.abs(a), math.abs(b)
    while b ~= 0 do a, b = b, a % b end
    return a
end

-- 两个有理数的最小公倍数（有理数, 有理数 -> 有理数）
local function rat_lcm(a, b)
    a, b = R.abs(a), R.abs(b)
    local an, ad = R.num(a), R.den(a)
    local bn, bd = R.num(b), R.den(b)
    -- lcm(p/q, r/s) = lcm(p, r) / gcd(q, s)
    local ln = (an // igcd(an, bn)) * bn
    local gd = igcd(ad, bd)
    return R.rat(ln, gd)
end

-- 把有理数倍表示为 k*pi 节点（有理数 -> 节点）
local function period_node_from_rat(k)
    local S = getS()
    return S.mul(Nd.num(k), Nd.sym("pi"))
end

-- 解析周期节点的形态，返回 { c = 有理系数, base = "pi" | "one" }（节点 -> 表或 nil）
local function period_info(node)
    if type(node) ~= "table" or node.k == nil then return nil end
    if node.k == "num" then return { c = R.abs(node.r), base = "one" } end
    if node.k == "sym" and node.name == "pi" then return { c = R.one, base = "pi" } end
    if node.k == "mul" then
        local S = getS()
        local coeff, rest = S.split_term(node)
        -- 只接受纯系数乘以 pi 的形态，含函数值(fv)的系数不算
        if rest ~= nil and rest.k == "sym" and rest.name == "pi"
            and not (type(coeff) == "table" and coeff.fv ~= nil) then
            return { c = R.abs(coeff), base = "pi" }
        end
    end
    return nil
end

-- 合并两个周期（周期节点|true|false|nil, 周期节点|true|false|nil -> 周期节点|true|false|nil）
local function combine_periods(p1, p2)
    if p1 == true then return p2 end
    if p2 == true then return p1 end
    if p1 == false or p2 == false then return false end
    if p1 == nil or p2 == nil then return nil end
    local i1, i2 = period_info(p1), period_info(p2)
    if not i1 or not i2 then return nil end
    if i1.base ~= i2.base then return nil end   -- pi 与有理数不可公度
    local c = rat_lcm(i1.c, i2.c)
    if i1.base == "one" then return Nd.num(c) end
    return period_node_from_rat(c)
end

-- 求三角函数 f(k*x) 的周期，coeff 为 k（函数名, 系数节点 -> 周期节点|true|nil）
local function linear_period(kind, coeff)
    if coeff == nil then return nil end
    local base_rat = (kind == "tan" or kind == "cot") and R.one or R.rat(2, 1)
    if coeff.k == "num" then
        local c = R.abs(coeff.r)
        if R.is_zero(c) then return true end
        return period_node_from_rat(R.div(base_rat, c))
    end
    if coeff.k == "float" then
        local c = math.abs(coeff.v)
        if c == 0 then return true end
        local base = (kind == "tan" or kind == "cot") and 1 or 2
        -- 用 17 位有效数字打印再转有理数，尽量还原浮点系数的本意
        return period_node_from_rat(R.from_string(string.format("%.17g", base / c)))
    end
    local kpi
    if coeff.k == "sym" and coeff.name == "pi" then
        kpi = R.one
    elseif coeff.k == "mul" then
        local S = getS()
        local cc, rest = S.split_term(coeff)
        if rest ~= nil and rest.k == "sym" and rest.name == "pi"
            and not (type(cc) == "table" and cc.fv ~= nil) then
            kpi = R.abs(cc)
        end
    end
    if kpi then
        if R.is_zero(kpi) then return nil end
        -- a = k*pi: 2*pi/(k*pi) = 2/k (有理周期, pi 约去)
        return Nd.num(R.div(base_rat, kpi))
    end
    return nil
end

local NONPERIODIC_UNARY = {
    exp = true, ln = true, log = true, log10 = true, log2 = true,
    sqrt = true, cbrt = true, abs = true, sign = true,
    floor = true, ceil = true, round = true, gamma = true,
}

local periodic_node

-- 递归判断表达式关于 var 的周期性，三值逻辑（节点, 变量名 -> 周期节点 | true | false | nil）
periodic_node = function(e, var)
    if not Nd.depends(e, var) then return true end
    local k = e.k
    if k == "sym" then return false end
    if k == "num" or k == "float" then return true end
    if k == "add" or k == "mul" then
        local acc = true
        local saw_false, saw_nil = false, false
        for i = 1, #e.args do
            local p = periodic_node(e.args[i], var)
            if p == false then saw_false = true
            elseif p == nil then saw_nil = true
            elseif p ~= true then
                if acc == true then acc = p else acc = combine_periods(acc, p) end
            end
        end
        -- 非周期项与未知项同时出现时只能给未知
        if saw_false then
            if saw_nil then return nil end
            return false
        end
        if saw_nil then return nil end
        return acc
    elseif k == "pow" then
        local base, ex = e.b, e.e
        if not Nd.depends(ex, var) then
            if not Nd.depends(base, var) then return true end
            local bp = periodic_node(base, var)
            if bp == true then return true end
            if bp == false then return false end
            if bp == nil then return nil end
            -- sin/cos 的偶次正幂: 周期减半 (sin(x)^2 周期 pi)
            if ex.k == "num" and R.is_int(ex.r) and base.k == "call"
                and (base.name == "sin" or base.name == "cos") then
                local n = R.to_number(ex.r)
                if n > 0 and n % 2 == 0 then
                    local a = lin_parts(base.args[1], var)
                    if a then
                        local p = linear_period("tan", a)
                        if p ~= nil then return p end
                    end
                end
            end
            return bp
        end
        if not Nd.depends(base, var) then
            -- 常底数 c^g(x) 与 g 同周期
            return periodic_node(ex, var)
        end
        local bp = periodic_node(base, var)
        local ep = periodic_node(ex, var)
        if bp == false or ep == false then
            if bp == nil or ep == nil then return nil end
            return false
        end
        return nil
    elseif k == "call" then
        local nm = e.name
        if nm == "conditional" then return periodic_node(e.args[1], var) end
        if nm == "sin" or nm == "cos" or nm == "tan" or nm == "cot" then
            local arg = e.args[1]
            if not Nd.depends(arg, var) then return true end
            local a = lin_parts(arg, var)
            if a then
                local p = linear_period(nm, a)
                if p ~= nil then return p end
            end
            local ap = periodic_node(arg, var)
            if ap == true then return true end
            if ap == false then return false end
            if ap == nil then return nil end
            return ap
        end
        if nm == "abs" then
            -- |sin|、|cos| 周期减半为 pi 类
            local arg = e.args[1]
            if arg.k == "call" and (arg.name == "sin" or arg.name == "cos"
                or arg.name == "tan" or arg.name == "cot") then
                local a = lin_parts(arg.args[1], var)
                if a then
                    local p = linear_period("tan", a)
                    if p ~= nil then return p end
                end
            end
        end
        if NONPERIODIC_UNARY[nm] then
            local ap = periodic_node(e.args[1], var)
            if ap == true then return true end
            if ap == false then return false end
            if ap == nil then return nil end
            return ap
        end
        -- 未知/其它函数: 对周期参数保持该周期; 含非周期参数时无法判断
        local acc = true
        local saw_false, saw_nil, any_dep = false, false, false
        for i = 1, #e.args do
            local arg = e.args[i]
            if Nd.depends(arg, var) then
                any_dep = true
                local ap = periodic_node(arg, var)
                if ap == false then saw_false = true
                elseif ap == nil then saw_nil = true
                elseif ap ~= true then
                    if acc == true then acc = ap else acc = combine_periods(acc, ap) end
                end
            end
        end
        if saw_false or saw_nil then return nil end
        if not any_dep then return true end
        return acc
    end
    return nil
end

-- 查询表达式关于变量的连续性（表达式[, 变量] -> true | false | nil）
function A.continuous(expr, var)
    local e = coerce(expr)
    local v = resolve_var(e, var)
    if v == nil then
        if next(Nd.free_symbols(e)) == nil then return true end
        return nil
    end
    return continuous_node(e, v)
end

-- 查询表达式关于变量的周期性（表达式[, 变量] -> 周期节点 | true | false | nil）
function A.periodic(expr, var)
    local e = coerce(expr)
    local v = resolve_var(e, var)
    if v == nil then
        if next(Nd.free_symbols(e)) == nil then return true end
        return nil
    end
    return periodic_node(e, v)
end

-- 查询表达式关于变量的单调性（表达式[, 变量] -> 1 | -1 | 0 | nil）
function A.monotonic(expr, var)
    local e = coerce(expr)
    local v = resolve_var(e, var)
    if v == nil then
        if next(Nd.free_symbols(e)) == nil then return 0 end
        return nil
    end
    if not Nd.depends(e, v) then return 0 end
    -- 优先按仿射 a*v+b 的斜率符号判断
    local a = lin_parts(e, v)
    if a then
        if a.k == "num" then
            local c = R.cmp(a.r, R.zero)
            if c > 0 then return 1 elseif c < 0 then return -1 else return 0 end
        elseif a.k == "float" then
            if a.v > 0 then return 1 elseif a.v < 0 then return -1 else return 0 end
        elseif not Nd.depends(a, v) then
            local s = sign_of(a)
            if s == 1 then return 1 elseif s == -1 then return -1 end
        end
    end
    local k = e.k
    if k == "call" then
        -- 单调初等函数在复合时继承内层仿射斜率的符号
        local nm = e.name
        if nm == "exp" or nm == "ln" or nm == "log" or nm == "log10"
            or nm == "log2" or nm == "sqrt" or nm == "cbrt" then
            local c = lin_parts(e.args[1], v)
            if c then
                if c.k == "num" then
                    local s = R.cmp(c.r, R.zero)
                    if s > 0 then return 1 elseif s < 0 then return -1 end
                elseif c.k == "float" then
                    if c.v > 0 then return 1 elseif c.v < 0 then return -1 end
                end
            end
        end
    elseif k == "pow" then
        -- 奇数次幂 v^n 在实数域严格递增
        if not Nd.depends(e.e, v) and e.e.k == "num" and R.is_int(e.e.r)
            and e.b.k == "sym" and e.b.name == v then
            local n = R.to_number(e.e.r)
            if n > 0 and n % 2 == 1 then return 1 end
        end
    end
    return nil
end

return A
