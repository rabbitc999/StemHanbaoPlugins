-- cas.diff: 符号求导 (显式导数 / 在点处求导 / 高阶导数)
--
-- 设计:
--   * 所有结果都用 E.add / E.mul / E.pow / E.call 等智能构造器组装,
--     由化简引擎保持规范形式 (不直接拼裸 AST)。
--   * 幂/商/积走纯代数法则; 初等函数查表。
--   * 未知函数、无法表示的组合结构返回未求值节点 call("diff", (f, x)),
--     绝不静默给出错误结果。
--   * asin/acos 的导数对 sqrt(1 - sin(u)^2) 做形式替换为 abs(cos(u))
--     (cos 同理), 对应 LMCAS 语料的实值约定: d(asin(sin(x))) = cos(x)/abs(cos(x))。
--
-- 导出:
--   diff(e, var)            -> 节点   一阶导数
--   diff_at(e, var, point)  -> 节点   求导后在 var = point 处代换并化简
--   higher(e, var, n)       -> 节点   n 阶导数 (n = 0 返回原式化简)
--   diffn = higher

local N = require("cas.numbers")
local R = N.R
local Nd = require("cas.node")
local S = require("cas.simplify")
local E = require("cas.expr")

local DIFF = {}

local ZERO = Nd.num(R.zero)
local ONE = Nd.num(R.one)
local TWO = Nd.num(R.rat(2, 1))
local HALF = Nd.num(R.rat(1, 2))

------------------------------------------------------------------------------
-- 小工具
------------------------------------------------------------------------------

-- 取变量名（符号节点或字符串 -> 字符串；否则报错）
local function varname(v)
    if type(v) == "string" then return v end
    if type(v) == "table" and v.k == "sym" then return v.name end
    error("diff: variable must be a symbol node or a string, got " .. type(v), 3)
end

-- 把输入统一为表达式节点（字符串解析、数字包装，其余要求已有 k 字段；e: 任意, who: 报错前缀 -> 节点）
local function coerce_expr(e, who)
    if type(e) == "string" then return E.parse(e) end
    if type(e) == "number" then return E.num(e) end
    if type(e) == "table" and e.k ~= nil then return e end
    error((who or "diff") .. ": first argument must be an expression node", 3)
end

-- 判断是否为数值 0 节点（e: 节点 -> boolean）
local function is_zero_node(e)
    return type(e) == "table" and e.k == "num" and R.is_zero(e.r)
end

-- 构造一元函数调用节点（name: 函数名, x: 参数节点 -> 节点）
local function fn(name, x) return E.call(name, x) end
-- 平方（x: 节点 -> 节点）
local function sq(x) return E.pow(x, TWO) end

-- 表达式是否 (自由地) 依赖 name; 不定积分 integral_v body 对积分变量本身求导时
-- 视为依赖 (微积分基本定理)。
local function depends(e, name)
    if e == nil then return false end
    if e.k == "integral" and e.lower == nil and e.upper == nil and e.var == name then
        return true
    end
    return Nd.depends(e, name)
end

-- 未求值形式: diff(expr, x)（e: 被求导节点, name: 变量名 -> 节点）
local function unevaluated(e, name)
    return Nd.call_raw("diff", { e, Nd.sym(name) })
end

------------------------------------------------------------------------------
-- asin/acos 导数中的形式替换:
--   sqrt(1 - sin(u)^2) -> abs(cos(u)),  sqrt(1 - cos(u)^2) -> abs(sin(u))
------------------------------------------------------------------------------

-- 若 base 表示 1 - f^2 则返回 f, 否则 nil（base: 节点 -> 节点或 nil）
local function one_minus_square(base)
    if base.k ~= "add" then return nil end
    local ones, f = 0, nil
    for i = 1, #base.args do
        local t = base.args[i]
        if t.k == "num" and R.is_one(t.r) then
            ones = ones + 1
        else
            -- 除常数 1 外只允许出现一个形如 -f^2 的项
            if f ~= nil then return nil end
            local g = nil
            if t.k == "mul" then
                local coeff, rest = S.split_term(t)
                -- 系数可能是有理数 (Rat 为普通 table) 或浮点包装 {fv=...}
                local is_float_coeff = type(coeff) == "table" and coeff.fv ~= nil
                if not is_float_coeff and R.cmp(coeff, R.neg_one) == 0
                    and rest ~= nil and rest.k == "pow"
                    and rest.e.k == "num" and R.cmp(rest.e.r, TWO.r) == 0 then
                    g = rest.b
                end
            end
            if g == nil then return nil end
            f = g
        end
    end
    if ones ~= 1 or f == nil then return nil end
    return f
end

-- 若 base = 1 - sin(u)^2 -> abs(cos(u)); base = 1 - cos(u)^2 -> abs(sin(u))（base: 节点 -> 节点或 nil）
local function sqrt_trig_replacement(base)
    local f = one_minus_square(base)
    if f == nil then return nil end
    if f.k == "call" and #f.args == 1 then
        if f.name == "sin" then return E.call("abs", E.call("cos", f.args[1])) end
        if f.name == "cos" then return E.call("abs", E.call("sin", f.args[1])) end
    end
    return nil
end

-- 自底向上遍历表达式，把 sqrt(1 - sin/cos(u)^2) 形式改写为 abs(...)（e: 节点, depth: 递归深度 -> 节点）
local function rewrite_trig_sqrt(e, depth)
    depth = depth or 0
    if depth > 200 or type(e) ~= "table" then return e end
    local k = e.k
    if k == "pow" then
        if e.e.k == "num" and R.cmp(e.e.r, HALF.r) == 0 then
            local rep = sqrt_trig_replacement(e.b)
            if rep then return rep end
        end
        local b = rewrite_trig_sqrt(e.b, depth + 1)
        local ex = rewrite_trig_sqrt(e.e, depth + 1)
        if b ~= e.b or ex ~= e.e then return E.pow(b, ex) end
        return e
    elseif k == "mul" or k == "add" or k == "call" then
        local changed = false
        local args = {}
        for i = 1, #e.args do
            local c = rewrite_trig_sqrt(e.args[i], depth + 1)
            args[i] = c
            if c ~= e.args[i] then changed = true end
        end
        -- 无变化时直接复用原节点，避免无谓重建
        if not changed then return e end
        if k == "mul" then return E.mul(args) end
        if k == "add" then return E.add(args) end
        return E.call(e.name, args)
    end
    return e
end

------------------------------------------------------------------------------
-- 初等函数导数规则 (一元): rule(u, du) -> 节点
------------------------------------------------------------------------------

local RULES = {}

RULES.sin = function(u, du) return E.mul(fn("cos", u), du) end
RULES.cos = function(u, du) return E.mul(E.neg(fn("sin", u)), du) end
RULES.tan = function(u, du) return E.div(du, sq(fn("cos", u))) end
RULES.cot = function(u, du) return E.neg(E.div(du, sq(fn("sin", u)))) end
RULES.sec = function(u, du) return E.div(E.mul(du, fn("sin", u)), sq(fn("cos", u))) end
RULES.csc = function(u, du) return E.neg(E.div(E.mul(du, fn("cos", u)), sq(fn("sin", u)))) end

RULES.sinh = function(u, du) return E.mul(fn("cosh", u), du) end
RULES.cosh = function(u, du) return E.mul(fn("sinh", u), du) end
RULES.tanh = function(u, du) return E.div(du, sq(fn("cosh", u))) end

-- 反三角: 根号内 1 - u^2; 若 u = sin(v)/cos(v) 用 trig_sqrt 替换为 |cos v| / |sin v|
local function inverse_circular_radicand(u)
    local rad = E.sqrt(E.sub(ONE, sq(u)))
    return rewrite_trig_sqrt(rad)
end
RULES.asin = function(u, du)
    local r = inverse_circular_radicand(u)
    return rewrite_trig_sqrt(E.div(du, r))
end
RULES.acos = function(u, du)
    local r = inverse_circular_radicand(u)
    return E.neg(rewrite_trig_sqrt(E.div(du, r)))
end
RULES.atan = function(u, du)
    return E.div(du, E.add(ONE, sq(u)))
end

RULES.asinh = function(u, du)
    return E.div(du, E.sqrt(E.add(ONE, sq(u))))
end
RULES.acosh = function(u, du)
    return E.div(du, E.mul(E.sqrt(E.sub(u, ONE)), E.sqrt(E.add(u, ONE))))
end
RULES.atanh = function(u, du)
    return E.div(du, E.sub(ONE, sq(u)))
end

RULES.exp = function(u, du) return E.mul(E.call("exp", u), du) end
RULES.ln = function(u, du) return E.div(du, u) end
RULES.log10 = function(u, du)
    return E.div(du, E.mul(u, E.call("ln", E.num(10))))
end
RULES.sqrt = function(u, du)
    return E.div(du, E.mul(TWO, E.sqrt(u)))
end
RULES.expm1 = function(u, du) return E.mul(E.call("exp", u), du) end
RULES.log1p = function(u, du) return E.div(du, E.add(ONE, u)) end

RULES.abs = function(u, du)
    -- d|u| = (u/|u|) * u'
    return E.mul(E.div(u, fn("abs", u)), du)
end
RULES.sign = function(u, du) return ZERO end          -- 除 x=0 外恒为局部常数
RULES.floor = function(u, du) return ZERO end         -- 几乎处处
RULES.ceil = function(u, du) return ZERO end
RULES.round = function(u, du) return ZERO end

-- 2/sqrt(pi) 常数因子（erf/erfc 导数共用）-> 节点
local function two_over_sqrt_pi()
    return E.div(TWO, E.sqrt(E.sym("pi")))
end
RULES.erf = function(u, du)
    return E.mul(two_over_sqrt_pi(), E.call("exp", E.neg(sq(u))), du)
end
RULES.erfc = function(u, du)
    return E.neg(E.mul(two_over_sqrt_pi(), E.call("exp", E.neg(sq(u))), du))
end
RULES.gamma = function(u, du)
    return E.mul(E.call("gamma", u), E.call("digamma", u), du)
end
RULES.lambert_w = function(u, du)
    -- W'(u) = W(u) / (u * (1 + W(u)))
    local w = E.call("lambert_w", u)
    return E.div(E.mul(w, du), E.mul(u, E.add(ONE, w)))
end

------------------------------------------------------------------------------
-- 递归求导核心
------------------------------------------------------------------------------

local diff_node, deriv_product, diff_mul, diff_pow, diff_call, diff_integral, diff_sum

-- 乘积的导数: d(∏ f_i) = Σ_j f_j' * ∏_{i≠j} f_i
-- @param facs 因子节点数组
-- @param name 求导变量名
-- @param depth 递归深度
-- @return 导数节点
deriv_product = function(facs, name, depth)
    local n = #facs
    if n == 0 then return ZERO end
    local terms = {}
    for j = 1, n do
        local dj = diff_node(facs[j], name, depth)
        if not is_zero_node(dj) then
            local fs = {}
            for i = 1, n do
                if i ~= j then fs[#fs + 1] = facs[i] end
            end
            fs[#fs + 1] = dj
            terms[#terms + 1] = E.mul(fs)
        end
    end
    if #terms == 0 then return ZERO end
    if #terms == 1 then return terms[1] end
    return E.add(terms)
end

-- 判断因子是否为负整数幂（f: 节点 -> boolean）
local function is_neg_int_pow(f)
    return f.k == "pow" and f.e.k == "num" and R.is_int(f.e.r) and R.cmp(f.e.r, R.zero) < 0
end

-- 乘法: 无负整数幂因子时用多因子乘积法则; 否则按 N/D 用商法则:
--   d(N/D) = (N'*D - N*D') / D^2   (保持单一分式, 便于外部约分)
-- @param e mul 节点
-- @param name 求导变量名
-- @param depth 递归深度
-- @return 导数节点
diff_mul = function(e, name, depth)
    local args = e.args
    local numf, denf = {}, {}
    local has_den = false
    for i = 1, #args do
        local f = args[i]
        if is_neg_int_pow(f) then
            has_den = true
            denf[#denf + 1] = E.pow(f.b, E.neg(f.e))
        else
            numf[#numf + 1] = f
        end
    end
    if not has_den then
        return deriv_product(args, name, depth)
    end
    local N = (#numf == 0) and ONE or (#numf == 1) and numf[1] or E.mul(numf)
    local D = (#denf == 1) and denf[1] or E.mul(denf)
    local dN = deriv_product(numf, name, depth)
    local dD = deriv_product(denf, name, depth)
    local top = E.sub(E.mul(dN, D), E.mul(N, dD))
    if is_zero_node(top) then return ZERO end
    return E.div(top, E.pow(D, TWO))
end

-- 幂: 常数幂 / 常数底数 / 一般幂指函数
-- @param u 底数节点
-- @param v 指数节点
-- @param name 求导变量名
-- @param depth 递归深度
-- @return 导数节点
diff_pow = function(u, v, name, depth)
    local du = diff_node(u, name, depth)
    local dv = diff_node(v, name, depth)
    local u_dep = not is_zero_node(du)
    local v_dep = not is_zero_node(dv)
    if not u_dep and not v_dep then return ZERO end
    if not v_dep then
        -- v 关于 name 为常数: (u^v)' = v * u^(v-1) * u'
        return E.mul(v, E.pow(u, E.sub(v, ONE)), du)
    end
    if not u_dep then
        -- 底数为常数: (a^v)' = a^v * ln(a) * v'   (0^v 恒为 0 处视作 0)
        if u.k == "num" and R.is_zero(u.r) then return ZERO end
        return E.mul(E.pow(u, v), dv, E.call("ln", u))
    end
    -- 一般: (u^v)' = u^v * (v'*ln(u) + v*u'/u)
    local p = E.pow(u, v)
    local inner = E.add(E.mul(dv, E.call("ln", u)), E.div(E.mul(v, du), u))
    return E.mul(p, inner)
end

-- 函数调用求导：atan2 特判、未支持形式保持未求值、其余查 RULES 表（e: call 节点, name: 变量名, depth: 深度 -> 节点）
diff_call = function(e, name, depth)
    local cname, args = e.name, e.args
    if cname == "atan2" then
        if #args ~= 2 then
            error("diff: atan2 requires exactly 2 arguments (y, x); got "
                .. tostring(#args), 0)
        end
        -- atan2(y,x): ∂/∂y = x/(x^2+y^2), ∂/∂x = -y/(x^2+y^2)
        local y, x = args[1], args[2]
        local dy = diff_node(y, name, depth)
        local dx = diff_node(x, name, depth)
        local num = E.sub(E.mul(x, dy), E.mul(y, dx))
        local den = E.add(sq(x), sq(y))
        return E.div(num, den)
    end
    -- 结构上不认识的调用: 保持未求值 (不静默猜测)
    if cname == "max" or cname == "min" or cname == "binomial"
        or cname == "diff" or cname == "digamma" then
        return unevaluated(e, name)
    end
    if cname == "factorial" then
        -- 仅常数阶乘的导数为 0，符号阶乘保留未求值
        if #args == 1 and (args[1].k == "num" or args[1].k == "float") then return ZERO end
        return unevaluated(e, name)
    end
    local rule = RULES[cname]
    if rule == nil or #args ~= 1 then
        -- 未知函数 / 多参数未知形式: call("diff", (e, x))
        return unevaluated(e, name)
    end
    local u = args[1]
    local du = diff_node(u, name, depth)
    return rule(u, du)
end

-- 变限积分 (微积分基本定理 + 莱布尼茨):
--   d/dx ∫_{a(x)}^{b(x)} f(x,t) dt = f(x,b)*b' - f(x,a)*a' + ∫ a^b ∂f/∂x dt
-- @param e integral 节点
-- @param name 求导变量名
-- @param depth 递归深度
-- @return 导数节点
diff_integral = function(e, name, depth)
    local body, bvar = e.body, e.var
    local lo, hi = e.lower, e.upper
    if lo == nil and hi == nil then
        -- 不定积分 ∫ body d(bvar): 对同名变量求导得到被积函数
        if bvar == name then return E.simplify(body) end
        return ZERO
    end
    local terms = {}
    if hi ~= nil then
        local dhi = diff_node(hi, name, depth)
        if not is_zero_node(dhi) then
            terms[#terms + 1] = E.mul(dhi, E.subs(body, bvar, hi))
        end
    end
    if lo ~= nil then
        local dlo = diff_node(lo, name, depth)
        if not is_zero_node(dlo) then
            terms[#terms + 1] = E.mul(E.neg(dlo), E.subs(body, bvar, lo))
        end
    end
    if bvar ~= name and Nd.depends(body, name) then
        local dbody = diff_node(body, name, depth)
        if not is_zero_node(dbody) then
            terms[#terms + 1] = Nd.integral(dbody, bvar, lo, hi)
        end
    end
    return E.add(terms)
end

-- 有限求和: 上下限与求导变量无关时逐项求导; 否则保留未求值
-- @param e sum 节点
-- @param name 求导变量名
-- @param depth 递归深度
-- @return 导数节点
diff_sum = function(e, name, depth)
    if e.var == name then return unevaluated(e, name) end
    if depends(e.lower, name) or depends(e.upper, name) then
        return unevaluated(e, name)
    end
    local dbody = diff_node(e.body, name, depth)
    if is_zero_node(dbody) then return ZERO end
    return Nd.sum(dbody, e.var, e.lower, e.upper)
end

-- 递归求导主函数（e: 节点, name: 变量名, depth: 递归深度 -> 导数节点）
diff_node = function(e, name, depth)
    if depth > 400 then
        error("diff: expression nesting too deep (possible cycle)", 0)
    end
    if type(e) ~= "table" or e.k == nil then
        error("diff: expected an expression node, got " .. type(e), 0)
    end
    if not depends(e, name) then return ZERO end
    local k = e.k
    local nd = depth + 1
    if k == "sym" then
        return (e.name == name) and ONE or ZERO
    elseif k == "num" or k == "float" or k == "inf" or k == "bool" then
        return ZERO
    elseif k == "add" then
        local terms = {}
        for i = 1, #e.args do terms[i] = diff_node(e.args[i], name, nd) end
        return E.add(terms)
    elseif k == "mul" then
        return diff_mul(e, name, nd)
    elseif k == "pow" then
        return diff_pow(e.b, e.e, name, nd)
    elseif k == "call" then
        return diff_call(e, name, nd)
    elseif k == "integral" then
        return diff_integral(e, name, nd)
    elseif k == "sum" then
        return diff_sum(e, name, nd)
    elseif k == "product" or k == "limit" then
        -- 乘积节点 / 极限: 不在本模块职责内, 保留未求值
        return unevaluated(e, name)
    else
        -- rel / logic / vector / matrix / finite_set / interval ...: 不静默猜测
        return unevaluated(e, name)
    end
end

------------------------------------------------------------------------------
-- 对外接口
------------------------------------------------------------------------------

-- 一阶导数
-- @param e 表达式节点或字符串
-- @param var 变量（符号节点或字符串）
-- @return 化简后的导数节点
function DIFF.diff(e, var)
    local name = varname(var)
    e = coerce_expr(e, "diff")
    local r = diff_node(e, name, 0)
    return E.simplify(r)
end

-- 把求值点统一为节点（节点 / 数字 / 字符串 -> 节点）
local function coerce_point(p)
    if type(p) == "table" and p.k ~= nil then return p end
    if type(p) == "number" then return E.num(p) end
    if type(p) == "string" then return E.parse(p) end
    error("diff: point must be a node, number, or string", 3)
end

-- diff_at(e, var, point) -> 节点: 先求导, 再在 var = point 处代换并化简
-- @param e 表达式节点或字符串
-- @param var 变量（符号节点或字符串）
-- @param point 求值点（节点、数字或字符串）
-- @return 代入后的导数节点
function DIFF.diff_at(e, var, point)
    local name = varname(var)
    local d = DIFF.diff(e, var)
    return E.subs(d, name, coerce_point(point))
end

-- higher(e, var, n) -> 节点: n 阶导数（n 可为整数或整数节点，最大 500）
-- @param e 表达式节点或字符串
-- @param var 变量（符号节点或字符串）
-- @param n 阶数，缺省为 1
-- @return n 阶导数节点
function DIFF.higher(e, var, n)
    local name = varname(var)
    if n == nil then n = 1 end
    if type(n) == "table" and n.k == "num" and R.is_int(n.r) then
        n = N.I.to_int(R.num(n.r))
    end
    if type(n) ~= "number" or n ~= math.floor(n) or n < 0 then
        error("diff.higher: order 'n' must be a non-negative integer", 2)
    end
    if n > 500 then
        error("diff.higher: order 'n' is too large (max 500)", 2)
    end
    local r = coerce_expr(e, "diff.higher")
    for _ = 1, n do
        r = DIFF.diff(r, name)
    end
    return r
end

DIFF.diffn = DIFF.higher

setmetatable(DIFF, { __call = function(_, e, var) return DIFF.diff(e, var) end })

return DIFF
