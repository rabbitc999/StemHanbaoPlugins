-- cas.multivar: 多元积分与向量分析定理
--
-- 最终导出函数签名（参数均为 AST 节点，除注明外；变量名可用字符串或 {k="sym"} 符号节点；
-- 数值可用 Lua number，表达式字符串会被 E.parse；积分区域 domain 统一支持以下写法：
--   vector(var, lower, upper) 节点 | {var=, lower=, upper=} | {var=, lo=, hi=} | {var, lower, upper}
--   | {lower, upper}（此时变量名来自对应位置参数或 domains 中内嵌的变量）):
--
--   integrate_multiple(expr, vars, domains, opts?)
--       vars: 变量名数组（或单个变量名/符号节点），顺序与 CLI 一致：
--             从最内层到最外层（innermost -> outermost）。
--       domains: 与 vars 对应的积分区域数组；每项可为 {lower, upper} 或完整 domain 写法。
--               若 domains 每项自带变量（vector(var,lo,hi) 等），vars 可为 nil。
--       返回: 节点（精确结果；无法求出时为嵌套的 integral 节点）。
--
--   curve_integral_scalar(field, curve, param, lower, upper, opts?)
--       field: 标量场表达式，默认坐标名为 x,y（2D 曲线）或 x,y,z（3D 曲线）。
--       curve: vector(x(t), y(t)[, z(t)]) 节点（或 Lua 数组，长度 2 或 3）。
--       param: 曲线参数名（字符串/符号节点）；lower, upper: 参数范围。
--       opts.coordinates: 覆盖场的坐标名数组，如 {"x","y"} 或 {"u","v","w"}。
--       计算: ∫_lower^upper field(r(t)) * |r'(t)| dt。
--       返回: 节点。
--
--   curve_integral_vector(field, curve, param, lower, upper, opts?)
--       field: 向量场 vector(F1,F2[,F3])，分量数须与曲线维数相同。
--       计算: ∫_lower^upper field(r(t)) · r'(t) dt。
--       返回: 节点。
--
--   surface_integral_scalar(field, surface, params, domains, opts?)
--   surface_integral_vector(field, surface, params, domains, opts?)
--   stokes_theorem(field, surface, params, domains, opts?)
--       surface: vector(x(u,v), y(u,v), z(u,v)) 节点（或长度 3 的 Lua 数组）。
--       params 的三种写法（按元素个数判定）:
--         * 长度 2：{outer_param, inner_param} 曲面参数名，顺序与 domains 一致（OUTER, INNER）；
--                   场的坐标名默认 {"x","y","z"}（可用 opts.coordinates 覆盖）。
--         * 长度 3：{cx, cy, cz} 场的坐标名（参考 CLI 的 --variable X Y Z）；曲面参数名必须
--                   由 domains 内嵌变量给出（或 opts.outer_param / opts.inner_param）。
--         * nil    ：同长度 3 的默认情形（场坐标默认 {"x","y","z"}，参数名取自 domains）。
--       domains: {outer_domain, inner_domain}，顺序与参考 CLI 相同（OUTER 在前，INNER 在后）。
--                内层积分先算（inner 可为 outer 的变量函数），外层后算。
--       opts.outer_param / opts.inner_param: 补充曲面参数名（当 params 为坐标名时）。
--       法向约定（与参考实现一致）: n = (∂r/∂outer) × (∂r/∂inner)。
--       surface_integral_scalar: ∫∫ field(r) * |n| dinner douter。
--       surface_integral_vector: ∫∫ field(r) · n dinner douter。
--       stokes_theorem: ∫∫ curl(field)(r) · n dinner douter（计算散度定理公式本身，不检查拓扑假设）。
--       返回: 节点。
--
--   greens_theorem(field, vars, domains)
--       field: 向量场 vector(P, Q)；vars: {x, y}（2 个坐标名）。
--       domains: 2 个积分区域（x 的外层区域与 y 的内层区域）。若区域自带变量，按变量名
--                自动配对（x 外层、y 内层）；若为裸 {lower, upper}，按 {outer(x), inner(y)} 顺序。
--       计算: ∫_{x_lo}^{x_hi} ∫_{y_lo(x)}^{y_hi(x)} (∂Q/∂x - ∂P/∂y) dy dx。
--       返回: 节点。
--
--   greens_theorem_area(curve, param, lower, upper)
--       curve: vector(x(t), y(t)) 节点（长度 2）。
--       计算: (1/2) ∫_lower^upper (x y' - y x') dt。
--       返回: 节点。
--
--   divergence_theorem(field, vars, domains)
--       field: 向量场 vector(F1, F2, F3)；vars: {x, y, z}（3 个坐标名）。
--       domains: 3 个积分区域（对应 x、y、z；若全部自带变量则按变量名配对，否则按坐标顺序）。
--       计算: ∫∫∫ (∂F1/∂x + ∂F2/∂y + ∂F3/∂z) dz dy dx（z 最内层，x 最外层）。
--       返回: 节点。
--
-- 实现约定:
--   * 不定积分复用 cas.integrate.integrate（integrate_def 在积分变量之外还有自由符号时，
--     其数值校验会拒绝正确结果，故本模块自行做 原函数 + 端点代入/极限 + 化简）。
--   * 端点求值失败/原函数含未求值 integral 时，保留 Nd.integral 未求值形式，不返回错误值。
--   * 被积函数含 sin/cos 时，先做精确的三角恒等式规范化（对同一角度的 sin^a cos^b 用
--     sin^2 = 1 - cos^2 降幂），以化简 |r'|、|n| 等模长；不涉及任何数值近似。
--   * 仅依赖 cas.expr / node / numbers / diff / integrate / limit（均已有核心模块）。

------------------------------------------------------------------------------
-- 依赖与模块表
------------------------------------------------------------------------------
local E = require("cas.expr")
local Nd = require("cas.node")
local N = require("cas.numbers")
local R = N.R
local DIFF = require("cas.diff")
local INT = require("cas.integrate")

local M = {}

------------------------------------------------------------------------------
-- 基础工具
------------------------------------------------------------------------------

-- 是否为 AST 节点（x -> boolean）
local function is_node(x)
    return type(x) == "table" and x.k ~= nil
end

-- 以模块名为前缀抛参数错误（msg -> 无返回, 抛出异常）
local function fail(msg)
    error("cas.multivar: " .. msg, 2)
end

-- 把节点 / 数字 / 表达式字符串统一成节点
-- @param v table|number|string 节点、Lua 数字或表达式字符串
-- @param who string|nil 报错前缀
-- @return table 表达式节点
local function to_node(v, who)
    if is_node(v) then return v end
    if type(v) == "number" then return E.num(v) end
    if type(v) == "string" then return E.parse(v) end
    fail((who or "value") .. ": expected node, number or expression string")
end

-- 变量名统一成字符串
-- @param v string|table 变量名或 sym 节点
-- @return string 变量名
local function varname(v)
    if type(v) == "string" then return v end
    if is_node(v) and v.k == "sym" then return v.name end
    fail("expected variable name (string or symbol node), got " .. tostring(v))
end

-- 是否为单变量的标量写法: 字符串或 sym 节点（v -> boolean）
local function is_var_scalar(v)
    return type(v) == "string" or (is_node(v) and v.k == "sym")
end

-- 整数值节点 -> Lua 整数（n -> integer|nil）
local function int_of_node(n)
    if is_node(n) and n.k == "num" and R.is_int(n.r) then
        return N.I.to_int(R.num(n.r))
    end
    return nil
end

-- 非自由变量的常数符号（数值求值时保留原样）
local CONST_SYMS = { pi = true, ["e"] = true, phi = true, I = true }

-- 是否含不能视为有效数值结果的结构（undefined 调用 / 浮点 nan / 未求值 limit / ln(非正数) / 0^负数）
-- @param n table 待检查节点
-- @param depth number|nil 递归深度, 超过 200 视为安全(防极深树)
-- @return boolean 是否含无效值
local function has_bad_value(n, depth)
    depth = depth or 0
    if depth > 200 or not is_node(n) then return false end
    if n.k == "call" then
        if n.name == "undefined" or n.name == "nan" then return true end
        if n.name == "ln" and n.args[1] and n.args[1].k == "num"
            and R.cmp(n.args[1].r, R.zero) <= 0 then
            return true
        end
    elseif n.k == "limit" then
        return true
    elseif n.k == "float" then
        if n.v ~= n.v then return true end
    elseif n.k == "pow" then
        if n.b and n.b.k == "num" and R.is_zero(n.b.r)
            and n.e and n.e.k == "num" and R.cmp(n.e.r, R.zero) < 0 then
            return true
        end
    end
    for _, c in ipairs(Nd.children(n)) do
        if has_bad_value(c, depth + 1) then return true end
    end
    return false
end

-- 是否包含无穷节点（任意层）（n, depth -> boolean）
local function has_infinity(n, depth)
    depth = depth or 0
    if depth > 200 or not is_node(n) then return false end
    if n.k == "inf" then return true end
    for _, c in ipairs(Nd.children(n)) do
        if has_infinity(c, depth + 1) then return true end
    end
    return false
end

-- 是否包含（任意层）integral 节点（n, depth -> boolean）
local function has_integral(n, depth)
    depth = depth or 0
    if depth > 200 or not is_node(n) then return false end
    if n.k == "integral" then return true end
    for _, c in ipairs(Nd.children(n)) do
        if has_integral(c, depth + 1) then return true end
    end
    return false
end

------------------------------------------------------------------------------
-- 三角恒等式规范化（供被积函数使用）
--   对同一角度 arg 的因子 sin^a cos^b，反复用 sin^2 = 1 - cos^2 化为
--   sin^(a mod 2) * cos^(b + 2k) 的组合（二项式展开），只使用恒等式，不改变表达式值。
------------------------------------------------------------------------------

-- 是否包含 sin / cos 调用（任意层）（n, depth -> boolean）
local function has_sin_cos(n, depth)
    depth = depth or 0
    if depth > 200 or not is_node(n) then return false end
    if n.k == "call" and (n.name == "sin" or n.name == "cos") then return true end
    for _, c in ipairs(Nd.children(n)) do
        if has_sin_cos(c, depth + 1) then return true end
    end
    return false
end

-- 识别单项三角因子: sin(θ), cos(θ), sin^n(θ), cos^n(θ)（n 在 1..40）
-- @param f table 乘积中的单个因子
-- @return string|nil, table|nil, number|nil sin / cos, 角度节点, 幂次
local function trig_factor(f)
    if f.k == "call" and (f.name == "sin" or f.name == "cos") and #f.args == 1 then
        return f.name, f.args[1], 1
    end
    if f.k == "pow" and f.b and f.b.k == "call"
        and (f.b.name == "sin" or f.b.name == "cos") and #f.b.args == 1 then
        local p = int_of_node(f.e)
        if p and p >= 1 and p <= 40 then
            return f.b.name, f.b.args[1], p
        end
    end
    return nil
end

-- 前向声明: 三者互相递归, 先声明再定义
local trig_reduce_expr, trig_reduce_term, reduce_nontrig

-- 按 (系数, 非三角因子, 各角度 sin^s cos^c) 重建单个乘积项; 系数 1 与零次幂省略
-- @param mult number 整数系数
-- @param rest table 非三角因子节点数组
-- @param trigs table { arg, s, c } 数组, 已按角度分组
-- @return table 乘积节点
local function build_trig_term(mult, rest, trigs)
    local fs = {}
    if mult ~= 1 then fs[#fs + 1] = E.num(mult) end
    for _, r in ipairs(rest) do fs[#fs + 1] = r end
    for _, tf in ipairs(trigs) do
        if tf.s > 0 and tf.c > 0 then
            fs[#fs + 1] = E.call("sin", tf.arg)
            if tf.c == 1 then
                fs[#fs + 1] = E.call("cos", tf.arg)
            else
                fs[#fs + 1] = E.pow(E.call("cos", tf.arg), E.num(tf.c))
            end
        elseif tf.s > 0 then
            if tf.s == 1 then
                fs[#fs + 1] = E.call("sin", tf.arg)
            else
                fs[#fs + 1] = E.pow(E.call("sin", tf.arg), E.num(tf.s))
            end
        elseif tf.c > 0 then
            if tf.c == 1 then
                fs[#fs + 1] = E.call("cos", tf.arg)
            else
                fs[#fs + 1] = E.pow(E.call("cos", tf.arg), E.num(tf.c))
            end
        end
    end
    if #fs == 0 then return E.num(1) end
    if #fs == 1 then return fs[1] end
    return E.mul(fs)
end

-- 把一个单项式（乘积 / 幂 / 原子）规范化: 每个角度组用 sin^2 = 1 - cos^2 把 sin 幂降到 0/1, 再各组取笛卡尔积
-- @param t table 单项式节点
-- @param depth number 递归深度
-- @return table|nil 规范化后的项数组; nil 表示放弃改写(保持原样)
local function reduce_monomial(t, depth)
    local factors = {}
    local function collect(f)
        if f.k == "mul" then
            for _, a in ipairs(f.args) do collect(a) end
        else
            factors[#factors + 1] = f
        end
    end
    collect(t)

    local coeff = 1
    local rest = {}
    local groups, order = {}, {}
    for _, f in ipairs(factors) do
        local name, arg, p = trig_factor(f)
        if name then
            local key = Nd.key(arg)
            local g = groups[key]
            if not g then
                g = { arg = arg, s = 0, c = 0 }
                groups[key] = g
                order[#order + 1] = key
            end
            if name == "sin" then g.s = g.s + p else g.c = g.c + p end
        elseif f.k == "num" and R.is_int(f.r) then
            local iv = N.I.to_int(R.num(f.r))
            if iv then
                coeff = coeff * iv
            else
                rest[#rest + 1] = f
            end
        else
            rest[#rest + 1] = reduce_nontrig(f, depth)
        end
    end

    if #order == 0 then
        return { build_trig_term(coeff, rest, {}) }
    end

    -- 逐组做 sin/ cos 幂降阶，然后笛卡尔积合并
    local acc = { { trigs = {}, mult = 1 } }
    for _, key in ipairs(order) do
        local g = groups[key]
        local m = g.s // 2
        local base_s = g.s % 2
        if m > 8 then return nil end -- 幂过大: 放弃该单项式的改写
        local gterms = {}
        local binom = 1
        for k = 0, m do
            -- 二项式展开: (sin^2)^m = Σ_k C(m,k) (-1)^k cos^(2k), 符号随 k 交替
            local sign = (k % 2 == 0) and 1 or -1
            if not (base_s == 0 and g.c + 2 * k == 0) then
                gterms[#gterms + 1] = {
                    arg = g.arg, s = base_s, c = g.c + 2 * k, mult = sign * binom,
                }
            else
                gterms[#gterms + 1] = { arg = g.arg, s = 0, c = 0, mult = sign * binom }
            end
            binom = binom * (m - k) // (k + 1)
        end
        local nxt = {}
        local count = 0
        for _, a in ipairs(acc) do
            for _, b in ipairs(gterms) do
                count = count + 1
                if count > 128 then return nil end
                local ts = {}
                for i, v in ipairs(a.trigs) do ts[i] = v end
                if not (b.s == 0 and b.c == 0) then
                    ts[#ts + 1] = { arg = b.arg, s = b.s, c = b.c }
                end
                nxt[#nxt + 1] = { trigs = ts, mult = a.mult * b.mult }
            end
        end
        acc = nxt
    end

    local out = {}
    for _, t2 in ipairs(acc) do
        out[#out + 1] = build_trig_term(coeff * t2.mult, rest, t2.trigs)
    end
    return out
end

-- 对非三角因子递归化简: 幂底与普通函数参数内部也做三角规范化（f, depth -> node）
function reduce_nontrig(f, depth)
    if depth > 20 then return f end
    if f.k == "pow" then
        local b = f.b
        local bk = b.k
        if bk == "add" or bk == "mul" or bk == "pow" or bk == "call" then
            b = trig_reduce_expr(b, depth + 1)
        end
        return E.pow(b, f.e)
    elseif f.k == "call" then
        if f.name == "sin" or f.name == "cos" then return f end
        local args = {}
        for i, a in ipairs(f.args) do args[i] = trig_reduce_expr(a, depth + 1) end
        return E.call(f.name, table.unpack(args))
    end
    return f
end

-- 对单个加项做三角规范化: 和式递归展开, 其余按单项式处理; 改写失败原样返回
-- @param t table 表达式节点
-- @param depth number 递归深度
-- @return table 改写后的节点
function trig_reduce_term(t, depth)
    if depth > 20 then return t end
    if t.k == "add" then return trig_reduce_expr(t, depth + 1) end
    local terms = reduce_monomial(t, depth + 1)
    if terms == nil then return t end
    if #terms == 1 then return terms[1] end
    return E.add(terms)
end

-- 三角规范化入口: 逐项处理和式, 单项直接归约; 深度超过 20 停止改写, 避免递归爆炸
-- @param e table 表达式节点
-- @param depth number 递归深度
-- @return table 改写后的节点
function trig_reduce_expr(e, depth)
    if depth > 20 then return e end
    if e.k == "add" then
        local out = {}
        for _, a in ipairs(e.args) do
            local r = trig_reduce_term(a, depth + 1)
            -- 子项展开成和式时拍平到外层 add, 避免嵌套加法影响后续化简
            if r.k == "add" then
                for _, x in ipairs(r.args) do out[#out + 1] = x end
            else
                out[#out + 1] = r
            end
        end
        return E.add(out)
    elseif e.k == "mul" or e.k == "pow" or e.k == "call" then
        return trig_reduce_term(e, depth + 1)
    end
    return e
end

-- 积分前处理: 含 sin / cos 时先展开做三角降幂再化简, 否则直接化简; 规范化失败退回原式化简
-- @param e table 被积表达式节点
-- @return table 化简后的被积表达式
local function prepare_integrand(e)
    if not has_sin_cos(e) then return E.simplify(e) end
    local ok, r = pcall(function()
        return trig_reduce_expr(E.expand(e), 0)
    end)
    if ok and is_node(r) then return E.simplify(r) end
    return E.simplify(e)
end

-- 数值常数求值: 非有限或失败返回 nil（n -> number|nil）
local function const_value(n)
    local ok, v = pcall(function()
        return require("cas.numeric").evaluate_number(n)
    end)
    if ok and type(v) == "number" and v == v
        and v ~= math.huge and v ~= -math.huge then
        return v
    end
    return nil
end

-- 1/2 的有理表示, 用来识别 (var^2)^(1/2) 这种根式
local HALF_RAT = R.rat(1, 2)

-- 当积分区间上积分变量 nonnegative / nonpositive 时, 把 sqrt(var^2) 化为 ±var
-- 仅当能由数值端点确定符号时才做, 以免引入绝对值或符号错误
-- @param e table 被积表达式
-- @param vn string 积分变量名
-- @param lo table|number 下限
-- @param hi table|number 上限
-- @return table 改写后的表达式(未命中时原样返回)
local function simplify_sqrt_var_square(e, vn, lo, hi)
    local a = const_value(lo)
    local b = const_value(hi)
    if a == nil or b == nil then return e end
    local mn = (a < b) and a or b
    local mx = (a < b) and b or a
    local sign
    if mn >= 0 then
        sign = 1
    elseif mx <= 0 then
        sign = -1
    else
        return e
    end
    local sym = E.sym(vn)
    local square = E.pow(sym, E.num(2))
    local skey = Nd.key(square)
    local repl = (sign > 0) and sym or E.neg(sym)
    local touched = false
    -- 只改写形如 (var^2)^(1/2) 的节点, 其余原样(回调返回 nil)
    local out = Nd.subs_raw(e, function(node)
        if node.k == "pow" and node.b and node.b.k ~= nil
            and node.e and node.e.k == "num" and R.cmp(node.e.r, HALF_RAT) == 0
            and Nd.key(node.b) == skey then
            touched = true
            return repl
        end
        return nil
    end)
    if not touched then return e end
    return E.simplify(out)
end

------------------------------------------------------------------------------
-- 定积分（支持积分变量以外还有自由符号、无穷端点与可去奇点）
------------------------------------------------------------------------------

-- 求极限并做有效性过滤: 结果仍是未求值 limit 或含无效值时返回 nil
-- @param F table 表达式节点
-- @param vn string 变量名
-- @param pt table 趋近点节点
-- @param dir string `left` | `right` | `both`
-- @return table|nil 极限结果节点
local function try_limit(F, vn, pt, dir)
    local ok, L = pcall(function()
        return require("cas.limit").limit(F, vn, pt, { dir = dir })
    end)
    if ok and is_node(L) and L.k ~= "limit" and not has_bad_value(L) then
        local s = E.simplify(L)
        if not has_bad_value(s) then return s end
        return L
    end
    return nil
end

-- 借积分模块的数值求值器在 env 下算值, 非有限或失败返回 nil
-- @param n table 表达式节点
-- @param env table 变量名到数值的映射
-- @return number|nil 数值结果
local function numeric_value(n, env)
    local evaln = INT._evaln
    if type(evaln) ~= "function" then return nil end
    local ok, v = pcall(evaln, n, env or {})
    if ok and type(v) == "number" and v == v
        and v ~= math.huge and v ~= -math.huge then
        return v
    end
    return nil
end

-- F 的自由符号是否只有 vn（pi / e / phi / I 等常数符号不计）
-- @param F table 表达式节点
-- @param vn string 变量名
-- @return boolean 是否只依赖 vn
local function only_depends_on(F, vn)
    for name in pairs(E.free_symbols(F)) do
        if name ~= vn and not CONST_SYMS[name] then return false end
    end
    return true
end

-- 用端点附近的数值取样确认有限极限候选值可信（避免极限模块在 abs/ln 奇点处给出错误有限值）
-- @param F table 被积表达式
-- @param vn string 变量名
-- @param pt table 端点节点
-- @param candidate table 候选极限值
-- @param dir string 从区间内侧逼近的方向
-- @return boolean 候选值是否可信
local function endpoint_candidate_ok(F, vn, pt, candidate, dir)
    if has_infinity(candidate) or has_bad_value(candidate) then return false end
    local pv = numeric_value(pt, {})
    if pv == nil then return true end -- 符号端点: 无法数值探查，保留候选
    if not only_depends_on(F, vn) then return true end
    local v0 = numeric_value(candidate, {})
    if v0 == nil then return true end
    local eps = 1e-4 * math.max(1, math.abs(pv))
    local xp = (dir == "right") and (pv + eps) or (pv - eps)
    local vp = numeric_value(F, { [vn] = xp })
    if vp == nil then return false end
    if math.abs(v0 - vp) > 0.05 * (1 + math.abs(v0)) then return false end
    return true
end

-- 求原函数 F 在端点 pt 的值: 无穷端点走极限; 有限端点先直接代入化简, 出现奇点再试单侧极限
-- @param F table 原函数节点
-- @param vn string 变量名
-- @param pt table 端点节点
-- @param dir string 从区间内侧逼近的方向
-- @return table|nil 端点值; 无法求值时为 nil
local function endpoint_value(F, vn, pt, dir)
    if pt.k == "inf" then
        local L = try_limit(F, vn, pt, "both")
        if L ~= nil and not has_infinity(L) and not has_bad_value(L) then
            return L
        end
        return nil
    end
    local ok, v = pcall(E.subs, F, vn, pt)
    if ok and is_node(v) then
        local ok2, s = pcall(E.simplify, v)
        if ok2 and is_node(s) and not has_bad_value(s) and not has_infinity(s) then
            return s
        end
    end
    -- 直接代入出现无穷/不定式(奇点): 尝试单侧极限并用临近数值探查确认
    local L = try_limit(F, vn, pt, dir)
    if L ~= nil and endpoint_candidate_ok(F, vn, pt, L, dir) then
        return L
    end
    return nil
end

-- 把除 vn 外的自由符号代入互异的小数值, 以便做数值比较; 无自由符号时原样返回
-- @param e table 表达式节点
-- @param vn string 积分变量名
-- @return table|nil 代入后的节点
local function sample_subst(e, vn)
    local frees = {}
    for name in pairs(E.free_symbols(e)) do
        if name ~= vn and not CONST_SYMS[name] then frees[#frees + 1] = name end
    end
    if #frees == 0 then return e end
    table.sort(frees)
    local map = {}
    for i, name in ipairs(frees) do
        -- 取无理感的小数值, 避免各自由符号取值相同或引发相消
        map[name] = E.float(0.731 + 0.137 * i)
    end
    local ok, r = pcall(Nd.subs_raw, e, map)
    if ok and is_node(r) then return r end
    return nil
end

-- 数值校验: 当端点均为有限数值常数时, 用数值求积交叉验证原函数代入结果;
-- 只拦截明显错误的闭式结果(典型如跨过内部奇点得到的错值), 校验无法进行时视为通过
-- @param e table 被积表达式
-- @param vn string 积分变量名
-- @param res table 待校验的结果节点
-- @param lo table|number 下限
-- @param hi table|number 上限
-- @return boolean 是否通过校验
local function validate_result(e, vn, res, lo, hi)
    local a = const_value(lo)
    local b = const_value(hi)
    if a == nil or b == nil or a == b then return true end
    local evaln, cquad = INT._evaln, INT._cquad
    if type(evaln) ~= "function" or type(cquad) ~= "function" then return true end
    local es = sample_subst(e, vn)
    local rs = sample_subst(res, vn)
    if es == nil or rs == nil then return true end
    local function finite(x)
        return x ~= nil and x == x and x ~= math.huge and x ~= -math.huge
    end
    local function ev_at(x)
        local ok, v = pcall(evaln, es, { [vn] = x })
        if not ok then return nil end
        return v
    end
    -- 1) 内部点扫描: 出现不可求值/爆大量视为内部奇点，拒绝该闭式结果
    local SCAN = 32
    for i = 1, SCAN - 1 do
        local x = a + (b - a) * i / SCAN
        local v = ev_at(x)
        if not finite(v) or math.abs(v) > 1e12 then return false end
    end
    -- 2) 端点无穷大(可积奇点)时不作数值比较
    local fa = ev_at(a)
    local fb = ev_at(b)
    if not (finite(fa) and finite(fb)) then return true end
    -- 3) 数值求积交叉验证
    local okq, qv = pcall(cquad, function(x)
        local v = ev_at(x)
        return v
    end, a, b)
    if not okq or not finite(qv) then return true end
    local okr, rv = pcall(evaln, rs, {})
    if not okr or not finite(rv) then return true end
    local scale = math.max(1.0, math.abs(qv), math.abs(rv))
    if math.abs(rv - qv) > 1e-4 * scale then return false end
    return true
end

-- 定积分: 原函数 + 端点代入/极限 + 化简, 再过数值校验; 任一步失败返回 Nd.integral 未求值节点
-- @param e table 被积表达式
-- @param vn string 积分变量名
-- @param lo table|number|string 下限
-- @param hi table|number|string 上限
-- @return table 结果节点或未求值的 integral 节点
local function def_integral(e, vn, lo, hi)
    e = prepare_integrand(e)
    lo = E.simplify(to_node(lo, "lower"))
    hi = E.simplify(to_node(hi, "upper"))
    if E.equals(lo, hi) then return E.num(0) end
    e = simplify_sqrt_var_square(e, vn, lo, hi)

    local ok_int, F = pcall(INT.integrate, e, vn)
    if not ok_int or not is_node(F) or has_integral(F) or has_bad_value(F) then
        return Nd.integral(e, vn, lo, hi)
    end

    local low = endpoint_value(F, vn, lo, "right")
    local high = endpoint_value(F, vn, hi, "left")
    if low == nil or high == nil then
        return Nd.integral(e, vn, lo, hi)
    end

    local ok, res = pcall(function() return E.simplify(E.sub(high, low)) end)
    if not ok or not is_node(res) or has_integral(res) or has_bad_value(res) then
        return Nd.integral(e, vn, lo, hi)
    end
    local okv, good = pcall(validate_result, e, vn, res, lo, hi)
    if not okv or not good then
        return Nd.integral(e, vn, lo, hi)
    end
    return res
end

-- 依次做多重积分
-- @param expr table 被积表达式
-- @param steps table { var=, lo=, hi= } 数组, 顺序由最内层到最外层
-- @return table 结果节点
local function integrate_steps(expr, steps)
    local cur = expr
    for _, st in ipairs(steps) do
        if cur.k == "integral" then
            -- 内层未求值: 直接包一层，不再尝试对被积的 integral 节点积分
            cur = Nd.integral(cur, st.var, st.lo, st.hi)
        else
            cur = def_integral(cur, st.var, st.lo, st.hi)
        end
    end
    return cur
end

------------------------------------------------------------------------------
-- 超参数解析
------------------------------------------------------------------------------

-- 取单个 domain 内嵌的变量名(若内嵌), 否则 nil
-- @param d table|node domain 规格
-- @return string|nil 变量名
local function embedded_var(d)
    if is_node(d) then
        if d.k == "vector" and #d.items == 3 then
            return varname(d.items[1])
        end
        return nil
    end
    if type(d) == "table" then
        local v = d.var
        if v == nil then v = d.variable end
        if v ~= nil then return varname(v) end
        if #d == 3 and (type(d[1]) == "string"
            or (is_node(d[1]) and d[1].k == "sym")) then
            return varname(d[1])
        end
    end
    return nil
end

-- 解析单个 domain 为 { var=string, lo=node, hi=node }; 支持 vector(var,lo,hi)、vector(lo,hi)、表字段与位置写法
-- @param d table|node domain 规格
-- @param var_hint string|nil 变量名缺省时的候选(来自 vars 或 domains 内嵌)
-- @return table { var=, lo=, hi= }
local function parse_domain(d, var_hint)
    if is_node(d) then
        if d.k == "vector" then
            if #d.items == 3 then
                return {
                    var = varname(d.items[1]),
                    lo = to_node(d.items[2], "lower"),
                    hi = to_node(d.items[3], "upper"),
                }
            elseif #d.items == 2 and var_hint ~= nil then
                return {
                    var = varname(var_hint),
                    lo = to_node(d.items[1], "lower"),
                    hi = to_node(d.items[2], "upper"),
                }
            end
        end
        fail("bad integration domain: expected vector(var, lower, upper) or table")
    end
    if type(d) ~= "table" then
        fail("bad integration domain: expected vector/table, got " .. type(d))
    end
    local var = d.var
    if var == nil then var = d.variable end
    local lo = d.lower
    if lo == nil then lo = d.lo end
    local hi = d.upper
    if hi == nil then hi = d.hi end
    if var == nil and lo == nil and hi == nil then
        if #d == 3 then
            var, lo, hi = d[1], d[2], d[3]
        elseif #d == 2 then
            lo, hi = d[1], d[2]
        end
    end
    if var == nil then var = var_hint end
    if var == nil then fail("integration domain is missing its variable") end
    if lo == nil or hi == nil then fail("integration domain is missing lower/upper bound") end
    return {
        var = varname(var),
        lo = to_node(lo, "lower"),
        hi = to_node(hi, "upper"),
    }
end

-- 变量列表归一化为字符串数组: 字符串 / sym 节点 / vector 节点 / Lua 数组
-- @param vars table|string|nil 变量表
-- @param who string|nil 报错前缀
-- @return table|nil 变量名数组; vars 为 nil 时返回 nil
local function var_list(vars, who)
    if vars == nil then return nil end
    if type(vars) == "string" or (is_node(vars) and vars.k == "sym") then
        return { varname(vars) }
    end
    if is_node(vars) and vars.k == "vector" then
        local out = {}
        for i, v in ipairs(vars.items) do out[i] = varname(v) end
        return out
    end
    if type(vars) == "table" then
        local out = {}
        for i, v in ipairs(vars) do out[i] = varname(v) end
        return out
    end
    fail((who or "vars") .. ": bad variable list")
end

-- 把单个 domain 或 domain 数组统一成数组（domains, who -> table）
local function domain_list(domains, who)
    if is_node(domains) then return { domains } end
    if type(domains) ~= "table" then
        fail((who or "domains") .. ": expected domain or array of domains")
    end
    return domains
end

-- 解析向量(节点 vector 或 Lua 数组)为节点数组, 可选校验维数
-- @param v table vector 节点或 Lua 数组
-- @param expected_dim number|nil 期望维数
-- @param who string|nil 报错前缀
-- @return table 分量节点数组
local function parse_vector(v, expected_dim, who)
    local items
    if is_node(v) then
        if v.k ~= "vector" then fail((who or "vector") .. ": expected vector node") end
        items = v.items
    elseif type(v) == "table" then
        items = v
    else
        fail((who or "vector") .. ": expected vector node or array")
    end
    if expected_dim and #items ~= expected_dim then
        fail((who or "vector") .. ": expected " .. expected_dim
            .. " components, got " .. #items)
    end
    local out = {}
    for i = 1, #items do out[i] = to_node(items[i], who) end
    return out
end

local DEFAULT_COORDS = {
    [2] = { "x", "y" },
    [3] = { "x", "y", "z" },
}

-- 取场坐标名: opts.coordinates 优先, 否则按维数用默认 { x, y } 或 { x, y, z }
-- @param opts table|nil 选项表, 可含 coordinates
-- @param n number 维数(2 或 3)
-- @return table 坐标名字符串数组
local function coord_names(opts, n)
    if opts and opts.coordinates ~= nil then
        local cs = opts.coordinates
        if is_node(cs) and cs.k == "vector" then cs = cs.items end
        if type(cs) ~= "table" or #cs ~= n then
            fail("opts.coordinates must contain " .. n .. " names")
        end
        local out = {}
        for i = 1, n do out[i] = varname(cs[i]) end
        return out
    end
    return DEFAULT_COORDS[n]
end

-- 构造坐标名到参数分量的代入表（coords, exprs -> table）
local function subst_map(coords, exprs)
    local map = {}
    for i, c in ipairs(coords) do map[c] = exprs[i] end
    return map
end

-- 对各分量逐个求关于 var 的导数
-- @param comps table 分量节点数组
-- @param var string 变量名
-- @return table 导数节点数组
local function deriv_components(comps, var)
    local out = {}
    for i = 1, #comps do out[i] = DIFF.diff(comps[i], var) end
    return out
end

-- 分量平方和 sum_i list[i]^2（list -> node）
local function sum_squares(list)
    local sq = {}
    for i = 1, #list do sq[i] = E.pow(list[i], E.num(2)) end
    return E.add(sq)
end

-- 曲面法向 n = ∂r/∂outer × ∂r/∂inner, 按叉积公式展开为三个分量
-- @param comps table 曲面参数式的三个分量
-- @param outer_var string 外层参数名
-- @param inner_var string 内层参数名
-- @return table 法向三个分量节点
local function surface_normal_parts(comps, outer_var, inner_var)
    local a = deriv_components(comps, outer_var)
    local b = deriv_components(comps, inner_var)
    local n1 = E.sub(E.mul(a[2], b[3]), E.mul(a[3], b[2]))
    local n2 = E.sub(E.mul(a[3], b[1]), E.mul(a[1], b[3]))
    local n3 = E.sub(E.mul(a[1], b[2]), E.mul(a[2], b[1]))
    return { n1, n2, n3 }
end

------------------------------------------------------------------------------
-- integrate_multiple
------------------------------------------------------------------------------

-- 多重积分: 按 (vars, domains) 从最内层到最外层依次积分
-- @param expr table|string|number 被积表达式
-- @param vars table|string|nil 变量名数组(由内到外); domains 自带变量时可为 nil
-- @param domains table|node domain 或 domain 数组
-- @param opts table|nil 预留未用
-- @return table 结果节点
function M.integrate_multiple(expr, vars, domains, opts)
    expr = to_node(expr, "expr")
    local names = var_list(vars, "vars")
    if domains == nil then fail("integrate_multiple: domains required") end

    local specs
    if is_node(domains) then
        specs = { domains }
    elseif type(domains) == "table" then
        -- vars 为单个变量且 domains 是裸 {lower, upper} 时，视为单个区域
        if names and #names == 1 and domains.var == nil and domains.variable == nil
            and domains.lower == nil and domains.upper == nil and domains.lo == nil
            and domains.hi == nil and #domains == 2 then
            specs = { domains }
        else
            specs = domains
        end
    else
        fail("domains: expected domain or array of domains")
    end

    if names and #names ~= #specs then
        fail("integrate_multiple: expected " .. #names .. " domains, got " .. #specs)
    end

    local steps = {}
    for i, d in ipairs(specs) do
        local hint = names and names[i]
        steps[i] = parse_domain(d, hint)
    end
    if #steps == 0 then return E.simplify(expr) end

    return integrate_steps(expr, steps)
end

------------------------------------------------------------------------------
-- 曲线积分
------------------------------------------------------------------------------

-- 解析曲线参数式: 取各分量为节点数组, 维数须为 2 或 3
-- @param curve table|string vector 节点或分量数组
-- @param who string 报错前缀
-- @return table, number 分量节点数组与维数
local function parse_curve(curve, who)
    local comps = parse_vector(curve, nil, who)
    local n = #comps
    if n ~= 2 and n ~= 3 then
        fail((who or "curve") .. ": must have two or three components")
    end
    return comps, n
end

-- 第一型曲线积分 integral field(r(t)) * |r'(t)| dt
-- @param field table|string 标量场表达式
-- @param curve table|string vector(x(t), y(t)[, z(t)])
-- @param param string|table 曲线参数名或 sym 节点
-- @param lower table|number|string 参数下限
-- @param upper table|number|string 参数上限
-- @param opts table|nil 可含 coordinates 覆盖坐标名
-- @return table 结果节点
function M.curve_integral_scalar(field, curve, param, lower, upper, opts)
    field = to_node(field, "field")
    local comps, n = parse_curve(curve, "curve")
    local pname = varname(param)
    local coords = coord_names(opts, n)
    local map = subst_map(coords, comps)
    local fsub = E.subs(field, map)
    local d = deriv_components(comps, pname)
    local speed = E.sqrt(sum_squares(d))
    local integrand = E.mul(fsub, speed)
    return def_integral(integrand, pname, lower, upper)
end

-- 第二型曲线积分 integral field(r(t)) · r'(t) dt
-- @param field table|string vector(F1, F2[, F3]) 向量场
-- @param curve table|string vector(x(t), y(t)[, z(t)])
-- @param param string|table 曲线参数名或 sym 节点
-- @param lower table|number|string 参数下限
-- @param upper table|number|string 参数上限
-- @param opts table|nil 可含 coordinates 覆盖坐标名
-- @return table 结果节点
function M.curve_integral_vector(field, curve, param, lower, upper, opts)
    local comps, n = parse_curve(curve, "curve")
    local f = parse_vector(field, n, "field")
    local pname = varname(param)
    local coords = coord_names(opts, n)
    local map = subst_map(coords, comps)
    local d = deriv_components(comps, pname)
    local terms = {}
    for i = 1, n do
        terms[i] = E.mul(E.subs(f[i], map), d[i])
    end
    return def_integral(E.add(terms), pname, lower, upper)
end

------------------------------------------------------------------------------
-- 曲面积分与 Stokes 定理
------------------------------------------------------------------------------

-- 解析曲面积分公共上下文: 曲面分量、内外层参数区域与场坐标名
--   params 长度 2 视为曲面参数名(outer, inner), 长度 3 或 nil 视为场坐标名;
--   参数名缺省时取 domains 内嵌变量, 或用 opts.outer_param / opts.inner_param
-- @param surface table|string vector(x(u,v), y(u,v), z(u,v))
-- @param params table|string|nil 参数名或坐标名
-- @param domains table|node 两个区域(先 outer 后 inner)
-- @param opts table|nil 可含 coordinates / outer_param / inner_param
-- @param who string 报错前缀
-- @return table { comps=, outer={var,lo,hi}, inner={var,lo,hi}, coords= }
local function surface_context(surface, params, domains, opts, who)
    local comps, n = parse_curve(surface, "surface")
    if n ~= 3 then
        fail((who or "surface") .. ": surface parametrization must have three components")
    end
    opts = opts or {}

    -- params 归一化为名字数组
    local plist = nil
    if params ~= nil then
        if is_node(params) and params.k == "vector" then
            plist = {}
            for i, v in ipairs(params.items) do plist[i] = varname(v) end
        elseif type(params) == "table" then
            plist = {}
            for i, v in ipairs(params) do plist[i] = varname(v) end
        elseif type(params) == "string" or (is_node(params) and params.k == "sym") then
            plist = { varname(params) }
        else
            fail((who or "surface") .. ": bad params")
        end
    end
    if plist and #plist ~= 2 and #plist ~= 3 then
        fail((who or "surface") .. ": params must have 2 (surface params) or 3 (coordinates) entries")
    end

    local param_names = nil
    local coords = nil
    if opts.coordinates ~= nil then
        coords = coord_names(opts, 3)
    elseif plist and #plist == 3 then
        coords = { plist[1], plist[2], plist[3] }
    else
        coords = { "x", "y", "z" }
    end
    if plist and #plist == 2 then param_names = plist end

    local specs = domain_list(domains, "domains")
    if #specs ~= 2 then
        fail((who or "surface") .. ": surface integral requires two domains (outer, inner)")
    end
    local outer_spec, inner_spec = specs[1], specs[2]
    local outer_var = embedded_var(outer_spec)
    local inner_var = embedded_var(inner_spec)
    if outer_var == nil then
        outer_var = opts.outer_param and varname(opts.outer_param)
            or (param_names and param_names[1])
    end
    if inner_var == nil then
        inner_var = opts.inner_param and varname(opts.inner_param)
            or (param_names and param_names[2])
    end
    if outer_var == nil or inner_var == nil then
        fail((who or "surface") .. ": cannot determine surface parameter variables; "
            .. "pass params={outer,inner} or embed variables in domains")
    end
    if outer_var == inner_var then
        fail((who or "surface") .. ": surface parameters must be distinct")
    end
    local outer = parse_domain(outer_spec, outer_var)
    local inner = parse_domain(inner_spec, inner_var)
    return {
        comps = comps,
        outer = outer,
        inner = inner,
        coords = coords,
    }
end

-- 第一型曲面积分 ∫∫ field(r) * |n| d(inner) d(outer), n = r_outer × r_inner
-- @param field table|string 标量场表达式
-- @param surface table|string vector(x(u,v), y(u,v), z(u,v))
-- @param params table|string|nil 见 surface_context
-- @param domains table|node 两个区域(先 outer 后 inner)
-- @param opts table|nil 可含 coordinates / outer_param / inner_param
-- @return table 结果节点
function M.surface_integral_scalar(field, surface, params, domains, opts)
    field = to_node(field, "field")
    local ctx = surface_context(surface, params, domains, opts, "surface_integral_scalar")
    local map = subst_map(ctx.coords, ctx.comps)
    local fsub = E.subs(field, map)
    local nrm = surface_normal_parts(ctx.comps, ctx.outer.var, ctx.inner.var)
    local mag = E.sqrt(sum_squares(nrm))
    local integrand = E.mul(fsub, mag)
    return integrate_steps(integrand, { ctx.inner, ctx.outer })
end

-- 第二型曲面积分 ∫∫ field(r) · n d(inner) d(outer)
-- @param field table|string vector(F1, F2, F3) 向量场
-- @param surface table|string vector(x(u,v), y(u,v), z(u,v))
-- @param params table|string|nil 见 surface_context
-- @param domains table|node 两个区域(先 outer 后 inner)
-- @param opts table|nil 可含 coordinates / outer_param / inner_param
-- @return table 结果节点
function M.surface_integral_vector(field, surface, params, domains, opts)
    local f = parse_vector(field, 3, "field")
    local ctx = surface_context(surface, params, domains, opts, "surface_integral_vector")
    local map = subst_map(ctx.coords, ctx.comps)
    local nrm = surface_normal_parts(ctx.comps, ctx.outer.var, ctx.inner.var)
    local terms = {}
    for i = 1, 3 do
        terms[i] = E.mul(E.subs(f[i], map), nrm[i])
    end
    return integrate_steps(E.add(terms), { ctx.inner, ctx.outer })
end

-- Stokes 公式右端 ∫∫ curl(field)(r) · n d(inner) d(outer); 只代入公式, 不校验拓扑前提
-- @param field table|string vector(F1, F2, F3) 向量场
-- @param surface table|string vector(x(u,v), y(u,v), z(u,v))
-- @param params table|string|nil 见 surface_context
-- @param domains table|node 两个区域(先 outer 后 inner)
-- @param opts table|nil 可含 coordinates / outer_param / inner_param
-- @return table 结果节点
function M.stokes_theorem(field, surface, params, domains, opts)
    local f = parse_vector(field, 3, "field")
    local ctx = surface_context(surface, params, domains, opts, "stokes_theorem")
    local c = ctx.coords
    -- curl(field) = (∂F3/∂c2 - ∂F2/∂c3, ∂F1/∂c3 - ∂F3/∂c1, ∂F2/∂c1 - ∂F1/∂c2)
    local curl = {
        E.sub(DIFF.diff(f[3], c[2]), DIFF.diff(f[2], c[3])),
        E.sub(DIFF.diff(f[1], c[3]), DIFF.diff(f[3], c[1])),
        E.sub(DIFF.diff(f[2], c[1]), DIFF.diff(f[1], c[2])),
    }
    local map = subst_map(c, ctx.comps)
    local nrm = surface_normal_parts(ctx.comps, ctx.outer.var, ctx.inner.var)
    local terms = {}
    for i = 1, 3 do
        terms[i] = E.mul(E.subs(curl[i], map), nrm[i])
    end
    return integrate_steps(E.add(terms), { ctx.inner, ctx.outer })
end

------------------------------------------------------------------------------
-- Green 定理与散度定理
------------------------------------------------------------------------------

-- 把若干 domain 与坐标名配对, 返回按坐标名顺序的区域数组
--   全部内嵌变量时按变量名配对, 全部未内嵌时按书写顺序赋值; 混用视为参数错误
-- @param names table 坐标名字符串数组
-- @param domains table|node domain 或 domain 数组
-- @param who string|nil 报错前缀
-- @return table 与 names 同序的 { var, lo, hi } 数组
local function pair_domains(names, domains, who)
    local specs = domain_list(domains, "domains")
    if #specs ~= #names then
        fail((who or "theorem") .. ": expected " .. #names .. " domains, got " .. #specs)
    end
    local emb_count, by_name = 0, {}
    for _, s in ipairs(specs) do
        local ev = embedded_var(s)
        if ev then
            emb_count = emb_count + 1
            if by_name[ev] then
                fail((who or "theorem") .. ": duplicate domain for variable '" .. ev .. "'")
            end
            by_name[ev] = s
        end
    end
    local out = {}
    if emb_count == 0 then
        for i = 1, #names do out[i] = parse_domain(specs[i], names[i]) end
    -- 全部内嵌时按变量名配对, 与 domains 的书写顺序无关
    elseif emb_count == #names then
        for i = 1, #names do
            if not by_name[names[i]] then
                fail((who or "theorem") .. ": missing domain for variable '" .. names[i] .. "'")
            end
            out[i] = parse_domain(by_name[names[i]], names[i])
        end
    else
        fail((who or "theorem") .. ": either all domains or none must carry their variable")
    end
    return out
end

-- Green 公式: ∫_x ∫_y (∂Q/∂x - ∂P/∂y) dy dx; 先对 y(内层), 再对 x(外层) 积分
-- @param field table|string vector(P, Q)
-- @param vars table { x, y } 坐标名
-- @param domains table|node 两个区域
-- @return table 结果节点
function M.greens_theorem(field, vars, domains)
    local f = parse_vector(field, 2, "field")
    local names = var_list(vars, "vars")
    if not names or #names ~= 2 then
        fail("greens_theorem: vars must be {x, y}")
    end
    local doms = pair_domains(names, domains, "greens_theorem")
    local P, Q = f[1], f[2]
    local integrand = E.sub(DIFF.diff(Q, names[1]), DIFF.diff(P, names[2]))
    -- doms[1] 为 x（外层），doms[2] 为 y（内层）
    return integrate_steps(integrand, { doms[2], doms[1] })
end

-- 用 Green 公式求曲线所围面积: (1/2) ∫ (x y' - y x') dt
-- @param curve table|string vector(x(t), y(t))
-- @param param string|table 参数名或 sym 节点
-- @param lower table|number|string 参数下限
-- @param upper table|number|string 参数上限
-- @return table 结果节点
function M.greens_theorem_area(curve, param, lower, upper)
    local comps, n = parse_curve(curve, "curve")
    if n ~= 2 then fail("greens_theorem_area: curve must have two components") end
    local pname = varname(param)
    local x, y = comps[1], comps[2]
    local dx = DIFF.diff(x, pname)
    local dy = DIFF.diff(y, pname)
    local integrand = E.div(E.sub(E.mul(x, dy), E.mul(y, dx)), E.num(2))
    return def_integral(integrand, pname, lower, upper)
end

-- 散度定理: ∫∫∫ (∂F1/∂x + ∂F2/∂y + ∂F3/∂z) dz dy dx, z 最内层, x 最外层
-- @param field table|string vector(F1, F2, F3) 向量场
-- @param vars table { x, y, z } 坐标名
-- @param domains table|node 三个区域
-- @return table 结果节点
function M.divergence_theorem(field, vars, domains)
    local f = parse_vector(field, 3, "field")
    local names = var_list(vars, "vars")
    if not names or #names ~= 3 then
        fail("divergence_theorem: vars must be {x, y, z}")
    end
    local doms = pair_domains(names, domains, "divergence_theorem")
    local integrand = E.add(
        DIFF.diff(f[1], names[1]),
        DIFF.diff(f[2], names[2]),
        DIFF.diff(f[3], names[3])
    )
    -- z 最内层，x 最外层（与参考实现 steps = {domains[2], domains[1], domains[0]} 一致）
    return integrate_steps(integrand, { doms[3], doms[2], doms[1] })
end

return M
