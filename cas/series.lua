-- cas.series: 级数展开 (Taylor / 广义幂级数 / Laurent / 渐近 / 反演)
--
-- 表示: 项表 { {e=Rat, l=int, c=node}, ... } 按 (e, l) 升序,
--       含义 c * var^e * ln(var)^l  (l>0 仅用于 x^x 之类的对数级数)。
--       级数对象同时带一个"精度" P: 指数 < P 的项都是精确已知的,
--       指数 >= P 的项未知(被截断)。运算按精度传播, 顶层自适应提高精度。
--
-- 设计要点:
--   * 系数是节点(经 E.* 化简), 因此支持含符号参数的系数 (如 (a^x+b^x+c^x)/3)。
--   * 广义指数(有理数)支持 sqrt(sin x) = x^(1/2) - x^(5/2)/12 + ...。
--   * 从右侧展开 (x -> 0+), abs 的符号由首项系数决定。
--
-- 主要导出:
--   M.series, M.series_terms, M.asymptotic_series, M.laurent_series,
--   M.series_coefficient, M.differentiate_series, M.integrate_series,
--   M.inverse_series

local E = require("cas.expr")
local Nd = require("cas.node")
local N = require("cas.numbers")
local R = N.R
local A = require("cas.assumptions")

local M = {}

------------------------------------------------------------------------------
-- 常量与通用小工具
------------------------------------------------------------------------------

local RZERO, RONE = R.zero, R.one
local ONE_NODE = E.num(1)
local NEG_NODE = E.num(-1)
local PI_NODE = E.sym("pi")

local PINF = R.rat(1000000, 1)   -- 精度上界(视为无穷)

local V = nil                    -- 当前展开变量名 (模块级, 顶层保存/恢复)

-- 变量名归一化：字符串/符号节点/其他 -> 字符串变量名
-- @param v 变量名或符号节点
-- @return string 变量名字符串
local function varname(v)
    if type(v) == "string" then return v end
    if type(v) == "table" and v.k == "sym" then return v.name end
    return tostring(v)
end

-- 判断节点是否为 0（nil 视为 0）；数值/浮点节点精确比较
-- @param c 节点或 nil
-- @return boolean 是否为 0
local function is_zero_node(c)
    if c == nil then return true end
    if c.k == "num" then return R.is_zero(c.r) end
    if c.k == "float" then return c.v == 0 end
    return false
end

-- 判断节点是否恰为数值 1（仅 num 节点）
-- @param c 节点
-- @return boolean 是否为 1
local function is_one_node(c)
    return c.k == "num" and R.is_one(c.r)
end

-- 判断表达式是否依赖指定符号
-- @param e 节点
-- @param name 符号名
-- @return boolean 是否依赖
local function depends_on(e, name)
    return Nd.depends(e, name)
end

-- 首项系数符号 (数值可判定时)；返回 1 / -1 / 0 / nil
--   nil 表示符号未知（含未激活假设系统的符号参数）
-- @param c 系数节点或 nil
-- @return number|nil 符号值
local function sign_of_node(c)
    if c == nil then return nil end
    if A.active() then
        local sa = A.sign_of(c)
        if sa ~= nil then return sa end
    end
    local k = c.k
    if k == "num" then return R.cmp(c.r, RZERO) end
    if k == "float" then return c.v > 0 and 1 or (c.v < 0 and -1 or 0) end
    if k == "mul" then
        local s = 1
        for i = 1, #c.args do
            local t = sign_of_node(c.args[i])
            if t == nil then return nil end
            if t == 0 then return 0 end
            s = s * t
        end
        return s
    end
    if k == "pow" then
        local b = sign_of_node(c.b)
        if b == nil then return nil end
        if b > 0 then return 1 end
        if b == 0 then return 0 end
        if c.e.k == "num" then
            local p = N.I.to_int(R.num(c.e.r))
            local q = N.I.to_int(R.den(c.e.r))
            if p and q and q % 2 == 1 then return (p % 2 == 0) and 1 or -1 end
        end
        return nil
    end
    if k == "call" then
        local n = c.name
        if n == "exp" or n == "abs" or n == "sqrt" then return 1 end
        return nil
    end
    return nil
end

------------------------------------------------------------------------------
-- 项表基础操作
------------------------------------------------------------------------------

-- 项排序：先按指数 e 升序，同指数按对数幂 l 升序
-- @param a, b 项 { e, l, c }
-- @return boolean a 是否应排在 b 前
local function cmp_term(a, b)
    local c = R.cmp(a.e, b.e)
    if c ~= 0 then return c < 0 end
    return a.l < b.l
end

-- 向项表累加一项（同 (e,l) 的系数相加，零系数忽略）
-- @param map 键为 "e|l" 的哈希表，值为项 { e, l, c }
-- @param e 指数 Rat
-- @param l 对数幂次 int
-- @param c 系数节点
-- @return nil 原地修改 map
local function add_term(map, e, l, c)
    if is_zero_node(c) then return end
    local key = R.tostring(e) .. "|" .. tostring(l)
    local ent = map[key]
    if ent then
        ent.c = E.add(ent.c, c)
    else
        map[key] = { e = e, l = l, c = c }
    end
end

-- 项表转有序项数组：过滤零系数与指数 >= cutoff 的项，按 (e,l) 排序
-- @param map 项哈希表
-- @param cutoff 截断指数 Rat（不含）
-- @return table 排序后的项数组
local function from_map(map, cutoff)
    local out = {}
    for _, t in pairs(map) do
        if not is_zero_node(t.c) and R.cmp(t.e, cutoff) < 0 then
            out[#out + 1] = t
        end
    end
    table.sort(out, cmp_term)
    return out
end

-- 两个截断级数相乘：逐项相乘，指数 >= cutoff 的项直接丢弃
-- @param A, B 项数组
-- @param cutoff 截断指数 Rat
-- @return table 乘积项数组（按 (e,l) 排序）
local function mul_terms(A, B, cutoff)
    local map = {}
    for i = 1, #A do
        local a = A[i]
        for j = 1, #B do
            local b = B[j]
            local ee = R.add(a.e, b.e)
            if R.cmp(ee, cutoff) < 0 then
                add_term(map, ee, a.l + b.l, E.mul(a.c, b.c))
            end
        end
    end
    return from_map(map, cutoff)
end

-- 项表整体平移指数并可选乘常数系数：c x^e ln^l -> (scale_c*c) x^(e+de) ln^l
-- @param A 项数组
-- @param de 指数增量 Rat
-- @param scale_c 系数乘子节点或 nil
-- @return table 新项数组
local function shift_terms(A, de, scale_c)
    local out = {}
    for i = 1, #A do
        local t = A[i]
        local c = t.c
        if scale_c ~= nil and not is_one_node(scale_c) then c = E.mul(scale_c, c) end
        out[#out + 1] = { e = R.add(t.e, de), l = t.l, c = c }
    end
    return out
end

-- 项表整体乘系数节点（0 得空表，1 直接复用原表）
-- @param A 项数组
-- @param c 系数节点
-- @return table 新项数组或 A 本身
local function scale_terms(A, c)
    if is_zero_node(c) then return {} end
    if is_one_node(c) then return A end
    local out = {}
    for i = 1, #A do
        out[i] = { e = A[i].e, l = A[i].l, c = E.mul(c, A[i].c) }
    end
    return out
end

-- 精度上限封顶：超过 PINF 的精度一律视为 PINF
-- @param p 精度 Rat
-- @return Rat 封顶后的精度
local function cap_prec(p)
    if R.cmp(p, PINF) > 0 then return PINF end
    return p
end

------------------------------------------------------------------------------
-- 核心求值: eval(node, pin) -> terms, P   (或 nil, reason)
------------------------------------------------------------------------------

local eval
local exp_series, ln_series, trig_series, atan_series, abs_series
local recip_series, mul_series, pow_int_pos

-- 取级数首项指数（空级数返回 nil）
-- @param A 项数组
-- @param PA 精度 Rat（保留形参以统一接口）
-- @return Rat|nil 首项指数
local function get_lead_prec(A, PA)
    if #A == 0 then return nil end
    return A[1].e
end

-- 级数乘法（带精度传播）：结果精度 Q = min(PA + rB, PB + rA, pin)
--   rA/rB 为各自的（相对）首项指数，乘法后不确定项从更高阶开始才可见
-- @param A, PA 左操作数项数组与精度
-- @param B, PB 右操作数项数组与精度
-- @param pin 目标精度上限 Rat
-- @return table, Rat 乘积项数组与结果精度（空级数且精度无穷时精度为 PINF）
mul_series = function(A, PA, B, PB, pin)
    if #A == 0 then
        if R.cmp(PA, PINF) >= 0 then return {}, PINF end
        local rb = (#B > 0) and B[1].e or RZERO
        return {}, cap_prec(R.add(PA, rb))
    end
    if #B == 0 then
        if R.cmp(PB, PINF) >= 0 then return {}, PINF end
        local ra = A[1].e
        return {}, cap_prec(R.add(PB, ra))
    end
    local rA, rB = A[1].e, B[1].e
    local q1 = R.add(PA, rB)
    local q2 = R.add(PB, rA)
    local Q = R.cmp(q1, q2) < 0 and q1 or q2
    Q = cap_prec(Q)
    return mul_terms(A, B, Q), Q
end

-- 级数求倒 1/C：提取首项 c*x^r 后对 G = C/(c*x^r) - 1 作几何级数求和
-- @param C, PC 被求倒的项数组与精度
-- @param pin 目标精度上限 Rat
-- @return table, Rat | nil, string 成功返回倒数额项与精度，失败返回 nil 与原因
recip_series = function(C, PC, pin)
    if #C == 0 then return nil, "recip_zero" end
    local lead = C[1]
    if lead.l ~= 0 then return nil, "log_recip" end
    local r, c = lead.e, lead.c
    local Pout = cap_prec(R.sub(PC, R.add(r, r)))
    if R.cmp(Pout, pin) > 0 then Pout = pin end
    -- 相对精度 D: 结果指数 = -r + 相对指数, 需要 D = Pout + r
    local D = R.add(Pout, r)
    local Dmax = R.sub(PC, r)
    if R.cmp(D, Dmax) > 0 then D = Dmax end
    local invc = E.div(ONE_NODE, c)
    -- G = C/(c x^r) - 1
    local G = {}
    for i = 2, #C do
        local t = C[i]
        G[#G + 1] = { e = R.sub(t.e, r), l = t.l, c = E.div(t.c, c) }
    end
    local map = {}
    add_term(map, RZERO, 0, ONE_NODE)
    if #G > 0 then
        local gv = G[1].e
        local power = { { e = RZERO, l = 0, c = ONE_NODE } }
        -- 对 G 的 kk 次幂逐项累加（系数 (-1)^kk），到下一阶指数越过 D 时停止
        for kk = 1, 300 do
            power = mul_terms(power, G, D)
            if #power == 0 then break end
            local coef = (kk % 2 == 1) and NEG_NODE or ONE_NODE
            for _, t in ipairs(power) do
                add_term(map, t.e, t.l, E.mul(coef, t.c))
            end
            -- gv 是 G 的最低指数：kk+1 次幂最低指数为 (kk+1)*gv，达到截断阶即可停
            if R.cmp(R.mul(gv, R.rat(kk + 1, 1)), D) >= 0 then break end
        end
    end
    local Vt = from_map(map, D)
    local out = {}
    for i = 1, #Vt do
        local t = Vt[i]
        out[i] = { e = R.sub(t.e, r), l = t.l, c = E.mul(invc, t.c) }
    end
    return out, Pout
end

-- 级数指数 exp(U)：拆出常数项 c0、对数线性项 a*ln(x)（即因子 x^a）与其余部分 rest
-- @param U, PU 指数项数组与精度
-- @param pin 目标精度上限 Rat
-- @return table, Rat | nil, string|table 成功返回项数组与精度，失败返回 nil 与原因（"inf" 表表示发散）
exp_series = function(U, PU, pin)
    if #U == 0 then
        return { { e = RZERO, l = 0, c = ONE_NODE } }, PINF
    end
    local c0 = nil
    local a = nil            -- exp(a ln x) = x^a
    local rest = {}
    for _, t in ipairs(U) do
        if R.cmp(t.e, RZERO) == 0 then
            if t.l == 0 then
                c0 = t.c
            elseif t.l == 1 then
                if t.c.k ~= "num" then return nil, "exp_log_symbolic" end
                a = a and R.add(a, t.c.r) or t.c.r
            else
                return nil, "exp_essential"   -- exp(ln^2 x) 之类
            end
        elseif R.cmp(t.e, RZERO) < 0 then
            -- 负指数: 分情况: ln^l 与 t^e 的符号
            local s = sign_of_node(t.c)
            if s == nil or s == 0 then return nil, "exp_neg_symbolic" end
            if t.l % 2 == 1 then s = -s end
            -- 参数 -> -inf : exp -> 0 ; +inf : 发散
            if s < 0 then
                return {}, PINF
            end
            return nil, { kind = "inf", sign = 1 }
        else
            rest[#rest + 1] = t
        end
    end
    local ec0 = ONE_NODE
    if c0 ~= nil and not is_zero_node(c0) then ec0 = E.call("exp", c0) end
    local shift = a or RZERO
    -- 结果精度 Pout = min(PU + shift, pin); W = exp(rest) 截断在相对精度 WC = Pout - shift
    local Pout = cap_prec(R.add(PU, shift))
    if R.cmp(Pout, pin) > 0 then Pout = pin end
    local WC = R.sub(Pout, shift)
    local map = {}
    add_term(map, RZERO, 0, ONE_NODE)
    if #rest > 0 then
        local rv = rest[1].e
        local power = { { e = RZERO, l = 0, c = ONE_NODE } }
        local fact = RONE
        -- rest 的 n 次幂累加 1/n!：term = rest^n / n!，到下一项越过相对截断阶 WC 时停止
        for n = 1, 400 do
            power = mul_terms(power, rest, WC)
            if #power == 0 then break end
            fact = R.mul(fact, R.rat(n, 1))
            local invf = E.num(R.inv(fact))
            for _, t in ipairs(power) do
                add_term(map, t.e, t.l, E.mul(invf, t.c))
            end
            if R.cmp(R.mul(rv, R.rat(n + 1, 1)), WC) >= 0 then break end
        end
    end
    local Wt = from_map(map, WC)
    local out = {}
    for _, t in ipairs(Wt) do
        out[#out + 1] = { e = R.add(t.e, shift), l = t.l, c = (ec0 == ONE_NODE) and t.c or E.mul(ec0, t.c) }
    end
    return out, Pout
end

-- 级数对数 ln(U)：拆出首项 c*x^r，写成 ln(c) + r*ln(x) + ln(1 + G) 后展开对数级数
-- @param U, PU 项数组与精度
-- @param pin 目标精度上限 Rat
-- @return table, Rat | nil, string 成功返回项数组与精度，失败返回 nil 与原因
ln_series = function(U, PU, pin)
    if #U == 0 then return nil, "ln_zero" end
    local lead = U[1]
    if lead.l ~= 0 then return nil, "ln_log" end
    local r, c = lead.e, lead.c
    if c.k == "num" and R.cmp(c.r, RZERO) < 0 then return nil, "ln_negative" end
    if c.k == "float" and c.v < 0 then return nil, "ln_negative" end
    local Pout = cap_prec(R.sub(PU, r))
    if R.cmp(Pout, pin) > 0 then Pout = pin end
    local map = {}
    if not (c.k == "num" and R.is_one(c.r)) then
        add_term(map, RZERO, 0, E.call("ln", c))
    end
    if not R.is_zero(r) then
        add_term(map, RZERO, 1, E.num(r))
    end
    local G = {}
    for i = 2, #U do
        local t = U[i]
        G[#G + 1] = { e = R.sub(t.e, r), l = t.l, c = E.div(t.c, c) }
    end
    if #G > 0 then
        local gv = G[1].e
        local power = { { e = RZERO, l = 0, c = ONE_NODE } }
        for n = 1, 300 do
            power = mul_terms(power, G, Pout)
            if #power == 0 then break end
            local coef = E.num(R.rat((n % 2 == 1) and 1 or -1, n))
            for _, t in ipairs(power) do
                add_term(map, t.e, t.l, E.mul(coef, t.c))
            end
            if R.cmp(R.mul(gv, R.rat(n + 1, 1)), Pout) >= 0 then break end
        end
    end
    return from_map(map, Pout), Pout
end

-- 级数正弦/余弦 sin(U) 或 cos(U)：拆出常数项 c0，对余下部分 rest 展开
--   再由和角公式 sin(c0+rest) = sin(c0)cos(rest) + cos(c0)sin(rest) 合成
-- @param name 函数名 "sin" 或 "cos"
-- @param U, PU 项数组与精度
-- @param pin 目标精度上限 Rat
-- @return table, Rat | nil, string 成功返回项数组与精度，失败返回 nil 与原因
trig_series = function(name, U, PU, pin)
    if #U == 0 then
        if name == "sin" then return {}, PINF end
        return { { e = RZERO, l = 0, c = ONE_NODE } }, PINF
    end
    local r = U[1].e
    if R.cmp(r, RZERO) < 0 then return nil, "oscillate" end
    local c0 = nil
    local rest = {}
    for _, t in ipairs(U) do
        if R.cmp(t.e, RZERO) == 0 then
            if t.l ~= 0 then return nil, "trig_log" end
            c0 = c0 and E.add(c0, t.c) or t.c
        else
            rest[#rest + 1] = t
        end
    end
    local Pout = PU
    if R.cmp(Pout, pin) > 0 then Pout = pin end
    -- sin(rest), cos(rest)
    local smap, cmap = {}, {}
    add_term(cmap, RZERO, 0, ONE_NODE)
    if #rest > 0 then
        local rv = rest[1].e
        local power = nil
        local fact = RONE
        for n = 1, 400 do
            if n == 1 then power = rest else power = mul_terms(power, rest, Pout) end
            if #power == 0 then break end
            fact = R.mul(fact, R.rat(n, 1))
            local invf = E.num(R.inv(fact))
            local sgn
            if n % 2 == 1 then
                sgn = (((n - 1) / 2) % 2 == 0) and RONE or R.neg(RONE)
            else
                sgn = ((n / 2) % 2 == 0) and RONE or R.neg(RONE)
            end
            local coef = E.num(R.mul(sgn, R.inv(fact)))
            local target = (n % 2 == 1) and smap or cmap
            for _, t in ipairs(power) do
                add_term(target, t.e, t.l, E.mul(coef, t.c))
            end
            if R.cmp(R.mul(rv, R.rat(n + 1, 1)), Pout) >= 0 then break end
        end
    end
    local St = from_map(smap, Pout)
    local Ct = from_map(cmap, Pout)
    if c0 == nil or is_zero_node(c0) then
        if name == "sin" then return St, Pout end
        return Ct, Pout
    end
    local s0 = E.call("sin", c0)
    local c0n = E.call("cos", c0)
    -- sin(c0+r) = s0*C + c0n*S ; cos(c0+r) = c0n*C - s0*S
    local map = {}
    -- 把带缩放系数 sc 的一整组项累加进结果表（sc 为 0 时跳过）
    local function acc(terms, sc)
        if is_zero_node(sc) then return end
        for _, t in ipairs(terms) do
            add_term(map, t.e, t.l, E.mul(sc, t.c))
        end
    end
    if name == "sin" then
        acc(Ct, s0)
        acc(St, c0n)
    else
        acc(Ct, c0n)
        acc(St, E.neg(s0))
    end
    return from_map(map, Pout), Pout
end

-- 级数 atan(U)，要求 U 首项指数 > 0（此时 |U| -> 0，可用幂级数逐项展开）
-- @param U 项数组（首项指数 > 0）
-- @param PU 精度 Rat
-- @param pin 目标精度上限 Rat
-- @return table, Rat 项数组与结果精度
local function atan_pos(U, PU, pin)
    local rv = U[1].e
    local Pout = PU
    if R.cmp(Pout, pin) > 0 then Pout = pin end
    local map = {}
    local U2 = mul_terms(U, U, Pout)
    local power = U
    for n = 0, 400 do
        local k = 2 * n + 1
        local coef = E.num(R.rat(((n % 2) == 0) and 1 or -1, k))
        for _, t in ipairs(power) do
            add_term(map, t.e, t.l, E.mul(coef, t.c))
        end
        if #U2 == 0 then break end
        if R.cmp(R.mul(rv, R.rat(k + 2, 1)), Pout) >= 0 then break end
        power = mul_terms(power, U2, Pout)
        if #power == 0 then break end
    end
    return from_map(map, Pout), Pout
end

-- 级数 atan(U)：按首项指数分三种情况
--   r > 0: 直接幂级数；r == 0: 拆出常数项 c0 后用 atan 和角公式；
--   r < 0: 利用 atan(u) = sgn(u)*pi/2 - atan(1/u) 化归到正指数
-- @param U, PU 项数组与精度
-- @param pin 目标精度上限 Rat
-- @return table, Rat | nil, string 项数组与精度，或 nil 与失败原因
atan_series = function(U, PU, pin)
    if #U == 0 then return {}, PINF end
    local r = U[1].e
    if R.cmp(r, RZERO) > 0 then
        return atan_pos(U, PU, pin)
    elseif R.cmp(r, RZERO) == 0 then
        if U[1].l ~= 0 then return nil, "atan_log" end
        local c0 = U[1].c
        local h = {}
        for i = 2, #U do h[#h + 1] = U[i] end
        local atc = E.call("atan", c0)
        local Pout = PU
        if R.cmp(Pout, pin) > 0 then Pout = pin end
        if #h == 0 then
            local map = {}
            add_term(map, RZERO, 0, atc)
            return from_map(map, Pout), Pout
        end
        -- atan(c0 + h) = atan(c0) + atan(h / (1 + c0*(c0+h)))
        local dmap = {}
        add_term(dmap, RZERO, 0, E.add(ONE_NODE, E.mul(c0, c0)))
        for _, t in ipairs(h) do
            add_term(dmap, t.e, t.l, E.mul(c0, t.c))
        end
        local Dt = from_map(dmap, Pout)
        local Rt, PR = recip_series(Dt, Pout, pin)
        if not Rt then return nil, PR end
        local Args, PAr = mul_series(h, Pout, Rt, PR, pin)
        if not Args then return nil, PAr end
        if #Args == 0 or R.cmp(Args[1].e, RZERO) <= 0 then
            local map = {}
            add_term(map, RZERO, 0, atc)
            return from_map(map, PAr), PAr
        end
        local Ats, PAt = atan_pos(Args, PAr, pin)
        local map = {}
        for _, t in ipairs(Ats) do add_term(map, t.e, t.l, t.c) end
        add_term(map, RZERO, 0, atc)
        return from_map(map, PAt), PAt
    else
        -- 负指数: atan(u) = sgn*pi/2 - atan(1/u)
        if U[1].l ~= 0 then return nil, "atan_log" end
        local s = sign_of_node(U[1].c)
        if s == nil or s == 0 then return nil, "atan_pole_symbolic" end
        local W, PW = recip_series(U, PU, pin)
        if not W then return nil, PW end
        if #W == 0 or R.cmp(W[1].e, RZERO) <= 0 then return nil, "atan_pole" end
        local Ats, PAt = atan_pos(W, PW, pin)
        local half_pi = E.mul(E.num(R.rat(1, 2)), PI_NODE)
        local map = {}
        for _, t in ipairs(Ats) do add_term(map, t.e, t.l, E.neg(t.c)) end
        add_term(map, RZERO, 0, s > 0 and half_pi or E.neg(half_pi))
        return from_map(map, PAt), PAt
    end
end

-- 级数绝对值 abs(U)：展开点为右侧 0+，符号由首项系数决定
--   系数为正直接返回，为负整体取反，符号未知则失败
-- @param U, PU 项数组与精度
-- @param pin 目标精度上限 Rat
-- @return table, Rat | nil, string 项数组与精度，或 nil 与失败原因
abs_series = function(U, PU, pin)
    if #U == 0 then return {}, PINF end
    if U[1].l ~= 0 then return nil, "abs_log" end
    local s = sign_of_node(U[1].c)
    if s == nil then return nil, "abs_symbolic" end
    if s >= 0 then return U, PU end
    local out = {}
    for i = 1, #U do
        out[i] = { e = U[i].e, l = U[i].l, c = E.neg(U[i].c) }
    end
    return out, PU
end

-- 整数次幂 (快速幂/二进制拆分)：B^n，n >= 1
-- @param B, PB 底数项数组与精度
-- @param n 正整数指数
-- @param pin 目标精度上限 Rat
-- @return table, Rat | nil, string 项数组与精度，或 nil 与失败原因
pow_int_pos = function(B, PB, n, pin)
    if n == 1 then return B, PB end
    local res, pres = nil, nil
    local base, pbase = B, PB
    while n > 0 do
        if n % 2 == 1 then
            if res == nil then
                res, pres = base, pbase
            else
                res, pres = mul_series(res, pres, base, pbase, pin)
                if not res then return nil, pres end
            end
        end
        n = math.floor(n / 2)
        if n > 0 then
            base, pbase = mul_series(base, pbase, base, pbase, pin)
            if not base then return nil, pbase end
        end
    end
    return res, pres
end

-- 常数系数 c 的有理数次幂 c^p（负底数仅在分母为奇数时有实意义，否则返回 nil）
-- @param c 系数节点
-- @param p 有理指数 Rat
-- @return table|nil 幂节点，无法取实根时为 nil
local function pow_cp(c, p)
    -- c^p 作为节点, 处理负底数
    if c.k == "num" and R.cmp(c.r, RZERO) < 0 then
        local q = N.I.to_int(R.den(p))
        local a = N.I.to_int(R.num(p))
        if not q or q % 2 == 0 then return nil end
        local absn = E.num(R.abs(c.r))
        local cp = E.pow(absn, E.num(p))
        if a and a % 2 ~= 0 then cp = E.neg(cp) end
        return cp
    end
    return E.pow(c, E.num(p))
end

-- 广义二项式展开 (c*x^r)^p * (1 + G)^p，G = B/(c*x^r) - 1
--   系数递推 b_n = b_{n-1} * (p - n + 1)/n，截断到相对精度 D
-- @param B, PB 底数项数组与精度
-- @param p 有理指数 Rat（非整数）
-- @param pin 目标精度上限 Rat
-- @return table, Rat | nil, string 项数组与精度，或 nil 与失败原因
local function pow_binom(B, PB, p, pin)
    if #B == 0 then return nil, "zero_pow" end
    local lead = B[1]
    if lead.l ~= 0 then return nil, "log_pow" end
    local r, c = lead.e, lead.c
    if c.k == "num" and R.is_zero(c.r) then return nil, "zero_pow" end
    if c.k == "num" and R.cmp(c.r, RZERO) < 0 then
        local q = N.I.to_int(R.den(p))
        if not q or q % 2 == 0 then return nil, "neg_root" end
    end
    local cp = pow_cp(c, p)
    if cp == nil then return nil, "neg_root" end
    local Pout = cap_prec(R.add(PB, R.mul(r, R.sub(p, RONE))))
    if R.cmp(Pout, pin) > 0 then Pout = pin end
    local D = R.sub(PB, r)               -- 相对精度
    local Dlim = R.sub(Pout, R.mul(r, p))
    if R.cmp(D, Dlim) > 0 then D = Dlim end
    -- G = B/(c x^r) - 1
    local G = {}
    for i = 2, #B do
        local t = B[i]
        G[#G + 1] = { e = R.sub(t.e, r), l = t.l, c = E.div(t.c, c) }
    end
    local map = {}
    add_term(map, RZERO, 0, ONE_NODE)
    if #G > 0 and R.cmp(D, RZERO) > 0 then
        local gv = G[1].e
        local power = { { e = RZERO, l = 0, c = ONE_NODE } }
        local bc = RONE
        for n = 1, 400 do
            power = mul_terms(power, G, D)
            if #power == 0 then break end
            bc = R.mul(bc, R.div(R.sub(p, R.rat(n - 1, 1)), R.rat(n, 1)))
            if not R.is_zero(bc) then
                local bcn = E.num(bc)
                for _, t in ipairs(power) do
                    add_term(map, t.e, t.l, E.mul(bcn, t.c))
                end
            end
            if R.cmp(R.mul(gv, R.rat(n + 1, 1)), D) >= 0 then break end
        end
    end
    local Vt = from_map(map, D)
    local rp = R.mul(r, p)
    local out = {}
    for _, t in ipairs(Vt) do
        local ee = R.add(rp, t.e)
        if R.cmp(ee, Pout) < 0 then
            out[#out + 1] = { e = ee, l = t.l, c = (is_one_node(cp)) and t.c or E.mul(cp, t.c) }
        end
    end
    return out, Pout
end

-- 数值底数 b 的有理数幂 b^p：整数指数走快速幂（负指数取倒），其余走二项式展开
-- @param b 底数节点
-- @param p 有理指数 Rat
-- @param pin 目标精度上限 Rat
-- @return table, Rat | nil, string 项数组与精度，或 nil 与失败原因
local function pow_rat(b, p, pin)
    local B, PB = eval(b, pin)
    if not B then return nil, PB end
    if R.is_zero(p) then
        if #B == 0 and R.cmp(PB, PINF) >= 0 then return nil, "zero_pow_zero" end
        return { { e = RZERO, l = 0, c = ONE_NODE } }, PINF
    end
    if #B == 0 then
        if R.cmp(p, RZERO) > 0 then
            if R.cmp(PB, PINF) >= 0 then return {}, PINF end
            return {}, PINF
        end
        return nil, "zero_pow"
    end
    if R.is_int(p) then
        local n = N.I.to_int(R.num(p))
        if not n or math.abs(n) > 4000 then return nil, "bigint_pow" end
        if n > 0 then return pow_int_pos(B, PB, n, pin) end
        local C, PC = pow_int_pos(B, PB, -n, pin)
        if not C then return nil, PC end
        return recip_series(C, PC, pin)
    end
    return pow_binom(B, PB, p, pin)
end

-- 幂 b^ex 的级数展开：
--   指数不含展开变量时按有理/浮点/符号指数分别处理（符号指数走 exp(ex*ln b)）；
--   指数含展开变量时统一走 u^v = exp(v ln u)，并对 0 的无穷小次幂单独判定
-- @param b 底数节点
-- @param ex 指数节点
-- @param pin 目标精度上限 Rat
-- @return table, Rat | nil, string|table 项数组与精度，或 nil 与失败原因
local function eval_pow(b, ex, pin)
    if not depends_on(ex, V) then
        if ex.k == "num" then
            return pow_rat(b, ex.r, pin)
        elseif ex.k == "float" then
            return pow_rat(b, R.from_string(string.format("%.17g", ex.v)), pin)
        else
            -- 符号指数: exp(ex * ln b)
            local B, PB = eval(b, pin)
            if not B then return nil, PB end
            if #B == 0 then return nil, "zero_pow" end
            local L, PL = ln_series(B, PB, pin)
            if not L then return nil, PL end
            local L2 = scale_terms(L, ex)
            return exp_series(L2, PL, pin)
        end
    else
        -- u^v = exp(v ln u)
        local B, PB = eval(b, pin)
        if not B then return nil, PB end
        if #B == 0 and R.cmp(PB, PINF) >= 0 then
            local Vv, PV = eval(ex, pin)
            if not Vv then return nil, PV end
            if #Vv == 0 then return nil, "zero_pow_zero" end
            if R.cmp(Vv[1].e, RZERO) > 0 or (R.is_zero(Vv[1].e) and Vv[1].l == 0 and sign_of_node(Vv[1].c) == 1) then
                return {}, PINF
            end
            return nil, "zero_pow"
        end
        local L, PL = ln_series(B, PB, pin)
        if not L then return nil, PL end
        local Vv, PV = eval(ex, pin)
        if not Vv then return nil, PV end
        local Prod, PPr = mul_series(L, PL, Vv, PV, pin)
        if not Prod then return nil, PPr end
        return exp_series(Prod, PPr, pin)
    end
end

-- 把不直接支持展开的函数改写为基本函数组合（tan/cot/sec/csc、反三角、双曲、
--   log10、sqrt 等），返回改写后的节点；无改写规则时返回 nil
-- @param name 函数名
-- @param args 参数节点数组（只用到 args[1]）
-- @return table|nil 改写后的表达式节点
local function rewrite_call(name, args)
    local u = args[1]
    local TWO = E.num(2)
    if name == "tan" then return E.div(E.call("sin", u), E.call("cos", u)) end
    if name == "cot" then return E.div(E.call("cos", u), E.call("sin", u)) end
    if name == "sec" then return E.div(ONE_NODE, E.call("cos", u)) end
    if name == "csc" then return E.div(ONE_NODE, E.call("sin", u)) end
    if name == "asin" then return E.call("atan", E.div(u, E.sqrt(E.sub(ONE_NODE, E.pow(u, TWO))))) end
    if name == "acos" then return E.sub(E.mul(E.num(R.rat(1, 2)), PI_NODE), E.call("asin", u)) end
    if name == "sinh" then return E.div(E.sub(E.call("exp", u), E.call("exp", E.neg(u))), TWO) end
    if name == "cosh" then return E.div(E.add(E.call("exp", u), E.call("exp", E.neg(u))), TWO) end
    if name == "tanh" then
        return E.div(E.sub(E.call("exp", u), E.call("exp", E.neg(u))), E.add(E.call("exp", u), E.call("exp", E.neg(u))))
    end
    if name == "asinh" then return E.call("ln", E.add(u, E.sqrt(E.add(ONE_NODE, E.pow(u, TWO))))) end
    if name == "acosh" then return E.call("ln", E.add(u, E.sqrt(E.sub(E.pow(u, TWO), ONE_NODE)))) end
    if name == "atanh" then return E.mul(E.num(R.rat(1, 2)), E.call("ln", E.div(E.add(ONE_NODE, u), E.sub(ONE_NODE, u)))) end
    if name == "log10" then return E.div(E.call("ln", u), E.call("ln", E.num(10))) end
    if name == "sqrt" then return E.sqrt(u) end
    return nil
end

-- 判断级数在 t -> 0+ 时是否发散：看首项（指数为负，或指数为 0 且带 ln 因子）
--   返回 (符号, "diverge") / (nil, "bounded") / (nil, "unknown")
-- @param U 项数组或 nil
-- @return number|nil, string 发散符号与分类
local function series_diverges(U)
    if U == nil or #U == 0 then return nil, "bounded" end
    local lead = U[1]
    local e_cmp = R.cmp(lead.e, RZERO)
    if lead.l == 0 then
        if e_cmp >= 0 then return nil, "bounded" end
    elseif e_cmp > 0 then
        return nil, "bounded"
    end
    local s = sign_of_node(lead.c)
    if s == nil or s == 0 then return nil, "unknown" end
    -- 指数 < 0 (t^e -> +inf); 若 l 为奇数, ln(t)^l -> -inf
    if lead.l > 0 and lead.l % 2 == 1 then s = -s end
    return s, "diverge"
end

-- 函数调用节点的级数展开：先处理 exp/ln/sin/cos/atan/abs 及双曲函数的发散极限特判，
--   其余函数经 rewrite_call 改写后递归求值
-- @param e call 节点
-- @param pin 目标精度上限 Rat
-- @return table, Rat | nil, string|table 项数组与精度，或 nil 与失败原因
local function eval_call(e, pin)
    local name, args = e.name, e.args
    local a = args[1]
    if a == nil then return nil, "unsupported:" .. tostring(name) end
    -- 双曲函数在自变量发散时直接给出极限 (避免改写为 exp 后无法展开)
    if name == "tanh" or name == "sinh" or name == "cosh" then
        local U, PU = eval(a, pin)
        local ds = nil
        if U then
            local kind
            ds, kind = series_diverges(U)
            if kind ~= "diverge" then ds = nil end
        elseif type(PU) == "table" and PU.kind == "inf" then
            ds = PU.sign
        end
        if ds ~= nil then
            if name == "tanh" then
                local c = (ds > 0) and ONE_NODE or NEG_NODE
                return { { e = RZERO, l = 0, c = c } }, PINF
            elseif name == "sinh" then
                return nil, { kind = "inf", sign = ds }
            else
                return nil, { kind = "inf", sign = 1 }
            end
        end
    end
    if name == "exp" then
        local U, PU = eval(a, pin)
        if not U then return nil, PU end
        return exp_series(U, PU, pin)
    elseif name == "ln" then
        local U, PU = eval(a, pin)
        if not U then return nil, PU end
        return ln_series(U, PU, pin)
    elseif name == "sin" or name == "cos" then
        local U, PU = eval(a, pin)
        if not U then return nil, PU end
        return trig_series(name, U, PU, pin)
    elseif name == "atan" then
        local U, PU = eval(a, pin)
        if not U then return nil, PU end
        return atan_series(U, PU, pin)
    elseif name == "abs" then
        local U, PU = eval(a, pin)
        if not U then return nil, PU end
        return abs_series(U, PU, pin)
    end
    local rw = rewrite_call(name, args)
    if rw ~= nil then return eval(rw, pin) end
    return nil, "unsupported:" .. tostring(name)
end

local e_add, e_mul, e_pow, e_call

-- 和式级数展开：各项展开后合并同类项，结果精度取各项精度最小值
-- @param args 加数节点数组
-- @param pin 目标精度上限 Rat
-- @return table, Rat | nil, string|table 项数组与精度，或 nil 与失败原因
e_add = function(args, pin)
    local map = {}
    local P = PINF
    for i = 1, #args do
        local A, PA = eval(args[i], pin)
        if not A then return nil, PA end
        if R.cmp(PA, P) < 0 then P = PA end
        for j = 1, #A do add_term(map, A[j].e, A[j].l, A[j].c) end
    end
    return from_map(map, P), P
end

-- 乘积级数展开：从左到右依次用 mul_series 相乘（不满足交换律时保持顺序）
-- @param args 因子节点数组
-- @param pin 目标精度上限 Rat
-- @return table, Rat | nil, string|table 项数组与精度，或 nil 与失败原因
e_mul = function(args, pin)
    if #args == 1 then return eval(args[1], pin) end
    local A, PA = eval(args[1], pin)
    if not A then return nil, PA end
    for i = 2, #args do
        local B, PB = eval(args[i], pin)
        if not B then return nil, PB end
        A, PA = mul_series(A, PA, B, PB, pin)
        if not A then return nil, PA end
    end
    return A, PA
end

-- 幂节点求值入口（委托给 eval_pow）
-- @param e pow 节点
-- @param pin 目标精度上限 Rat
-- @return table, Rat | nil, string|table 项数组与精度，或 nil 与失败原因
e_pow = function(e, pin)
    return eval_pow(e.b, e.e, pin)
end

-- 函数调用节点求值入口（委托给 eval_call）
-- @param e call 节点
-- @param pin 目标精度上限 Rat
-- @return table, Rat | nil, string|table 项数组与精度，或 nil 与失败原因
e_call = function(e, pin)
    return eval_call(e, pin)
end

-- 把表达式节点展开为精度至少 pin 的级数（模块主递归）
--   变量节点直接给 x；与变量无关的子表达式整体作为 0 次项系数
-- @param e 表达式节点
-- @param pin 目标精度上限 Rat
-- @return table, Rat | nil, string|table 项数组与精度，或 nil 与失败原因
eval = function(e, pin)
    local k = e.k
    if k == "num" or k == "float" or k == "bool" or k == "inf" then
        return { { e = RZERO, l = 0, c = e } }, PINF
    end
    if k == "sym" then
        if e.name == V then return { { e = RONE, l = 0, c = ONE_NODE } }, PINF end
        return { { e = RZERO, l = 0, c = e } }, PINF
    end
    if k == "add" then return e_add(e.args, pin) end
    if k == "mul" then return e_mul(e.args, pin) end
    if k == "pow" then return eval_pow(e.b, e.e, pin) end
    if k == "call" then return eval_call(e, pin) end
    return nil, "unsupported_node:" .. tostring(k)
end

-- 自适应提高精度直到达到目标阶 T：若结果精度不足，按缺口补足 pin 后重试（最多 14 轮）
-- @param e 表达式节点
-- @param T 目标截断阶 Rat
-- @return table, Rat | nil, string 项数组与精度，或 nil 与失败原因（"precision" 表示精度耗尽）
local function series_terms(e, T)
    if R.cmp(T, PINF) > 0 then T = PINF end
    local extra = RZERO
    local terms, P
    for _ = 1, 14 do
        local pin = cap_prec(R.add(T, extra))
        terms, P = eval(e, pin)
        if terms == nil then return nil, P end
        if R.cmp(P, T) >= 0 then return terms, P end
        -- 精度缺口：把目标提高同样的量再试，迫使内部展开更深
        local deficit = R.sub(T, P)
        extra = R.add(extra, deficit)
        if R.cmp(extra, RZERO) <= 0 then extra = R.add(extra, RONE) end
    end
    return nil, "precision"
end

-- 在变量 vname 下求值：临时设置模块级展开变量 V，结束后恢复（可重入）
-- @param e 表达式节点
-- @param vname 展开变量名字符串
-- @param T 目标截断阶 Rat
-- @return table, Rat | nil, string 项数组与精度，或失败原因；内部错误会重新抛出
local function run_series(e, vname, T)
    local saved = V
    V = vname
    local ok, terms, reason = pcall(series_terms, e, T)
    V = saved
    -- 非 Lua 错误（如 "precision" 字符串）经 error 原样抛出，保留调用方 pcall 语义
    if not ok then error(terms, 0) end
    return terms, reason
end

------------------------------------------------------------------------------
-- 输出
------------------------------------------------------------------------------

-- 项数组转回表达式节点：按 c * x^e * ln(x)^l 逐项重建后求和
-- @param terms 项数组
-- @param xnode 展开变量对应的节点
-- @return table 表达式节点（无项时为 0）
local function terms_to_node(terms, xnode)
    local args = {}
    for i = 1, #terms do
        local t = terms[i]
        local fac = t.c
        if is_zero_node(fac) then fac = nil end
        if fac ~= nil then
            if not R.is_zero(t.e) then
                fac = E.mul(fac, E.pow(xnode, E.num(t.e)))
            end
            if t.l > 0 then
                fac = E.mul(fac, E.pow(E.call("ln", xnode), E.num(t.l)))
            end
            args[#args + 1] = fac
        end
    end
    if #args == 0 then return E.num(0) end
    return E.add(args)
end

-- 阶数归一化为整数：接受 Lua 数、整数 num 节点或取整的 float 节点
-- @param x 数字或节点
-- @return number|nil 整数值，非整数/不可解析时为 nil
local function to_int(x)
    if type(x) == "number" then return math.tointeger(x) or nil end
    if type(x) == "table" then
        if x.k == "num" and R.is_int(x.r) then return N.I.to_int(R.num(x.r)) end
        if x.k == "float" then return math.tointeger(x.v) end
    end
    return nil
end

-- 提取有理数：接受 Lua 数、num 节点或 { n, d } 形式的有理数表
-- @param x 数字或节点/有理数表
-- @return table|nil 有理数 Rat，无法提取时为 nil
local function to_rat(x)
    if type(x) == "number" then return R.rat(x, 1) end
    if type(x) == "table" and x.k == "num" then return x.r end
    if type(x) == "table" and x.n and x.d then return x end
    return nil
end

-- 构造同名未求值 call 节点（数字参数自动转 num 节点）
-- @param name 函数名
-- @return table call 节点
local function unevaluated(name, ...)
    local args = { ... }
    for i = 1, #args do
        if type(args[i]) == "number" then args[i] = E.num(args[i]) end
    end
    return Nd.call_raw(name, args)
end

-- 生成未被表达式占用的新符号名（base, base1, base2, ...），且避开 extra
-- @param e 表达式节点（查看其自由符号）
-- @param base 符号名基础前缀
-- @param extra 额外需避开的符号名（通常是展开变量）
-- @return string 可用符号名
local function fresh_symbol(e, base, extra)
    local used = Nd.free_symbols(e)
    local cand = base
    local i = 0
    while used[cand] or cand == extra do
        i = i + 1
        cand = base .. tostring(i)
    end
    return cand
end

-- 用 repl 替换变量 vname 后化简
-- @param e 表达式节点
-- @param vname 变量名字符串
-- @param repl 替换节点
-- @return table 替换化简后的节点
local function substitute(e, vname, repl)
    return E.simplify(Nd.subs_raw(e, { [vname] = repl }))
end

------------------------------------------------------------------------------
-- 公开 API
------------------------------------------------------------------------------

-- 内部：返回项数组与精度（terms 中指数 < P 的项精确）
-- @param e 表达式节点
-- @param var 展开变量（字符串或符号节点）
-- @param order 截断阶（整数或 num 节点）
-- @return table, Rat | nil, string 项数组与精度，或 nil 与失败原因
function M.series_terms(e, var, order)
    local v = varname(var)
    local n = to_int(order)
    if not n then return nil, "bad_order" end
    return run_series(e, v, R.rat(n, 1))
end

-- 在 var -> 0 处展开为截断到 order 阶的幂级数（节点形式）
-- @param e 表达式节点
-- @param var 展开变量（字符串或符号节点）
-- @param order 截断阶（整数或 num 节点）
-- @return table 级数表达式节点；无法展开时返回未求值的 series(...)
function M.series(e, var, order)
    local v = varname(var)
    local n = to_int(order)
    if not n then return unevaluated("series", e, E.sym(v), E.num(0)) end
    local terms = run_series(e, v, R.rat(n, 1))
    if not terms then return unevaluated("series", e, E.sym(v), E.num(n)) end
    local out = {}
    local T = R.rat(n, 1)
    -- 只保留指数严格小于 n 的项（截断到 n 阶）
    for _, t in ipairs(terms) do
        if R.cmp(t.e, T) < 0 then out[#out + 1] = t end
    end
    return terms_to_node(out, E.sym(v))
end

-- 在 var -> infinity 处作渐近展开（通过 x -> 1/t 置换后在 t -> 0+ 展开再换回）
-- @param e 表达式节点
-- @param var 展开变量（字符串或符号节点）
-- @param order 截断阶（整数或 num 节点）
-- @return table 渐近级数节点；无法展开时返回未求值的 asymptotic_series(...)
function M.asymptotic_series(e, var, order)
    local v = varname(var)
    local n = to_int(order)
    if not n then return unevaluated("asymptotic_series", e, E.sym(v), E.num(0)) end
    local t = fresh_symbol(e, "t", v)
    local xnode = E.sym(v)
    local e2 = substitute(e, v, E.div(ONE_NODE, E.sym(t)))
    local terms = run_series(e2, t, R.rat(n, 1))
    if not terms then return unevaluated("asymptotic_series", e, xnode, E.num(n)) end
    -- t^a -> x^(-a), 只保留 t 指数 < n 的项
    local mapped = {}
    local T = R.rat(n, 1)
    for i = 1, #terms do
        if R.cmp(terms[i].e, T) < 0 then
            mapped[#mapped + 1] = { e = R.neg(terms[i].e), l = terms[i].l, c = terms[i].c }
        end
    end
    table.sort(mapped, cmp_term)
    return terms_to_node(mapped, xnode)
end

-- 在 var = center 处作 Laurent 展开，负幂次保留到 -neg_order，正幂次截断到 order
-- @param e 表达式节点
-- @param var 展开变量（字符串或符号节点）
-- @param center 展开中心（数字、字符串或节点）
-- @param neg_order 负幂次下界（非负整数）
-- @param order 正幂次截断阶
-- @return table Laurent 级数节点；无法展开时返回未求值的 laurent_series(...)
function M.laurent_series(e, var, center, neg_order, order)
    local v = varname(var)
    local n = to_int(order)
    local nlo = to_int(neg_order) or 0
    if not n then return unevaluated("laurent_series", e, E.sym(v)) end
    local xnode = E.sym(v)
    local pnode = center
    if type(pnode) == "number" then pnode = E.num(pnode) end
    if type(pnode) == "string" then pnode = E.parse(pnode) end
    local t = fresh_symbol(e, "t", v)
    local e2 = substitute(e, v, E.add(E.sym(t), pnode))
    local terms = run_series(e2, t, R.rat(n, 1))
    if not terms then return unevaluated("laurent_series", e, xnode) end
    local base = E.sub(xnode, pnode)
    local map = {}
    local lo = R.rat(-nlo, 1)
    for _, tt in ipairs(terms) do
        if R.cmp(tt.e, lo) >= 0 then
            add_term(map, tt.e, tt.l, tt.c)
        end
    end
    local out = from_map(map, R.rat(n, 1))
    return terms_to_node(out, base)
end

-- 通项匹配 (符号 index)
-- 若 arg 是关于 v 的一次齐次式 c*v，返回常数系数 c；否则 nil
-- @param arg 表达式节点
-- @param v 变量名字符串
-- @return table|nil 系数节点 c
local function linear_coeff(arg, v)
    local xs = E.sym(v)
    if not depends_on(arg, v) then return nil end
    if arg.k == "sym" and arg.name == v then return ONE_NODE end
    if arg.k == "mul" then
        local cparts = {}
        local found = 0
        for i = 1, #arg.args do
            local f = arg.args[i]
            if f.k == "sym" and f.name == v then found = found + 1
            elseif depends_on(f, v) then return nil
            else cparts[#cparts + 1] = f end
        end
        if found ~= 1 then return nil end
        if #cparts == 0 then return ONE_NODE end
        return E.mul(cparts)
    end
    return nil
end

-- 判断 arg 是否 1 + c*x 形式；返回 c（x 为变量 v），否则 nil
-- @param arg 表达式节点
-- @param v 变量名字符串
-- @return table|nil 系数节点 c
local function one_plus_cx(arg, v)
    if arg.k ~= "add" then return nil end
    local one = false
    local cx = nil
    for i = 1, #arg.args do
        local f = arg.args[i]
        if is_one_node(f) then
            if one then return nil end
            one = true
        elseif cx == nil then
            local c = linear_coeff(f, v)
            if not c then return nil end
            cx = c
        else
            return nil
        end
    end
    if not one then return nil end
    return cx
end

-- 符号通项匹配：对含符号 index 的常见初等函数给出第 n 项系数的闭式
--   支持 exp(cx)、ln(1+cx)、sin/cos(cx)、(1+cx)^a 及其倒数等；无法匹配返回 nil
-- @param e 表达式节点
-- @param var 变量名字符串
-- @param index 符号指标节点（通常为 sym("n")）
-- @return table|nil 第 index 项系数节点
local function coeff_symbolic(e, var, index)
    local v = varname(var)
    local xs = E.sym(v)
    local n_node = index
    local k = e.k
    -- exp(c*x)
    if k == "call" and e.name == "exp" and #e.args == 1 then
        local c = linear_coeff(e.args[1], v)
        if c then
            return E.div(E.pow(c, n_node), E.call("factorial", n_node))
        end
    end
    -- ln(1+c*x)
    if k == "call" and e.name == "ln" and #e.args == 1 then
        local c = one_plus_cx(e.args[1], v)
        if c then
            -- (-1)^(n-1) c^n / n
            local sgn = E.pow(E.num(-1), E.sub(n_node, ONE_NODE))
            return E.div(E.mul(sgn, E.pow(c, n_node)), n_node)
        end
    end
    -- sin(c*x), cos(c*x)
    if k == "call" and (e.name == "sin" or e.name == "cos") and #e.args == 1 then
        local c = linear_coeff(e.args[1], v)
        if c then
            if e.name == "sin" then
                return E.div(E.mul(E.call("sin", E.mul(E.num(R.rat(1, 2)), E.mul(PI_NODE, n_node))), E.pow(c, n_node)),
                    E.call("factorial", n_node))
            else
                return E.div(E.mul(E.call("cos", E.mul(E.num(R.rat(1, 2)), E.mul(PI_NODE, n_node))), E.pow(c, n_node)),
                    E.call("factorial", n_node))
            end
        end
    end
    -- 1/(1 - c*x)  -> c^n  (也覆盖 1/(1-x))
    if k == "pow" and e.b.k == "add" and e.e.k == "num" and R.cmp(e.e.r, RONE) < 0 then
        -- 计算 e.b 的常数项与线性项
        local has_one, cx = false, nil
        local ok = true
        for i = 1, #e.b.args do
            local f = e.b.args[i]
            if is_one_node(f) and not has_one then has_one = true
            elseif cx == nil then
                local c = linear_coeff(f, v)
                if c then cx = c else ok = false end
            else ok = false end
        end
        if ok and has_one and cx then
            local p = to_rat(e.e)
            if p then
                -- (1 + c1 x)^p with c1 = cx
                -- 负整数 p=-k: binomial(-k,n) = (-1)^n binomial(k+n-1,n)
                local numi, deni = N.I.to_int(R.num(p)), N.I.to_int(R.den(p))
                if numi and deni == 1 and numi < 0 then
                    local kk = -numi
                    if kk == 1 then
                        return E.pow(E.neg(cx), n_node)
                    end
                    local top = E.add(n_node, E.num(kk - 1))
                    return E.mul(E.call("binomial", top, n_node), E.pow(E.neg(cx), n_node))
                end
                return E.mul(E.call("binomial", E.num(p), n_node), E.pow(cx, n_node))
            end
        end
    end
    -- (1 + c*x)^a  a 为符号
    if k == "pow" and e.b.k == "add" then
        local c = one_plus_cx(e.b, v)
        if c and not depends_on(e.e, v) then
            if is_one_node(c) then return E.call("binomial", e.e, n_node) end
            return E.mul(E.call("binomial", e.e, n_node), E.pow(c, n_node))
        end
    end
    -- 1/(1-x)^k  -> binomial(n+k-1, k-1)
    if k == "pow" and e.b.k == "pow" and e.e.k == "num" and e.e.r and R.is_int(e.e.r) and R.cmp(e.e.r, RZERO) < 0 then
        local inner = e.b
        local c = one_plus_cx(inner.b, v)
        if c and is_one_node(c) and inner.e.k == "num" and R.is_int(inner.e.r) then
            local kk = N.I.to_int(R.num(inner.e.r))
            local neg = N.I.to_int(R.num(e.e.r))
            if kk and kk > 0 and neg and neg == -1 then
                return E.call("binomial", E.sub(E.add(n_node, E.num(kk)), ONE_NODE), E.num(kk - 1))
            end
        end
    end
    -- 常数(不依赖变量)
    if not depends_on(e, v) then
        if is_zero_node(index) or (index.k == "num" and R.is_zero(index.r)) then return e end
        return E.num(0)
    end
    return nil
end

-- 求 x^index 项的系数：整数 index 走级数提取（截断阶不足时逐步提高 T 重试），
--   符号 index 走 coeff_symbolic 的闭式匹配
-- @param e 表达式节点
-- @param var 变量（字符串或符号节点）
-- @param index 指标（整数、数字或符号节点）
-- @return table 系数节点；无法求得时返回未求值的 series_coefficient(...)
function M.series_coefficient(e, var, index)
    local v = varname(var)
    local idx = index
    if type(idx) == "number" then idx = E.num(idx) end
    if idx.k == "num" and R.is_int(idx.r) then
        local n = N.I.to_int(R.num(idx.r))
        if not n then return unevaluated("series_coefficient", e, E.sym(v), idx) end
        if n < -200 or n > 200 then return unevaluated("series_coefficient", e, E.sym(v), idx) end
        -- 截断阶 T=n+1; 若表达式首项指数较低(如 1/sin(x) 首项 x^-1)导致
        -- 小截断阶下展开失败, 逐步提高 T 重试 (T>n 时系数才可靠)
        local T = n + 1
        local terms = nil
        for _ = 1, 8 do
            local ok, t = pcall(run_series, e, v, R.rat(T, 1))
            if ok and t then terms = t break end
            T = math.max(T + 2, 2)
        end
        if not terms then return E.call("undefined") end
        for _, t in ipairs(terms) do
            if R.cmp(t.e, R.rat(n, 1)) == 0 and t.l == 0 then return t.c end
        end
        return E.num(0)
    end
    local r = coeff_symbolic(e, v, idx)
    if r then return r end
    return E.call("series_coefficient", e, E.sym(v), idx)
end

-- 对级数逐项求导（多展开 1 阶以保证结果到 order 阶）
-- @param e 表达式节点
-- @param var 变量（字符串或符号节点）
-- @param order 结果截断阶（整数或 num 节点）
-- @return table 导数级数节点；无法展开时返回未求值的 differentiate_series(...)
function M.differentiate_series(e, var, order)
    local v = varname(var)
    local n = to_int(order)
    if not n then return unevaluated("differentiate_series", e, E.sym(v)) end
    local terms = run_series(e, v, R.rat(n + 1, 1))
    if not terms then return unevaluated("differentiate_series", e, E.sym(v), E.num(n)) end
    local map = {}
    local T = R.rat(n, 1)
    for _, t in ipairs(terms) do
        -- d/dx (c x^e ln^l) = c*(e x^(e-1) ln^l + l x^(e-1) ln^(l-1))
        local ee = R.sub(t.e, RONE)
        if R.cmp(ee, T) < 0 then
            if not R.is_zero(t.e) then
                add_term(map, ee, t.l, E.mul(E.num(t.e), t.c))
            end
            if t.l > 0 then
                add_term(map, ee, t.l - 1, E.mul(E.num(R.rat(t.l, 1)), t.c))
            end
        end
    end
    return terms_to_node(from_map(map, T), E.sym(v))
end

-- 单项 c*x^e*ln(x)^l 的不定积分（零常数）：返回若干项 { e, l, c } 的数组
--   l == 0 且 e == -1 得对数项；l > 0 且 e == -1 得 ln^(l+1)；其余按分部积分递推
-- @param c 系数节点
-- @param e 指数 Rat
-- @param l 对数幂次 int（非负）
-- @return table 积分结果项数组
local function integrate_term(c, e, l)
    -- 返回若干项 (c, e, l) 的积分(零常数)
    if l == 0 then
        if R.cmp(e, R.neg(RONE)) == 0 then
            return { { e = RZERO, l = 1, c = c } }
        end
        return { { e = R.add(e, RONE), l = 0, c = E.div(c, E.num(R.add(e, RONE))) } }
    end
    if R.cmp(e, R.neg(RONE)) == 0 then
        local nl = l + 1
        return { { e = RZERO, l = nl, c = E.div(c, E.num(R.rat(nl, 1))) } }
    end
    -- ∫ x^e ln^l = x^(e+1) ln^l/(e+1) - l/(e+1) ∫ x^e ln^(l-1)
    local ep1 = R.add(e, RONE)
    local out = { { e = ep1, l = l, c = E.div(c, E.num(ep1)) } }
    local fac = E.num(R.rat(l, 1))
    local sub = integrate_term(E.div(E.mul(E.neg(c), fac), E.num(ep1)), e, l - 1)
    for _, t in ipairs(sub) do
        out[#out + 1] = { e = t.e, l = t.l, c = t.c }
    end
    return out
end

-- 对级数逐项积分（零常数），结果截断到 order 阶
-- @param e 表达式节点
-- @param var 变量（字符串或符号节点）
-- @param order 结果截断阶（正整数或 num 节点）
-- @return table 积分级数节点；无法展开时返回未求值的 integrate_series(...)
function M.integrate_series(e, var, order)
    local v = varname(var)
    local n = to_int(order)
    if not n then return unevaluated("integrate_series", e, E.sym(v)) end
    if n <= 0 then return E.num(0) end
    local terms = run_series(e, v, R.rat(n - 1, 1))
    if not terms then return unevaluated("integrate_series", e, E.sym(v), E.num(n)) end
    local map = {}
    for _, t in ipairs(terms) do
        local parts = integrate_term(t.c, t.e, t.l)
        for _, p in ipairs(parts) do
            add_term(map, p.e, p.l, p.c)
        end
    end
    return terms_to_node(from_map(map, R.rat(n, 1)), E.sym(v))
end

-- 级数反演（Lagrange 反演）：求 g 使 f(g(x)) = x，要求 f(0)=0 且 f'(0) != 0
--   g(x) = sum_{m>=1} (1/m) * [t^(m-1)] h(t)^m * x^m，其中 h(t) = t/f(t)
-- @param e 表达式节点
-- @param var 变量（字符串或符号节点）
-- @param order 反演级数截断阶（正整数或 num 节点）
-- @return table 反级数节点；不满足前提或无法展开时返回未求值的 inverse_series(...)
function M.inverse_series(e, var, order)
    local v = varname(var)
    local n = to_int(order)
    local xnode = E.sym(v)
    if not n or n <= 0 then return unevaluated("inverse_series", e, xnode) end
    local T = R.rat(n, 1)
    local terms = run_series(e, v, T)
    if not terms or #terms == 0 then return unevaluated("inverse_series", e, xnode, E.num(n)) end
    -- 要求 e(0)=0, e'(0) != 0
    local lead = terms[1]
    if not (R.is_one(lead.e) and lead.l == 0) then
        return unevaluated("inverse_series", e, xnode, E.num(n))
    end
    if is_zero_node(lead.c) then return unevaluated("inverse_series", e, xnode, E.num(n)) end
    -- h(t) = t/f(t) = 1/(f(t)/t)
    local U = {}
    for i = 1, #terms do
        local t = terms[i]
        U[i] = { e = R.sub(t.e, RONE), l = t.l, c = t.c }
    end
    -- f/t: 首项 e=0, c=a1
    if U[1].l ~= 0 then return unevaluated("inverse_series", e, xnode, E.num(n)) end
    local H, PH = recip_series(U, R.sub(T, RONE), T)
    if not H then return unevaluated("inverse_series", e, xnode, E.num(n)) end
    -- Lagrange: g = sum_{m>=1} (1/m) [t^(m-1)] h^m x^m
    local map = {}
    local p = nil
    for m = 1, n - 1 do
        if m == 1 then
            p = H
        else
            p = mul_terms(p, H, T)
        end
        if #p == 0 then break end
        local want = R.rat(m - 1, 1)
        local coef = nil
        -- p 按指数升序排列，找到指数 m-1 的项即可提前结束
        for _, t in ipairs(p) do
            if R.cmp(t.e, want) == 0 and t.l == 0 then coef = t.c break end
            if R.cmp(t.e, want) > 0 then break end
        end
        if coef ~= nil and not is_zero_node(coef) then
            add_term(map, R.rat(m, 1), 0, E.div(coef, E.num(m)))
        end
    end
    return terms_to_node(from_map(map, T), xnode)
end

return M
