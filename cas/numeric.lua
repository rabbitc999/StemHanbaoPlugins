-- cas.numeric: 常量表达式数值求值 (double) 与 evalf
-- 仅依赖核心 numbers/node (不依赖 expr, 避免循环 require)
--
-- 主要导出:
--   M.evaluate_number / M.evaluate / M.eval_real  实数求值 (节点 -> number)
--   M.evaluate_complex                            复数求值 (节点 -> {re, im})
--   M.is_numeric                                  判断节点能否实数求值 (节点 -> boolean)
--   M.evalf / M.round_significant                 有效数字舍入并返回数值节点
--   M.gamma / log_gamma / erf / erfc / digamma / zeta / lambert_w
--   M.ei / E1 / si / ci / li / elliptic_k / elliptic_e
--   M.cubic_real_roots / cubic_real_root          三次方程实根
local N = require("cas.numbers")
local R = N.R
local Nd = require("cas.node")

local M = {}

local PI = math.pi
local EULER = math.exp(1)
local SQRT_PI = math.sqrt(math.pi)

------------------------------------------------------------------------------
-- 特殊函数 (double)
------------------------------------------------------------------------------

-- 拒绝 NaN：若值为 NaN 则按名称报错，否则原样返回（值, 名称 -> 值）
local function check_finite(v, what)
    if v ~= v then error("numeric: " .. (what or "value") .. " is not a real number (NaN)") end
    return v
end

-- Lanczos 近似的 gamma (g = 7)
local LANCZOS = {
    0.99999999999980993, 676.5203681218851, -1259.1392167224028,
    771.32342877765313, -176.61502916214059, 12.507343278686905,
    -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7,
}

-- 正实数 log-gamma，Lanczos 级数（x>0 -> ln Γ(x)）
local function log_gamma_pos(x)
    -- x > 0
    x = x - 1
    local a = LANCZOS[1]
    local t = x + 7.5
    for i = 2, #LANCZOS do a = a + LANCZOS[i] / (x + i - 1) end
    return 0.5 * math.log(2 * PI) + (x + 0.5) * math.log(t) - t + math.log(a)
end

-- Gamma 函数实数实现（x -> Γ(x)；非正整数极点报错）
local function gamma_impl(x)
    if x ~= x then return 0 / 0 end
    if x == math.huge then return math.huge end
    if x == -math.huge then return 0 / 0 end
    if x <= 0 and x == math.floor(x) then
        error("numeric: gamma has a pole at non-positive integer " .. tostring(x))
    end
    if x < 0.5 then
        -- 反射公式
        local s = math.sin(PI * x)
        return PI / (s * gamma_impl(1 - x))
    end
    -- 171.624 之后 Gamma 溢出 double 上界
    if x > 171.624 then return math.huge end
    x = x - 1
    local a = LANCZOS[1]
    local t = x + 7.5
    for i = 2, #LANCZOS do a = a + LANCZOS[i] / (x + i - 1) end
    return math.sqrt(2 * PI) * t ^ (x + 0.5) * math.exp(-t) * a
end

-- log|Gamma| 实数实现（x -> ln|Γ(x)|；非正整数极点报错）
local function log_gamma_impl(x)
    if x ~= x then return 0 / 0 end
    if x <= 0 and x == math.floor(x) then
        error("numeric: log_gamma has a pole at non-positive integer " .. tostring(x))
    end
    if x < 0.5 then
        -- log|gamma(x)| = log(pi) - log|sin(pi x)| - log_gamma(1-x)
        return math.log(PI) - math.log(math.abs(math.sin(PI * x))) - log_gamma_impl(1 - x)
    end
    return log_gamma_pos(x)
end

-- erf 的幂级数求和，收敛快但仅适用于中小 |x|（x -> erf(x)，|x| <= 4）
local function erf_series(x)
    -- |x| <= 4
    local x2 = x * x
    local term = x
    local sum = x
    for n = 1, 200 do
        term = -term * x2 / n
        local add = term / (2 * n + 1)
        sum = sum + add
        if math.abs(add) < 1e-18 * math.abs(sum) then break end
    end
    return 2 / SQRT_PI * sum
end

-- erfc 的连分式展开，大 |x| 时收敛快（x -> erfc(x)，x >= 3）
local function erfc_cf(x)
    -- x >= 3: 连分式 erfc(x) = exp(-x^2)/sqrt(pi) / (x + (1/2)/(x + 1/(x + (3/2)/(x + ...))))
    local f = 0
    -- 自底向上回代连分式
    for k = 200, 1, -1 do
        f = (k / 2) / (x + f)
    end
    return math.exp(-x * x) / SQRT_PI / (x + f)
end

-- erf 实数实现，按 |x| 分段选择级数或连分式（x -> erf(x)）
local function erf_impl(x)
    if x ~= x then return 0 / 0 end
    if x == 0 then return 0 end
    local sgn = x < 0 and -1 or 1
    local ax = math.abs(x)
    if ax < 3.5 then return sgn * erf_series(ax) end
    -- |x| > 27 时 erf 与符号值在 double 下无差别
    if ax > 27 then return sgn * 1.0 end
    return sgn * (1 - erfc_cf(ax))
end

-- erfc 实数实现，利用奇偶对称转到正半轴（x -> erfc(x)）
local function erfc_impl(x)
    if x ~= x then return 0 / 0 end
    if x < 0 then return 2 - erfc_impl(-x) end
    if x < 3.5 then return 1 - erf_series(x) end
    if x > 27 then return 0.0 end
    return erfc_cf(x)
end

-- 双 Gamma 函数 psi(x)（x -> psi(x)；非正整数极点报错）
local function digamma_impl(x)
    if x ~= x then return 0 / 0 end
    if x <= 0 and x == math.floor(x) then
        error("numeric: digamma has a pole at non-positive integer " .. tostring(x))
    end
    local result = 0
    -- 递推/反射到 x >= 8
    if x < 0 then
        -- psi(x) = psi(1-x) - pi*cot(pi*x)
        return digamma_impl(1 - x) - PI / math.tan(PI * x)
    end
    -- 逐步上移自变量，累积 -1/x 修正项，直到可用渐近展开
    while x < 8 do
        result = result - 1 / x
        x = x + 1
    end
    local inv = 1 / x
    local inv2 = inv * inv
    local series = inv2 * (1 / 12 - inv2 * (1 / 120 - inv2 * (1 / 252 - inv2 * (1 / 240 - inv2 * (1 / 132 - inv2 * (691 / 32760))))))
    result = result + math.log(x) - 0.5 * inv - series
    return result
end

-- Bernoulli 数 B_{2k} / (2k)!
local EM_COEF = {}
do
    local B = {
        1 / 6, -1 / 30, 1 / 42, -1 / 30, 5 / 66, -691 / 2730, 7 / 6,
        -3617 / 510, 43867 / 798, -174611 / 330, 854513 / 138,
        -236364091 / 2730, 8553103 / 6, -23749461029 / 870,
        8615841276005 / 14322, -7709321041217 / 510,
    }
    local fact = 1
    for k = 1, #B do
        -- (2k)!
        for j = 2 * k - 1, 2 * k do fact = fact * j end
        EM_COEF[k] = B[k] / fact
    end
end

-- Euler-Maclaurin 求 Riemann zeta，要求 s ~= 1（s -> zeta(s)）
local function zeta_em(s)
    -- Euler-Maclaurin (s ~= 1), N = 16
    local NN = 16
    local sum = 0
    for n = 1, NN - 1 do sum = sum + n ^ (-s) end
    sum = sum + NN ^ (1 - s) / (s - 1) + 0.5 * NN ^ (-s)
    local rising = s
    local nf = NN ^ (-s - 1) -- N^{-s-2k+1} for k=1 -> N^{-s-1}
    for k = 1, #EM_COEF do
        -- rising = s(s+1)...(s+2k-2)
        if k == 1 then rising = s else rising = rising * (s + 2 * k - 3) * (s + 2 * k - 2) end
        local term = EM_COEF[k] * rising * nf
        sum = sum + term
        nf = nf / (NN * NN)
        -- 前几项不稳定，至少算到 k>4 再按相对误差提前截断
        if k > 4 and math.abs(term) < 1e-18 * math.abs(sum) then break end
    end
    return sum
end

-- Riemann zeta 实数实现（s -> zeta(s)；s = 1 极点报错）
local function zeta_impl(s)
    if s ~= s then return 0 / 0 end
    if s == 1 then error("numeric: zeta has a pole at s = 1") end
    if s == math.huge then return 1.0 end
    if s < 0 then
        -- 函数方程, 1-s > 1 走 EM
        return 2 ^ s * PI ^ (s - 1) * math.sin(PI * s / 2) * gamma_impl(1 - s) * zeta_em(1 - s)
    end
    if s == 0 then return -0.5 end
    return zeta_em(s)
end

-- Lambert W 主分支实数实现，Halley/Newton 迭代（x -> W(x)；x < -1/e 无实值）
local function lambert_w_impl(x)
    if x ~= x then return 0 / 0 end
    if x < -1 / EULER then error("numeric: lambert_w is not real for x < -1/e") end
    if x == math.huge then return math.huge end
    if x == 0 then return 0.0 end
    if x == -1 / EULER then return -1.0 end
    local w
    -- 按 x 所在区间选初值，避免 Newton 迭代跑出定义域
    if x < -0.3 then
        local p = math.sqrt(2 * (EULER * x + 1))
        w = -1 + p - p * p / 3
    elseif x < 2 then
        w = x * (1 - x + 1.5 * x * x)
        if w <= 0 then w = x / (1 + x) end
    else
        local lx = math.log(x)
        local llx = math.log(lx)
        w = lx - llx + llx / lx
    end
    if w <= -1 then w = -1 + 1e-8 end
    -- Newton 迭代解 w*exp(w) = x
    for _ = 1, 100 do
        local ew = math.exp(w)
        local f = w * ew - x
        local fp = ew * (w + 1)
        if fp == 0 then break end
        local dw = f / fp
        w = w - dw
        if math.abs(dw) <= 1e-15 * (1 + math.abs(w)) then break end
    end
    return w
end

-- 反双曲正弦，Lua 5.4 数学库缺失时用对数式兜底（x -> asinh(x)）
local function asinh_impl(x)
    if math.asinh then return math.asinh(x) end
    local s = x < 0 and -1 or 1
    return s * math.log(math.abs(x) + math.sqrt(x * x + 1))
end
-- 反双曲余弦，缺失时用对数式兜底（x -> acosh(x)，x >= 1）
local function acosh_impl(x)
    if math.acosh then return math.acosh(x) end
    return math.log(x + math.sqrt(x * x - 1))
end
-- 反双曲正切，缺失时用对数式兜底（x -> atanh(x)，|x| < 1）
local function atanh_impl(x)
    if math.atanh then return math.atanh(x) end
    return 0.5 * math.log((1 + x) / (1 - x))
end

M.gamma = gamma_impl
M.log_gamma = log_gamma_impl
M.erf = erf_impl
M.erfc = erfc_impl
M.digamma = digamma_impl
M.zeta = zeta_impl
M.lambert_w = lambert_w_impl

------------------------------------------------------------------------------
-- 指数/三角/对数积分与椭圆积分 (实数)
------------------------------------------------------------------------------
local EULER_GAMMA = 0.577215664901532860606512090082402431

-- Gauss-Legendre 16 点 (延迟初始化), 用于 Si / Ci 的数值积分
local GL_CACHE = nil
-- 返回缓存的 16 点 Gauss-Legendre 节点与权重（-> {xs, ws}）
local function gl16()
    if GL_CACHE then return GL_CACHE end
    local n = 16
    local xs, ws = {}, {}
    local m = (n + 1) // 2
    -- Legendre 多项式及其导数（z, n -> P_n(z), P_n'(z)）
    local function leg(z)
        local p1, p2 = 1.0, 0.0
        for j = 1, n do
            local p3 = p2
            p2 = p1
            p1 = ((2 * j - 1) * z * p2 - (j - 1) * p3) / j
        end
        local pp = n * (z * p1 - p2) / (z * z - 1)
        return p1, pp
    end
    -- 对称性：只求正半轴节点，再镜像到负半轴
    for i = 1, m do
        local z = math.cos(math.pi * (i - 0.25) / (n + 0.5))
        for _ = 1, 100 do
            local p1, pp = leg(z)
            local z1 = z - p1 / pp
            if math.abs(z1 - z) < 1e-16 then z = z1; break end
            z = z1
        end
        local _, pp = leg(z)
        xs[i] = -z; xs[n + 1 - i] = z
        ws[i] = 2 / ((1 - z * z) * pp * pp)
        ws[n + 1 - i] = ws[i]
    end
    GL_CACHE = { xs, ws }
    return GL_CACHE
end

-- 复合 16 点 Gauss-Legendre 积分 (f 在 [0, T], T>0)
local function gl_integrate(f, T)
    if T == 0 then return 0.0 end
    local g = gl16()
    local xs, ws = g[1], g[2]
    -- 每个单位长度至少一个面板，保证大区间上的精度
    local panels = math.max(1, math.ceil(T / 1.0))
    local h = T / panels
    local total = 0.0
    for p = 0, panels - 1 do
        local x0 = p * h
        local mid = x0 + h / 2
        local half = h / 2
        local s = 0.0
        for i = 1, #xs do
            s = s + ws[i] * f(mid + half * xs[i])
        end
        total = total + half * s
    end
    return total
end

-- 指数积分 E1 的正实轴实现，Lentz 连分式（x>0 -> E1(x)）
local function e1_pos_impl(x)
    if x <= 0 then error("numeric: E1 requires positive argument") end
    local tiny = 1e-300
    local b = x + 1.0
    local c = 1.0 / tiny
    local d = 1.0 / b
    local h = d
    -- Lentz 算法求连分式，防止中间分母为零时除零
    for i = 1, 300 do
        local a = -i * i
        b = b + 2.0
        d = 1.0 / (a * d + b)
        if d == 0 then d = tiny end
        c = b + a / c
        if c == 0 then c = tiny end
        local delta = c * d
        h = h * delta
        if math.abs(delta - 1.0) < 1e-16 then break end
    end
    return math.exp(-x) * h
end

-- Ei(x): x>0 用正项级数 (无大抵消), x<0 用 -E1(-x)
local function ei_impl(x)
    if x ~= x then return 0 / 0 end
    if x == 0 then error("numeric: ei has a logarithmic singularity at 0") end
    if x < 0 then return -e1_pos_impl(-x) end
    if x > 700 then return math.huge end
    local sum = EULER_GAMMA + math.log(x)
    local term = 1.0
    -- 级数各项同号（x>0），可安全按相对误差截断
    for k = 1, 1000 do
        term = term * x / k
        local add = term / k
        sum = sum + add
        if add <= 1e-18 * sum then break end
    end
    return sum
end

-- Si(x) 渐近展开 (|x| 较大时)
local function si_asym_pos(x)
    local f = 1.0 / x
    local term = f
    local prev = math.abs(term)
    -- 渐近级数先减后增，取到项绝对值开始变大前为止
    for k = 1, 80 do
        term = term * (-(2 * k) * (2 * k + 1)) / (x * x)
        if math.abs(term) > prev then break end
        f = f + term
        prev = math.abs(term)
    end
    local g = 1.0 / (x * x)
    term = g
    prev = math.abs(term)
    for k = 1, 80 do
        term = term * (-(2 * k + 1) * (2 * k + 2)) / (x * x)
        if math.abs(term) > prev then break end
        g = g + term
        prev = math.abs(term)
    end
    return math.pi / 2 - math.cos(x) * f - math.sin(x) * g
end

-- 正弦积分 Si 实数实现，按 |x| 分三段选方法（x -> Si(x)）
local function si_impl(x)
    if x ~= x then return 0 / 0 end
    if x == 0 then return 0.0 end
    local ax = math.abs(x)
    local v
    if ax > 50 then
        v = si_asym_pos(ax)
    elseif ax < 1e-4 then
        -- 小 |x| 用级数避免 sin(t)/t 在 0 附近的数值噪声
        local x2 = ax * ax
        local s = ax
        local term = ax
        for k = 1, 20 do
            term = term * (-x2) / ((2 * k) * (2 * k + 1))
            local add = term / (2 * k + 1)
            s = s + add
            if math.abs(add) < 1e-18 * math.abs(s) then break end
        end
        v = s
    else
        v = gl_integrate(function(t)
            if t == 0 then return 1.0 end
            return math.sin(t) / t
        end, ax)
    end
    return x < 0 and -v or v
end

-- 余弦积分 Ci 实数实现，利用 C + ln x + ∫(cos t - 1)/t 形式（x -> Ci(x)）
local function ci_impl(x)
    if x ~= x then return 0 / 0 end
    if x == 0 then error("numeric: ci has a logarithmic singularity at 0") end
    local ax = math.abs(x)
    if ax < 1e-8 then
        return EULER_GAMMA + math.log(ax)
    end
    local integral = gl_integrate(function(t)
        -- 用半角公式把 cos t - 1 改写成 -2 sin^2(t/2)，避免小 t 处的抵消
        local s = math.sin(t / 2)
        return -2.0 * s * s / t
    end, ax)
    return EULER_GAMMA + math.log(ax) + integral
end

-- 对数积分 li(x)（x -> li(x)，x>0 且 x ~= 1）
local function li_impl(x)
    if x ~= x then return 0 / 0 end
    if x <= 0 then error("numeric: li requires positive argument") end
    if x == 1 then error("numeric: li has a pole at 1") end
    return ei_impl(math.log(x))
end

-- 完全椭圆积分 (参数 m): K(m)=∫(1-m sin^2)^-1/2, E(m)=∫sqrt(1-m sin^2)

-- 第一类完全椭圆积分 K(m)，AGM 迭代（参数 m -> K(m)，m < 1）
local function elliptic_k_impl(m)
    if m ~= m then return 0 / 0 end
    if m >= 1 then error("numeric: elliptic_k requires parameter m less than 1") end
    local a, b = 1.0, math.sqrt(1.0 - m)
    -- Gauss 算术几何平均：a、b 收敛到同一极限
    for _ = 1, 100 do
        local an = (a + b) / 2
        local bn = math.sqrt(a * b)
        if math.abs(an - bn) <= 1e-16 * an then a, b = an, bn; break end
        a, b = an, bn
    end
    return math.pi / (2 * a)
end

-- 第二类完全椭圆积分 E(m)，AGM 伴随求和（参数 m -> E(m)，m <= 1）
local function elliptic_e_impl(m)
    if m ~= m then return 0 / 0 end
    if m > 1 then error("numeric: elliptic_e requires parameter m at most 1") end
    if m == 1 then return 1.0 end
    local a, b = 1.0, math.sqrt(1.0 - m)
    local s = 0.5 * m
    local coef = 1.0
    for n = 1, 100 do
        local an = (a + b) / 2
        local bn = math.sqrt(a * b)
        local cn = (a - b) / 2
        -- AGM 的 E 修正项权重从第二项起每次翻倍
        if n > 1 then coef = coef * 2.0 end
        s = s + coef * cn * cn
        a, b = an, bn
        if math.abs(cn) <= 1e-16 * a then break end
    end
    return (math.pi / (2 * a)) * (1 - s)
end

M.ei = ei_impl
M.E1 = e1_pos_impl
M.si = si_impl
M.ci = ci_impl
M.li = li_impl
M.elliptic_k = elliptic_k_impl
M.elliptic_e = elliptic_e_impl

------------------------------------------------------------------------------
-- 三次方程实根
------------------------------------------------------------------------------

-- 实系数三次方程 c3 z^3 + c2 z^2 + c1 z + c0 = 0 的相异实根 (升序)

-- 实立方根，显式处理负号避免负数分数幂得到 NaN（x -> cbrt(x)）
local function cbrt_real(x)
    if x > 0 then return x ^ (1 / 3) elseif x < 0 then return -((-x) ^ (1 / 3)) end
    return 0.0
end

-- 三次方程的三个实根（按判别式分支，升序且已合并重根；c3..c0 -> 根数组）
local function cubic_real_roots(c3, c2, c1, c0)
    if c3 == 0 then error("numeric: algebraic_root requires a cubic (c3 ~= 0)") end
    local b, c, d = c2 / c3, c1 / c3, c0 / c3
    local p = c - b * b / 3
    local q = 2 * b * b * b / 27 - b * c / 3 + d
    local disc = (q / 2) * (q / 2) + (p / 3) * (p / 3) * (p / 3)
    -- 用系数规模构造容差，避免接近重根时因舍入误判分支
    local scale = 1 + math.abs(b) + math.abs(c) + math.abs(d)
    local roots = {}
    if disc > 1e-14 * scale ^ 3 then
        -- 单实根：Cardano 公式
        local s = math.sqrt(disc)
        roots[1] = cbrt_real(-q / 2 + s) + cbrt_real(-q / 2 - s) - b / 3
    elseif disc < -1e-14 * scale ^ 3 then
        -- 三个相异实根：三角形式，acos 参数先钳制到 [-1,1]
        local m = 2 * math.sqrt(-p / 3)
        local arg = (3 * q) / (2 * p) * math.sqrt(-3 / p)
        if arg > 1 then arg = 1 elseif arg < -1 then arg = -1 end
        local theta = math.acos(arg) / 3
        for k = 0, 2 do
            roots[#roots + 1] = m * math.cos(theta - 2 * math.pi * k / 3) - b / 3
        end
    else
        -- 判别式近似为零：重根情形
        if math.abs(p) < 1e-14 * scale ^ 2 then
            roots[1] = -b / 3
        else
            local u = cbrt_real(-q / 2)
            roots[1] = 2 * u - b / 3
            roots[2] = -u - b / 3
        end
    end
    table.sort(roots)
    -- 合并数值重根
    local merged = {}
    for _, r in ipairs(roots) do
        if #merged == 0 or math.abs(r - merged[#merged]) > 1e-10 * (1 + math.abs(r)) then
            merged[#merged + 1] = r
        end
    end
    return merged
end

M.cubic_real_roots = cubic_real_roots

-- 取第 k 个相异实根（k 从 1 起、升序；c3..c0, k -> 根数值）
-- 第 k 个相异实根 (k 从 1 起, 升序)
function M.cubic_real_root(c3, c2, c1, c0, k)
    k = math.floor(k + 0.5)
    local roots = cubic_real_roots(c3, c2, c1, c0)
    if k < 1 or k > #roots then
        error("numeric: algebraic_root index " .. tostring(k) .. " out of range (" .. #roots .. " real roots)")
    end
    return roots[k]
end

------------------------------------------------------------------------------
-- 实数求值
------------------------------------------------------------------------------

-- 逐个求值函数调用的参数节点（节点列表 -> 数值列表）
local function bind_args(args)
    local vals = {}
    for i = 1, #args do vals[i] = M.evaluate_number(args[i]) end
    return vals
end

-- 分派 call 节点的求值：特殊形式、谓词、代数根与全部实数初等函数（名称, 参数节点列表 -> number）
local function eval_call(name, args)
    -- 特殊形式: conditional / piecewise / 关系谓词 (条件节点)
    if name == "conditional" then
        if #args < 1 then error("numeric: conditional requires a value") end
        return M.evaluate_number(args[1])
    end
    if name == "piecewise" then
        -- 参数成对出现 (值, 条件)，最后可跟无条件默认值
        local i = 1
        while i + 1 <= #args do
            local cv = M.evaluate_number(args[i + 1])
            -- 条件值非零且非 NaN 才算成立
            if cv ~= 0 and cv == cv then
                return M.evaluate_number(args[i])
            end
            i = i + 2
        end
        if i <= #args then return M.evaluate_number(args[i]) end
        error("numeric: piecewise has no matching branch")
    end
    if name == "real" or name == "positive" or name == "negative" or name == "zero"
        or name == "nonzero" or name == "nonnegative" or name == "nonpositive" then
        if #args < 1 then error("numeric: " .. name .. " requires an argument") end
        local ok, v = pcall(M.evaluate_number, args[1])
        if not ok then
            -- 无法数值求值时，real 恒真，其余谓词无法判定
            if name == "real" then return 1.0 end
            error("numeric: cannot evaluate condition " .. name)
        end
        if name == "real" then return 1.0 end
        if name == "positive" then return v > 0 and 1.0 or 0.0 end
        if name == "negative" then return v < 0 and 1.0 or 0.0 end
        if name == "zero" then return v == 0 and 1.0 or 0.0 end
        if name == "nonzero" then return v ~= 0 and 1.0 or 0.0 end
        if name == "nonnegative" then return v >= 0 and 1.0 or 0.0 end
        return v <= 0 and 1.0 or 0.0
    end
    if name == "algebraic_root" then
        if #args ~= 5 then error("numeric: algebraic_root requires (c3, c2, c1, c0, k)") end
        local v = bind_args(args)
        return M.cubic_real_root(v[1], v[2], v[3], v[4], v[5])
    end
    local v = bind_args(args)
    local a = v[1]
    local res
    if name == "exp" then res = math.exp(a)
    elseif name == "expm1" then res = math.expm1 and math.expm1(a) or (math.exp(a) - 1)
    elseif name == "ln" then
        if a <= 0 then error("numeric: ln argument must be positive (got " .. tostring(a) .. ")") end
        res = math.log(a)
    elseif name == "log" then
        -- log(x) 为自然对数，log(x, b) 为以 b 为底的对数
        if #v >= 2 then
            if a <= 0 or v[2] <= 0 then error("numeric: log argument must be positive") end
            res = math.log(a) / math.log(v[2])
        else
            if a <= 0 then error("numeric: ln argument must be positive (got " .. tostring(a) .. ")") end
            res = math.log(a)
        end
    elseif name == "log1p" then
        if a <= -1 then error("numeric: log1p argument must be > -1") end
        res = math.log1p and math.log1p(a) or math.log(1 + a)
    elseif name == "log10" then
        if a <= 0 then error("numeric: log10 argument must be positive") end
        res = math.log(a) / math.log(10)
    elseif name == "sin" then res = math.sin(a)
    elseif name == "cos" then res = math.cos(a)
    elseif name == "tan" then res = math.tan(a)
    elseif name == "cot" then
        local t = math.tan(a)
        if t == 0 then error("numeric: cot is undefined at " .. tostring(a)) end
        res = 1 / t
    elseif name == "sec" then
        local c = math.cos(a)
        if c == 0 then error("numeric: sec is undefined at " .. tostring(a)) end
        res = 1 / c
    elseif name == "csc" then
        local s = math.sin(a)
        if s == 0 then error("numeric: csc is undefined at " .. tostring(a)) end
        res = 1 / s
    elseif name == "asin" then
        -- 容忍浮点误差导致的越界（如 asin(1.0000000000001)）
        if a > 1 and a <= 1 + 1e-12 then a = 1 elseif a < -1 and a >= -1 - 1e-12 then a = -1 end
        if a < -1 or a > 1 then error("numeric: asin argument out of [-1,1]: " .. tostring(a)) end
        res = math.asin(a)
    elseif name == "acos" then
        if a > 1 and a <= 1 + 1e-12 then a = 1 elseif a < -1 and a >= -1 - 1e-12 then a = -1 end
        if a < -1 or a > 1 then error("numeric: acos argument out of [-1,1]: " .. tostring(a)) end
        res = math.acos(a)
    elseif name == "atan" then res = math.atan(a)
    elseif name == "atan2" then
        if v[2] == nil then error("numeric: atan2 requires two arguments") end
        res = math.atan(a, v[2])
    elseif name == "sinh" then res = math.sinh(a)
    elseif name == "cosh" then res = math.cosh(a)
    elseif name == "tanh" then res = math.tanh(a)
    elseif name == "asinh" then res = asinh_impl(a)
    elseif name == "acosh" then
        if a < 1 then error("numeric: acosh argument must be >= 1") end
        res = acosh_impl(a)
    elseif name == "atanh" then
        if a <= -1 or a >= 1 then error("numeric: atanh argument must be in (-1,1)") end
        res = atanh_impl(a)
    elseif name == "abs" then res = math.abs(a)
    elseif name == "sign" then res = (a > 0 and 1) or (a < 0 and -1) or 0
    elseif name == "floor" then res = math.floor(a)
    elseif name == "ceil" then res = math.ceil(a)
    elseif name == "round" then res = math.floor(a + 0.5)
    elseif name == "sqrt" then
        if a < 0 then error("numeric: sqrt of negative number " .. tostring(a)) end
        res = math.sqrt(a)
    elseif name == "cbrt" then
        if a > 0 then res = a ^ (1 / 3)
        elseif a < 0 then res = -((-a) ^ (1 / 3))
        else res = 0.0 end
    elseif name == "gamma" then res = gamma_impl(a)
    elseif name == "log_gamma" then res = log_gamma_impl(a)
    elseif name == "digamma" then res = digamma_impl(a)
    elseif name == "erf" then res = erf_impl(a)
    elseif name == "erfc" then res = erfc_impl(a)
    elseif name == "zeta" then res = zeta_impl(a)
    elseif name == "lambert_w" then res = lambert_w_impl(a)
    elseif name == "ei" then
        if #v ~= 1 then error("numeric: ei requires one argument") end
        res = ei_impl(a)
    elseif name == "E1" then
        if #v ~= 1 then error("numeric: E1 requires one argument") end
        res = e1_pos_impl(a)
    elseif name == "si" then
        if #v ~= 1 then error("numeric: si requires one argument") end
        res = si_impl(a)
    elseif name == "ci" then
        if #v ~= 1 then error("numeric: ci requires one argument") end
        res = ci_impl(a)
    elseif name == "li" then
        if #v ~= 1 then error("numeric: li requires one argument") end
        res = li_impl(a)
    elseif name == "elliptic_k" then
        if #v ~= 1 then error("numeric: elliptic_k requires one argument") end
        res = elliptic_k_impl(a)
    elseif name == "elliptic_e" then
        if #v ~= 1 then error("numeric: elliptic_e requires one argument") end
        res = elliptic_e_impl(a)
    elseif name == "beta" then
        if v[2] == nil then error("numeric: beta requires two arguments") end
        res = gamma_impl(a) * gamma_impl(v[2]) / gamma_impl(a + v[2])
    elseif name == "factorial" then
        if a < 0 or a ~= math.floor(a) then
            -- 非整数: 通过 gamma 延拓
            if a < 0 and a == math.floor(a) then error("numeric: factorial pole at " .. tostring(a)) end
            res = gamma_impl(a + 1)
        else
            -- 170! 已接近 double 上界，更大直接视为无穷
            if a > 170 then res = math.huge else
                local r = 1
                for i = 2, a do r = r * i end
                res = r
            end
        end
    elseif name == "binomial" then
        if v[2] == nil then error("numeric: binomial requires two arguments") end
        local k = v[2]
        if k < 0 or k > a then
            if a == math.floor(a) and k == math.floor(k) then res = 0
            else res = 0 end
        elseif a == math.floor(a) and k == math.floor(k) and a <= 1000 then
            -- 小整数用连乘避免 gamma 的浮点误差
            local r = 1
            for i = 1, k do r = r * (a - k + i) / i end
            res = r
        else
            res = gamma_impl(a + 1) / (gamma_impl(k + 1) * gamma_impl(a - k + 1))
        end
    elseif name == "max" then
        res = a
        for i = 2, #v do if v[i] > res then res = v[i] end end
    elseif name == "min" then
        res = a
        for i = 2, #v do if v[i] < res then res = v[i] end end
    elseif name == "remainder" then
        if v[2] == nil then error("numeric: remainder requires two arguments") end
        if v[2] == 0 then error("numeric: remainder by zero") end
        res = a - math.floor(a / v[2]) * v[2]
    elseif name == "complex" then
        error("numeric: complex numbers are not real; use complex mode")
    else
        error("numeric: cannot numerically evaluate function '" .. tostring(name) .. "'")
    end
    -- 统一拦截各分支产生的 NaN，给出带函数名的错误
    if res ~= res then
        error("numeric: " .. tostring(name) .. " evaluated to NaN (domain error)")
    end
    return res
end

local eval_depth = 0

-- 将常量表达式节点按 double 求值为实数（节点 -> number；符号自由、非实数分支报错）
function M.evaluate_number(e)
    if type(e) ~= "table" or e.k == nil then
        error("numeric: expected an expression node, got " .. type(e))
    end
    eval_depth = eval_depth + 1
    -- 递归深度上限，防止恶意或循环结构导致栈溢出
    if eval_depth > 400 then
        eval_depth = eval_depth - 1
        error("numeric: recursion too deep while evaluating")
    end
    local ok, res = pcall(function()
        local k = e.k
        if k == "num" then
            return R.to_number(e.r)
        elseif k == "float" then
            return e.v
        elseif k == "inf" then
            return e.s > 0 and math.huge or -math.huge
        elseif k == "sym" then
            if e.name == "pi" then return PI end
            if e.name == "phi" then return (1 + math.sqrt(5)) / 2 end
            if e.name == "e" then return math.exp(1) end
            if e.name == "I" then
                error("numeric: imaginary unit I has no real value (real evaluation only)")
            end
            error("numeric: cannot evaluate expression with free symbol '" .. tostring(e.name) .. "'")
        elseif k == "add" then
            local s = 0
            for i = 1, #e.args do s = s + M.evaluate_number(e.args[i]) end
            if s ~= s then error("numeric: NaN in sum") end
            return s
        elseif k == "mul" then
            local p = 1
            for i = 1, #e.args do p = p * M.evaluate_number(e.args[i]) end
            if p ~= p then error("numeric: NaN in product") end
            return p
        elseif k == "pow" then
            local b = M.evaluate_number(e.b)
            local ex = M.evaluate_number(e.e)
            if b ~= b or ex ~= ex then error("numeric: NaN in power") end
            if b == 0 then
                if ex < 0 then error("numeric: division by zero in 0^negative") end
                if ex == 0 then return 1.0 end
                return 0.0
            end
            if b < 0 then
                -- 需要有理指数信息
                local en = e.e
                local is_rat = false
                local pnum, qden
                if en.k == "num" then
                    is_rat = true
                    local pi_ = N.I.to_int(R.num(en.r))
                    local qi_ = N.I.to_int(R.den(en.r))
                    if not pi_ or not qi_ then is_rat = false else pnum, qden = pi_, qi_ end
                end
                if not is_rat then
                    -- 浮点指数是否整数或有理? 非整数 → 复数域
                    if ex == math.floor(ex) then
                        local v = b ^ ex
                        return check_finite(v, "power")
                    end
                    error("numeric: negative base to non-integer power is not real")
                end
                -- 有理指数 p/q
                if qden % 2 == 0 then
                    error("numeric: even root of negative number is not real")
                end
                -- 分母为奇数时可按实数奇次根计算，符号由分子奇偶决定
                local ab = -b
                local v = ab ^ (pnum / qden)
                if (pnum % 2) ~= 0 then v = -v end
                return v
            end
            local v = b ^ ex
            if v ~= v then error("numeric: power produced NaN") end
            return v
        elseif k == "call" then
            return eval_call(e.name, e.args)
        else
            error("numeric: cannot numerically evaluate node kind '" .. tostring(k) .. "'")
        end
    end)
    eval_depth = eval_depth - 1
    -- 保留原始错误文本（level 0），避免重复附加位置
    if not ok then error(res, 0) end
    return res
end

-- evaluate_number 的简写（节点 -> number）
function M.evaluate(e) return M.evaluate_number(e) end
M.eval_real = M.evaluate_number

-- 判断节点能否实数求值（节点 -> boolean）
function M.is_numeric(e)
    local ok = pcall(M.evaluate_number, e)
    return ok
end

------------------------------------------------------------------------------
-- 复数求值 (a + b*i)
------------------------------------------------------------------------------

-- 复数加法，表元素为 {re, im}（a, b -> a+b）
local function cadd(a, b) return { a[1] + b[1], a[2] + b[2] } end
-- 复数减法（a, b -> a-b）
local function csub(a, b) return { a[1] - b[1], a[2] - b[2] } end
-- 复数乘法（a, b -> a*b）
local function cmul(a, b)
    return { a[1] * b[1] - a[2] * b[2], a[1] * b[2] + a[2] * b[1] }
end
-- 复数除法，除数为零时报错（a, b -> a/b）
local function cdiv(a, b)
    local d = b[1] * b[1] + b[2] * b[2]
    if d == 0 then error("numeric: complex division by zero") end
    return { (a[1] * b[1] + a[2] * b[2]) / d, (a[2] * b[1] - a[1] * b[2]) / d }
end
-- 复数模长（a -> |a|）
local function cabs(a) return math.sqrt(a[1] * a[1] + a[2] * a[2]) end
-- 复数指数函数（a -> exp(a)）
local function cexp(a)
    local er = math.exp(a[1])
    return { er * math.cos(a[2]), er * math.sin(a[2]) }
end
-- 复数主值对数，模为零时报错（a -> ln a）
local function clog(a)
    local m = cabs(a)
    if m == 0 then error("numeric: log of zero") end
    return { math.log(m), math.atan(a[2], a[1]) }
end
-- 复数幂 a^b，整数指数与正实底数走快速路径（a, b -> a^b）
local function cpow(a, b)
    -- 实数指数快速路径
    if b[2] == 0 then
        if a[2] == 0 and a[1] > 0 then return { a[1] ^ b[1], 0 } end
        -- 小整数指数用连乘，避免 exp/log 分支带来的相位误差
        if b[1] == math.floor(b[1]) and math.abs(b[1]) <= 64 then
            local n = b[1]
            local r = { 1, 0 }
            local base = a
            if n < 0 then base = cdiv({ 1, 0 }, a); n = -n end
            for _ = 1, n do r = cmul(r, base) end
            return r
        end
    end
    if a[1] == 0 and a[2] == 0 then
        if b[1] == 0 and b[2] == 0 then return { 1, 0 } end
        error("numeric: 0^z is undefined")
    end
    return cexp(cmul(b, clog(a)))
end
-- 复数主值平方根，分支切割取虚部符号跟随输入（a -> sqrt(a)）
local function csqrt(a)
    local m = cabs(a)
    if m == 0 then return { 0, 0 } end
    -- 用模长形式求实/虚部，避免直接对复数开方
    local re = math.sqrt((m + a[1]) / 2)
    local im = math.sqrt((m - a[1]) / 2)
    if a[2] < 0 then im = -im end
    return { re, im }
end

-- 表达式节点的复数求值核心（节点 -> {re, im}）
local function ceval(e)
    local k = e.k
    if k == "num" then return { R.to_number(e.r), 0 }
    elseif k == "float" then return { e.v, 0 }
    elseif k == "inf" then return { e.s > 0 and math.huge or -math.huge, 0 }
    elseif k == "sym" then
        if e.name == "I" then return { 0, 1 } end
        if e.name == "pi" then return { PI, 0 } end
        if e.name == "phi" then return { (1 + math.sqrt(5)) / 2, 0 } end
        if e.name == "e" then return { math.exp(1), 0 } end
        error("numeric: cannot evaluate free symbol '" .. tostring(e.name) .. "'")
    elseif k == "add" then
        local r = { 0, 0 }
        for i = 1, #e.args do r = cadd(r, ceval(e.args[i])) end
        return r
    elseif k == "mul" then
        local r = { 1, 0 }
        for i = 1, #e.args do r = cmul(r, ceval(e.args[i])) end
        return r
    elseif k == "pow" then
        return cpow(ceval(e.b), ceval(e.e))
    elseif k == "call" then
        local name = e.name
        if name == "complex" then
            -- complex(re, im) 取两分量的实部作为坐标；单参数视为原样转换
            if #e.args == 2 then
                return { ceval(e.args[1])[1], ceval(e.args[2])[1] }
            elseif #e.args == 1 then
                local z = ceval(e.args[1]); return z
            end
        end
        local v = {}
        for i = 1, #e.args do v[i] = ceval(e.args[i]) end
        local a = v[1]
        if name == "exp" then return cexp(a)
        elseif name == "ln" or name == "log" then
            if name == "log" and #v == 2 then return cdiv(clog(a), clog(v[2])) end
            return clog(a)
        elseif name == "sqrt" then return csqrt(a)
        elseif name == "sin" then
            -- sin(a+bi) = sin a cosh b + i cos a sinh b
            return { math.sin(a[1]) * math.cosh(a[2]), math.cos(a[1]) * math.sinh(a[2]) }
        elseif name == "cos" then
            return { math.cos(a[1]) * math.cosh(a[2]), -math.sin(a[1]) * math.sinh(a[2]) }
        elseif name == "tan" then
            local s = { math.sin(a[1]) * math.cosh(a[2]), math.cos(a[1]) * math.sinh(a[2]) }
            local c = { math.cos(a[1]) * math.cosh(a[2]), -math.sin(a[1]) * math.sinh(a[2]) }
            return cdiv(s, c)
        elseif name == "sinh" then
            return { math.sinh(a[1]) * math.cos(a[2]), math.cosh(a[1]) * math.sin(a[2]) }
        elseif name == "cosh" then
            return { math.cosh(a[1]) * math.cos(a[2]), math.sinh(a[1]) * math.sin(a[2]) }
        elseif name == "tanh" then
            local s = { math.sinh(a[1]) * math.cos(a[2]), math.cosh(a[1]) * math.sin(a[2]) }
            local c = { math.cosh(a[1]) * math.cos(a[2]), math.sinh(a[1]) * math.sin(a[2]) }
            return cdiv(s, c)
        elseif name == "abs" then return { cabs(a), 0 }
        elseif name == "sign" then
            if a[1] == 0 and a[2] == 0 then return { 0, 0 } end
            -- 复数的 sign 取单位方向向量
            local m = cabs(a); return { a[1] / m, a[2] / m }
        elseif name == "log10" then
            local l = clog(a); return { l[1] / math.log(10), l[2] / math.log(10) }
        else
            error("numeric: function '" .. tostring(name) .. "' is not supported in complex evaluation")
        end
    end
    error("numeric: cannot evaluate node kind '" .. tostring(k) .. "' in complex mode")
end

-- 复数求值入口，拦截 NaN 结果（节点 -> {re, im}，返回的表不拷贝）
-- 返回 Lua 复数表 {re, im} (不拷贝)
function M.evaluate_complex(e)
    local ok, z = pcall(ceval, e)
    if not ok then error(z, 0) end
    if z[1] ~= z[1] or z[2] ~= z[2] then error("numeric: complex evaluation produced NaN") end
    return z
end

------------------------------------------------------------------------------
-- evalf
------------------------------------------------------------------------------

-- 四舍五入到 digits 位有效数字
function M.round_significant(v, digits)
    digits = math.floor(tonumber(digits) or 15)
    if digits < 1 then digits = 1 end
    if digits > 15 then digits = 15 end
    if v ~= v then return v end
    if v == 0 then return 0.0 end
    if v == math.huge or v == -math.huge then return v end
    -- 借助 C 的 %g 完成十进制舍入，再解析回 double
    local s = string.format("%." .. digits .. "g", v)
    local r = tonumber(s)
    if r == nil then return v end
    return r
end

-- 将有效数字位数钳制到 [1, 15] 的整数（任意值 -> integer）
local function clamp_digits(d)
    d = tonumber(d) or 15
    d = math.floor(d)
    if d < 1 then d = 1 end
    if d > 15 then d = 15 end
    return d
end

-- 判断表达式树是否含虚数单位 I 或 complex(...) 调用（节点 -> boolean）
local function has_I(e)
    if e.k == "sym" and e.name == "I" then return true end
    if e.k == "call" and e.name == "complex" then return true end
    for _, c in ipairs(Nd.children(e)) do
        if has_I(c) then return true end
    end
    return false
end

-- 数值求值并按有效数字输出表达式节点（节点, 位数[, 模式] -> float 或 complex 节点）
function M.evalf(e, digits, mode)
    digits = clamp_digits(digits)
    -- 显式复数模式或表达式中出现 I 时走复数求值
    if mode == "complex" or has_I(e) then
        local z = M.evaluate_complex(e)
        -- 虚部在舍入误差内且非强制复数模式时，降级为实数输出
        if z[2] == 0 or math.abs(z[2]) <= 1e-15 * (1 + math.abs(z[1])) and mode ~= "complex" then
            return Nd.float(M.round_significant(z[1], digits))
        end
        local re = M.round_significant(z[1], digits)
        local im = M.round_significant(z[2], digits)
        local sc = math.max(math.abs(re), math.abs(im))
        -- 相对舍入噪声清零，避免输出 1e-17 量级的伪虚部/实部
        if sc > 0 then
            if math.abs(re) <= 1e-14 * sc then re = 0.0 end
            if math.abs(im) <= 1e-14 * sc then im = 0.0 end
        end
        if re == 0 and im == 0 then return Nd.float(0) end
        if im == 0 then return Nd.float(re) end
        return Nd.call_raw("complex", { Nd.float(re), Nd.float(im) })
    end
    local v = M.evaluate_number(e)
    return Nd.float(M.round_significant(v, digits))
end

return M
