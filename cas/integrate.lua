-- cas.integrate: 符号积分
--   integrate(e, var)                 -> 不定积分节点 (无法求出时返回 Nd.integral(e, var, nil, nil))
--   integrate_def(e, var, lower, upper) -> 定积分节点 (牛顿-莱布尼茨 + 数值校验; 失败保留未求值形式)
--   主要导出: M.integrate, M.integrate_def; 调试/测试用导出见文件末尾 M._* 系列。
--
-- 覆盖范围 (主要分派链, 见 integ_core):
--   (1) 有理函数: 假分式多项式除法 + 部分分式 (线性因子/重因子/不可约二次任意重数;
--       判别式>0 非完全平方的二次因式在 Q(sqrt(D)) 上裂解, 结果含 sqrt(D) 与 ln;
--       偶四次分母 x^4+S*x^2+T 用实二次因式分解; 一般不可约四次分母经预解三次
--       取最大正实根 (紧凑节点 algebraic_root(c3,c2,c1,c0,k)) 作实二次因式分解)
--   (2) 基本初等函数表 (幂/指数/对数/三角/反三角/双曲/反双曲; 符号幂 (a*x+b)^p)
--   (2.5) 线性根式 sqrt(a*x+b)
--   (3) 二次根式 sqrt(a*x^2+b*x+c) (含三角/双曲代换)
--   (3.5) 线性分式根式 sqrt((c*x+d)/(e*x+f)) (解出 x 为 t 的有理式) 与欧拉代换
--        (sqrt(q) 为有理平方, 或判别式为有理平方)
--   (4) 1/(二次式) (含符号系数 A,B,C 与 B=0 的 atan 形式)
--   (5) 三角幂 sin^m cos^n; 双曲幂 sinh/cosh 指数展开、tanh/coth 递推、sech/csch
--   (5.5) 三角有理式 R(sin,cos,tan) 万能代换 t=tan(u/2); 指数有理式 (t=exp(g/L*x))
--   (6) 分部积分: 多项式 x (exp/sin/cos/ln/反三角/反双曲) 及一般 logother 因子;
--       多因子三角乘积积化和差 (<=5 因子)
--   (6.5) 三角 x 双曲乘积 (展开为 exp 项)
--   (8) u-换元; (9) 展开后逐项积分
--
-- 已知限制:
--   - 分母次数 >=5 且含不可约四次及以上因子的有理函数 (如 1/((x^2+1)*(x^4+x+1)))、
--     分母为高次符号系数多项式 (如 1/(x^3+a)) 不做完全符号部分分式, 返回未求值 integral 节点。
--   - 三角有理式仅支持单一线性角 u=a*x+b; 多个不同角度的乘积/商仅部分支持
--     (如 sin(2x)/(1+cos(x)^2) 未求值)。
--   - exp(x)*ln(x), x*tanh(x), atan(x)^2 等混合/复合乘积不保证求出。
--   - 对数项使用 ln(abs(...)), 不自动补积分常数; 双曲/反双曲混用 sinh/cosh/atan 表示。
--   - 定积分沿用既有牛顿-莱布尼茨 + 数值校验语义, 无法求值保留未求值形式。
--
-- 说明: 本模块不修改核心, 可选的 cas.poly / cas.limit / cas.diff 都经 pcall(require) 惰性访问,
-- 缺失时使用模块内自带的回退实现。代数与求导、数值求值均为本模块自含实现。
local N = require("cas.numbers")
local R = N.R
local Nd = require("cas.node")
local E = require("cas.expr")
local S = require("cas.simplify")
local Num = require("cas.numeric")

local M = {}

------------------------------------------------------------------------------
-- 0. 常量与通用工具 (变量名解析/节点构造/化简与依赖判断)
------------------------------------------------------------------------------
local RZ = R.zero
local RO = R.one

-- 取变量名字符串: 允许直接传字符串或符号节点
-- @param v string|table 变量名或 sym 节点
-- @return string 变量名字符串 (非法输入抛错)
local function varname(v)
    if type(v) == "string" then return v end
    if type(v) == "table" and v.k == "sym" then return v.name end
    error("integrate: var must be a string or symbol node")
end

-- 有理数转数值节点 (Rat -> node)
local function numnode(r) return E.num(r) end
local ZERO = E.num(0)
local ONE = E.num(1)

-- 和/积列表的化简构造 (过滤零项)
-- @param list table 节点数组
-- @return table 过滤零项后的和节点 (空列表为 0, 单项原样返回)
local function sadd(list)
    local t = {}
    for i = 1, #list do
        local v = list[i]
        if not (v.k == "num" and R.is_zero(v.r)) then t[#t + 1] = v end
    end
    if #t == 0 then return ZERO end
    if #t == 1 then return t[1] end
    return E.add(t)
end
-- 构造乘积节点并化简 (空列表为 1, 单项原样返回)
-- @param list table 节点数组
-- @return table 积节点
local function smul(list)
    if #list == 0 then return ONE end
    if #list == 1 then return list[1] end
    return E.mul(list)
end

-- 构造 ln(abs(u)) 节点 (u 节点 -> node)
local function ln_abs(u) return E.call("ln", E.call("abs", u)) end

-- 判断表达式是否依赖某变量 (e 节点, xname 变量名 -> boolean)
local function depends(e, xname) return Nd.depends(e, xname) end

-- 含"数值根式" (num^(非整数)) 的表达式: 核心对这类节点的除法/负幂有缺陷, 需绕开
-- @param n table 表达式节点
-- @return boolean 含底数为数值且指数为非整数的幂时返回 true
local function has_numeric_radical(n)
    if type(n) ~= "table" or n.k == nil then return false end
    if n.k == "pow" then
        local b, ex = n.b, n.e
        if (b.k == "num" or b.k == "float") and ex.k == "num" and not R.is_int(ex.r) then return true end
    end
    for _, c in ipairs(Nd.children(n)) do
        if has_numeric_radical(c) then return true end
    end
    return false
end

------------------------------------------------------------------------------
-- 1. 一元有理系数多项式 (p[i+1] = x^i 的系数 Rat)
------------------------------------------------------------------------------
-- 去掉高次零系数并原地返回 (系数数组 p -> p)
local function ptrim(p) while #p > 0 and R.is_zero(p[#p]) do p[#p] = nil end return p end
-- 多项式次数 (-1 表示零多项式) (p -> integer)
local function pdeg(p) return #p - 1 end
-- 判断是否为零多项式 (p -> boolean)
local function piszero(p) return #p == 0 end
-- 有理常数转常数多项式 ({r} 或空数组) (Rat -> table)
local function pconst(r) if R.is_zero(r) then return {} end return { r } end
-- 取第 i 次项系数 (p, i -> Rat; 缺项为 0)
local function pcoef(p, i) return p[i + 1] or RZ end
-- 多项式加法
-- @param p table Rat 系数数组 (p[i+1] 为 x^i 系数)
-- @param q table Rat 系数数组
-- @return table 和的系数数组
local function padd(p, q)
    local n = math.max(#p, #q)
    local r = {}
    for i = 1, n do r[i] = R.add(pcoef(p, i - 1), pcoef(q, i - 1)) end
    return ptrim(r)
end
-- 多项式取负 (p -> -p)
local function pneg(p) local r = {}; for i = 1, #p do r[i] = R.neg(p[i]) end; return r end
-- 多项式减法 (p, q -> p - q)
local function psub(p, q) return padd(p, pneg(q)) end
-- 多项式乘有理常数
-- @param p table 系数数组
-- @param r Rat 常数
-- @return table 积的系数数组
local function pscale(p, r)
    if R.is_zero(r) or piszero(p) then return {} end
    local s = {}
    for i = 1, #p do s[i] = R.mul(p[i], r) end
    return ptrim(s)
end
-- 多项式乘法 (朴素卷积)
-- @param p table Rat 系数数组
-- @param q table Rat 系数数组
-- @return table 积的系数数组
local function pmul(p, q)
    if piszero(p) or piszero(q) then return {} end
    local r = {}
    for i = 0, pdeg(p) do
        local a = p[i + 1]
        for j = 0, pdeg(q) do
            r[i + j + 1] = R.add(pcoef(r, i + j), R.mul(a, q[j + 1]))
        end
    end
    return ptrim(r)
end
-- 多项式非负整数次幂 (快速幂)
-- @param p table 系数数组
-- @param n integer 指数 (>= 0)
-- @return table p^n 的系数数组
local function ppow(p, n)
    local res = pconst(RO)
    local base = p
    while n > 0 do
        if n % 2 == 1 then res = pmul(res, base) end
        n = n // 2
        if n > 0 then base = pmul(base, base) end
        if pdeg(base) > 60 then error("poly too large") end
    end
    return res
end
-- 多项式带余除法
-- @param p table 被除式系数数组
-- @param q table 除式系数数组 (非零)
-- @return table, table 商与余式的系数数组
local function pdivmod(p, q)
    local r = {}
    for i = 1, #p do r[i] = p[i] end
    local dq = pdeg(q)
    local lq = q[#q]
    local quo = {}
    local dr = pdeg(r)
    while dr >= dq and not piszero(r) do
        local k = dr - dq
        local c = R.div(r[dr + 1], lq)
        quo[k + 1] = R.add(pcoef(quo, k), c)
        for j = 0, dq do
            local idx = k + j
            r[idx + 1] = R.sub(pcoef(r, idx), R.mul(c, q[j + 1]))
        end
        ptrim(r)
        dr = pdeg(r)
    end
    -- 商数组可能含"低次项缺失"的洞 (如 x/1 -> quo[2]); 压实为稠密数组
    local qmax = -1
    for k in pairs(quo) do
        if type(k) == "number" and k > qmax then qmax = k end
    end
    local qd = {}
    for i = 1, qmax do qd[i] = quo[i] or RZ end
    return ptrim(qd), ptrim(r)
end
-- 多项式整除
-- @param p table 被除式系数数组
-- @param q table 除式系数数组
-- @return table|nil 商系数数组; 不能整除返回 nil
local function pdiv_exact(p, q)
    local quo, rem = pdivmod(p, q)
    if not piszero(rem) then return nil end
    return quo
end
-- 化为首一多项式 (首项系数归一)
-- @param p table 系数数组
-- @return table 首一化后的系数数组 (零多项式原样返回)
local function pmonic(p)
    if piszero(p) then return p end
    local l = p[#p]
    if R.is_one(l) then return p end
    return pscale(p, R.inv(l))
end
-- 多项式最大公因式 (首一化)
-- @param a table 系数数组
-- @param b table 系数数组
-- @return table 首一化的 gcd
local function pgcd(a, b)
    if piszero(a) then return pmonic(b) end
    if piszero(b) then return pmonic(a) end
    while not piszero(b) do
        local _, r = pdivmod(a, b)
        a = b; b = r
    end
    return pmonic(a)
end
-- 多项式求导 (p -> p')
local function pderiv(p)
    local r = {}
    for i = 1, pdeg(p) do r[i] = R.mul(p[i + 1], R.rat(i, 1)) end
    return ptrim(r)
end
-- 多项式在有理点求值 (Horner) (p, r Rat -> Rat)
local function peval(p, r)
    local acc = RZ
    for i = pdeg(p), 0, -1 do acc = R.add(R.mul(acc, r), pcoef(p, i)) end
    return acc
end

-- 单调理多次式的有理根; 枚举失败返回 nil 表示"无法确定"(调用方放弃)
-- @param p table 有理系数多项式 (p[i+1] 为 x^i 系数)
-- @return Rat|nil 有理根; 次数不足/系数过大/非整系数时返回 nil 表示无法确定
local function rational_root(p)
    if pdeg(p) < 1 then return nil end
    local c0 = pcoef(p, 0)
    if R.is_zero(c0) then return RZ end
    -- 清除分母得到整系数
    local L = N.I.from_int(1)
    for i = 0, pdeg(p) do
        local d = R.den(p[i + 1])
        local g = N.I.gcd(L, d)
        L = N.I.mul(N.I.div(L, g), d)
    end
    local ints = {}
    for i = 0, pdeg(p) do
        local v = R.mul(p[i + 1], R.rat(L, 1))
        local iv = N.I.to_int(R.num(v))
        if iv == nil then return nil end
        ints[i] = iv
    end
    local a0, an = ints[0], ints[pdeg(p)]
    if a0 == 0 then return RZ end
    local aa, ab = math.abs(a0), math.abs(an)
    if aa > 1e11 or ab > 1e11 then return nil end
    -- 枚举 n 的正因数 (n integer -> integer 数组)
    local function divisors(n)
        local ds = {}
        local i = 1
        while i * i <= n do
            if n % i == 0 then
                ds[#ds + 1] = i
                if i ~= n // i then ds[#ds + 1] = n // i end
            end
            i = i + 1
        end
        return ds
    end
    local ps, qs = divisors(aa), divisors(ab)
    for _, pv in ipairs(ps) do
        for _, qv in ipairs(qs) do
            for _, sgn in ipairs({ 1, -1 }) do
                local cand = R.rat(sgn * pv, qv)
                if R.is_zero(peval(p, cand)) then return cand end
            end
        end
    end
    return nil
end

-- 单项平方自由分解 (Yun): 返回 { {poly=平方自由单式, mult=i}, ... } 或 nil
-- @param q table 有理系数多项式系数数组
-- @return table|nil { {poly=首一平方自由因式, mult=重数}, ... }; 失败返回 nil
local function yun_factor(q)
    local out = {}
    local f = q
    local a0 = pgcd(f, pderiv(f))
    local b = pdiv_exact(f, a0); if not b then return nil end
    local c = pdiv_exact(pderiv(f), a0); if not c then return nil end
    local d = psub(c, pderiv(b))
    local i = 1
    while pdeg(b) > 0 do
        local ai = pgcd(b, d)
        if pdeg(ai) > 0 then out[#out + 1] = { poly = pmonic(ai), mult = i } end
        local bnext = pdiv_exact(b, ai); if not bnext then return nil end
        local cnext = pdiv_exact(d, ai); if not cnext then return nil end
        b = pmonic(bnext)
        d = psub(cnext, pderiv(b))
        i = i + 1
        if i > 40 then return nil end
    end
    return out
end

-- 分解平方自由多项式为一次/二次不可约(有理系数)因式; 失败返回 false
-- @param s table 平方自由首一多项式系数数组
-- @param mult integer 该因式的重数
-- @param out table 输出数组, 追加 {kind=..., mult=...} 形式的因式描述
-- @return boolean 成功返回 true, 遇到不可处理因子返回 false
local function factor_squarefree(s, mult, out)
    s = pmonic(s)
    local guard = 0
    while pdeg(s) >= 1 do
        guard = guard + 1
        if guard > 80 then return false end
        local root = rational_root(s)
        if root then
            local lin = { R.neg(root), RO }
            local q2 = pdiv_exact(s, lin); if not q2 then return false end
            out[#out + 1] = { kind = "linear", a = root, mult = mult }
            s = pmonic(q2)
        else
            local dd = pdeg(s)
            if dd == 1 then
                local rt = R.neg(pcoef(s, 0))
                out[#out + 1] = { kind = "linear", a = rt, mult = mult }
                s = {}
            elseif dd == 2 then
                local bb, cc = pcoef(s, 1), pcoef(s, 0)
                local disc = R.sub(R.mul(bb, bb), R.mul(R.rat(4, 1), cc))
                if R.cmp(disc, RZ) < 0 then
                    out[#out + 1] = { kind = "quad", b = bb, c = cc, mult = mult, D4 = R.neg(disc) }
                    s = {}
                elseif R.cmp(disc, RZ) > 0 then
                    -- 实根但非有理根: 在 Q(sqrt(D)) 上裂为两个共轭一次式
                    out[#out + 1] = { kind = "quadsplit", b = bb, c = cc, mult = mult, D = disc }
                    s = {}
                else
                    return false
                end
            else
                return false
            end
        end
    end
    return true
end

-- 分解首一多项式为一次/二次不可约因式 (先 Yun 平方自由分解, 再逐个因式分解)
-- @param q table 首一多项式系数数组
-- @return table|nil 因式描述数组; 失败返回 nil
local function factor_poly_monic(q)
    local out = {}
    local y = yun_factor(q); if not y then return nil end
    for _, item in ipairs(y) do
        if not factor_squarefree(item.poly, item.mult, out) then return nil end
    end
    return out
end

-- 解线性方程组 A x = b (Rat), 奇异返回 nil
-- @param A table n x n 系数矩阵 (A[r][c] 为 Rat)
-- @param b table 长度 n 的右端项 (Rat)
-- @return table|nil 解向量; 矩阵奇异返回 nil
local function solve_linear(A, b)
    local n = #b
    for col = 1, n do
        local piv = nil
        for r = col, n do
            local v = A[r][col]
            if v and not R.is_zero(v) then piv = r; break end
        end
        if not piv then return nil end
        if piv ~= col then
            A[col], A[piv] = A[piv], A[col]
            b[col], b[piv] = b[piv], b[col]
        end
        local pv = A[col][col]
        for c = col, n do A[col][c] = R.div(A[col][c], pv) end
        b[col] = R.div(b[col], pv)
        for r = 1, n do
            if r ~= col then
                local fac = A[r][col]
                if fac and not R.is_zero(fac) then
                    for c = col, n do
                        A[r][c] = R.sub(A[r][c], R.mul(fac, A[col][c]))
                    end
                    b[r] = R.sub(b[r], R.mul(fac, b[col]))
                end
            end
        end
    end
    return b
end

-- 多项式(有理系数)积分
-- @param p table 有理系数多项式系数数组
-- @param xnode table 积分变量的符号节点
-- @return table 原函数节点
local function pinteg_rat(p, xnode)
    local terms = {}
    for i = 0, pdeg(p) do
        local c = pcoef(p, i)
        if not R.is_zero(c) then
            local k = i + 1
            local co = R.div(c, R.rat(k, 1))
            local pw = (k == 1) and xnode or E.pow(xnode, E.num(k))
            terms[#terms + 1] = E.mul(E.num(co), pw)
        end
    end
    return sadd(terms)
end

-- 部分分式积分 (p/q 真分式, q 单式且已分解)
-- @param p table 真分式分子系数数组 (deg p < deg q)
-- @param q table 首一且已分解的分母系数数组
-- @param factors table factor_poly_monic 产出的因式描述数组
-- @param xnode table 积分变量符号节点
-- @return table|nil 原函数节点; 部分分式方程组退化时返回 nil
local function integrate_proper(p, q, factors, xnode)
    local n = pdeg(q)
    -- 分母列表(逐个重数)
    local dens = {}
    for _, fac in ipairs(factors) do
        if fac.kind == "linear" then
            local lin = { R.neg(fac.a), RO }
            for k = 1, fac.mult do
                dens[#dens + 1] = { d = ppow(lin, k), kind = "linear", a = fac.a, k = k }
            end
        else
            local quad = { fac.c, fac.b, RO }
            for k = 1, fac.mult do
                dens[#dens + 1] = { d = ppow(quad, k), kind = fac.kind, b = fac.b, c = fac.c, k = k, D4 = fac.D4 }
            end
        end
    end
    -- 未知量列
    local cols = {}
    local nbytes = 0
    for _, dn in ipairs(dens) do
        local co = pdiv_exact(q, dn.d); if not co then return nil end
        if dn.kind == "linear" then
            cols[#cols + 1] = { den = dn, poly = co }
        else
            cols[#cols + 1] = { den = dn, poly = pmul({ RZ, RO }, co) }
            cols[#cols + 1] = { den = dn, poly = co }
        end
    end
    if #cols ~= n then return nil end
    local A = {}
    for r = 1, n do A[r] = {} end
    for cidx, col in ipairs(cols) do
        for r = 1, n do A[r][cidx] = pcoef(col.poly, r - 1) end
    end
    local rhs = {}
    for r = 1, n do rhs[r] = pcoef(p, r - 1) end
    local sol = solve_linear(A, rhs)
    if not sol then return nil end

    local result = nil
    -- 向结果累加一个积分项 (node 节点 -> 无返回)
    local function addterm(node)
        if node == nil then return end
        if result == nil then result = node else result = E.add(result, node) end
    end

    local idx = 1
    for _, fac in ipairs(factors) do
        if fac.kind == "linear" then
            local denom_node = E.sub(xnode, E.num(fac.a))
            for k = 1, fac.mult do
                local val = sol[idx]; idx = idx + 1
                if not R.is_zero(val) then
                    if k == 1 then
                        addterm(E.mul(E.num(val), E.call("ln", E.call("abs", denom_node))))
                    else
                        local co = R.div(val, R.rat(1 - k, 1))
                        addterm(E.mul(E.num(co), E.pow(denom_node, E.num(1 - k))))
                    end
                end
            end
        else
            local b, c = fac.b, fac.c
            local D4 = fac.D4
            local qnode = E.add(E.pow(xnode, E.num(2)), E.mul(E.num(b), xnode), E.num(c))
            local u = E.add(xnode, E.num(R.div(b, R.rat(2, 1))))
            local J = {}
            if fac.kind == "quadsplit" then
                -- q = u^2 - D/4; 实根情形分母裂为 (u-a)(u+a), a=sqrt(D)/2
                local D = fac.D
                local sqD = E.sqrt(E.num(D))
                local two_u = E.add(E.mul(E.num(2), xnode), E.num(b))
                J[1] = E.mul(E.num(R.inv(D)), sqD,
                    E.call("ln", E.call("abs", E.div(E.sub(two_u, sqD), E.add(two_u, sqD)))))
                for k = 2, fac.mult do
                    local c1 = R.div(R.neg(R.rat(2, 1)), R.mul(D, R.rat(k - 1, 1)))
                    local c2 = R.neg(R.div(R.rat(2 * (2 * k - 3), 1), R.mul(D, R.rat(k - 1, 1))))
                    J[k] = E.add(
                        E.mul(E.num(c1), u, E.pow(qnode, E.num(1 - k))),
                        E.mul(E.num(c2), J[k - 1]))
                end
            else
                local invSqrtD4 = E.sqrt(E.num(R.inv(D4)))
                -- J[k] = ∫ dx / q^k
                J[1] = E.mul(E.num(R.rat(2, 1)), invSqrtD4,
                    E.call("atan", E.mul(E.add(E.mul(E.num(2), xnode), E.num(b)), invSqrtD4)))
                for k = 2, fac.mult do
                    local c1 = R.div(RO, R.rat(k - 1, 1))
                    local c2 = R.div(R.rat(2 * k - 3, 1), R.rat(k - 1, 1))
                    local inner = E.add(
                        E.mul(E.num(c1), u, E.pow(qnode, E.num(1 - k))),
                        E.mul(E.num(c2), J[k - 1]))
                    J[k] = E.mul(E.num(R.div(R.rat(2, 1), D4)), inner)
                end
            end
            for k = 1, fac.mult do
                local B = sol[idx]; local Cv = sol[idx + 1]; idx = idx + 2
                if not R.is_zero(B) then
                    if k == 1 then
                        addterm(E.mul(E.num(R.div(B, R.rat(2, 1))), E.call("ln", E.call("abs", qnode))))
                    else
                        local co = R.div(R.neg(B), R.mul(R.rat(2, 1), R.rat(k - 1, 1)))
                        addterm(E.mul(E.num(co), E.pow(qnode, E.num(1 - k))))
                    end
                end
                local Dv = R.sub(Cv, R.div(R.mul(B, b), R.rat(2, 1)))
                if not R.is_zero(Dv) then
                    addterm(E.mul(E.num(Dv), J[k]))
                end
            end
        end
    end
    return result or ZERO
end

-- 偶四次分母 x^4 + S x^2 + T 的偶部积分 (分子 A2 x^2 + A0)
-- @param T Rat 常数项
-- @param S Rat x^2 项系数
-- @param A0 Rat 分子偶部常数项
-- @param A2 Rat 分子 x^2 项系数
-- @param xnode table 积分变量节点
-- @return table|nil 原函数节点; T=0 或判别式为零时返回 nil
local function biquad_even(T, S, A0, A2, xnode)
    local Tn = E.num(T)
    local Sn = E.num(S)
    local x2 = E.pow(xnode, E.num(2))
    local disc = R.sub(R.mul(S, S), R.mul(R.rat(4, 1), T))
    if R.is_zero(T) or R.is_zero(disc) then return nil end
    if R.cmp(disc, RZ) < 0 then
        local t = E.sqrt(Tn)
        local s = E.sqrt(E.sub(E.mul(E.num(2), t), Sn))
        local r = E.sqrt(E.add(E.mul(E.num(2), t), Sn))
        local q1 = E.add(x2, E.mul(s, xnode), t)
        local q2 = E.sub(E.add(x2, t), E.mul(s, xnode))
        local At = E.mul(E.num(A2), t)
        local m = E.div(E.sub(E.num(A0), At), E.mul(E.num(2), t, s))
        local D = E.div(E.add(E.num(A0), At), E.mul(E.num(4), t))
        local logpart = E.mul(E.mul(E.rat(1, 2), m), ln_abs(E.div(q1, q2)))
        local arg1 = E.div(E.add(E.mul(E.num(2), xnode), s), r)
        local arg2 = E.div(E.sub(E.mul(E.num(2), xnode), s), r)
        local atanpart = E.mul(D, E.div(E.num(2), r),
            E.add(E.call("atan", arg1), E.call("atan", arg2)))
        return E.add(logpart, atanpart)
    end
    -- disc > 0: q = (x^2 + b)(x^2 + c) 为实二次因式 (b,c 可为负/无理数)
    local sqD = E.sqrt(E.num(disc))
    local b = E.div(E.sub(E.num(S), sqD), E.num(2))
    local c = E.div(E.add(E.num(S), sqD), E.num(2))
    local A = E.div(E.sub(E.num(A0), E.mul(E.num(A2), b)), E.sub(c, b))
    local B = E.div(E.sub(E.mul(E.num(A2), c), E.num(A0)), E.sub(c, b))
    local bpos = R.cmp(T, RZ) > 0 and R.cmp(S, RZ) > 0
    local cpos = R.cmp(T, RZ) < 0 or (R.cmp(T, RZ) > 0 and R.cmp(S, RZ) > 0)
    -- 计算 ∫ dx/(x^2 + k) 型积分
    -- @param knode table 常数 k 的节点
    -- @param kpos boolean k > 0 时用 atan 形式, 否则用 ln 形式
    -- @return table 原函数节点
    local function recip(knode, kpos)
        if kpos then
            local sk = E.sqrt(knode)
            return E.mul(E.div(ONE, sk), E.call("atan", E.div(xnode, sk)))
        else
            local ak = E.sqrt(E.neg(knode))
            return E.mul(E.div(ONE, E.mul(E.num(2), ak)),
                ln_abs(E.div(E.sub(xnode, ak), E.add(xnode, ak))))
        end
    end
    return E.add(E.mul(A, recip(b, bpos)), E.mul(B, recip(c, cpos)))
end

local rational_integrate
-- 偶四次分母有理函数: 奇部 u=x^2 化为二次有理式, 偶部用实二次因式分解
-- @param p table 分子系数数组
-- @param q table 分母系数数组 (偶四次 x^4+Sx^2+T)
-- @param xnode table 积分变量节点
-- @return table|nil 原函数节点; 非偶四次或分解失败返回 nil
local function biquad_integrate(p, q, xnode)
    if pdeg(q) ~= 4 then return nil end
    if not (R.is_zero(pcoef(q, 1)) and R.is_zero(pcoef(q, 3))) then return nil end
    local T, S = pcoef(q, 0), pcoef(q, 2)
    if R.is_zero(T) then return nil end
    local terms = {}
    local a1, a3 = pcoef(p, 1), pcoef(p, 3)
    if not (R.is_zero(a1) and R.is_zero(a3)) then
        local pu = ptrim({ R.div(a1, R.rat(2, 1)), R.div(a3, R.rat(2, 1)) })
        local qu = { T, S, RO }
        local u_node = E.pow(xnode, E.num(2))
        local ok, odd = pcall(rational_integrate, pu, qu, u_node, "u")
        if not ok or odd == nil then return nil end
        terms[#terms + 1] = odd
    end
    local A0, A2 = pcoef(p, 0), pcoef(p, 2)
    if not (R.is_zero(A0) and R.is_zero(A2)) then
        local ev = biquad_even(T, S, A0, A2, xnode)
        if ev == nil then return nil end
        terms[#terms + 1] = ev
    end
    if #terms == 0 then return nil end
    return sadd(terms)
end

-- 一般四次分母 (Q 上不可约) 的实二次因式分解积分。
--   q(x) = x^4 + a3 x^3 + a2 x^2 + a1 x + a0, 平移 x = y - s (s = a3/4)
--   化为 y^4 + P y^2 + Q y + R。
--   Q != 0: 预解三次 z^3 + 2P z^2 + (P^2-4R) z - Q^2 = 0 取最大正实根 z
--     (以紧凑代数根节点 algebraic_root(c3,c2,c1,c0,k) 表示, k 为升序第 k 个相异实根)
--     U = sqrt(z), V = (P+z-Q/U)/2, W = (P+z+Q/U)/2,
--     q = (y^2+U y+V)(y^2-U y+W) 回代 x。
--   Q == 0: 双二次, P^2-4R >= 0 时 (y^2+u1)(y^2+u2); 否则 (y^2+U y+V)(y^2-U y+V)。
--   再对两个二次因式作部分分式并用 ln + atan/log 积分 (系数可含代数数表达式)。
-- @param p table 分子系数数组 (次数 < 4)
-- @param q table 一般四次分母系数数组
-- @param xnode table 积分变量节点
-- @return table|nil 原函数节点; 无法分出实二次因式或判别式退化时返回 nil
local function quartic_integrate(p, q, xnode)
    if pdeg(q) ~= 4 then return nil end
    local a3, a2, a1, a0 = pcoef(q, 3), pcoef(q, 2), pcoef(q, 1), pcoef(q, 0)
    local sR = R.div(a3, R.rat(4, 1))
    local P = R.sub(a2, R.mul(R.rat(3, 8), R.mul(a3, a3)))
    local Q = R.add(R.sub(a1, R.div(R.mul(a2, a3), R.rat(2, 1))),
        R.div(R.mul(a3, R.mul(a3, a3)), R.rat(8, 1)))
    local Rr = R.sub(
        R.add(R.sub(a0, R.div(R.mul(a1, a3), R.rat(4, 1))),
            R.div(R.mul(a2, R.mul(a3, a3)), R.rat(16, 1))),
        R.div(R.mul(R.rat(3, 1), R.mul(R.mul(a3, a3), R.mul(a3, a3))), R.rat(256, 1)))
    local PN, QN, RN, sN = E.num(P), E.num(Q), E.num(Rr), E.num(sR)
    local s2 = E.pow(sN, E.num(2))
    local B1N, C1N, B2N, C2N

    if R.is_zero(Q) then
        if R.is_zero(Rr) then return nil end
        local D2 = R.sub(R.mul(P, P), R.mul(R.rat(4, 1), Rr))
        if R.cmp(D2, RZ) >= 0 then
            local sq = E.sqrt(E.num(D2))
            local u1 = E.div(E.sub(PN, sq), E.num(2))
            local u2 = E.div(E.add(PN, sq), E.num(2))
            B1N = E.mul(E.num(2), sN); B2N = B1N
            C1N = E.add(s2, u1); C2N = E.add(s2, u2)
        else
            -- Rr > 0: (y^2+U y+V)(y^2-U y+V), V=sqrt(Rr), U=sqrt(2V-P)
            local V = E.sqrt(RN)
            local U = E.sqrt(E.sub(E.mul(E.num(2), V), PN))
            B1N = E.add(E.mul(E.num(2), sN), U)
            B2N = E.sub(E.mul(E.num(2), sN), U)
            C1N = E.add(E.add(s2, E.mul(U, sN)), V)
            C2N = E.add(E.sub(s2, E.mul(U, sN)), V)
        end
    else
        -- 预解三次 z^3 + b z^2 + c z + d = 0
        local b = R.mul(R.rat(2, 1), P)
        local c = R.sub(R.mul(P, P), R.mul(R.rat(4, 1), Rr))
        local d = R.neg(R.mul(Q, Q))
        -- 取最大相异实根: 因 f(0) = -Q^2 < 0, 最大实根必为正
        local roots = Num.cubic_real_roots(1.0, R.to_number(b), R.to_number(c), R.to_number(d))
        local k = #roots
        if k < 1 then return nil end
        local zN = E.call("algebraic_root", E.num(1), E.num(b), E.num(c), E.num(d), E.num(k))
        local U = E.sqrt(zN)
        local V = E.div(E.sub(E.add(PN, zN), E.div(QN, U)), E.num(2))
        local W = E.div(E.add(E.add(PN, zN), E.div(QN, U)), E.num(2))
        B1N = E.add(E.mul(E.num(2), sN), U)
        B2N = E.sub(E.mul(E.num(2), sN), U)
        C1N = E.add(E.add(s2, E.mul(U, sN)), V)
        C2N = E.add(E.sub(s2, E.mul(U, sN)), W)
    end

    -- 部分分式: p/(f1 f2) = (a x + b)/f1 + (c x + d)/f2
    local c0, c1, c2, c3 = E.num(pcoef(p, 0)), E.num(pcoef(p, 1)), E.num(pcoef(p, 2)), E.num(pcoef(p, 3))
    local alpha = E.sub(B2N, B1N)
    local beta = E.sub(C2N, C1N)
    local Det = E.sub(E.sub(E.mul(E.mul(alpha, beta), B1N),
        E.mul(E.mul(alpha, alpha), C1N)), E.mul(beta, beta))
    if E.is_zero(Det) then return nil end
    local invR = E.div(alpha, Det)
    local invT = E.div(E.sub(E.mul(alpha, B1N), beta), Det)
    local B1sq = E.pow(B1N, E.num(2))
    local m1 = E.add(E.sub(E.mul(c3, E.sub(B1sq, C1N)), E.mul(c2, B1N)), c1)
    local m0 = E.add(E.sub(E.mul(c3, E.mul(B1N, C1N)), E.mul(c2, C1N)), c0)
    local a = E.sub(E.add(E.mul(m1, invT), E.mul(m0, invR)), E.mul(E.mul(m1, invR), B1N))
    local bN = E.sub(E.mul(m0, invT), E.mul(E.mul(m1, invR), C1N))
    local cc = E.sub(c3, a)
    local dN = E.sub(E.sub(E.sub(c2, E.mul(a, B2N)), bN), E.mul(cc, B1N))

    -- 对二次分母 f=x^2+B*x+C 积分真分式 (n1*x+n0)/f
    -- @param B table x 项系数节点
    -- @param C table 常数项节点
    -- @param n1 table 分子一次项系数节点
    -- @param n0 table 分子常数项系数节点
    -- @return table|nil 原函数节点; 判别式近零或数值求值失败返回 nil
    local function integrate_over_quad(B, C, n1, n0)
        local parts = {}
        local fnode = E.add(E.add(E.pow(xnode, E.num(2)), E.mul(B, xnode)), C)
        if not E.is_zero(n1) then
            parts[#parts + 1] = E.mul(E.div(n1, E.num(2)), ln_abs(fnode))
        end
        local r0 = E.sub(n0, E.div(E.mul(n1, B), E.num(2)))
        if not E.is_zero(r0) then
            local Knode = E.sub(C, E.div(E.pow(B, E.num(2)), E.num(4)))
            local ok, kv = pcall(Num.evaluate_number, Knode)
            if not ok or type(kv) ~= "number" or kv ~= kv then return nil end
            local J
            if kv > 1e-9 then
                local qN = E.sqrt(E.sub(E.mul(E.num(4), C), E.pow(B, E.num(2))))
                J = E.mul(E.div(E.num(2), qN),
                    E.call("atan", E.div(E.add(E.mul(E.num(2), xnode), B), qN)))
            elseif kv < -1e-9 then
                local qN = E.sqrt(E.sub(E.pow(B, E.num(2)), E.mul(E.num(4), C)))
                local lin = E.add(E.mul(E.num(2), xnode), B)
                J = E.mul(E.div(ONE, qN),
                    ln_abs(E.div(E.sub(lin, qN), E.add(lin, qN))))
            else
                return nil
            end
            parts[#parts + 1] = E.mul(r0, J)
        end
        return sadd(parts)
    end

    local part1 = integrate_over_quad(B1N, C1N, a, bN)
    if part1 == nil then return nil end
    local part2 = integrate_over_quad(B2N, C2N, cc, dN)
    if part2 == nil then return nil end
    return E.add(part1, part2)
end

-- 有理函数积分: p/q -> 节点 | nil
-- @param p table 分子有理系数数组
-- @param q table 分母有理系数数组
-- @param xnode table 积分变量节点
-- @param xname string 积分变量名
-- @return table|nil 原函数节点; 无法处理返回 nil
rational_integrate = function(p, q, xnode, xname)
    if piszero(q) then return nil end
    if piszero(p) then return ZERO end
    if pdeg(q) == 0 then
        return pinteg_rat(pscale(p, R.inv(q[1])), xnode)
    end
    -- q 单式化
    local lead = q[#q]
    q = pmonic(q)
    p = pscale(p, R.inv(lead))
    local res = ZERO
    -- 假分式: 多项式除法
    if pdeg(p) >= pdeg(q) then
        local quo, rem = pdivmod(p, q)
        res = pinteg_rat(quo, xnode)
        p = rem
        if piszero(p) then return res end
    end
    -- 真分式部分分式
    local factors = factor_poly_monic(q)
    if not factors then
        local bq = biquad_integrate(p, q, xnode)
        if bq == nil then bq = quartic_integrate(p, q, xnode) end
        if bq == nil then return nil end
        if E.is_zero(res) then return bq end
        return E.add(res, bq)
    end
    local frac = integrate_proper(p, q, factors, xnode)
    if frac == nil then return nil end
    return E.add(res, frac)
end

-- 节点 -> 有理函数 (p,q), 失败返回 nil。仅支持有理系数。
-- @param e table 表达式节点
-- @param xname string 自变量名
-- @return table|nil, table|nil 分子、分母的系数数组; 不支持的结构或次数过高返回 nil
local function node_to_ratpoly(e, xname)
    -- 抛错中止递归转换 (无参数 -> 无返回)
    local function bail() error("bail") end
    -- 递归把节点转为有理函数对 (p, q)
    -- @param n table 表达式节点
    -- @return table, table 分子与分母系数数组 (不支持的节点调用 bail 抛出)
    local function go(n)
        local k = n.k
        if k == "num" then return pconst(n.r), pconst(RO) end
        if k == "sym" then
            if n.name == xname then return { RZ, RO }, pconst(RO) end
            bail()
        end
        if k == "add" then
            local rp, rq = pconst(RZ), pconst(RO)
            for _, t in ipairs(n.args) do
                local tp, tq = go(t)
                rp = padd(pmul(rp, tq), pmul(tp, rq))
                rq = pmul(rq, tq)
                if pdeg(rp) > 28 or pdeg(rq) > 28 then bail() end
            end
            return rp, rq
        end
        if k == "mul" then
            local rp, rq = pconst(RO), pconst(RO)
            for _, f in ipairs(n.args) do
                local fp, fq = go(f)
                rp = pmul(rp, fp); rq = pmul(rq, fq)
                if pdeg(rp) > 28 or pdeg(rq) > 28 then bail() end
            end
            return rp, rq
        end
        if k == "pow" then
            local ex = n.e
            if ex.k == "num" and R.is_int(ex.r) then
                local ei = N.I.to_int(R.num(ex.r))
                if not ei or ei > 20 or ei < -20 then bail() end
                local bp, bq = go(n.b)
                if ei >= 0 then
                    local rp, rq = ppow(bp, ei), ppow(bq, ei)
                    if pdeg(rp) > 28 or pdeg(rq) > 28 then bail() end
                    return rp, rq
                else
                    local rp, rq = ppow(bq, -ei), ppow(bp, -ei)
                    if pdeg(rp) > 28 or pdeg(rq) > 28 then bail() end
                    return rp, rq
                end
            end
            bail()
        end
        bail()
    end
    local ok, p, q = pcall(go, e)
    if not ok or not p or not q then return nil end
    if piszero(q) then return nil end
    return p, q
end

-- 尝试把表达式当作有理函数积分
-- @param e table 被积表达式节点
-- @param xname string 积分变量名
-- @param xnode table 积分变量节点
-- @return table|nil 原函数节点; 非有理函数或积分失败返回 nil
local function try_rational(e, xname, xnode)
    local p, q = node_to_ratpoly(e, xname)
    if not p then return nil end
    local ok, res = pcall(rational_integrate, p, q, xnode, xname)
    if ok and res then return res end
    return nil
end

------------------------------------------------------------------------------
-- 2. 展开 (自带, 用于多项式系数提取与乘积展开回退)
------------------------------------------------------------------------------
local EXPAND_LIMIT = 6000
-- 递归展开乘积与低次幂 (自带实现, 带步数上限防组合爆炸)
-- @param e table 表达式节点
-- @return table 展开结果; 溢出时原样返回 e
local function expand_node(e)
    local steps = 0
    local overflow = false
    -- 展开单个节点 (内部递归)
    -- @param n table 表达式节点
    -- @return table 展开后的节点
    local function go(n)
        steps = steps + 1
        if steps > EXPAND_LIMIT then overflow = true; return n end
        local k = n.k
        if k == "add" then
            local t = {}
            for _, a in ipairs(n.args) do t[#t + 1] = go(a) end
            return E.add(t)
        elseif k == "mul" then
            -- 先展开每个因子
            local acc = { ONE }
            for _, f in ipairs(n.args) do
                local ef = go(f)
                local newacc = {}
                if ef.k == "add" then
                    for _, a in ipairs(acc) do
                        for _, t in ipairs(ef.args) do
                            newacc[#newacc + 1] = E.mul(a, t)
                        end
                    end
                else
                    for _, a in ipairs(acc) do newacc[#newacc + 1] = E.mul(a, ef) end
                end
                acc = newacc
                if #acc > 400 then overflow = true; return n end
            end
            if #acc == 1 then return acc[1] end
            return E.add(acc)
        elseif k == "pow" then
            local b = go(n.b)
            if n.e.k == "num" and R.is_int(n.e.r) then
                local ei = N.I.to_int(R.num(n.e.r))
                if ei and ei >= 2 and ei <= 12 and b.k == "add" then
                    local acc = ONE
                    for _ = 1, ei do acc = E.mul(acc, b) end
                    return go(acc)
                end
            end
            return E.pow(b, n.e)
        end
        return n
    end
    local res = go(e)
    if overflow then return e end
    return res
end

-- 去掉节点数组末尾的零项 (数组 t -> 同一数组)
local function ptrim_nodes(t)
    while #t > 0 and E.is_zero(t[#t]) do t[#t] = nil end
    return t
end

-- 多项式系数(节点系数, 需与 x 无关); 返回数组 c (c[i+1] 为 x^i 系数) 或 nil
-- @param e table 表达式节点
-- @param xname string 自变量名
-- @return table|nil 系数节点数组 c (c[i+1] 为 x^i 系数); 非多项式或含 x 的复杂项返回 nil
local function poly_coeffs(e, xname)
    local ex = expand_node(e)
    local coeffs = {}

    -- 把展开后的单项并入系数表 (t 节点 -> boolean 是否成功)
    local function add_term(t)
        local d = 0
        local cparts = {}
        local factors
        if t.k == "mul" then factors = t.args else factors = { t } end
        for _, f in ipairs(factors) do
            if f.k == "sym" and f.name == xname then
                d = d + 1
            elseif f.k == "pow" and f.b.k == "sym" and f.b.name == xname then
                if not (f.e.k == "num" and R.is_int(f.e.r)) then return false end
                local ei = N.I.to_int(R.num(f.e.r))
                if not ei or ei < 0 then return false end
                d = d + ei
            elseif depends(f, xname) then
                return false
            else
                cparts[#cparts + 1] = f
            end
        end
        if d > 24 then return false end
        local coeff = (#cparts == 0) and ONE or smul(cparts)
        coeffs[d + 1] = coeffs[d + 1] and E.add(coeffs[d + 1], coeff) or coeff
        return true
    end

    local terms
    if ex.k == "add" then terms = ex.args else terms = { ex } end
    for _, t in ipairs(terms) do
        if not add_term(t) then return nil end
    end
    local maxd = -1
    for k in pairs(coeffs) do
        if type(k) == "number" and k > maxd then maxd = k end
    end
    local out = {}
    for i = 1, maxd do out[i] = coeffs[i] or ZERO end
    out = ptrim_nodes(out)
    return out
end

-- 二次多项式 q 的系数 (c0,c1,c2); 要求系数与 x 无关
-- @param e table 二次表达式节点
-- @param xname string 自变量名
-- @return table|nil, table|nil, table|nil 常数项 c0、一次项 c1、二次项 c2 节点; 非二次返回 nil
local function quad_coeffs(e, xname)
    local cs = poly_coeffs(e, xname)
    if not cs or #cs ~= 3 then return nil end
    local c0, c1, c2 = cs[1], cs[2], cs[3]
    if c2 == nil or E.is_zero(c2) then return nil end
    return c0, c1, c2
end

-- 线性分解 e = a*x + b (a 为与 x 无关的节点, a≠0) ; 失败 nil
-- @param e table 表达式节点
-- @param xname string 自变量名
-- @return table|nil, table|nil 斜率 a 与截距 b 节点; 非线性或含 x 的复杂项返回 nil
local function linear_decomp(e, xname)
    if not depends(e, xname) then return nil end
    local k = e.k
    if k == "sym" then
        if e.name == xname then return ONE, ZERO end
        return nil
    elseif k == "add" then
        local a = nil
        local bparts = {}
        for _, t in ipairs(e.args) do
            if depends(t, xname) then
                if a ~= nil then return nil end
                if t.k == "sym" and t.name == xname then
                    a = ONE
                elseif t.k == "mul" then
                    local cparts = {}
                    local vc = 0
                    for _, f in ipairs(t.args) do
                        if depends(f, xname) then
                            if f.k == "sym" and f.name == xname then vc = vc + 1 else return nil end
                        else
                            cparts[#cparts + 1] = f
                        end
                    end
                    if vc ~= 1 then return nil end
                    a = (#cparts > 0) and smul(cparts) or ONE
                else
                    return nil
                end
            else
                bparts[#bparts + 1] = t
            end
        end
        if a == nil then return nil end
        return a, sadd(bparts)
    elseif k == "mul" then
        local cparts = {}
        local vc = 0
        for _, f in ipairs(e.args) do
            if depends(f, xname) then
                if f.k == "sym" and f.name == xname then vc = vc + 1 else return nil end
            else
                cparts[#cparts + 1] = f
            end
        end
        if vc ~= 1 then return nil end
        return (#cparts > 0) and smul(cparts) or ONE, ZERO
    end
    return nil
end

-- 除以与 x 无关的系数 (数值时乘倒数, 否则符号除法)
-- @param F table 原函数节点
-- @param a table 与 x 无关的系数节点
-- @return table|nil 相除结果; a 为 0 或含数值根式时返回 nil
local function div_const(F, a)
    if a.k == "num" then
        if R.is_zero(a.r) then return nil end
        return E.mul(E.num(R.inv(a.r)), F)
    end
    if has_numeric_radical(a) then return nil end
    return E.div(F, a)
end

------------------------------------------------------------------------------
-- 3. 求导 (仅用于换元/分部/校验, 自含实现)
------------------------------------------------------------------------------
local diff
-- 对表达式求关于 x 的形式导数 (自含实现, 只覆盖积分所需的函数)
-- @param e table 表达式节点
-- @param x string 求导变量名
-- @return table|nil 导数节点; 遇到未支持的函数返回 nil
diff = function(e, x)
    local k = e.k
    if k == "num" or k == "float" then return ZERO end
    if k == "sym" then
        if e.name == x then return ONE end
        return ZERO
    end
    if k == "add" then
        local t = {}
        for _, a in ipairs(e.args) do t[#t + 1] = diff(a, x) end
        return E.add(t)
    end
    if k == "mul" then
        local fs = e.args
        local n = #fs
        local terms = {}
        for i = 1, n do
            local d = diff(fs[i], x)
            if d ~= nil and not E.is_zero(d) then
                local others = {}
                for j = 1, n do if j ~= i then others[#others + 1] = fs[j] end end
                terms[#terms + 1] = E.mul(d, smul(others))
            end
        end
        return sadd(terms)
    end
    if k == "pow" then
        if not depends(e, x) then return ZERO end
        local b, ex = e.b, e.e
        local bd = diff(b, x); if bd == nil then return nil end
        local ed = diff(ex, x); if ed == nil then return nil end
        if E.is_zero(ed) then
            return E.mul(ex, E.pow(b, E.sub(ex, ONE)), bd)
        end
        local inner = E.add(E.mul(ed, E.call("ln", b)), E.div(E.mul(ex, bd), b))
        return E.mul(E.pow(b, ex), inner)
    end
    if k == "call" then
        if not depends(e, x) then return ZERO end
        if e.name == "conditional" then
            if #e.args < 1 then return nil end
            local dv = diff(e.args[1], x)
            if dv == nil then return nil end
            local args = { dv }
            for i = 2, #e.args do args[#args + 1] = e.args[i] end
            return E.call("conditional", table.unpack(args))
        end
        if e.name == "piecewise" then
            local args = {}
            local i = 1
            while i + 1 <= #e.args do
                local dv = diff(e.args[i], x)
                if dv == nil then return nil end
                args[#args + 1] = dv
                args[#args + 1] = e.args[i + 1]
                i = i + 2
            end
            if i <= #e.args then
                local dv = diff(e.args[i], x)
                if dv == nil then return nil end
                args[#args + 1] = dv
            end
            return E.call("piecewise", table.unpack(args))
        end
        if e.name == "positive" or e.name == "negative" or e.name == "zero"
            or e.name == "nonzero" or e.name == "nonnegative" or e.name == "nonpositive"
            or e.name == "real" then
            return ZERO
        end
        if #e.args ~= 1 then return nil end
        local name, u = e.name, e.args[1]
        local du = diff(u, x); if du == nil then return nil end
        local fac
        if name == "sin" then fac = E.call("cos", u)
        elseif name == "cos" then fac = E.neg(E.call("sin", u))
        elseif name == "tan" then fac = E.pow(E.call("sec", u), E.num(2))
        elseif name == "cot" then fac = E.neg(E.pow(E.call("csc", u), E.num(2)))
        elseif name == "sec" then fac = E.mul(E.call("sec", u), E.call("tan", u))
        elseif name == "csc" then fac = E.neg(E.mul(E.call("csc", u), E.call("cot", u)))
        elseif name == "exp" then fac = E.call("exp", u)
        elseif name == "ln" then fac = E.div(ONE, u)
        elseif name == "ei" then fac = E.div(E.call("exp", u), u)
        elseif name == "si" then fac = E.div(E.call("sin", u), u)
        elseif name == "ci" then fac = E.div(E.call("cos", u), u)
        elseif name == "li" then fac = E.div(ONE, E.call("ln", u))
        elseif name == "erf" then
            fac = E.mul(E.rat(2, 1), E.pow(E.sym("pi"), E.rat(-1, 2)), E.call("exp", E.neg(E.pow(u, E.num(2)))))
        elseif name == "erfc" then
            fac = E.neg(E.mul(E.rat(2, 1), E.pow(E.sym("pi"), E.rat(-1, 2)), E.call("exp", E.neg(E.pow(u, E.num(2))))))
        elseif name == "log10" then fac = E.div(ONE, E.mul(u, E.call("ln", E.num(10))))
        elseif name == "asin" then fac = E.pow(E.sub(ONE, E.pow(u, E.num(2))), E.rat(-1, 2))
        elseif name == "acos" then fac = E.neg(E.pow(E.sub(ONE, E.pow(u, E.num(2))), E.rat(-1, 2)))
        elseif name == "atan" then fac = E.div(ONE, E.add(ONE, E.pow(u, E.num(2))))
        elseif name == "sinh" then fac = E.call("cosh", u)
        elseif name == "cosh" then fac = E.call("sinh", u)
        elseif name == "tanh" then fac = E.pow(E.call("cosh", u), E.num(-2))
        elseif name == "asinh" then fac = E.pow(E.add(E.pow(u, E.num(2)), ONE), E.rat(-1, 2))
        elseif name == "acosh" then fac = E.pow(E.sub(E.pow(u, E.num(2)), ONE), E.rat(-1, 2))
        elseif name == "atanh" then fac = E.div(ONE, E.sub(ONE, E.pow(u, E.num(2))))
        elseif name == "abs" then fac = E.call("sign", u)
        elseif name == "sign" or name == "floor" or name == "ceil" or name == "round" then
            return ZERO
        else
            return nil
        end
        return E.mul(du, fac)
    end
    return nil
end

------------------------------------------------------------------------------
-- 4. 基本函数表 + 线性换元
------------------------------------------------------------------------------
-- 基本初等函数的标准原函数表
-- @param name string 函数名 (sin/cos/exp/ln/...)
-- @param u table 函数自变量节点
-- @return table|nil 原函数节点; 未收录函数返回 nil
local function basic_anti(name, u)
    if name == "exp" then return E.call("exp", u)
    elseif name == "sin" then return E.neg(E.call("cos", u))
    elseif name == "cos" then return E.call("sin", u)
    elseif name == "tan" then return E.neg(ln_abs(E.call("cos", u)))
    elseif name == "cot" then return ln_abs(E.call("sin", u))
    elseif name == "sec" then return ln_abs(E.add(E.call("sec", u), E.call("tan", u)))
    elseif name == "csc" then return E.neg(ln_abs(E.add(E.call("csc", u), E.call("cot", u))))
    elseif name == "sinh" then return E.call("cosh", u)
    elseif name == "cosh" then return E.call("sinh", u)
    elseif name == "tanh" then return E.call("ln", E.call("cosh", u))
    elseif name == "asinh" then
        return E.sub(E.mul(u, E.call("asinh", u)), E.sqrt(E.add(E.pow(u, E.num(2)), ONE)))
    elseif name == "acosh" then
        return E.sub(E.mul(u, E.call("acosh", u)), E.sqrt(E.sub(E.pow(u, E.num(2)), ONE)))
    elseif name == "atanh" then
        return E.add(E.mul(u, E.call("atanh", u)),
            E.mul(E.rat(1, 2), E.call("ln", E.sub(ONE, E.pow(u, E.num(2))))))
    elseif name == "ln" then
        return E.sub(E.mul(u, E.call("ln", u)), u)
    elseif name == "asin" then
        return E.add(E.mul(u, E.call("asin", u)), E.sqrt(E.sub(ONE, E.pow(u, E.num(2)))))
    elseif name == "acos" then
        return E.sub(E.mul(u, E.call("acos", u)), E.sqrt(E.sub(ONE, E.pow(u, E.num(2)))))
    elseif name == "atan" then
        return E.sub(E.mul(u, E.call("atan", u)),
            E.mul(E.rat(1, 2), E.call("ln", E.add(ONE, E.pow(u, E.num(2))))))
    elseif name == "erf" then
        return E.add(E.mul(u, E.call("erf", u)),
            E.div(E.call("exp", E.neg(E.pow(u, E.num(2)))), E.sqrt(E.sym("pi"))))
    elseif name == "erfc" then
        return E.sub(E.mul(u, E.call("erfc", u)),
            E.div(E.call("exp", E.neg(E.pow(u, E.num(2)))), E.sqrt(E.sym("pi"))))
    end
    return nil
end

-- 高斯型 exp(A*x^2+B*x+C) (A<0 有理数): sqrt(pi)/(2*sqrt(-A)) * exp(C-B^2/(4A)) * erf(...)
-- @param e table 被积表达式节点
-- @param xname string 积分变量名
-- @param xnode table 积分变量节点
-- @return table|nil 原函数节点; 非 exp(二次) 或二次项系数非负返回 nil
local function try_gaussian(e, xname, xnode)
    if e.k ~= "call" or e.name ~= "exp" or #e.args ~= 1 then return nil end
    local cs = poly_coeffs(e.args[1], xname)
    if not cs or #cs ~= 3 then return nil end
    local c0, c1, c2 = cs[1], cs[2], cs[3]
    if c2.k ~= "num" or R.cmp(c2.r, RZ) >= 0 then return nil end
    local a = R.neg(c2.r)
    local u = E.add(xnode, E.div(c1, E.mul(E.num(2), c2)))
    local K = E.sub(c0, E.div(E.pow(c1, E.num(2)), E.mul(E.num(4), c2)))
    local coef = E.div(E.mul(E.sqrt(E.sym("pi")), E.call("exp", K)),
        E.mul(E.num(2), E.sqrt(E.num(a))))
    return E.mul(coef, E.call("erf", E.mul(E.sqrt(E.num(a)), u)))
end

-- log10 修正
-- 在基本原函数表基础上补充 log10
-- @param name string 函数名
-- @param u table 自变量节点
-- @return table|nil 原函数节点; 未收录返回 nil
local function basic_anti_full(name, u)
    if name == "log10" then
        local lu = E.sub(E.mul(u, E.call("ln", u)), u)
        return E.div(lu, E.call("ln", E.num(10)))
    end
    return basic_anti(name, u)
end

-- 尝试基本函数表 + 线性换元 (含 1/ln、a^(cx+d)、符号幂 (a*x+b)^p)
-- @param e table 被积表达式节点
-- @param xname string 积分变量名
-- @return table|nil 原函数节点; 不匹配返回 nil
local function try_basic(e, xname)
    local k = e.k
    if k == "call" then
        if #e.args ~= 1 then return nil end
        local a, b = linear_decomp(e.args[1], xname)
        if not a then return nil end
        local Fu = basic_anti_full(e.name, e.args[1])
        if not Fu then return nil end
        return div_const(Fu, a)
    elseif k == "pow" then
        local pe = e.e
        -- 1/ln(线性) -> li(线性)
        if pe.k == "num" and R.cmp(pe.r, R.neg_one) == 0 and e.b.k == "call"
            and e.b.name == "ln" and #e.b.args == 1 then
            local la = linear_decomp(e.b.args[1], xname)
            if la then return div_const(E.call("li", e.b.args[1]), la) end
        end
        -- a^(c*x+d) 形式 (底数不含 x)
        if not depends(e.b, xname) and pe.k ~= "num" then
            local ea = linear_decomp(pe, xname)
            if ea then
                if e.b.k == "num" and R.cmp(e.b.r, RZ) <= 0 then return nil end
                if e.b.k == "num" and R.is_one(e.b.r) then return nil end
                local res = E.div(E.pow(e.b, pe), E.call("ln", e.b))
                return div_const(res, ea)
            end
        end
        if pe.k ~= "num" then
            -- 符号指数 (与 x 无关): (a*x+b)^p -> (a*x+b)^(p+1)/(a*(p+1)), p+1≠0
            if depends(pe, xname) then return nil end
            local a, _ = linear_decomp(e.b, xname)
            if not a or a.k ~= "num" or R.is_zero(a.r) then return nil end
            local p1 = E.add(pe, ONE)
            if E.is_zero(p1) then return nil end
            return E.div(E.pow(e.b, p1), E.mul(a, p1))
        end
        local a, b = linear_decomp(e.b, xname)
        if not a then return nil end
        local pr = pe.r
        if R.cmp(pr, R.neg_one) == 0 then
            return div_const(ln_abs(e.b), a)
        end
        local p1 = R.add(pr, RO)
        if R.is_zero(p1) then return nil end
        local P = E.pow(e.b, E.num(p1))
        local res = E.mul(E.num(R.inv(p1)), P)
        return div_const(res, a)
    elseif k == "sym" then
        if e.name == xname then return E.mul(E.rat(1, 2), E.pow(e, E.num(2))) end
    end
    return nil
end

------------------------------------------------------------------------------
-- 5. 二次根式: ∫ sqrt(q), 1/sqrt(q), (线性)*sqrt(q), (线性)/sqrt(q)
------------------------------------------------------------------------------
-- 推断表达式在实数范围内的符号 (保守规则, 无法确定返回 nil)
-- @param n table 表达式节点
-- @return integer|nil 1 / -1 / 0 或 nil (未知)
local function sign_of(n)
    local k = n.k
    if k == "num" then
        local c = R.cmp(n.r, RZ)
        return c < 0 and -1 or (c > 0 and 1 or 0)
    elseif k == "float" then
        if n.v ~= n.v or n.v == 0 then return nil end
        return n.v > 0 and 1 or -1
    elseif k == "pow" then
        if n.e.k == "num" and R.is_int(n.e.r) then
            local ei = N.I.to_int(R.num(n.e.r))
            if ei then
                if ei % 2 == 0 then
                    -- 偶次幂: 未知非零实数基底按正处理
                    return 1
                end
                local sb = sign_of(n.b)
                if sb == nil or sb == 0 then return nil end
                return sb
            end
        end
        if n.e.k == "num" and R.cmp(n.e.r, RZ) > 0 then
            local sb = sign_of(n.b)
            if sb ~= nil then return sb end
        end
        return nil
    elseif k == "mul" then
        local s = 1
        for _, f in ipairs(n.args) do
            local sf = sign_of(f)
            if sf == nil or sf == 0 then return nil end
            s = s * sf
        end
        return s
    elseif k == "call" then
        if n.name == "exp" or n.name == "abs" then return 1 end
        return nil
    elseif k == "sym" then
        if n.name == "pi" or n.name == "e" or n.name == "phi" then return 1 end
        return nil
    end
    return nil
end

-- f 是 pow(quadratic, ±1/2)? 返回 qnode, s(±1)
-- @param f table 候选因子节点
-- @param xname string 自变量名
-- @return table|nil, integer|nil 二次式节点 q 与符号 s (1 表示 sqrt(q), -1 表示 1/sqrt(q)); 不匹配返回 nil
local function as_radical(f, xname)
    if f.k ~= "pow" or f.e.k ~= "num" then return nil end
    local er = f.e.r
    local s
    if R.cmp(er, R.rat(1, 2)) == 0 then s = 1
    elseif R.cmp(er, R.rat(-1, 2)) == 0 then s = -1
    else return nil end
    local c0, c1, c2 = quad_coeffs(f.b, xname)
    if not c2 then return nil end
    return f.b, s
end

-- P(x) * (a*x+b)^p, p 为非整数有理数, 线性换元化为幂函数之和
-- @param e table 被积表达式节点
-- @param xname string 积分变量名
-- @param xnode table 积分变量节点
-- @return table|nil 原函数节点; 形式不匹配返回 nil
local function try_linear_radical(e, xname, xnode)
    local factors
    if e.k == "mul" then factors = e.args else factors = { e } end
    local radbase, pnode = nil, nil
    local others = {}
    for _, f in ipairs(factors) do
        if f.k == "pow" and f.e.k == "num" and not R.is_int(f.e.r) then
            local a, b = linear_decomp(f.b, xname)
            if a and a.k == "num" and b.k == "num" then
                if radbase then return nil end
                radbase, pnode = f, f.e
            else
                others[#others + 1] = f
            end
        else
            others[#others + 1] = f
        end
    end
    if not radbase then return nil end
    if not (radbase.e.k == "num" and not R.is_int(radbase.e.r)) then return nil end
    local an, bn = linear_decomp(radbase.b, xname)
    if not an or an.k ~= "num" or bn.k ~= "num" then return nil end
    local Mnode = (#others == 0) and ONE or smul(others)
    local cs = poly_coeffs(Mnode, xname)
    if not cs or #cs > 8 then return nil end
    local cr = {}
    for i = 1, #cs do
        if cs[i].k ~= "num" then return nil end
        cr[i] = cs[i].r
    end
    local p = pnode.r
    local a = an.r
    local b = bn.r
    if R.is_zero(a) then return nil end
    -- 计算二项式系数 C(k, j) (k, j integer -> integer)
    local function binom(k, j)
        local r = 1
        for i = 1, j do r = r * (k - j + i) // i end
        return r
    end
    local terms = {}
    local u = radbase.b
    local negb = R.neg(b)
    for k = 0, #cr - 1 do
        local ck = cr[k + 1]
        if not R.is_zero(ck) then
            for j = 0, k do
                local coef = R.mul(ck, R.rat(binom(k, j), 1))
                coef = R.mul(coef, R.pow(negb, k - j))
                coef = R.mul(coef, R.pow(a, -(k + 1)))
                local ex = R.add(R.add(p, R.rat(j, 1)), RO)
                if not R.is_zero(ex) then
                    coef = R.div(coef, ex)
                    terms[#terms + 1] = E.mul(E.num(coef), E.pow(u, E.num(ex)))
                end
            end
        end
    end
    if #terms == 0 then return nil end
    return sadd(terms)
end

-- 尝试二次根式积分: (线性分子)*sqrt(q) 或 (线性分子)/sqrt(q)
-- @param e table 被积表达式节点
-- @param xname string 积分变量名
-- @param xnode table 积分变量节点
-- @return table|nil 原函数节点; 不匹配或符号不确定返回 nil
local function try_quad_radical(e, xname, xnode)
    local qnode, s, mnode
    if e.k == "pow" then
        qnode, s = as_radical(e, xname)
        if not qnode then return nil end
        mnode = ONE
    elseif e.k == "mul" then
        local radq = nil
        local rads = nil
        local others = {}
        for _, f in ipairs(e.args) do
            local q, ss = as_radical(f, xname)
            if q then
                if radq then return nil end
                radq, rads = q, ss
            else
                others[#others + 1] = f
            end
        end
        if not radq then return nil end
        qnode, s = radq, rads
        mnode = (#others == 0) and ONE or smul(others)
    else
        return nil
    end
    -- 分子: 关于 x 次数 ≤1
    local mc = poly_coeffs(mnode, xname)
    if not mc then return nil end
    if #mc > 2 then return nil end
    local r0 = mc[1] or ZERO
    local p1 = mc[2] or ZERO
    -- q = A x^2 + B x + C
    local C, B, A = quad_coeffs(qnode, xname)
    if not A or E.is_zero(A) then return nil end
    local sA = sign_of(A)
    if sA == nil or sA == 0 then return nil end
    local K = E.sub(C, E.div(E.pow(B, E.num(2)), E.mul(E.num(4), A)))
    local sK = sign_of(K)
    if sK == nil or sK == 0 then return nil end
    local u = E.add(xnode, E.div(B, E.mul(E.num(2), A)))
    local sqrtq = E.sqrt(qnode)
    local J, Ss
    if sA > 0 and sK > 0 then
        local sqrtA = E.sqrt(A)
        local invSqrtA = E.sqrt(E.div(ONE, A))
        local L = E.call("ln", E.add(E.mul(u, sqrtA), sqrtq))
        J = E.mul(invSqrtA, L)
        Ss = E.add(E.mul(E.rat(1, 2), u, sqrtq), E.mul(K, invSqrtA, L, E.rat(1, 2)))
    elseif sA > 0 and sK < 0 then
        local M = E.neg(K)
        local sqrtA = E.sqrt(A)
        local invSqrtA = E.sqrt(E.div(ONE, A))
        local L = E.call("ln", E.call("abs", E.add(E.mul(u, sqrtA), sqrtq)))
        J = E.mul(invSqrtA, L)
        Ss = E.add(E.mul(E.rat(1, 2), u, sqrtq), E.mul(E.neg(M), invSqrtA, L, E.rat(1, 2)))
    elseif sA < 0 and sK > 0 then
        local P = E.neg(A)
        local invSqrtP = E.sqrt(E.div(ONE, P))
        local arg = E.mul(u, E.sqrt(E.div(P, K)))
        local Aasin = E.call("asin", arg)
        J = E.mul(invSqrtP, Aasin)
        Ss = E.add(E.mul(E.rat(1, 2), u, sqrtq), E.mul(K, invSqrtP, Aasin, E.rat(1, 2)))
    else
        return nil
    end
    local invA = E.div(ONE, A)
    local D = E.sub(r0, E.div(E.mul(p1, B), E.mul(E.num(2), A)))
    if s == -1 then
        return E.add(E.mul(p1, invA, sqrtq), E.mul(D, J))
    else
        return E.add(E.mul(p1, invA, E.rat(1, 3), qnode, sqrtq), E.mul(D, Ss))
    end
end

-- 1/(二次式)  (符号系数/无理根情形)
-- @param e table 被积表达式节点 (形如 (二次式)^-1)
-- @param xname string 积分变量名
-- @param xnode table 积分变量节点
-- @return table|nil 原函数节点; 符号系数时返回 piecewise 节点
local function try_recip_quad(e, xname, xnode)
    if e.k ~= "pow" or e.e.k ~= "num" or R.cmp(e.e.r, R.neg_one) ~= 0 then return nil end
    local C, B, A = quad_coeffs(e.b, xname)
    if not A or E.is_zero(A) then return nil end
    local sA = sign_of(A)
    if sA == 0 then return nil end
    local K = E.sub(C, E.div(E.pow(B, E.num(2)), E.mul(E.num(4), A)))
    local sK = sign_of(K)
    if sK == 0 then return nil end
    if sK == nil or sA == nil then
        -- 符号系数: 按判别式 D = B^2 - 4AC 的符号分三段 (piecewise)
        local Dnode = E.sub(E.pow(B, E.num(2)), E.mul(E.num(4), A, C))
        local w = E.add(E.mul(E.num(2), A, xnode), B)
        local sD = E.sqrt(Dnode)
        local logform = E.div(ln_abs(E.div(E.sub(w, sD), E.add(w, sD))), sD)
        local zeroform = E.div(E.num(-2), w)
        local negD = E.neg(Dnode)
        local sNegD = E.sqrt(negD)
        local coef = E.div(E.mul(E.num(2), E.sqrt(E.pow(A, E.num(2)))), E.mul(A, sNegD))
        local atanform = E.mul(coef, E.call("atan", E.div(w, sNegD)))
        return E.call("piecewise",
            logform, E.call("positive", Dnode),
            zeroform, E.call("zero", Dnode),
            atanform, E.call("negative", Dnode))
    end
    local u = E.add(xnode, E.div(B, E.mul(E.num(2), A)))
    if sA > 0 and sK > 0 then
        local inv = E.sqrt(E.div(ONE, E.mul(A, K)))
        local arg = E.mul(u, E.sqrt(E.div(A, K)))
        return E.mul(inv, E.call("atan", arg))
    elseif sA > 0 and sK < 0 then
        local M = E.neg(K)
        local inv = E.sqrt(E.div(ONE, E.mul(A, M)))
        local sqrtA = E.sqrt(A)
        local sqrtM = E.sqrt(M)
        local l1 = E.call("ln", E.call("abs", E.sub(E.mul(u, sqrtA), sqrtM)))
        local l2 = E.call("ln", E.call("abs", E.add(E.mul(u, sqrtA), sqrtM)))
        return E.mul(E.rat(1, 2), inv, E.sub(l1, l2))
    elseif sA < 0 and sK > 0 then
        local P = E.neg(A)
        local inv = E.sqrt(E.div(ONE, E.mul(K, P)))
        local sqrtK = E.sqrt(K)
        local sqrtP = E.sqrt(P)
        local l1 = E.call("ln", E.call("abs", E.add(sqrtK, E.mul(u, sqrtP))))
        local l2 = E.call("ln", E.call("abs", E.sub(sqrtK, E.mul(u, sqrtP))))
        return E.mul(E.rat(1, 2), inv, E.sub(l1, l2))
    end
    return nil
end

-- (线性分子)/(符号系数二次分母): 拆成对数 + 常数倍 1/二次式
-- @param e table 被积表达式节点
-- @param xname string 积分变量名
-- @param xnode table 积分变量节点
-- @return table|nil 原函数节点; 不匹配返回 nil
local function try_symbolic_quad_linear(e, xname, xnode)
    if e.k ~= "mul" then return nil end
    local invf = nil
    for _, f in ipairs(e.args) do
        if f.k == "pow" and f.e.k == "num" and R.cmp(f.e.r, R.neg_one) == 0
            and not invf and f.b.k ~= "num" then
            local C, B, A = quad_coeffs(f.b, xname)
            if A and not E.is_zero(A) then
                invf = f
            end
        end
    end
    if not invf then return nil end
    local others = {}
    for _, f in ipairs(e.args) do
        if f ~= invf then others[#others + 1] = f end
    end
    local C, B, A = quad_coeffs(invf.b, xname)
    if not A or E.is_zero(A) then return nil end
    local N = (#others == 0) and ONE or smul(others)
    local p1, p0 = linear_decomp(N, xname)
    if not p1 then
        if depends(N, xname) then return nil end
        p1, p0 = ZERO, N
    end
    local Rnode = try_recip_quad(invf, xname, xnode)
    if Rnode == nil then return nil end
    local logpart = E.mul(E.div(p1, E.mul(E.num(2), A)), ln_abs(invf.b))
    local K = E.sub(p0, E.div(E.mul(p1, B), E.mul(E.num(2), A)))
    if E.is_zero(K) then return logpart end
    return E.add(logpart, E.mul(K, Rnode))
end

------------------------------------------------------------------------------
-- 6. 三角幂: sin^m * cos^n (整数 m,n, 含负指数) ; 同一线性角
------------------------------------------------------------------------------
-- 各三角函数在 sin^m cos^n 表示中的 (m,n) 指数增量
local TRIG_MN = {
    sin = { 1, 0 }, cos = { 0, 1 }, tan = { 1, -1 },
    cot = { -1, 1 }, sec = { 0, -1 }, csc = { -1, 0 },
}

-- 解析单个因子为 sin/cos 的指数增量
-- @param f table 因子节点 (call 或 pow(call, 整数))
-- @return integer|nil, integer|nil, table|nil sin 指数增量、cos 指数增量、角参数节点; 非三角因子返回 nil
local function trig_factor(f)
    local base, p
    if f.k == "call" then
        base, p = f, 1
    elseif f.k == "pow" and f.b.k == "call" then
        if f.e.k ~= "num" or not R.is_int(f.e.r) then return nil end
        p = N.I.to_int(R.num(f.e.r))
        if not p or p == 0 then return nil end
        base = f.b
    else
        return nil
    end
    local mn = TRIG_MN[base.name]
    if not mn or #base.args ~= 1 then return nil end
    return mn[1] * p, mn[2] * p, base.args[1]
end

-- 构造 base^k (k=0 为 1, k=1 原样) (base 节点, k integer -> node)
local function npow(base, k)
    if k == 0 then return ONE end
    if k == 1 then return base end
    return E.pow(base, E.num(k))
end

local sc_int
-- 递归计算 sin(U)^m cos(U)^n 的原函数 (m, n 可含负指数), 用 memo 记忆化
-- @param m integer sin 指数
-- @param n integer cos 指数
-- @param U table 角参数节点
-- @param memo table 记忆化表 (键为 "m:n")
-- @return table|nil 原函数节点; 指数过大或无法归约返回 nil
sc_int = function(m, n, U, memo)
    local key = m .. ":" .. n
    if memo[key] then return memo[key] end
    if math.abs(m) + math.abs(n) > 80 then return nil end
    local res
    -- 构造有理数 (a, b integer -> Rat)
    local function rr(a, b) return R.rat(a, b) end
    if m == 0 and n == 0 then
        res = U
    elseif m == 1 and n == 0 then
        res = E.neg(E.call("cos", U))
    elseif m == 0 and n == 1 then
        res = E.call("sin", U)
    elseif m == 1 and n == 1 then
        local S = E.call("sin", U)
        res = E.mul(E.rat(1, 2), E.pow(S, E.num(2)))
    elseif m + n == 0 then
        local S, C = E.call("sin", U), E.call("cos", U)
        if m == 1 then
            res = E.neg(ln_abs(C))
        elseif n == 1 then
            res = ln_abs(S)
        elseif m > 1 then
            -- tan^m
            local T = E.call("tan", U)
            local prev = sc_int(m - 2, -(m - 2), U, memo)
            if not prev then return nil end
            res = E.add(E.mul(E.num(rr(1, m - 1)), npow(T, m - 1)), E.neg(prev))
        else
            -- cot^n
            local Cc = E.call("cot", U)
            local nn = -m
            local prev = sc_int(-(nn - 2), nn - 2, U, memo)
            if not prev then return nil end
            res = E.add(E.neg(E.mul(E.num(rr(1, nn - 1)), npow(Cc, nn - 1))), E.neg(prev))
        end
    elseif m >= 2 then
        local S, C = E.call("sin", U), E.call("cos", U)
        local prev = sc_int(m - 2, n, U, memo); if not prev then return nil end
        local co = rr(1, m + n)
        local t1 = E.neg(E.mul(E.num(co), npow(S, m - 1), npow(C, n + 1)))
        local t2 = E.mul(E.num(rr(m - 1, m + n)), prev)
        res = E.add(t1, t2)
    elseif n >= 2 then
        local S, C = E.call("sin", U), E.call("cos", U)
        local prev = sc_int(m, n - 2, U, memo); if not prev then return nil end
        local t1 = E.mul(E.num(rr(1, m + n)), npow(S, m + 1), npow(C, n - 1))
        local t2 = E.mul(E.num(rr(n - 1, m + n)), prev)
        res = E.add(t1, t2)
    elseif m == 1 and n <= -1 then
        local C = E.call("cos", U)
        if n == -1 then
            res = E.neg(ln_abs(C))
        else
            res = E.mul(E.num(rr(-1, n + 1)), npow(C, n + 1))
        end
    elseif n == 1 and m <= -1 then
        local S = E.call("sin", U)
        if m == -1 then
            res = ln_abs(S)
        else
            res = E.mul(E.num(rr(1, m + 1)), npow(S, m + 1))
        end
    elseif n == 0 and m <= -1 then
        -- 纯 csc^|m|
        local S, C = E.call("sin", U), E.call("cos", U)
        if m == -1 then
            res = E.call("ln", E.call("abs", E.call("tan", E.mul(E.rat(1, 2), U))))
        elseif m == -2 then
            res = E.neg(E.call("cot", U))
        else
            local prev = sc_int(m + 2, 0, U, memo); if not prev then return nil end
            local t1 = E.mul(E.num(rr(1, m + 1)), C, npow(S, m + 1))
            local t2 = E.mul(E.num(rr(m + 2, m + 1)), prev)
            res = E.add(t1, t2)
        end
    elseif m == 0 and n <= -1 then
        -- 纯 sec^|n|
        local S = E.call("sin", U)
        local C = E.call("cos", U)
        if n == -1 then
            res = ln_abs(E.add(E.call("sec", U), E.call("tan", U)))
        elseif n == -2 then
            res = E.call("tan", U)
        else
            local prev = sc_int(0, n + 2, U, memo); if not prev then return nil end
            local t1 = E.mul(E.num(rr(-1, n + 1)), S, npow(C, n + 1))
            local t2 = E.mul(E.num(rr(n + 2, n + 1)), prev)
            res = E.add(t1, t2)
        end
    else
        return nil
    end
    if res ~= nil then memo[key] = res end
    return res
end

-- 尝试三角幂乘积积分 sin^m(u) cos^n(u) (同一线性角)
-- @param e table 被积表达式节点
-- @param xname string 积分变量名
-- @param xnode table 积分变量节点
-- @return table|nil 原函数节点; 不匹配返回 nil
local function try_trig_power(e, xname, xnode)
    local factors
    if e.k == "mul" then factors = e.args else factors = { e } end
    local m, n = 0, 0
    local arg = nil
    for _, f in ipairs(factors) do
        local dm, dn, a = trig_factor(f)
        if not dm then return nil end
        if arg == nil then arg = a
        elseif Nd.key(a) ~= Nd.key(arg) then return nil end
        m = m + dm; n = n + dn
    end
    if arg == nil then return nil end
    if math.abs(m) + math.abs(n) > 80 or (m == 0 and n == 0) then return nil end
    local a, b = linear_decomp(arg, xname)
    if not a then return nil end
    local F = sc_int(m, n, arg, {})
    if not F then return nil end
    return div_const(F, a)
end

------------------------------------------------------------------------------
-- 7. 分部积分
------------------------------------------------------------------------------
-- 判断函数名是否属于对数/反三角/反双曲类 (name -> boolean)
local function is_loginv_name(nm)
    return nm == "ln" or nm == "log10" or nm == "atan" or nm == "asin" or nm == "acos"
        or nm == "asinh" or nm == "acosh" or nm == "atanh"
end

-- 对乘积因子分类, 供分部积分选择 u 与 dv
-- @param f table 因子节点
-- @param xname string 积分变量名
-- @return string "exp" / "simple" / "loginv" / "logother" / "other"
local function classify_factor(f, xname)
    if f.k == "call" and #f.args == 1 then
        local a = linear_decomp(f.args[1], xname)
        if a then
            local nm = f.name
            if nm == "exp" then return "exp" end
            if nm == "sin" or nm == "cos" or nm == "sinh" or nm == "cosh" then return "simple" end
            if is_loginv_name(nm) then return "loginv" end
        elseif is_loginv_name(f.name) and depends(f.args[1], xname) then
            return "logother"
        end
    end
    return "other"
end

-- 线性角函数的原函数 (仅 exp/sin/cos/sinh/cosh 族)
-- @param F table 线性角函数或 常数*线性角函数 节点 (仅 exp/sin/cos/sinh/cosh 族)
-- @param xname string 积分变量名
-- @return table|nil 原函数节点; 不匹配返回 nil
local function anti_lin(F, xname)
    local callpart, others
    if F.k == "call" then
        callpart = F
    elseif F.k == "mul" then
        others = {}
        for _, f in ipairs(F.args) do
            if f.k == "call" then
                if callpart then return nil end
                callpart = f
            elseif depends(f, xname) then
                return nil
            else
                others[#others + 1] = f
            end
        end
        if not callpart then return nil end
    else
        return nil
    end
    if #callpart.args ~= 1 then return nil end
    local a = linear_decomp(callpart.args[1], xname)
    if not a then return nil end
    local u = callpart.args[1]
    local name = callpart.name
    local G
    if name == "exp" then G = E.call("exp", u)
    elseif name == "sin" then G = E.neg(E.call("cos", u))
    elseif name == "cos" then G = E.call("sin", u)
    elseif name == "sinh" then G = E.call("cosh", u)
    elseif name == "cosh" then G = E.call("sinh", u)
    else return nil end
    G = div_const(G, a)
    if G == nil then return nil end
    if others and #others > 0 then G = E.mul(smul(others), G) end
    return G
end

-- 节点系数多项式积分 (系数为与 x 无关的节点)
-- @param cs table 系数节点数组 (cs[i] 为 x^(i-1) 的系数)
-- @param xnode table 积分变量节点
-- @return table 原函数节点
local function pinteg_nodes(cs, xnode)
    local terms = {}
    for i = 1, #cs do
        local c = cs[i]
        local k = i
        if not E.is_zero(c) then
            local pw = (k == 1) and xnode or E.pow(xnode, E.num(k))
            terms[#terms + 1] = E.mul(c, E.num(R.rat(1, k)), pw)
        end
    end
    return sadd(terms)
end

-- 单项式分解: e = c * x^k (c 与 x 无关节点, k 任意整数); 失败 nil
-- @param e table 单项式表达式节点
-- @param xname string 积分变量名
-- @return table|nil, integer|nil 常数因子节点 c 与次数 k; 非单项式返回 nil
local function monomial_decomp(e, xname)
    local k, c = 0, ONE
    -- 吸收一个因子到 c 或 k (f 节点 -> boolean 是否成功)
    local function take(f)
        if f.k == "sym" and f.name == xname then k = k + 1; return true end
        if f.k == "pow" and f.b.k == "sym" and f.b.name == xname and f.e.k == "num" and R.is_int(f.e.r) then
            local ei = N.I.to_int(R.num(f.e.r))
            if not ei then return false end
            k = k + ei; return true
        end
        if depends(f, xname) then return false end
        c = E.mul(c, f); return true
    end
    if e.k == "mul" then
        for _, f in ipairs(e.args) do if not take(f) then return nil end end
    else
        if not take(e) then return nil end
    end
    if k == 0 and Nd.key(c) == Nd.key(e) then return nil end
    return c, k
end

-- 指向主积分函数的引用 (稍后赋值)
local integ

-- exp(线性)*ln(线性), sin/cos(线性)*ln(线性), 以及 P(x)*exp(a*x+b)*ln(x)
-- @param e table 被积表达式节点
-- @param xname string 积分变量名
-- @param xnode table 积分变量节点
-- @return table|nil 原函数节点; 不匹配返回 nil
local function try_special_log(e, xname, xnode)
    if e.k ~= "mul" then return nil end
    local logf, expf, trigf, rest = nil, nil, nil, {}
    for _, f in ipairs(e.args) do
        if f.k == "call" and (f.name == "ln" or f.name == "log") and #f.args == 1 and not logf then
            logf = f
        elseif f.k == "call" and f.name == "exp" and #f.args == 1 and not expf then
            expf = f
        elseif f.k == "call" and (f.name == "sin" or f.name == "cos") and #f.args == 1 and not trigf then
            trigf = f
        else
            rest[#rest + 1] = f
        end
    end
    if not logf or (not expf and not trigf) or (expf and trigf) then return nil end
    local c, d = linear_decomp(logf.args[1], xname)
    if not c or E.is_zero(c) then return nil end
    local a, b
    if expf then
        a, b = linear_decomp(expf.args[1], xname)
    else
        a, b = linear_decomp(trigf.args[1], xname)
    end
    if not a or E.is_zero(a) then return nil end
    local Pnode = (#rest == 0) and ONE or smul(rest)
    local un = E.call("ln", logf.args[1])
    -- 多项式 P(x)*exp(a*x+b)*ln(x) (a 为有理数, P 有理系数)
    if expf and Nd.key(logf.args[1]) == Nd.key(xnode) then
        local okp, cs = pcall(poly_coeffs, Pnode, xname)
        if okp and cs and #cs >= 1 and #cs <= 15 then
            local cr = {}
            local allnum = true
            for i = 1, #cs do
                if cs[i].k ~= "num" then allnum = false; break end
                cr[i] = cs[i].r
            end
            if allnum and a.k == "num" and not R.is_zero(a.r) then
                local ar = a.r
                local n = #cr - 1
                local q = {}
                for k = n, 0, -1 do
                    local rhs = cr[k + 1]
                    if k < n then
                        rhs = R.sub(rhs, R.mul(R.rat(k + 1, 1), q[k + 2]))
                    end
                    q[k + 1] = R.div(rhs, ar)
                end
                -- 有理系数数组转多项式节点 (coefs 数组 -> node)
                local function build_poly(coefs)
                    local terms = {}
                    for k = 0, #coefs - 1 do
                        local ck = coefs[k + 1]
                        if not R.is_zero(ck) and k >= 0 then
                            local pw = (k == 0) and ONE or E.pow(xnode, E.num(k))
                            terms[#terms + 1] = E.mul(E.num(ck), pw)
                        end
                    end
                    return sadd(terms)
                end
                local Qnode = build_poly(q)
                -- Q = x*S + r
                local r = q[1]
                local S = {}
                for k = 1, n do S[k] = q[k + 1] end
                local T = {}
                if #S > 0 then
                    local m = #S - 1
                    for k = m, 0, -1 do
                        local rhs = S[k + 1]
                        if k < m then rhs = R.sub(rhs, R.mul(R.rat(k + 1, 1), T[k + 2])) end
                        T[k + 1] = R.div(rhs, ar)
                    end
                end
                local eab = E.call("exp", E.add(E.mul(a, xnode), b))
                local res = E.mul(eab, Qnode, un)
                local sub = ZERO
                if #T > 0 then sub = E.add(sub, E.mul(eab, build_poly(T))) end
                if not R.is_zero(r) then
                    sub = E.add(sub, E.mul(E.num(r), E.call("exp", b), E.call("ei", E.mul(a, xnode))))
                end
                res = E.sub(res, sub)
                return res
            elseif allnum then
                -- 符号 a: 节点系数的多项式递推
                local n = #cr - 1
                local q = {}
                for k = n, 0, -1 do
                    local rhs = E.num(cr[k + 1])
                    if k < n then rhs = E.sub(rhs, E.mul(E.num(k + 1), q[k + 2])) end
                    q[k + 1] = E.div(rhs, a)
                end
                -- 节点系数数组转多项式节点 (coefs 数组 -> node)
                local function build_poly_nodes(coefs)
                    local terms = {}
                    for k = 0, #coefs - 1 do
                        local ck = coefs[k + 1]
                        if ck ~= nil and not E.is_zero(ck) then
                            local pw = (k == 0) and ONE or E.pow(xnode, E.num(k))
                            terms[#terms + 1] = E.mul(ck, pw)
                        end
                    end
                    return sadd(terms)
                end
                local Qnode = build_poly_nodes(q)
                local r = q[1]
                local S = {}
                for k = 1, n do S[k] = q[k + 1] end
                local T = {}
                if #S > 0 then
                    local m = #S - 1
                    for k = m, 0, -1 do
                        local rhs = S[k + 1]
                        if k < m then rhs = E.sub(rhs, E.mul(E.num(k + 1), T[k + 2])) end
                        T[k + 1] = E.div(rhs, a)
                    end
                end
                local eab = E.call("exp", E.add(E.mul(a, xnode), b))
                local res = E.mul(eab, Qnode, un)
                local sub = ZERO
                if #T > 0 then sub = E.add(sub, E.mul(eab, build_poly_nodes(T))) end
                if not E.is_zero(r) then
                    sub = E.add(sub, E.mul(r, E.call("exp", b), E.call("ei", E.mul(a, xnode))))
                end
                return E.sub(res, sub)
            end
        end
        if depends(Pnode, xname) then return nil end
    elseif depends(Pnode, xname) then
        return nil
    end
    -- 一般线性角: 常数倍
    local w = E.mul(a, xnode)
    -- w_arg = a*x + a*d/c; phi = b - a*d/c
    local adc = E.div(E.mul(a, d), c)
    local warg = E.add(w, adc)
    local phi = E.sub(b, adc)
    local res
    if expf then
        local eab = E.call("exp", E.add(w, b))
        res = E.sub(E.div(E.mul(eab, un), a),
            E.div(E.mul(E.call("exp", phi), E.call("ei", warg)), a))
    elseif trigf.name == "sin" then
        local u = trigf.args[1]
        local term1 = E.mul(E.neg(E.div(E.call("cos", u), a)), un)
        local cphi, sphi = E.call("cos", phi), E.call("sin", phi)
        local inner = E.sub(
            E.mul(cphi, E.call("ci", warg)),
            E.mul(sphi, E.call("si", warg)))
        res = E.add(term1, E.div(inner, a))
    else
        local u = trigf.args[1]
        local term1 = E.mul(E.div(E.call("sin", u), a), un)
        local cphi, sphi = E.call("cos", phi), E.call("sin", phi)
        local inner = E.add(
            E.mul(cphi, E.call("si", warg)),
            E.mul(sphi, E.call("ci", warg)))
        res = E.sub(term1, E.div(inner, a))
    end
    if not E.is_one(Pnode) then res = E.mul(Pnode, res) end
    return res
end

-- 尝试分部积分: P(x)*f(x)、P(x)*L(x)^k、exp*trig 等情形
-- @param e table 被积表达式节点
-- @param xname string 积分变量名
-- @param xnode table 积分变量节点
-- @param depth integer 当前递归深度
-- @return table|nil 原函数节点; 不匹配返回 nil
local function try_by_parts(e, xname, xnode, depth)
    local factors
    if e.k == "mul" then factors = e.args else factors = { e } end
    local exps, simples, logins, logpows, rest = {}, {}, {}, {}, {}
    local logothers = {}
    for _, f in ipairs(factors) do
        local kind = classify_factor(f, xname)
        if kind == "exp" then exps[#exps + 1] = f
        elseif kind == "simple" then simples[#simples + 1] = f
        elseif kind == "loginv" then logins[#logins + 1] = f
        elseif kind == "logother" then logothers[#logothers + 1] = f
        else
            -- ln(x)^k / atan(x)^k 等 (k>=2 整数)
            local handled = false
            if f.k == "pow" and f.e.k == "num" and R.is_int(f.e.r) and f.b.k == "call" then
                local ei = N.I.to_int(R.num(f.e.r))
                if ei and ei >= 2 and ei <= 12 and classify_factor(f.b, xname) == "loginv" then
                    logpows[#logpows + 1] = { base = f.b, k = ei }
                    handled = true
                end
            end
            if not handled then rest[#rest + 1] = f end
        end
    end
    -- 合并 exp(线性)
    local expnode = nil
    if #exps > 0 then
        local asum, bsum = ZERO, ZERO
        local ok = true
        for _, f in ipairs(exps) do
            local a, b = linear_decomp(f.args[1], xname)
            if not a then ok = false; break end
            asum = E.add(asum, a); bsum = E.add(bsum, b)
        end
        if ok then
            if E.is_zero(asum) then
                rest[#rest + 1] = E.call("exp", bsum)
            else
                expnode = E.call("exp", E.add(E.mul(asum, xnode), bsum))
            end
        else
            for _, f in ipairs(exps) do rest[#rest + 1] = f end
        end
    end
    local total = (expnode and 1 or 0) + #simples + #logins + #logpows + #logothers
    local Pnode = (#rest == 0) and ONE or smul(rest)

    -- 情形 A: P(x) * f(x), f 为 exp/sin/cos/sinh/cosh(线性)
    if total == 1 and (expnode or #simples == 1) then
        local f = expnode or simples[1]
        local pc = poly_coeffs(Pnode, xname)
        if not pc then return nil end
        local deg = #pc - 1
        if deg < 0 then return nil end
        local res = nil
        local Pk = Pnode
        local Fk = anti_lin(f, xname)
        if Fk == nil then return nil end
        for k = 0, deg do
            local term = E.mul(Pk, Fk)
            if k % 2 == 1 then term = E.neg(term) end
            if res == nil then res = term else res = E.add(res, term) end
            if k < deg then
                Pk = diff(Pk, xname); if Pk == nil then return nil end
                Fk = anti_lin(Fk, xname); if Fk == nil then return nil end
            end
        end
        return res
    end

    -- 情形 B: P(x) * L(x)^k, L 为 ln/反三角/反双曲 (线性或一般, 导数有理时); k=1 或 pow 形式
    if total == 1 and (#logins == 1 or #logpows == 1 or #logothers == 1) and #simples == 0 and not expnode then
        local L, kk
        if #logins == 1 then L = logins[1]; kk = 1
        elseif #logpows == 1 then L = logpows[1].base; kk = logpows[1].k
        else L = logothers[1]; kk = 1 end
        local pc = poly_coeffs(Pnode, xname)
        local Q
        if pc then
            Q = pinteg_nodes(pc, xnode)
        else
            -- 单项式因子 (含负幂): c*x^k -> c/(k+1) x^(k+1), k≠-1
            local mc, mk = monomial_decomp(Pnode, xname)
            if not mc or mk == -1 or mk < -4 or mk > 12 then return nil end
            Q = E.mul(mc, E.num(R.rat(1, mk + 1)), E.pow(xnode, E.num(mk + 1)))
        end
        local Lp = diff(L, xname); if Lp == nil then return nil end
        local Lk
        if kk == 1 then Lk = L else Lk = E.pow(L, E.num(kk)) end
        local remarg
        if kk == 1 then
            remarg = E.mul(Q, Lp)
        else
            remarg = E.mul(Q, E.num(kk), E.pow(L, E.num(kk - 1)), Lp)
        end
        if E.is_zero(remarg) then return E.mul(Q, Lk) end
        local rem = integ(remarg, xname, depth + 1)
        if rem == nil then return nil end
        return E.sub(E.mul(Q, Lk), rem)
    end

    -- 情形 C: exp(线性) * sin/cos/sinh/cosh(线性)
    if expnode and #simples == 1 and #logins == 0 then
        local s = simples[1]
        if depends(Pnode, xname) then return nil end -- 多项式因子不支持
        local earg = expnode.args[1]
        local sarg = s.args[1]
        local a = linear_decomp(earg, xname)
        local c = linear_decomp(sarg, xname)
        if not a or not c then return nil end
        local res
        if s.name == "sin" or s.name == "cos" then
            local eu = E.call("exp", earg)
            local sv, cv = E.call("sin", sarg), E.call("cos", sarg)
            local denom = E.add(E.mul(a, a), E.mul(c, c))
            local num
            if s.name == "sin" then
                num = E.mul(eu, E.sub(E.mul(a, sv), E.mul(c, cv)))
            else
                num = E.mul(eu, E.add(E.mul(a, cv), E.mul(c, sv)))
            end
            res = E.div(num, denom)
        elseif s.name == "sinh" or s.name == "cosh" then
            local a1, b1 = linear_decomp(earg, xname)
            local a2, b2 = linear_decomp(sarg, xname)
            if not a1 or not a2 then return nil end
            -- 计算 exp(argnode) 关于 x 的原函数 (argnode 节点 -> node)
            local function Iexp(argnode)
                local aa, bb = linear_decomp(argnode, xname)
                if not aa or E.is_zero(aa) then
                    return E.mul(E.call("exp", argnode), xnode)
                end
                return div_const(E.call("exp", argnode), aa)
            end
            local argp = E.add(E.mul(E.add(a1, a2), xnode), E.add(b1, b2))
            local argm = E.add(E.mul(E.sub(a1, a2), xnode), E.sub(b1, b2))
            if s.name == "sinh" then
                res = E.mul(E.rat(1, 2), E.sub(Iexp(argp), Iexp(argm)))
            else
                res = E.mul(E.rat(1, 2), E.add(Iexp(argp), Iexp(argm)))
            end
        else
            return nil
        end
        if not E.is_one(Pnode) then res = E.mul(Pnode, res) end
        return res
    end
    return nil
end

-- 多个 (≥2) 不同线性角的 sin/cos 乘积 -> 反复积化和差
-- @param e table 被积表达式节点 (2~5 个 sin/cos 因子之积)
-- @param xname string 积分变量名
-- @param xnode table 积分变量节点
-- @param depth integer 当前递归深度
-- @return table|nil 原函数节点; 因子不满足条件或项数爆炸返回 nil
local function try_trig_product(e, xname, xnode, depth)
    if e.k ~= "mul" or #e.args < 2 or #e.args > 5 then return nil end
    local factors = {}
    for _, f in ipairs(e.args) do
        if f.k ~= "call" or #f.args ~= 1 then return nil end
        if f.name ~= "sin" and f.name ~= "cos" then return nil end
        if not linear_decomp(f.args[1], xname) then return nil end
        factors[#factors + 1] = f
    end
    -- 对两个 sin/cos 因子使用积化和差
    -- @param f1 table 第一个 sin/cos 调用节点
    -- @param f2 table 第二个 sin/cos 调用节点
    -- @return table { {系数 Rat, 节点}, ... } 展开后的两项
    local function combine(f1, f2)
        local n1, n2 = f1.name, f2.name
        local A, B = f1.args[1], f2.args[1]
        local ApB = E.add(A, B); local AmB = E.sub(A, B)
        local half = R.rat(1, 2)
        if n1 == "sin" and n2 == "sin" then
            return { { half, E.call("cos", AmB) }, { R.neg(half), E.call("cos", ApB) } }
        elseif n1 == "cos" and n2 == "cos" then
            return { { half, E.call("cos", AmB) }, { half, E.call("cos", ApB) } }
        elseif n1 == "sin" and n2 == "cos" then
            return { { half, E.call("sin", ApB) }, { half, E.call("sin", AmB) } }
        else
            return { { half, E.call("sin", ApB) }, { R.neg(half), E.call("sin", AmB) } }
        end
    end
    local terms = { { R.rat(1, 1), factors[1] } }
    for i = 2, #factors do
        local g = factors[i]
        local nt = {}
        for _, t in ipairs(terms) do
            for _, pr in ipairs(combine(t[2], g)) do
                nt[#nt + 1] = { R.mul(t[1], pr[1]), pr[2] }
                if #nt > 16 then return nil end
            end
        end
        terms = nt
    end
    local parts = {}
    for _, t in ipairs(terms) do
        local r = integ(E.mul(E.num(t[1]), t[2]), xname, depth + 1)
        if r == nil then return nil end
        parts[#parts + 1] = r
    end
    return sadd(parts)
end

------------------------------------------------------------------------------
-- 8. u-换元: 寻找 u 使 e = h(u) * u'
------------------------------------------------------------------------------
-- 收集表达式中可作为换元 u 的候选子节点 (call/pow/add/mul, 按节点大小降序)
-- @param e table 表达式节点
-- @param xname string 积分变量名
-- @return table 去重后的候选节点数组
local function collect_candidates(e, xname)
    local cands = {}
    local seen = {}
    -- 深度优先收集子节点 (n 节点 -> 无返回)
    local function walk(n)
        if type(n) ~= "table" or n.k == nil then return end
        if depends(n, xname) and (n.k == "call" or n.k == "pow" or n.k == "add" or n.k == "mul") then
            local k = Nd.key(n)
            if not seen[k] then
                seen[k] = true
                cands[#cands + 1] = n
            end
        end
        for _, c in ipairs(Nd.children(n)) do walk(c) end
    end
    for _, c in ipairs(Nd.children(e)) do walk(c) end
    table.sort(cands, function(a, b) return Nd.size(a) > Nd.size(b) end)
    return cands
end

-- 结构商: 尝试通过消去公因子得到 e/du 的商 (绕开核心除法对 exp 等的不化简)
-- @param e table 被积表达式节点
-- @param du table 候选换元 u 的导数节点
-- @return table|nil 商节点 e/du; 无法结构消去时返回 nil
local function quotient_cancel(e, du)
    if Nd.key(e) == Nd.key(du) then return ONE end
    local c = ONE
    local dfac = du
    if du.k == "mul" then
        local nonnum = {}
        for _, f in ipairs(du.args) do
            if f.k == "num" then c = E.mul(c, f) else nonnum[#nonnum + 1] = f end
        end
        if #nonnum ~= 1 then return nil end
        dfac = nonnum[1]
    end
    if c.k ~= "num" or R.is_zero(c.r) then return nil end
    -- 按数值因子 c 的倒数缩放节点 h (h 节点 -> node)
    local function scale(h)
        if R.is_one(c.r) then return h end
        return E.mul(E.num(R.inv(c.r)), h)
    end
    if Nd.key(e) == Nd.key(dfac) then return scale(ONE) end
    if e.k == "mul" then
        for i, f in ipairs(e.args) do
            if Nd.key(f) == Nd.key(dfac) then
                local rest = {}
                for j, a in ipairs(e.args) do if j ~= i then rest[#rest + 1] = a end end
                return scale(smul(rest))
            end
        end
        -- exp(a2)/exp(a1) = exp(a2 - a1)
        if dfac.k == "call" and dfac.name == "exp" and #dfac.args == 1 then
            for i, f in ipairs(e.args) do
                if f.k == "call" and f.name == "exp" and #f.args == 1 then
                    local rest = {}
                    for j, a in ipairs(e.args) do if j ~= i then rest[#rest + 1] = a end end
                    local expq = E.call("exp", E.sub(f.args[1], dfac.args[1]))
                    local q = E.mul(smul(rest), expq)
                    return scale(q)
                end
            end
        end
    end
    return nil
end

-- 生成与表达式自由符号不冲突的新符号名 (e 节点, base 前缀 -> string)
local function fresh_name(e, base)
    local syms = Nd.free_symbols(e)
    local nm = base
    local i = 0
    while syms[nm] do i = i + 1; nm = base .. tostring(i) end
    return nm
end

-- 尝试 u-换元: 寻找 u 使 e = h(u) * u' 并递归积分
-- @param e table 被积表达式节点
-- @param xname string 积分变量名
-- @param xnode table 积分变量节点
-- @param depth integer 当前递归深度
-- @return table|nil 原函数节点; 未找到合适换元返回 nil
local function try_subst(e, xname, xnode, depth)
    if depth > 5 then return nil end
    local cands = collect_candidates(e, xname)
    local tried = 0
    for _, u in ipairs(cands) do
        if tried >= 10 then break end
        local ukey = Nd.key(u)
        if ukey ~= Nd.key(e) then
            local du = diff(u, xname)
            if du ~= nil and not E.is_zero(du) and not has_numeric_radical(du) then
                tried = tried + 1
                local tname0 = fresh_name(e, "t")
                local tname = tname0 .. "v"
                while Nd.free_symbols(e)[tname] do tname = tname .. "x" end
                local tnode = E.sym(tname)
                -- 方案1: h = e/du (结构消去公因子), 再把 u 换成 t
                local h = quotient_cancel(e, du)
                if h == nil then h = E.div(e, du) end
                local Gt = nil
                if h ~= nil then
                    local ht = E.replace(h, u, tnode)
                    if ht ~= nil and not depends(ht, xname) then
                        Gt = integ(ht, tname, depth + 1)
                    end
                end
                -- 方案2: 先把 e 与 du 中的 u 都换成 t, 若都不再含 x 则直接相除
                if Gt == nil then
                    local et = E.replace(e, u, tnode)
                    if et ~= nil and not depends(et, xname) then
                        local dut = E.replace(du, u, tnode)
                        if dut ~= nil and not depends(dut, xname) then
                            local h2 = quotient_cancel(et, dut)
                            if h2 == nil then h2 = E.div(et, dut) end
                            if h2 ~= nil and not has_numeric_radical(dut) then
                                Gt = integ(h2, tname, depth + 1)
                            end
                        end
                    end
                end
                if Gt ~= nil then
                    local res = E.replace(Gt, tnode, u)
                    if res ~= nil and not depends(res, tname) then
                        return res
                    end
                end
            end
        end
    end
    return nil
end

-- 乘积展开回退
-- @param e table 被积表达式节点
-- @param xname string 积分变量名
-- @param xnode table 积分变量节点
-- @param depth integer 当前递归深度
-- @return table|nil 原函数节点; 展开无变化或某项失败返回 nil
local function try_expand_fallback(e, xname, xnode, depth)
    local ex = expand_node(e)
    if ex == nil or Nd.key(ex) == Nd.key(e) then return nil end
    if ex.k ~= "add" then return nil end
    local parts = {}
    for _, t in ipairs(ex.args) do
        if Nd.key(t) == Nd.key(e) then return nil end
        local r = integ(t, xname, depth + 1)
        if r == nil then return nil end
        parts[#parts + 1] = r
    end
    return sadd(parts)
end

------------------------------------------------------------------------------
-- 8.5 扩展: 三角有理式 (万能代换 t=tan(u/2)) / 指数有理式 / 欧拉代换 /
--     线性分式根式 / 双曲幂 / 符号参数有理性
------------------------------------------------------------------------------
-- 按 key 替换若干子节点 (一次性, 不化简)
-- @param e table 表达式节点
-- @param map table 以 Nd.key 为键的替换表
-- @return table|nil 替换后的节点; 替换失败返回 nil
local function sub_map(e, map)
    -- 按键查找替换节点 (n 节点 -> node|nil)
    local function f(n)
        local r = map[Nd.key(n)]
        if r ~= nil then return r end
        return nil
    end
    local ok, r = pcall(Nd.subs_raw, e, f)
    if ok then return r end
    return nil
end

-- 对关于 tname 的有理函数节点积分 (先约去公因式, 失败时对二次分母回退)
-- @param expr table 表达式节点
-- @param tname string 积分变量名
-- @return table|nil 原函数节点; 非有理函数或积分失败返回 nil
local function rat_integrate_node(expr, tname)
    local tnode = E.sym(tname)
    local p, q = node_to_ratpoly(expr, tname)
    if not p then return nil end
    local g = pgcd(p, q)
    if pdeg(g) > 0 then
        p = pdiv_exact(p, g); q = pdiv_exact(q, g)
        if not p or not q then return nil end
    end
    local ok, res = pcall(rational_integrate, p, q, tnode, tname)
    if ok and res ~= nil then return res end
    -- 回退: 分母为不可约二次式时按 Q'/Q + 1/Q 分解
    if pdeg(q) == 2 then
        local lead = q[#q]
        q = pmonic(q); p = pscale(p, R.inv(lead))
        local poly = ZERO
        if pdeg(p) >= 2 then
            local quo, rem = pdivmod(p, q)
            poly = pinteg_rat(quo, tnode); p = rem
        end
        local b, c = pcoef(q, 1), pcoef(q, 0)
        local p4, p0 = pcoef(p, 1), pcoef(p, 0)
        local qnode = E.add(E.pow(tnode, E.num(2)), E.mul(E.num(b), tnode), E.num(c))
        local invnode = E.pow(qnode, E.num(R.neg_one))
        local okq, J = pcall(try_recip_quad, invnode, tname, tnode)
        if okq and J then
            local F = E.mul(E.num(R.mul(R.rat(1, 2), p4)), ln_abs(qnode))
            local alpha = R.sub(p0, R.mul(R.rat(1, 2), R.mul(p4, b)))
            F = E.add(F, E.mul(E.num(alpha), J))
            return E.add(poly, F)
        end
    end
    return nil
end

-- 在表达式树中收集满足 pred 的节点
-- @param e table 表达式节点
-- @param pred function 节点谓词 (n 节点 -> boolean)
-- @return table 满足条件的去重节点数组 (按 Nd.key 去重)
local function collect_nodes(e, pred)
    local out, seen = {}, {}
    -- 深度优先遍历并收集 (n 节点 -> 无返回)
    local function walk(n)
        if type(n) ~= "table" or n.k == nil then return end
        if pred(n) then
            local k = Nd.key(n)
            if not seen[k] then seen[k] = true; out[#out + 1] = n end
        end
        for _, c in ipairs(Nd.children(n)) do walk(c) end
    end
    walk(e)
    return out
end

-- 万能代换支持的三角函数名集合
local TRIG_RAT_NAMES = { sin = true, cos = true, tan = true, cot = true, sec = true, csc = true }

-- 万能代换核心: e 的所有三角调用均为同一角 U (dU/dx = a_rat 数值)
-- @param e table 被积表达式节点
-- @param U table 统一的三角角参数节点
-- @param a_rat Rat 角参数对 x 的导数 dU/dx
-- @param xname string 积分变量名
-- @return table|nil 原函数节点; 角度不一致或回代失败返回 nil
local function trig_rat_core(e, U, a_rat, xname)
    local calls = collect_nodes(e, function(n)
        return n.k == "call" and TRIG_RAT_NAMES[n.name] and #n.args == 1
    end)
    if #calls == 0 then return nil end
    local names = {}
    for _, c in ipairs(calls) do
        if Nd.key(c.args[1]) ~= Nd.key(U) then return nil end
        names[c.name] = true
    end
    local tname = fresh_name(e, "t")
    local tnode = E.sym(tname)
    local T2 = E.mul(E.num(R.rat(2, 1)), tnode)
    local t2 = E.pow(tnode, E.num(2))
    local D = E.add(ONE, t2)
    local Dm = E.sub(ONE, t2)
    local reps = {
        sin = E.div(T2, D), cos = E.div(Dm, D),
        tan = E.div(T2, Dm), cot = E.div(Dm, T2),
        sec = E.div(D, Dm), csc = E.div(D, T2),
    }
    local map = {}
    for nm in pairs(names) do
        map[Nd.key(E.call(nm, U))] = reps[nm]
    end
    local e1 = sub_map(e, map)
    if e1 == nil then return nil end
    if depends(e1, xname) then return nil end
    -- dx = 2/(a*(1+t^2)) dt
    local w = E.div(E.num(R.div(R.rat(2, 1), a_rat)), D)
    local expr = E.mul(e1, w)
    local Gt = rat_integrate_node(expr, tname)
    if Gt == nil then return nil end
    local tback = E.call("tan", E.mul(E.rat(1, 2), U))
    return E.replace(Gt, tnode, tback)
end

-- 多倍角/半角展开: 将 sin/cos/tan...(a_i*x+b_i) (a_i 为有理数) 统一成
-- 同角 U = base*x 的 sin(U), cos(U) 有理式
-- @param e table 被积表达式节点
-- @param xname string 积分变量名
-- @param xnode table 积分变量节点
-- @return table|nil, table|nil, table|nil 展开后节点 e2、公共角 U、公共角系数 base; 失败返回 nil
local function expand_trig_common(e, xname, xnode)
    local calls = collect_nodes(e, function(n)
        return n.k == "call" and TRIG_RAT_NAMES[n.name] and #n.args == 1
    end)
    if #calls == 0 then return nil end
    local angles = {}
    local L = 1
    -- 整数最大公约数 (a, b integer -> integer)
    local function gcd(a, b) while b ~= 0 do a, b = b, a % b end return a end
    for i, c in ipairs(calls) do
        local a, b = linear_decomp(c.args[1], xname)
        if not a or a.k ~= "num" or R.is_zero(a.r) then return nil end
        local an = N.I.to_int(R.num(a.r))
        local ad = N.I.to_int(R.den(a.r))
        if not an or not ad then return nil end
        angles[i] = { a = a.r, an = an, ad = ad, b = b, name = c.name }
        L = L // gcd(L, ad) * ad
        if L > 1000 then return nil end
    end
    local Ns, g = {}, 0
    for i, ag in ipairs(angles) do
        local v = ag.an * (L // ag.ad)
        Ns[i] = v
        local av = v < 0 and -v or v
        g = gcd(g, av)
    end
    if g == 0 then return nil end
    local base = R.rat(g, L)
    local U
    if R.is_one(base) then U = xnode else U = E.mul(E.num(base), xnode) end
    local S = E.call("sin", U)
    local C = E.call("cos", U)
    -- 用倍角递推求 sin(nU), cos(nU) 的节点表示
    -- @param n integer 倍数 (可负, |n| <= 24)
    -- @return table|nil, table|nil sin(nU) 与 cos(nU) 节点; 超出范围返回 nil, nil
    local function sin_cos_n(n)
        if n == 0 then return ZERO, ONE end
        if n < 0 then
            local sn, cn = sin_cos_n(-n)
            return E.neg(sn), cn
        end
        if n > 24 then return nil, nil end
        local sn, cn = S, C
        for _ = 2, n do
            local sn2 = E.add(E.mul(sn, C), E.mul(cn, S))
            local cn2 = E.sub(E.mul(cn, C), E.mul(sn, S))
            sn, cn = sn2, cn2
        end
        return sn, cn
    end
    local map = {}
    for i, c in ipairs(calls) do
        local ag = angles[i]
        local n = Ns[i] // g
        if n > 24 or n < -24 then return nil end
        local sn, cn = sin_cos_n(n)
        if not sn then return nil end
        local sinv, cosv
        if ag.b == nil or (ag.b.k == "num" and R.is_zero(ag.b.r)) then
            sinv, cosv = sn, cn
        else
            local cb, sb = E.call("cos", ag.b), E.call("sin", ag.b)
            sinv = E.add(E.mul(sn, cb), E.mul(cn, sb))
            cosv = E.sub(E.mul(cn, cb), E.mul(sn, sb))
        end
        local repl
        local nm = c.name
        if nm == "sin" then repl = sinv
        elseif nm == "cos" then repl = cosv
        elseif nm == "tan" then repl = E.div(sinv, cosv)
        elseif nm == "cot" then repl = E.div(cosv, sinv)
        elseif nm == "sec" then repl = E.div(ONE, cosv)
        else repl = E.div(ONE, sinv) end
        map[Nd.key(c)] = repl
    end
    local e2 = sub_map(e, map)
    if e2 == nil then return nil end
    return e2, U, base
end

-- 判断节点是否为单个已收录三角函数的调用 (n 节点 -> boolean)
local function pure_call(n)
    return n and n.k == "call" and TRIG_RAT_NAMES[n.name] and #n.args == 1
end

-- 纯 sin/cos 的乘积式(无分母、无其它函数): 交给积化和差(try_trig_product)更干净,
-- 不走万能代换(否则定积分端点出现 tan(pi/2) 之类未化简项)
-- @param e table 表达式节点
-- @return boolean 是纯 sin/cos 乘积式返回 true
local function is_pure_trig_product(e)
    if e.k == "num" then return true end
    if pure_call(e) then return true end
    if e.k == "pow" then
        local kids = Nd.children(e)
        return #kids == 2 and pure_call(kids[1])
    end
    if e.k == "neg" then return is_pure_trig_product(e.args[1]) end
    if e.k == "mul" then
        for _, f in ipairs(Nd.children(e)) do
            if not is_pure_trig_product(f) then return false end
        end
        return true
    end
    return false
end

-- 三角有理式: 先尝试同一线性角; 若含多倍角, 展开为同角后万能代换 t=tan(u/2)
-- @param e table 被积表达式节点
-- @param xname string 积分变量名
-- @param xnode table 积分变量节点
-- @return table|nil 原函数节点; 失败返回 nil
local function try_trig_rational(e, xname, xnode)
    local calls = collect_nodes(e, function(n)
        return n.k == "call" and TRIG_RAT_NAMES[n.name] and #n.args == 1
    end)
    if #calls == 0 then return nil end
    local U, a1, same = nil, nil, true
    for _, c in ipairs(calls) do
        local a, b = linear_decomp(c.args[1], xname)
        if not a or a.k ~= "num" or R.is_zero(a.r) then same = false; break end
        if U == nil then U = c.args[1]; a1 = a
        elseif Nd.key(c.args[1]) ~= Nd.key(U) then same = false; break end
    end
    if same then
        return trig_rat_core(e, U, a1.r, xname)
    end
    if is_pure_trig_product(e) then return nil end
    local ok, e2, U2, base = pcall(expand_trig_common, e, xname, xnode)
    if not ok or not e2 then return nil end
    return trig_rat_core(e2, U2, base, xname)
end

-- 指数有理式: 所有 exp(c_i*x) 化为 t^(k_i), t = exp(a*x); 再有理积分
-- @param e table 被积表达式节点
-- @param xname string 积分变量名
-- @param xnode table 积分变量节点
-- @return table|nil 原函数节点; 含非纯线性指数或积分失败返回 nil
local function try_exp_rational(e, xname, xnode)
    local calls = collect_nodes(e, function(n)
        return n.k == "call" and n.name == "exp" and #n.args == 1
    end)
    if #calls == 0 then return nil end
    local cs = {}
    for _, c in ipairs(calls) do
        local a, b = linear_decomp(c.args[1], xname)
        if not a or a.k ~= "num" or R.is_zero(a.r) or not E.is_zero(b) then return nil end
        cs[#cs + 1] = a.r
    end
    -- 有理数集合 {c_i}: 求最小公分母 L 与最大公约 g, 使 c_i = k_i * g/L
    local L = 1
    for _, c in ipairs(cs) do
        local d = N.I.to_int(R.den(c))
        if not d or d <= 0 then return nil end
        local g = L
        local dd = d
        while dd ~= 0 do g, dd = dd, g % dd end
        L = L // g * d
        if L > 100000 then return nil end
    end
    local Ns, gg = {}, 0
    for _, c in ipairs(cs) do
        local n = N.I.to_int(R.num(c))
        local d = N.I.to_int(R.den(c))
        if not n or not d then return nil end
        local v = n * (L // d)
        Ns[#Ns + 1] = v
        local av = v < 0 and -v or v
        while av ~= 0 do gg, av = av, gg % av end
    end
    if gg == 0 or gg > 1000 then return nil end
    local abase = R.rat(gg, L)
    local tname = fresh_name(e, "t")
    local tnode = E.sym(tname)
    local map = {}
    local idx = 0
    for _, c in ipairs(calls) do
        idx = idx + 1
        local k = Ns[idx] // gg
        if k > 30 or k < -30 then return nil end
        map[Nd.key(c)] = E.pow(tnode, E.num(k))
    end
    local e1 = sub_map(e, map)
    if e1 == nil then return nil end
    if depends(e1, xname) then return nil end
    -- dx = dt/(abase*t)
    local w = E.div(ONE, E.mul(E.num(abase), tnode))
    local expr = E.mul(e1, w)
    local Gt = rat_integrate_node(expr, tname)
    if Gt == nil then return nil end
    local tback = E.call("exp", E.mul(E.num(abase), xnode))
    return E.replace(Gt, tnode, tback)
end

-- 二次根式 q(x) (数值有理系数)
-- @param qnode table 二次式节点
-- @param xname string 自变量名
-- @return Rat|nil, Rat|nil, Rat|nil A, B, C 系数; 非数值有理系数返回 nil
local function numeric_quad(qnode, xname)
    local C, B, A = quad_coeffs(qnode, xname)
    if not A then return nil end
    if A.k ~= "num" or B.k ~= "num" or C.k ~= "num" then return nil end
    return A.r, B.r, C.r
end

-- 欧拉代换: R(x, sqrt(q)) 型被积函数有理化
--   A 为有理平方且 >0 : t = sqrt(q) - sqrt(A)*x
--   D = B^2-4AC 为有理平方且 >0 : t = sqrt(q)/(x-r1)
-- @param e table 被积表达式节点
-- @param xname string 积分变量名
-- @param xnode table 积分变量节点
-- @return table|nil 原函数节点; 根式不一致或无有理平方条件返回 nil
local function try_euler(e, xname, xnode)
    local rads = collect_nodes(e, function(n)
        if n.k ~= "pow" or n.e.k ~= "num" then return false end
        local er = n.e.r
        if R.cmp(er, R.rat(1, 2)) ~= 0 and R.cmp(er, R.rat(-1, 2)) ~= 0 then return false end
        return numeric_quad(n.b, xname) ~= nil
    end)
    if #rads == 0 then return nil end
    local qnode = rads[1].b
    local qkey = Nd.key(qnode)
    for _, r in ipairs(rads) do
        if Nd.key(r.b) ~= qkey then return nil end
    end
    local A, B, C = numeric_quad(qnode, xname)
    local tname = fresh_name(e, "t")
    local tnode = E.sym(tname)
    local snode = E.sym(fresh_name(e, "s"))
    local map = {}
    local sqrtq = E.sqrt(qnode)
    map[Nd.key(sqrtq)] = snode
    map[Nd.key(E.div(ONE, sqrtq))] = E.div(ONE, snode)
    local e1 = sub_map(e, map)
    if e1 == nil then return nil end
    local t2 = E.pow(tnode, E.num(2))
    local xt, sqt, tback
    local sA = (R.cmp(A, RZ) > 0) and R.sqrt(A) or nil
    if sA then
        local num = E.sub(E.num(C), t2)
        local den = E.sub(E.mul(E.num(R.mul(R.rat(2, 1), sA)), tnode), E.num(B))
        xt = E.div(num, den)
        sqt = E.add(tnode, E.mul(E.num(sA), xt))
        tback = E.sub(sqrtq, E.mul(E.num(sA), xnode))
    else
        local D = R.sub(R.mul(B, B), R.mul(R.rat(4, 1), R.mul(A, C)))
        local sD = (R.cmp(D, RZ) > 0) and R.sqrt(D) or nil
        if not sD then return nil end
        local r1 = R.div(R.add(R.neg(B), sD), R.mul(R.rat(2, 1), A))
        local r2 = R.div(R.sub(R.neg(B), sD), R.mul(R.rat(2, 1), A))
        if R.is_zero(r1) then r1, r2 = r2, r1 end
        if R.is_zero(r1) then return nil end
        local num = E.sub(E.mul(t2, E.num(r1)), E.num(R.mul(A, r2)))
        local den = E.sub(t2, E.num(A))
        xt = E.div(num, den)
        sqt = E.mul(tnode, E.sub(xt, E.num(r1)))
        tback = E.div(sqrtq, E.sub(xnode, E.num(r1)))
    end
    local e2 = E.replace(e1, xnode, xt)
    if e2 == nil then return nil end
    e2 = E.replace(e2, snode, sqt)
    if e2 == nil then return nil end
    local dxdt = diff(xt, tname)
    if dxdt == nil then return nil end
    local expr = E.mul(e2, dxdt)
    local Gt = rat_integrate_node(expr, tname)
    if Gt == nil then return nil end
    return E.replace(Gt, tnode, tback)
end

-- 线性分式根式 sqrt((a*x+b)/(c*x+d)) (含其倒数/多项式倍): t = sqrt((a*x+b)/(c*x+d))
-- @param e table 被积表达式节点
-- @param xname string 积分变量名
-- @param xnode table 积分变量节点
-- @return table|nil 原函数节点; 根式不匹配返回 nil
local function try_linear_fractional(e, xname, xnode)
    local rads = collect_nodes(e, function(n)
        if n.k ~= "pow" or n.e.k ~= "num" then return false end
        local er = n.e.r
        if R.cmp(er, R.rat(1, 2)) ~= 0 and R.cmp(er, R.rat(-1, 2)) ~= 0 then return false end
        return true
    end)
    if #rads == 0 then return nil end
    local rp = rads[1]
    if #rads > 1 then
        -- 只允许同一个根式重复出现
        local k0 = Nd.key(rp)
        for _, r in ipairs(rads) do if Nd.key(r) ~= k0 then return nil end end
    end
    local rp_, rq_ = node_to_ratpoly(rp.b, xname)
    if not rp_ then return nil end
    if pdeg(rp_) ~= 1 or pdeg(rq_) ~= 1 then return nil end
    local c0, c1 = pcoef(rp_, 0), pcoef(rp_, 1)
    local d0, d1 = pcoef(rq_, 0), pcoef(rq_, 1)
    if R.is_zero(c1) or R.is_zero(d1) then return nil end
    local tname = fresh_name(e, "t")
    local tnode = E.sym(tname)
    local t2 = E.pow(tnode, E.num(2))
    local xt = E.div(E.sub(E.num(c0), E.mul(E.num(d0), t2)),
        E.sub(E.mul(E.num(d1), t2), E.num(c1)))
    local sval = (R.cmp(rp.e.r, R.rat(1, 2)) == 0) and tnode or E.div(ONE, tnode)
    local map = {}
    map[Nd.key(rp)] = sval
    local e1 = sub_map(e, map)
    if e1 == nil then return nil end
    e1 = E.replace(e1, xnode, xt)
    if e1 == nil then return nil end
    local dxdt = diff(xt, tname)
    if dxdt == nil then return nil end
    local expr = E.mul(e1, dxdt)
    local Gt = rat_integrate_node(expr, tname)
    if Gt == nil then return nil end
    local tback = E.sqrt(rp.b)
    return E.replace(Gt, tnode, tback)
end

-- 双曲幂: sinh^m cosh^n (m,n>=0 整数, 指数展开), tanh^m/coth^m, 以及 csch/sech
local HYP_NAMES = { sinh = true, cosh = true, tanh = true, coth = true, sech = true, csch = true }
-- 解析双曲因子为 (函数名, 整数指数, 角参数)
-- @param f table 因子节点 (call 或 pow(call, 整数))
-- @return string|nil, integer|nil, table|nil 函数名、指数、角参数; 非双曲因子返回 nil
local function hyp_factor(f)
    local base, p
    if f.k == "call" then base, p = f, 1
    elseif f.k == "pow" and f.b.k == "call" then
        if f.e.k ~= "num" or not R.is_int(f.e.r) then return nil end
        p = N.I.to_int(R.num(f.e.r))
        if not p or p == 0 then return nil end
        base = f.b
    else return nil end
    if not HYP_NAMES[base.name] or #base.args ~= 1 then return nil end
    return base.name, p, base.args[1]
end

-- 尝试双曲幂积分: sinh^m cosh^n (指数展开)、tanh^m/coth^m (递推)、sech/csch
-- @param e table 被积表达式节点
-- @param xname string 积分变量名
-- @param xnode table 积分变量节点
-- @return table|nil 原函数节点; 不匹配返回 nil
local function try_hyp_power(e, xname, xnode)
    local factors
    if e.k == "mul" then factors = e.args else factors = { e } end
    local arg = nil
    local cnt = {}
    for _, f in ipairs(factors) do
        local nm, p, a = hyp_factor(f)
        if not nm then return nil end
        if arg == nil then arg = a
        elseif Nd.key(a) ~= Nd.key(arg) then return nil end
        cnt[nm] = (cnt[nm] or 0) + p
    end
    if arg == nil then return nil end
    local a, _ = linear_decomp(arg, xname)
    if not a then return nil end
    local names = {}
    for nm, p in pairs(cnt) do
        if p ~= 0 then names[#names + 1] = nm end
    end
    if #names == 0 then return nil end
    local U = arg
    local res = nil
    local onlyshch = true
    for _, nm in ipairs(names) do
        if nm ~= "sinh" and nm ~= "cosh" then onlyshch = false end
    end
    if onlyshch then
        local m, n = cnt.sinh or 0, cnt.cosh or 0
        if m == -1 and n == 0 then
            res = E.call("ln", E.call("abs", E.call("tanh", E.mul(E.rat(1, 2), U))))
        elseif m == 0 and n == -1 then
            res = E.call("atan", E.call("sinh", U))
        elseif m < 0 or n < 0 or m + n > 24 then
            return nil
        else
        -- sinh^m cosh^n = 2^-(m+n) sum_{i,j} C(m,i)C(n,j)(-1)^i e^{(m-2i+n-2j)u}
        local terms = {}
        -- 计算二项式系数 C(k, j) (k, j integer -> integer)
        local function binom(k, j)
            local r = 1
            for q = 1, j do r = r * (k - q + 1) // q end
            return r
        end
        local denom = 2 ^ (m + n)
        for i = 0, m do
            for j = 0, n do
                local k = (m - 2 * i) + (n - 2 * j)
                local coef = binom(m, i) * binom(n, j) * ((i % 2 == 1) and -1 or 1)
                if coef ~= 0 then
                    local c = R.rat(coef, denom)
                    local term
                    if k == 0 then
                        term = E.mul(E.num(c), U)
                    else
                        term = E.mul(E.num(R.div(c, R.rat(k, 1))), E.call("exp", E.mul(E.num(k), U)))
                    end
                    terms[#terms + 1] = term
                end
            end
        end
        res = sadd(terms)
        end
    elseif #names == 1 and (names[1] == "tanh" or names[1] == "coth") then
        local nm = names[1]
        local m = cnt[nm]
        local tx = E.call(nm, U)
        if nm == "tanh" and m == -1 then
            res = ln_abs(E.call("sinh", U))
        elseif nm == "coth" and m == -1 then
            res = E.call("ln", E.call("cosh", U))
        elseif m < 1 or m > 20 then
            return nil
        elseif m == 1 then
            if nm == "tanh" then res = E.call("ln", E.call("cosh", U))
            else res = ln_abs(E.call("sinh", U)) end
        else
            -- 递推: tanh^m -> int tanh^(m-2) - tanh^(m-1)/(m-1); coth 同理
            -- @param k integer 当前幂次
            -- @param memo table 记忆化表
            -- @return table 原函数节点
            local function rec(k, memo)
                if k <= 0 then return U end
                if memo[k] then return memo[k] end
                local r
                if k == 1 then
                    if nm == "tanh" then r = E.call("ln", E.call("cosh", U))
                    else r = ln_abs(E.call("sinh", U)) end
                else
                    local prev = rec(k - 2, memo)
                    local term = E.mul(E.num(R.rat(-1, k - 1)), E.pow(tx, E.num(k - 1)))
                    r = E.add(prev, term)
                end
                memo[k] = r
                return r
            end
            res = rec(m, {})
        end
    elseif #names == 1 and (names[1] == "csch" or names[1] == "sech") then
        local m = cnt[names[1]]
        if m ~= 1 then return nil end
        if names[1] == "csch" then
            res = E.call("ln", E.call("abs", E.call("tanh", E.mul(E.rat(1, 2), U))))
        else
            res = E.call("atan", E.call("sinh", U))
        end
    else
        return nil
    end
    return div_const(res, a)
end

-- 符号系数: (线性分子)/(线性分母), 或两个不同线性因子之积的倒数
-- @param e table 被积表达式节点
-- @param xname string 积分变量名
-- @param xnode table 积分变量节点
-- @return table|nil 原函数节点; 不匹配返回 nil
local function try_symbolic_linear(e, xname, xnode)
    local factors
    if e.k == "mul" then factors = e.args else factors = { e } end
    local recips, rest = {}, {}
    for _, f in ipairs(factors) do
        if f.k == "pow" and f.e.k == "num" and R.cmp(f.e.r, R.neg_one) == 0 then
            recips[#recips + 1] = f.b
        else
            rest[#rest + 1] = f
        end
    end
    if #recips == 0 or #recips > 2 then return nil end
    local lines = {}
    for _, L in ipairs(recips) do
        local a, b = linear_decomp(L, xname)
        if not a then return nil end
        lines[#lines + 1] = { L = L, a = a, b = b }
    end
    local Rnode = (#rest == 0) and ONE or smul(rest)
    if #recips == 2 then
        if depends(Rnode, xname) then return nil end
        local l1, l2 = lines[1], lines[2]
        -- 1/(L1 L2): K = b1 - a1*b2/a2 ; F = (1/(a2 K)) ln|L2| - (1/(a1 K)) ln|L1|
        local K = E.sub(l1.b, E.div(E.mul(l1.a, l2.b), l2.a))
        if E.is_zero(K) then return nil end
        local t1 = E.mul(E.div(ONE, E.mul(l2.a, K)), ln_abs(l2.L))
        local t2 = E.mul(E.div(ONE, E.mul(l1.a, K)), ln_abs(l1.L))
        local F = E.sub(t1, t2)
        if not E.is_one(Rnode) then F = E.mul(Rnode, F) end
        return F
    end
    -- 单个线性倒数: Rnode 须为关于 x 的线性式 (节点系数可与 x 无关)
    local c1, c0 = linear_decomp(Rnode, xname)
    if not c1 then
        if depends(Rnode, xname) then return nil end
        c1, c0 = ZERO, Rnode
    end
    local l = lines[1]
    local q = E.div(c1, l.a)                 -- 商 (常数)
    local r = E.sub(c0, E.mul(q, l.b))      -- 余数
    local res = E.mul(q, xnode)
    if not E.is_zero(r) then
        res = E.add(res, E.mul(E.div(r, l.a), ln_abs(l.L)))
    end
    return res
end

-- 三角 × 双曲: 双曲因子改写为 exp(+-u), 化为 exp*sin/cos
-- @param e table 被积表达式节点
-- @param xname string 积分变量名
-- @param xnode table 积分变量节点
-- @param depth integer 当前递归深度
-- @return table|nil 原函数节点; 不匹配或子积分失败返回 nil
local function try_trig_hyper(e, xname, xnode, depth)
    if e.k ~= "mul" then return nil end
    local trigf, hypf, others = nil, nil, {}
    for _, f in ipairs(e.args) do
        if f.k == "call" and #f.args == 1 and (f.name == "sin" or f.name == "cos")
            and linear_decomp(f.args[1], xname) then
            if trigf then return nil end
            trigf = f
        elseif f.k == "call" and #f.args == 1 and (f.name == "sinh" or f.name == "cosh")
            and linear_decomp(f.args[1], xname) then
            if hypf then return nil end
            hypf = f
        else
            if depends(f, xname) then return nil end
            others[#others + 1] = f
        end
    end
    if not trigf or not hypf then return nil end
    local U = hypf.args[1]
    local ep = E.call("exp", U)
    local em = E.call("exp", E.neg(U))
    local hnode
    if hypf.name == "sinh" then hnode = E.mul(E.rat(1, 2), E.sub(ep, em))
    else hnode = E.mul(E.rat(1, 2), E.add(ep, em)) end
    -- 展开为两项: (1/2)(exp(U)*(+-)exp(-U)) * trigf
    local t1 = integ(E.mul(trigf, E.mul(E.rat(1, 2), ep)), xname, depth + 1)
    local t2 = integ(E.mul(trigf, E.mul(E.rat(1, 2), em)), xname, depth + 1)
    if t1 == nil or t2 == nil then return nil end
    local res
    if hypf.name == "sinh" then res = E.sub(t1, t2) else res = E.add(t1, t2) end
    if #others > 0 then res = E.mul(smul(others), res) end
    return res
end

------------------------------------------------------------------------------
-- 9. 主积分流程
------------------------------------------------------------------------------
-- 积分递归调用的最大深度, 超过即放弃以免递归失控
local MAX_DEPTH = 14
local integ_core

-- 主积分入口 (内部): 线性拆分和/乘以提取常数因子, 再转交 integ_core
-- @param e table 被积表达式节点
-- @param xname string 积分变量名
-- @param depth integer|nil 递归深度 (顶层传 nil 或 0)
-- @return table|nil 原函数节点; 失败返回 nil
integ = function(e, xname, depth)
    depth = depth or 0
    if depth > MAX_DEPTH then return nil end
    local xnode = E.sym(xname)
    if not depends(e, xname) then
        return E.mul(e, xnode)
    end
    local k = e.k
    if k == "add" then
        local parts = {}
        for _, term in ipairs(e.args) do
            local r = integ(term, xname, depth + 1)
            if r == nil then return nil end
            parts[#parts + 1] = r
        end
        return sadd(parts)
    end
    if k == "mul" then
        local cst, rest = {}, {}
        for _, f in ipairs(e.args) do
            if depends(f, xname) then rest[#rest + 1] = f else cst[#cst + 1] = f end
        end
        if #rest == 0 then return E.mul(e, xnode) end
        local coeff = (#cst > 0) and smul(cst) or nil
        local core = (#rest == 1) and rest[1] or E.mul(rest)
        local r = integ_core(core, xname, xnode, depth)
        if r == nil then return nil end
        if coeff ~= nil and not E.is_one(coeff) then r = E.mul(coeff, r) end
        return r
    end
    return integ_core(e, xname, xnode, depth)
end

-- 积分分派核心: 按下面注释编号从 (1) 到 (9) 依次尝试各类积分方法
-- @param e table 被积表达式节点 (已剥离与 x 无关的常数因子)
-- @param xname string 积分变量名
-- @param xnode table 积分变量节点
-- @param depth integer 当前递归深度
-- @return table|nil 原函数节点; 全部方法失败返回 nil
integ_core = function(e, xname, xnode, depth)
    local k = e.k
    if k == "num" or k == "float" then
        if not depends(e, xname) then return E.mul(e, xnode) end
    end
    local r

    -- (1) 有理函数 (含多项式)
    r = try_rational(e, xname, xnode); if r then return r end

    -- (1.5) 符号系数的线性分式有理函数
    if k == "mul" or k == "pow" then
        r = try_symbolic_linear(e, xname, xnode); if r then return r end
    end

    -- (2) 基本函数表 + 线性换元 / 高斯型 exp(二次)
    r = try_basic(e, xname); if r then return r end
    if k == "call" then
        local okg, rg = pcall(try_gaussian, e, xname, xnode)
        if okg and rg then return rg end
    end

    -- (2.5) 线性底数幂因子 x 多项式
    if k == "pow" or k == "mul" then
        r = try_linear_radical(e, xname, xnode); if r then return r end
    end

    -- (3) 二次根式
    if k == "pow" or k == "mul" then
        r = try_quad_radical(e, xname, xnode); if r then return r end
    end

    -- (3.5) 线性分式根式 / 欧拉代换
    if k == "pow" or k == "mul" then
        local ok1, er = pcall(try_linear_fractional, e, xname, xnode)
        if ok1 and er then return er end
        local ok2, eu = pcall(try_euler, e, xname, xnode)
        if ok2 and eu then return eu end
    end

    -- (4) 1/(二次式) 与 (线性分子)/(符号二次式)
    if k == "pow" then
        r = try_recip_quad(e, xname, xnode); if r then return r end
    elseif k == "mul" then
        local okq, rq = pcall(try_symbolic_quad_linear, e, xname, xnode)
        if okq and rq then return rq end
    end

    -- (5) 三角幂 / 双曲幂
    if k == "pow" or k == "mul" or k == "call" then
        r = try_trig_power(e, xname, xnode); if r then return r end
        r = try_hyp_power(e, xname, xnode); if r then return r end
    end

    -- (5.5) 三角有理式 (万能代换) / 指数有理式
    if k == "pow" or k == "mul" or k == "call" or k == "add" then
        local ok1, tr = pcall(try_trig_rational, e, xname, xnode)
        if ok1 and tr then return tr end
        local ok2, ex = pcall(try_exp_rational, e, xname, xnode)
        if ok2 and ex then return ex end
    end

    -- (6) 分部积分
    if k == "mul" then
        local oks, sl = pcall(try_special_log, e, xname, xnode)
        if oks and sl then return sl end
    end
    if k == "mul" or k == "call" or k == "pow" then
        r = try_by_parts(e, xname, xnode, depth); if r then return r end
    end

    -- (6.5) 三角 × 双曲
    if k == "mul" then
        local okth, th = pcall(try_trig_hyper, e, xname, xnode, depth)
        if okth and th then return th end
    end

    -- (7) 三角积化和差
    if k == "mul" then
        r = try_trig_product(e, xname, xnode, depth); if r then return r end
    end

    -- (8) u-换元
    r = try_subst(e, xname, xnode, depth); if r then return r end

    -- (9) 展开后逐项积分
    if k == "mul" or k == "pow" then
        r = try_expand_fallback(e, xname, xnode, depth); if r then return r end
    end

    return nil
end

-- 顶层求解(返回节点或 nil), 带异常保护
-- @param e table 被积表达式节点
-- @param xname string 积分变量名
-- @return table|nil 化简后的原函数节点; 异常或无法求出返回 nil
local function integrate_raw(e, xname)
    local ok, res = pcall(integ, e, xname, 0)
    if not ok then
        M._last_error = tostring(res)
        return nil
    end
    if res == nil then return nil end
    local ok2, sres = pcall(E.simplify, res)
    if ok2 then return sres end
    return res
end

-- 计算不定积分 (公开接口)
-- @param e table 被积表达式节点
-- @param var string|table 积分变量名或符号节点
-- @return table 原函数节点; 无法求出时返回未求值的 integral 节点
function M.integrate(e, var)
    local vn = varname(var)
    if type(e) ~= "table" or e.k == nil then error("integrate: expression must be a node") end
    local s = S.simplify(e)
    local r = integrate_raw(s, vn)
    if r == nil then
        return Nd.integral(s, vn, nil, nil)
    end
    return r
end

------------------------------------------------------------------------------
-- 10. 数值求值 (自含) 与定积分
------------------------------------------------------------------------------
-- 把节点数值求值到浮点数
-- @param e table 表达式节点
-- @param env table|nil 变量名到数值的映射
-- @return number|nil 数值结果; 含自由变量/定义域外/非实数时返回 nil
local function evaln(e, env)
    local k = e.k
    if k == "num" then return R.to_number(e.r) end
    if k == "float" then return e.v end
    if k == "sym" then
        local nm = e.name
        if nm == "pi" then return math.pi end
        if nm == "e" then return math.exp(1) end
        if nm == "phi" then return (1 + math.sqrt(5)) / 2 end
        if env then return env[nm] end
        return nil
    end
    if k == "add" then
        local s = 0.0
        for _, a in ipairs(e.args) do
            local v = evaln(a, env); if v == nil then return nil end
            s = s + v
        end
        return s
    end
    if k == "mul" then
        local s = 1.0
        for _, a in ipairs(e.args) do
            local v = evaln(a, env); if v == nil then return nil end
            s = s * v
        end
        return s
    end
    if k == "pow" then
        local b = evaln(e.b, env); local ex = evaln(e.e, env)
        if b == nil or ex == nil then return nil end
        if b == 0 and ex <= 0 then return nil end
        if b < 0 and ex ~= math.floor(ex) then return nil end
        local r = b ^ ex
        if r ~= r then return nil end
        return r
    end
    if k == "call" then
        local cname = e.name
        if cname == "conditional" then
            if #e.args < 1 then return nil end
            return evaln(e.args[1], env)
        elseif cname == "piecewise" then
            local i = 1
            while i + 1 <= #e.args do
                local cv = evaln(e.args[i + 1], env)
                if cv == nil then return nil end
                if cv ~= 0 then return evaln(e.args[i], env) end
                i = i + 2
            end
            if i <= #e.args then return evaln(e.args[i], env) end
            return nil
        elseif cname == "real" then
            return 1.0
        elseif cname == "positive" or cname == "negative" or cname == "zero"
            or cname == "nonzero" or cname == "nonnegative" or cname == "nonpositive" then
            if #e.args < 1 then return nil end
            local v = evaln(e.args[1], env)
            if v == nil then return nil end
            if cname == "positive" then return v > 0 and 1.0 or 0.0 end
            if cname == "negative" then return v < 0 and 1.0 or 0.0 end
            if cname == "zero" then return v == 0 and 1.0 or 0.0 end
            if cname == "nonzero" then return v ~= 0 and 1.0 or 0.0 end
            if cname == "nonnegative" then return v >= 0 and 1.0 or 0.0 end
            return v <= 0 and 1.0 or 0.0
        elseif cname == "algebraic_root" then
            if #e.args ~= 5 then return nil end
            local vals = {}
            for i = 1, 5 do
                vals[i] = evaln(e.args[i], env)
                if vals[i] == nil then return nil end
            end
            local ok, z = pcall(Num.cubic_real_root, vals[1], vals[2], vals[3], vals[4], vals[5])
            if not ok then return nil end
            return z
        end
        if #e.args ~= 1 then return nil end
        local v = evaln(e.args[1], env); if v == nil then return nil end
        local nm = e.name
        local r
        if nm == "sin" then r = math.sin(v)
        elseif nm == "cos" then r = math.cos(v)
        elseif nm == "tan" then r = math.tan(v)
        elseif nm == "cot" then local t = math.tan(v); if t == 0 then return nil end; r = 1 / t
        elseif nm == "sec" then local c = math.cos(v); if c == 0 then return nil end; r = 1 / c
        elseif nm == "csc" then local s = math.sin(v); if s == 0 then return nil end; r = 1 / s
        elseif nm == "exp" then
            if v > 709 then return math.huge elseif v < -745 then return 0.0 end
            r = math.exp(v)
        elseif nm == "ln" then if v <= 0 then return nil end; r = math.log(v)
        elseif nm == "log10" then if v <= 0 then return nil end; r = math.log(v, 10)
        elseif nm == "asin" then
            if v > 1 and v <= 1 + 1e-12 then v = 1 elseif v < -1 and v >= -1 - 1e-12 then v = -1 end
            if v < -1 or v > 1 then return nil end; r = math.asin(v)
        elseif nm == "acos" then
            if v > 1 and v <= 1 + 1e-12 then v = 1 elseif v < -1 and v >= -1 - 1e-12 then v = -1 end
            if v < -1 or v > 1 then return nil end; r = math.acos(v)
        elseif nm == "atan" then r = math.atan(v)
        elseif nm == "sinh" then
            r = math.sinh and math.sinh(v) or ((math.exp(v) - math.exp(-v)) / 2)
        elseif nm == "cosh" then
            r = math.cosh and math.cosh(v) or ((math.exp(v) + math.exp(-v)) / 2)
        elseif nm == "tanh" then
            if math.tanh then r = math.tanh(v) else
                local e2 = math.exp(2 * v)
                r = (e2 - 1) / (e2 + 1)
            end
        elseif nm == "sech" then
            local c = math.cosh and math.cosh(v) or ((math.exp(v) + math.exp(-v)) / 2)
            if c == 0 then return nil end
            r = 1 / c
        elseif nm == "csch" then
            local s = math.sinh and math.sinh(v) or ((math.exp(v) - math.exp(-v)) / 2)
            if s == 0 then return nil end
            r = 1 / s
        elseif nm == "coth" then
            local t = math.tanh and math.tanh(v) or 1.0
            if math.tanh then
                if t == 0 then return nil end
                r = 1 / t
            else
                local e2 = math.exp(2 * v)
                r = (e2 + 1) / (e2 - 1)
            end
        elseif nm == "asinh" then
            r = math.asinh and math.asinh(v) or math.log(v + math.sqrt(v * v + 1))
        elseif nm == "acosh" then
            if v < 1 then return nil end
            r = math.acosh and math.acosh(v) or math.log(v + math.sqrt(v * v - 1))
        elseif nm == "atanh" then
            if v <= -1 or v >= 1 then return nil end
            r = math.atanh and math.atanh(v) or (0.5 * math.log((1 + v) / (1 - v)))
        elseif nm == "abs" then r = math.abs(v)
        elseif nm == "sign" then r = v > 0 and 1 or (v < 0 and -1 or 0)
        elseif nm == "floor" then r = math.floor(v)
        elseif nm == "ceil" then r = math.ceil(v)
        elseif nm == "round" then r = math.floor(v + 0.5)
        elseif nm == "sqrt" then if v < 0 then return nil end; r = math.sqrt(v)
        elseif nm == "cbrt" then
            if v > 0 then r = v ^ (1 / 3) elseif v < 0 then r = -((-v) ^ (1 / 3)) else r = 0.0 end
        elseif nm == "erf" then
            local ok, z = pcall(Num.erf, v); if not ok then return nil end; r = z
        elseif nm == "erfc" then
            local ok, z = pcall(Num.erfc, v); if not ok then return nil end; r = z
        elseif nm == "ei" then
            local ok, z = pcall(Num.ei, v); if not ok then return nil end; r = z
        elseif nm == "si" then
            local ok, z = pcall(Num.si, v); if not ok then return nil end; r = z
        elseif nm == "ci" then
            local ok, z = pcall(Num.ci, v); if not ok then return nil end; r = z
        elseif nm == "li" then
            local ok, z = pcall(Num.li, v); if not ok then return nil end; r = z
        elseif nm == "elliptic_e" then
            local ok, z = pcall(Num.elliptic_e, v); if not ok then return nil end; r = z
        elseif nm == "elliptic_k" then
            local ok, z = pcall(Num.elliptic_k, v); if not ok then return nil end; r = z
        else return nil end
        if r == nil or r ~= r then return nil end
        return r
    end
    return nil
end

-- 检查节点是否含未求值结构或非法数值 (inf/nan/ln(<=0)/0^负 等)
-- @param n table 表达式节点
-- @param depth integer|nil 递归深度 (用于截断)
-- @return boolean 含坏结构返回 true
local function has_bad(n, depth)
    depth = depth or 0
    if depth > 200 then return true end
    if type(n) ~= "table" or n.k == nil then return false end
    local k = n.k
    if k == "inf" then return true end
    if k == "float" then
        local v = n.v
        if v ~= v or v == math.huge or v == -math.huge then return true end
    end
    if k == "call" then
        local nm = n.name
        if nm == "undefined" or nm == "nan" or nm == "limit" or nm == "integral" then return true end
        if nm == "ln" and n.args[1] and n.args[1].k == "num" and R.cmp(n.args[1].r, RZ) <= 0 then return true end
    end
    if k == "limit" or k == "integral" then return true end
    if k == "pow" then
        if n.b.k == "num" and R.is_zero(n.b.r) and n.e.k == "num" and R.cmp(n.e.r, RZ) < 0 then return true end
    end
    for _, c in ipairs(Nd.children(n)) do
        if has_bad(c, depth + 1) then return true end
    end
    return false
end

-- Gauss-Legendre 节点(延迟初始化)
local GL = nil
-- 计算 n 点 Gauss-Legendre 求积节点与权重 (牛顿迭代求 Legendre 多项式根)
-- @param n integer 节点数
-- @return table, table 节点数组 xs 与权重数组 ws
local function gauss_legendre(n)
    local xs, ws = {}, {}
    local m = (n + 1) // 2
    -- 计算 n 阶 Legendre 多项式在 z 处的值及导数 (z -> P_n(z), P_n'(z))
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
    for i = 1, m do
        local z = math.cos(math.pi * (i - 0.25) / (n + 0.5))
        for _ = 1, 100 do
            local p1, pp = leg(z)
            local z1 = z - p1 / pp
            local dz = math.abs(z1 - z)
            z = z1
            if dz < 1e-16 then break end
        end
        local _, pp = leg(z)
        xs[i] = -z; xs[n + 1 - i] = z
        ws[i] = 2 / ((1 - z * z) * pp * pp)
        ws[n + 1 - i] = ws[i]
    end
    return xs, ws
end

-- 复合 Gauss-Legendre 数值积分
-- @param f function 被积函数 (x -> number|nil)
-- @param a number 积分下限
-- @param b number 积分上限
-- @param panels integer|nil 子区间数 (默认 24)
-- @return number|nil 积分值; 求值失败或结果为 NaN 返回 nil
local function composite_quad(f, a, b, panels)
    if not GL then GL = { gauss_legendre(16) } end
    local xs, ws = GL[1], GL[2]
    panels = panels or 24
    local h = (b - a) / panels
    local total = 0.0
    for p = 0, panels - 1 do
        local x0 = a + p * h
        local mid = x0 + h / 2
        local half = h / 2
        local s = 0.0
        for i = 1, #xs do
            local xv = mid + half * xs[i]
            local fv = f(xv)
            if fv == nil then return nil end
            s = s + ws[i] * fv
        end
        total = total + half * s
    end
    if total ~= total then return nil end
    return total
end

-- 可选 limit 模块
-- 通过可选的 cas.limit 模块求极限 (模块缺失时返回 nil)
-- @param F table 表达式节点
-- @param vn string 变量名
-- @param pt table 趋近点节点
-- @param dir string 方向 ("left"/"right"/"both")
-- @return table|nil 极限节点; 失败返回 nil
local function try_limit(F, vn, pt, dir)
    local ok, L = pcall(function()
        local mod = require("cas.limit")
        return mod.limit(F, vn, pt, { dir = dir })
    end)
    if ok and L ~= nil and type(L) == "table" and L.k ~= nil then
        if has_bad(L) then return nil end
        return L
    end
    return nil
end

-- 将积分端点输入统一为节点
-- @param v number|string|table 数值/字符串/节点
-- @return table|nil 节点; 无法识别返回 nil
local function coerce_endpoint(v)
    if type(v) == "number" then return E.num(v) end
    if type(v) == "string" then return E.parse(v) end
    if type(v) == "table" and v.k ~= nil then return v end
    return nil
end

-- 有理函数在无穷远处的极限 (比较分子分母次数)
-- @param F table 表达式节点
-- @param vn string 变量名
-- @return table|nil 极限节点; 非有理函数或极限非有限常数返回 nil
local function rational_limit_inf(F, vn)
    local p, q = node_to_ratpoly(F, vn)
    if not p then return nil end
    local dp, dq = pdeg(p), pdeg(q)
    if dp < dq then return ZERO end
    if dp == dq then
        return E.num(R.div(p[#p], q[#q]))
    end
    return nil
end

-- 求原函数在端点的值 (先直接代入, 遇到奇点或坏值时改用极限)
-- @param F table 原函数节点
-- @param vn string 变量名
-- @param pt table 端点节点
-- @param dir string 单侧极限方向
-- @return table|nil 端点值节点; 失败返回 nil
local function endpoint_value(F, vn, pt, dir)
    if pt.k == "inf" then
        local L = try_limit(F, vn, pt, "both")
        if L then return E.simplify(L) end
        local rl = rational_limit_inf(F, vn)
        if rl then return rl end
        return nil
    end
    local ok, v = pcall(function() return E.subs(F, vn, pt) end)
    if ok and v ~= nil then
        local okc, vs = pcall(E.simplify, v)
        if okc then v = vs end
        if not has_bad(v) then return v end
    end
    -- 端点奇点: 用单侧极限
    local L = try_limit(F, vn, pt, dir)
    if L then return E.simplify(L) end
    return nil
end

-- 不视为自由参数的常数符号名集合
local CONST_SYMS = { pi = true, e = true, phi = true, I = true }

-- 收集节点中除积分变量和常数符号外的自由符号 (排序后返回)
-- @param nodes table 节点数组
-- @param vn string 积分变量名
-- @return table 自由参数名字符串数组
local function free_params_of(nodes, vn)
    local seen = {}
    for _, n in ipairs(nodes) do
        if n ~= nil then
            for nm in pairs(Nd.free_symbols(n)) do
                if nm ~= vn and not CONST_SYMS[nm] then seen[nm] = true end
            end
        end
    end
    local out = {}
    for nm in pairs(seen) do out[#out + 1] = nm end
    table.sort(out)
    return out
end

-- 判断节点是否含参数表中的符号 (n 节点, pmap 参数集合 -> boolean)
local function node_has_param(n, pmap)
    local fs = Nd.free_symbols(n)
    for nm in pairs(fs) do if pmap[nm] then return true end end
    return false
end

-- 扫描节点, 标记参数是否出现在负整数幂分母/根式/对数中
-- @param n table 表达式节点
-- @param pmap table 参数名集合
-- @param flags table {denom, sqrt, log} 标记表 (就地修改)
-- @param denom_only boolean|nil 仅扫描分母条件时为 true
-- @return nil 无返回值
local function scan_param_flags(n, pmap, flags, denom_only)
    if type(n) ~= "table" or n.k == nil then return end
    local k = n.k
    if k == "pow" then
        local es = n.e
        if es.k == "num" then
            if R.is_int(es.r) then
                if R.cmp(es.r, RZ) < 0 and node_has_param(n.b, pmap) then
                    for nm in pairs(Nd.free_symbols(n.b)) do
                        if pmap[nm] then flags.denom[nm] = true end
                    end
                end
            elseif not denom_only and node_has_param(n.b, pmap) then
                for nm in pairs(Nd.free_symbols(n.b)) do
                    if pmap[nm] then flags.sqrt[nm] = true end
                end
            end
        end
    elseif k == "call" and not denom_only then
        if n.name == "sqrt" and #n.args >= 1 and node_has_param(n.args[1], pmap) then
            for nm in pairs(Nd.free_symbols(n.args[1])) do
                if pmap[nm] then flags.sqrt[nm] = true end
            end
        elseif (n.name == "ln" or n.name == "log" or n.name == "log10")
            and #n.args >= 1 and node_has_param(n.args[1], pmap) then
            for nm in pairs(Nd.free_symbols(n.args[1])) do
                if pmap[nm] then flags.log[nm] = true end
            end
        end
    end
    for _, c in ipairs(Nd.children(n)) do scan_param_flags(c, pmap, flags, denom_only) end
end

-- 汇总定积分结果所需的参数假设条件 (real/nonzero/positive)
-- @param nodes table 被积式、端点等节点数组
-- @param vn string 积分变量名
-- @param extra table|nil 额外条件节点数组 (如椭圆积分附加条件)
-- @param resnode table|nil 结果节点 (只检查其结果分母中的参数)
-- @return table|nil 条件节点数组; 无参数时返回 nil
local function collect_param_conditions(nodes, vn, extra, resnode)
    local params = free_params_of(nodes, vn)
    if #params == 0 and (not extra or #extra == 0) then return nil end
    local pmap = {}
    for _, p in ipairs(params) do pmap[p] = true end
    local flags = { denom = {}, sqrt = {}, log = {} }
    for _, n in ipairs(nodes) do
        if n ~= nil then scan_param_flags(n, pmap, flags) end
    end
    -- 结果的分母含参数时同样需要 nonzero(参数); 结果里的 sqrt/对数不反推
    -- positive(参数)(例如符号二次分母的 piecewise 分支已自带条件)
    if resnode ~= nil then scan_param_flags(resnode, pmap, flags, true) end
    local conds, seen = {}, {}
    -- 按 Nd.key 去重追加条件 (c 节点 -> 无返回)
    local function add(c)
        local key = Nd.key(c)
        if not seen[key] then seen[key] = true; conds[#conds + 1] = c end
    end
    for _, p in ipairs(params) do
        add(E.call("real", E.sym(p)))
    end
    for _, p in ipairs(params) do
        if flags.denom[p] then add(E.call("nonzero", E.sym(p))) end
        if flags.sqrt[p] or flags.log[p] then add(E.call("positive", E.sym(p))) end
    end
    if extra then
        for _, c in ipairs(extra) do add(c) end
    end
    if #conds == 0 then return nil end
    return conds
end

-- 定积分结果的数值交叉验证 (内部奇点扫描 + 端点检查 + 复合求积比较)
-- @param e table 被积表达式节点
-- @param vn string 积分变量名
-- @param res table 候选结果节点
-- @param lo table 下限节点
-- @param hi table 上限节点
-- @return boolean 通过验证(或无法验证而放行)返回 true
local function validate_def(e, vn, res, lo, hi)
    -- 被积函数/结果含自由参数时不做数值交叉验证
    do
        local more = free_params_of({ e, res }, vn)
        if #more > 0 then return true end
    end
    local a = evaln(lo, {})
    local b = evaln(hi, {})
    if a == nil or b == nil then return true end -- 端点含符号参数: 不做数值校验
    if a ~= a or b ~= b or a == math.huge or a == -math.huge or b == math.huge or b == -math.huge then
        return true
    end
    if a == b then return true end
    -- 1) 内部奇点扫描
    local NINT = 64
    for i = 1, NINT - 1 do
        local xi = a + (b - a) * i / NINT
        local v = evaln(e, { [vn] = xi })
        if v == nil then return false end
        if v ~= v or v == math.huge or v == -math.huge then return false end
        if math.abs(v) > 1e12 then return false end
    end
    -- 2) 端点性态
    local fa = evaln(e, { [vn] = a })
    local fb = evaln(e, { [vn] = b })
    local finite_ends = fa ~= nil and fb ~= nil and fa == fa and fb == fb
        and fa ~= math.huge and fa ~= -math.huge and fb ~= math.huge and fb ~= -math.huge
    if not finite_ends then return true end
    -- 3) 数值积分交叉验证
    local ok, qv = pcall(composite_quad, function(x) return evaln(e, { [vn] = x }) end, a, b)
    if not ok or qv == nil or qv ~= qv or qv == math.huge or qv == -math.huge then return true end
    local rv = evaln(res, {})
    if rv == nil or rv ~= rv then return true end
    local scale = math.max(1.0, math.abs(qv))
    if math.abs(rv - qv) > 1e-4 * scale then return false end
    return true
end

-- 将 a + b*sin(x)^2 (或 cos^2, 或二者混合) 分解为 a_use + b_use*sin(x)^2
-- @param base table 根号内表达式节点 (关于 x 的 sin^2/cos^2 二次式)
-- @param vn string 积分变量名
-- @return table|nil, table|nil a_use 与 b_use 节点; 形式不符返回 nil
local function decompose_quadrad(base, vn)
    local xnode = E.sym(vn)
    local ex = expand_node(base)
    local terms = (ex.k == "add") and ex.args or { ex }
    local a, bs, bc = ZERO, ZERO, ZERO
    local saw = false
    for _, t in ipairs(terms) do
        if not depends(t, vn) then
            a = E.add(a, t)
        else
            local factors = (t.k == "mul") and t.args or { t }
            local tt = nil
            local cps = {}
            local ok = true
            for _, f in ipairs(factors) do
                if f.k == "pow" and f.e.k == "num" and R.cmp(f.e.r, R.rat(2, 1)) == 0
                    and f.b.k == "call" and (f.b.name == "sin" or f.b.name == "cos")
                    and #f.b.args == 1 and Nd.key(f.b.args[1]) == Nd.key(xnode) then
                    if tt then ok = false; break end
                    tt = f.b.name
                elseif not depends(f, vn) then
                    cps[#cps + 1] = f
                else
                    ok = false; break
                end
            end
            if not ok or not tt then return nil end
            saw = true
            local coef = (#cps == 0) and ONE or smul(cps)
            if tt == "sin" then bs = E.add(bs, coef) else bc = E.add(bc, coef) end
        end
    end
    if not saw then return nil end
    if not E.is_zero(bs) and E.is_zero(bc) then return a, bs end
    if not E.is_zero(bc) and E.is_zero(bs) then return a, bc end
    if not E.is_zero(bs) and not E.is_zero(bc) then
        return E.add(a, bc), E.sub(bs, bc)
    end
    return nil
end

-- 定积分: ∫ sqrt(a+b*sin^2) / 1/sqrt(...) 在 π/2 整数倍区间 -> 完全椭圆积分
-- @param e table 被积表达式节点
-- @param vn string 积分变量名
-- @param lo table 下限节点
-- @param hi table 上限节点
-- @return table|nil, table|nil 定积分结果节点与附加条件数组; 不适用返回 nil
local function try_elliptic_def(e, vn, lo, hi)
    local power, sgn
    if e.k == "call" and e.name == "sqrt" and #e.args == 1 then
        power, sgn = e.args[1], 1
    elseif e.k == "pow" and e.e.k == "num" then
        local er = e.e.r
        if R.cmp(er, R.rat(1, 2)) == 0 then power, sgn = e.b, 1
        elseif R.cmp(er, R.rat(-1, 2)) == 0 then power, sgn = e.b, -1
        else return nil end
    else
        return nil
    end
    local a, b = decompose_quadrad(power, vn)
    if not a or E.is_zero(a) then return nil end
    -- 数值节点转浮点数 (n 节点 -> number|nil)
    local function ratval(n) if n.k == "num" then return R.to_number(n.r) end return nil end
    local av, bv = ratval(a), ratval(b)
    if av and bv then
        if av <= 0 then return nil end
        if sgn == 1 and av + bv < 0 then return nil end
        if sgn == -1 and av + bv <= 0 then return nil end
    end
    local la = evaln(lo, {})
    local hb = evaln(hi, {})
    if la == nil or hb == nil or la ~= la or hb ~= hb then return nil end
    if la == math.huge or la == -math.huge or hb == math.huge or hb == -math.huge then return nil end
    local q = math.pi / 2
    local nl = math.floor(la / q + 0.5)
    local nh = math.floor(hb / q + 0.5)
    local tol = 1e-8
    if math.abs(la / q - nl) > tol * math.max(1, math.abs(nl)) then return nil end
    if math.abs(hb / q - nh) > tol * math.max(1, math.abs(nh)) then return nil end
    local n = nh - nl
    if n == 0 or math.abs(n) > 1000 then return nil end
    local ratio = E.div(E.neg(b), a)
    local term
    if sgn == 1 then
        term = E.mul(E.sqrt(a), E.call("elliptic_e", ratio))
    else
        term = E.div(E.call("elliptic_k", ratio), E.sqrt(a))
    end
    local res
    if n == 1 then res = term
    elseif n == -1 then res = E.neg(term)
    else res = E.mul(E.num(n), term) end
    local extras = {}
    if not (av and bv) then
        extras[#extras + 1] = E.call("positive", a)
        extras[#extras + 1] = E.call("positive", E.add(a, b))
    end
    return res, extras
end

-- 计算定积分 (公开接口): 牛顿-莱布尼茨公式 + 数值交叉验证, 椭圆积分型走快速路径
-- @param e table 被积表达式节点
-- @param var string|table 积分变量名或符号节点
-- @param lower number|string|table 积分下限
-- @param upper number|string|table 积分上限
-- @return table 定积分结果节点; 无法求值或校验失败时返回未求值 integral 节点
function M.integrate_def(e, var, lower, upper)
    local vn = varname(var)
    local s = S.simplify(e)
    local lo = coerce_endpoint(lower)
    local hi = coerce_endpoint(upper)
    if lo == nil or hi == nil then error("integrate_def: bad endpoint") end
    lo = S.simplify(lo); hi = S.simplify(hi)
    -- 构造未求值的定积分节点 (无参数 -> node)
    local function unevaluated() return Nd.integral(s, vn, lo, hi) end
    -- 给结果附加参数假设条件 (需要时包装为 conditional)
    -- @param res table 结果节点
    -- @param extra table|nil 额外条件节点数组
    -- @return table 结果节点或 conditional 节点
    local function finish(res, extra)
        local conds = collect_param_conditions({ s, lo, hi }, vn, extra, res)
        if conds and #conds > 0 then
            local args = { res }
            for _, c in ipairs(conds) do args[#args + 1] = c end
            return E.call("conditional", table.unpack(args))
        end
        return res
    end
    -- 椭圆积分型定积分快速路径
    local ell_ok, ell_res, ell_extra = pcall(try_elliptic_def, s, vn, lo, hi)
    if ell_ok and ell_res then
        local okv, r = pcall(E.simplify, ell_res)
        if okv and r and not has_bad(r) then
            local okval, good = pcall(validate_def, s, vn, r, lo, hi)
            if okval and good then
                return finish(r, ell_extra)
            end
        end
    end
    local F = integrate_raw(s, vn)
    if F == nil or has_bad(F) then
        return unevaluated()
    end
    -- 端点为无穷或奇点
    local low_val, up_val
    if lo.k == "inf" or hi.k == "inf" then
        -- 至少一端无穷: 两端都用极限
        -- 求原函数在无穷端点 pt 处的极限 (可选 limit 模块优先, 有理函数回退) (pt 节点, dir 方向 -> node|nil)
        local function at_inf(pt, dir)
            local L = try_limit(F, vn, pt, dir)
            if L then return E.simplify(L) end
            local rl = rational_limit_inf(F, vn)
            if rl then return rl end
            return nil
        end
        if lo.k == "inf" then
            low_val = at_inf(lo, lo.s > 0 and "right" or "right")
        else
            low_val = endpoint_value(F, vn, lo, "right")
        end
        if hi.k == "inf" then
            up_val = at_inf(hi, "both")
        else
            up_val = endpoint_value(F, vn, hi, "left")
        end
    else
        -- 先直接代入; 出问题再用极限
        local ok1, v1 = pcall(function() return E.subs(F, vn, lo) end)
        if ok1 and v1 and not has_bad(v1) then low_val = E.simplify(v1)
        else low_val = endpoint_value(F, vn, lo, "right") end
        local ok2, v2 = pcall(function() return E.subs(F, vn, hi) end)
        if ok2 and v2 and not has_bad(v2) then up_val = E.simplify(v2)
        else up_val = endpoint_value(F, vn, hi, "left") end
    end
    if low_val == nil or up_val == nil then return unevaluated() end
    if has_bad(low_val) or has_bad(up_val) then return unevaluated() end
    local ok, res = pcall(function() return E.simplify(E.sub(up_val, low_val)) end)
    if not ok or res == nil or has_bad(res) then return unevaluated() end
    -- 数值校验
    local okv, good = pcall(validate_def, s, vn, res, lo, hi)
    if not okv or not good then return unevaluated() end
    return finish(res)
end

------------------------------------------------------------------------------
-- 调试/测试用导出 (非契约接口)
------------------------------------------------------------------------------
M._diff = diff
M._evaln = evaln
M._expand = expand_node
M._rational = try_rational
M._quad = try_quad_radical
M._recip = try_recip_quad
M._poly_coeffs = poly_coeffs
M._sign = sign_of
M._ratpoly = node_to_ratpoly
M._factor = factor_poly_monic
M._pmonic = pmonic
M._pdivmod = pdivmod
M._yun = yun_factor
M._pgcd = pgcd
M._pderiv = pderiv
M._rroot = rational_root
M._fsf = factor_squarefree
M._fpm = factor_poly_monic
M._pdiv_exact = pdiv_exact
M._psub = psub
M._pdeg = pdeg
M._raw = integrate_raw
M._validate = validate_def
M._cquad = composite_quad
-- 惰性初始化并返回 16 点 Gauss-Legendre 节点与权重表 (无参数 -> {xs, ws})
M._gl = function() if not GL then GL = { gauss_legendre(16) } end return GL end
M._ptrim = ptrim
M._rational_integrate = rational_integrate
M._integrate_proper = integrate_proper
M._try_trig_rational = try_trig_rational
M._try_euler = try_euler
M._try_exp_rational = try_exp_rational
M._try_linear_fractional = try_linear_fractional
M._try_symbolic_linear = try_symbolic_linear
M._monomial_decomp = monomial_decomp
M._rat_integrate_node = rat_integrate_node
M._expand_trig = expand_trig_common
M._try_special_log = try_special_log

return M
