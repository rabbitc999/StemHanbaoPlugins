-- cas.solve: 方程/不等式求解
--   多项式(有理函数)精确/数值求根, 根式/指数/对数方程变换求解, 线性/二次, 简单方程组
--   主要导出: solve, roots, truth, inequality, solve_system
--
-- 扩展覆盖范围 (solve_F 分派链):
--   - 三角方程: 单一线性角 u=a*x+b 的 sin/cos/tan/cot/sec/csc 多项式方程
--     (如 sin(x)=1/2, tan(x)^2=1, sin(x)=cos(x), sin(x)=a);
--     返回周期解族, 族表达式含自由整数参数 k (必要时 k1/k2 避冲突),
--     形如 vector(2*k*pi + 1/6*pi, 2*k*pi + 5/6*pi); 无实解/不可解返回空 vector 或 nil。
--   - 指数/对数: exp(u)=K, b^u=K (数值底 b>0), 符号参数 (exp(x)=a -> ln(a));
--     Lambert W 型 q*(a*x+b)*exp(a*x+b)+R=0 -> lambert_w(K) /
--     lambert_w_minus_one(K) (K<0 两支), 边界 K=-1/e -> -1, K=0 -> 0, K<-1/e -> 空。
--   - 零乘积分派 A*B=0 -> 合并各自解; 分式方程剔除分母零点 (验证时舍去无定义根);
--   - 绝对值方程 (多绝对值 2^n 符号分支 + 数值校验), 根式方程 (平方后校验增根);
--   - 含参数方程 (asin/ln 等以符号节点形式保留)。
--   - solve_system: 1..4 变量的线性方程组 (cas.matrix 数值/符号 rref 或消元),
--     2x2 非线性消元/代入, 线性代入消元递归, 双二次系统 (x^2,y^2 的 2x2 线性)。
--   - inequality: 含参数时委托 cas.parametric.parametric_inequality (守卫格式)。
--
-- 已知限制:
--   - 三角解族使 solve 对 sin(x)=0 等返回带自由参数 k 的解族 (非有限根列表);
--     旧调用方 (如 calculus.solve_roots_any) 需自行过滤含自由符号的参数根。
--   - 高次三角多项式 (非 sin/cos/tan 的多项式形式)、多个不同角度混合方程
--     (如 sin(x)+sin(2x)=0) 以及非初等角 (asin 不在特殊值表) 不保证展开为显式族。
--   - 幂指换元仅覆盖 c*exp(u)=R / c*b^u=R 单一指数项; 一般 exp(2x)-a*exp(x)+b 未自动换元。
--   - 分式方程 1/(x-a)=0 等恒不成立情形暂返回未求值而非空集 (依验证器可判定的部分处理)。
--   - Lambert W 的数值求值依赖 cas.numeric (无 lambert_w 数值实现时保留符号根)。
--   - 方程组仅支持至多 4 变量, 非线性仅限 2x2 消元/代入/双二次等简单结构。
local N = require("cas.numbers")
local R = N.R
local BI = N.I
local Nd = require("cas.node")
local E = require("cas.expr")
local numeric = require("cas.numeric")
local AS = require("cas.assumptions")
local SIMP = require("cas.simplify")

-- 内部统一使用不收集 conditional 的化简核心 (E.simplify 可能带条件收集)
-- @param e 表达式节点
-- @return 化简后的节点
local function simp(e) return SIMP.simplify(e) end

local M = {}

local ZERO_R = R.zero
local ONE_R = R.one
local HALF_R = R.rat(1, 2)

------------------------------------------------------------------------------
-- 通用小工具
------------------------------------------------------------------------------

-- 取变量名: 字符串或符号节点返回名字, 其余转字符串 (v -> string)
local function varname(v)
    if type(v) == "string" then return v end
    if type(v) == "table" and v.k == "sym" then return v.name end
    return tostring(v)
end

-- 字符串输入解析为表达式节点, 节点原样返回 (e -> node)
local function coerce(e)
    if type(e) == "string" then return E.parse(e) end
    return e
end

-- 条件/分支工具: 条件统一为谓词调用 positive/nonnegative/negative/nonpositive/zero/nonzero(expr)
local REL_PRED = { [">"] = "positive", [">="] = "nonnegative", ["<"] = "negative",
    ["<="] = "nonpositive", ["="] = "zero", ["!="] = "nonzero" }
-- 构造关系条件: 数值可直接判定时返回布尔节点, 否则返回谓词调用 (op, expr -> node)
local function rel0(op, expr)
    local e = simp(expr)
    if e.k == "num" then
        local z = R.is_zero(e.r)
        if op == "=" then return Nd.bool(z) end
        if op == "!=" then return Nd.bool(not z) end
        local neg = R.cmp(e.r, ZERO_R) < 0
        if op == ">" then return Nd.bool(not z and not neg) end
        if op == ">=" then return Nd.bool(not neg) end
        if op == "<" then return Nd.bool(neg) end
        if op == "<=" then return Nd.bool(neg or z) end
    end
    if e.k == "float" then
        local z = e.v == 0
        if op == "=" then return Nd.bool(z) end
        if op == "!=" then return Nd.bool(not z) end
        local neg = e.v < 0
        if op == ">" then return Nd.bool(not z and not neg) end
        if op == ">=" then return Nd.bool(not neg) end
        if op == "<" then return Nd.bool(neg) end
        if op == "<=" then return Nd.bool(neg or z) end
    end
    return Nd.call_raw(REL_PRED[op], { e })
end

-- 依据当前假设判定条件真值: true / false / nil(未知)
-- @param cond 谓词调用节点或布尔节点
-- @return true/false 可判定, nil 未知
local function eval_cond(cond)
    if cond == nil then return nil end
    if cond.k == "bool" then return cond.v end
    local ok, res = pcall(AS.holds, cond)
    if ok and res ~= nil then return res end
    -- 谓词条件借助 sign_of 再判定 (holds 对复合表达式推断较弱)
    if cond.k == "call" and #cond.args == 1 then
        local nm, arg = cond.name, cond.args[1]
        local sg = AS.sign_of(arg)
        if sg ~= nil then
            if nm == "positive" then return sg == 1 end
            if nm == "negative" then return sg == -1 end
            if nm == "nonnegative" then return sg >= 0 end
            if nm == "nonpositive" then return sg <= 0 end
            if nm == "zero" then return sg == 0 end
            if nm == "nonzero" then return sg ~= 0 end
        end
    end
    return nil
end

-- 生成条件分支: 条件被当前假设证明为真则省略, 证明为假则整支丢弃 (返回 nil)
-- @param value 分支值节点
-- @param conds 条件节点数组, 可为 nil
-- @return 有效分支值 (必要时包成 conditional), 条件被证伪返回 nil
local function mk_branch(value, conds)
    local rem = {}
    for _, c in ipairs(conds or {}) do
        local v = eval_cond(c)
        if v == false then return nil end
        if v ~= true then rem[#rem + 1] = c end
    end
    if #rem == 0 then return value end
    return AS.conditional(value, rem)
end

-- 已知某参数为 0 时先代入化简
-- @param F 表达式节点
-- @param var 当前求解变量名, 不参与代入
-- @return 代入已知零参数后的节点
local function apply_zero_assumptions(F, var)
    local ok, fs = pcall(Nd.free_symbols, F)
    if not ok or not fs then return F end
    local names = {}
    for name in pairs(fs) do
        if name ~= var and name ~= "pi" and name ~= "phi" and name ~= "I" and name ~= "e" then
            names[#names + 1] = name
        end
    end
    table.sort(names)
    for _, name in ipairs(names) do
        local sg = AS.sign_of(E.sym(name))
        if sg == 0 then
            local ok2, F2 = pcall(E.subs, F, name, Nd.num(ZERO_R))
            if ok2 then F = F2 end
        end
    end
    return F
end

-- 常量符号集合: 统计变量时排除 pi/phi/I/e
local CONST_SYMS = { pi = true, phi = true, I = true, ["e"] = true }

-- 判断节点是否数值为零 (n -> boolean)
local function is_zero_like(n)
    if n == nil then return false end
    if n.k == "num" then return R.is_zero(n.r) end
    if n.k == "float" then return n.v == 0 end
    return false
end

-- 数值 (re, im); 无法数值化返回 nil
-- @return 实部, 虚部 (number); 无法数值化返回 nil
local function node_num_pair(node)
    local ok, z = pcall(numeric.evaluate_complex, node)
    if ok and z[1] == z[1] and z[2] == z[2] then return z[1], z[2] end
    return nil
end

-- 整数最小公倍数 (a, b -> integer)
local function lcm_int(a, b)
    if a == 0 or b == 0 then return 0 end
    local x, y = a, b
    while y ~= 0 do x, y = y, x % y end
    return (a // x) * b
end

-- 浅拷贝数组 (t -> 新数组)
local function copy_table(t)
    local r = {}
    for i = 1, #t do r[i] = t[i] end
    return r
end

-- 推断默认求解变量: 字典序最小的非恒定自由符号 (F -> string)
local function infer_var(F)
    local set = {}
    for name in pairs(Nd.free_symbols(F)) do
        if not CONST_SYMS[name] then set[#set + 1] = name end
    end
    table.sort(set)
    if #set >= 1 then return set[1] end
    return "x"
end

------------------------------------------------------------------------------
-- 一元多项式 (有理系数). p[i] = x^(i-1) 的系数; 零多项式 = {}
------------------------------------------------------------------------------

-- 去掉多项式尾部零系数 (p -> p)
local function ptrim(p)
    local n = #p
    while n > 0 and R.is_zero(p[n]) do p[n] = nil; n = n - 1 end
    return p
end

-- 有理常数转常数多项式, 0 返回空表 (r -> p)
local function pconst(r)
    if R.is_zero(r) then return {} end
    return { r }
end

-- 多项式加法 (a, b -> p)
local function padd(a, b)
    local n = math.max(#a, #b)
    local r = {}
    for i = 1, n do
        local x = a[i] or ZERO_R
        local y = b[i] or ZERO_R
        r[i] = R.add(x, y)
    end
    return ptrim(r)
end

-- 多项式取负 (a -> p)
local function pneg(a)
    local r = {}
    for i = 1, #a do r[i] = R.neg(a[i]) end
    return r
end

-- 多项式减法 (a, b -> p)
local function psub(a, b) return padd(a, pneg(b)) end

-- 多项式数乘 (a, r -> p)
local function pscale(a, r)
    if R.is_zero(r) then return {} end
    local out = {}
    for i = 1, #a do out[i] = R.mul(a[i], r) end
    return out
end

-- 多项式乘法 (a, b -> p)
local function pmul(a, b)
    if #a == 0 or #b == 0 then return {} end
    local r = {}
    for i = 1, #a + #b - 1 do r[i] = ZERO_R end
    for i = 1, #a do
        local ai = a[i]
        if not R.is_zero(ai) then
            for j = 1, #b do
                r[i + j - 1] = R.add(r[i + j - 1], R.mul(ai, b[j]))
            end
        end
    end
    return ptrim(r)
end

-- 多项式非负整数次幂 (a, n -> p)
local function ppow(a, n)
    local r = { ONE_R }
    for _ = 1, n do r = pmul(r, a) end
    return r
end

-- 多项式带余除法 (a, b -> 商 q, 余式 r)
local function pdivmod(a, b)
    if #b == 0 then error("solve: polynomial division by zero") end
    local r = ptrim(copy_table(a))
    local db = #b - 1
    local lb = b[#b]
    local q = {}
    local dmax = #r - 1 - db
    if dmax < 0 then return {}, r end
    for i = 1, dmax + 1 do q[i] = ZERO_R end
    while #r > 0 and #r - 1 >= db do
        local d = #r - 1 - db
        local c = R.div(r[#r], lb)
        q[d + 1] = c
        if not R.is_zero(c) then
            for i = 1, #b do
                r[i + d] = R.sub(r[i + d] or ZERO_R, R.mul(c, b[i]))
            end
        end
        ptrim(r)
    end
    return ptrim(q), ptrim(r)
end

-- 多项式精确除法, 不能整除返回 nil (a, b -> q|nil)
local function pdiv_exact(a, b)
    local q, r = pdivmod(a, b)
    if #r == 0 then return q end
    return nil
end

-- 多项式首一化 (a -> p)
local function pmonic(a)
    if #a == 0 then return a end
    local lc = a[#a]
    if R.is_one(lc) then return a end
    return pscale(a, R.inv(lc))
end

-- 多项式最大公因式, 结果首一 (a, b -> p)
local function pgcd(a, b)
    a = ptrim(copy_table(a))
    b = ptrim(copy_table(b))
    local guard = 0
    while #b > 0 do
        guard = guard + 1
        if guard > 500 then break end
        local _, r = pdivmod(a, b)
        a = b
        b = r
    end
    return pmonic(a)
end

-- 形式导数 (a -> p)
local function pderiv(a)
    local r = {}
    for i = 2, #a do
        r[i - 1] = R.mul(a[i], R.rat(i - 1, 1))
    end
    return ptrim(r)
end

-- 有理数点求值, 霍纳法 (p, x: Rat -> Rat)
local function peval_rat(p, x)
    local s = ZERO_R
    for i = #p, 1, -1 do
        s = R.add(R.mul(s, x), p[i])
    end
    return s
end

-- 浮点系数点求值, 霍纳法 (p, x: number -> number)
local function peval_float(p, x)
    local s = 0.0
    for i = #p, 1, -1 do
        s = s * x + R.to_number(p[i])
    end
    return s
end

------------------------------------------------------------------------------
-- 常量有理数提取 与 表达式 -> 有理函数 (num/den)
------------------------------------------------------------------------------

-- 数值节点转有理数: num 直接取, float 按 15 位有效数字转分数 (e -> Rat|nil)
local function const_rat(e)
    if e.k == "num" then return e.r end
    if e.k == "float" then
        return R.from_string(string.format("%.15g", e.v))
    end
    return nil
end

-- 返回 num, den 两个多项式; 若含非有理系数/非整数幂/超越函数返回 nil
local to_ratfunc
-- @param e 表达式节点
-- @param var 变量名
-- @return 分子多项式, 分母多项式; 无法表示为有理函数时返回 nil
to_ratfunc = function(e, var)
    local k = e.k
    if k == "num" or k == "float" then
        local r = const_rat(e)
        if not r then return nil end
        return pconst(r), { ONE_R }
    end
    if k == "sym" then
        if e.name == var then return { ZERO_R, ONE_R }, { ONE_R } end
        return nil
    end
    if not Nd.depends(e, var) then
        local r = const_rat(e)
        if r then return pconst(r), { ONE_R } end
        return nil
    end
    if k == "add" then
        local n, d = {}, { ONE_R }
        for i = 1, #e.args do
            local ni, di = to_ratfunc(e.args[i], var)
            if not ni then return nil end
            local g = pgcd(d, di)
            local d1 = pdiv_exact(d, g) or d
            local di1 = pdiv_exact(di, g) or di
            local nn = padd(pmul(n, di1), pmul(ni, d1))
            local dd = pmul(d, di1)
            n, d = nn, dd
        end
        return n, d
    elseif k == "mul" then
        local n, d = { ONE_R }, { ONE_R }
        for i = 1, #e.args do
            local ni, di = to_ratfunc(e.args[i], var)
            if not ni then return nil end
            n = pmul(n, ni)
            d = pmul(d, di)
        end
        return n, d
    elseif k == "pow" then
        local en = e.e
        if en.k ~= "num" or not R.is_int(en.r) then return nil end
        local ei = BI.to_int(R.num(en.r))
        if not ei then return nil end
        if ei == 0 then return { ONE_R }, { ONE_R } end
        local bn, bd = to_ratfunc(e.b, var)
        if not bn then return nil end
        if ei > 0 then
            return ppow(bn, ei), ppow(bd, ei)
        end
        if #bn == 0 then return nil end
        return ppow(bd, -ei), ppow(bn, -ei)
    end
    return nil
end

------------------------------------------------------------------------------
-- 有理根提取
------------------------------------------------------------------------------

-- 整数最大公约数 (a, b -> integer)
local function gcd_int(a, b)
    while b ~= 0 do a, b = b, a % b end
    return a
end

-- 试除法质因数分解 (n -> { {质因子, 指数}, ... })
local function factor_int(n)
    local out = {}
    local d = 2
    local limit = 200000
    while d * d <= n and d <= limit do
        if n % d == 0 then
            local c = 0
            while n % d == 0 do n = n // d; c = c + 1 end
            out[#out + 1] = { d, c }
        end
        d = (d == 2) and 3 or (d + 2)
    end
    if n > 1 then out[#out + 1] = { n, 1 } end
    return out
end

-- 由质因数分解生成约数, 最多返回 cap 个 (n, cap -> 数组)
local function gen_divisors(n, cap)
    if n <= 0 then return {} end
    local fac = factor_int(n)
    local divs = { 1 }
    for _, pc in ipairs(fac) do
        local p, c = pc[1], pc[2]
        local base = copy_table(divs)
        local mul = 1
        for _ = 1, c do
            mul = mul * p
            for _, d0 in ipairs(base) do
                if #divs >= cap then return divs end
                divs[#divs + 1] = d0 * mul
            end
        end
    end
    return divs
end

-- 返回 roots = { {root=Rat, mult=n}, ... }, rem = 剩余多项式
-- @param p_in 有理系数多项式, 下标 i 对应 x^(i-1)
-- @return roots ({ {root=Rat, mult=n}, ... }), rem 剩余多项式
local function extract_rational_roots(p_in)
    local p = ptrim(copy_table(p_in))
    local roots = {}
-- 反复除以 (x - r) 提取重数并登记 (r -> 无返回值, 修改 roots 与 p)
    local function add_root(r)
        local cnt = 0
        while #p > 1 do
            if not R.is_zero(peval_rat(p, r)) then break end
            local q = pdiv_exact(p, { R.neg(r), ONE_R })
            if not q then break end
            p = q
            cnt = cnt + 1
        end
        if cnt > 0 then roots[#roots + 1] = { root = r, mult = cnt } end
    end
    if #p > 1 and R.is_zero(p[1]) then add_root(ZERO_R) end
    if #p <= 1 then return roots, p end

    local L = BI.ONE
    for i = 1, #p do
        L = BI.lcm(L, R.den(p[i]))
    end
    local ints = {}
    for i = 1, #p do
        ints[i] = BI.div(BI.mul(R.num(p[i]), L), R.den(p[i]))
    end
    local g = BI.ZERO
    for i = 1, #ints do g = BI.gcd(g, BI.abs(ints[i])) end
    if not BI.is_zero(g) and not BI.is_one(g) then
        for i = 1, #ints do ints[i] = BI.div(ints[i], g) end
    end
    local c0 = BI.to_int(BI.abs(ints[1]))
    local cn = BI.to_int(BI.abs(ints[#ints]))
    if not c0 or not cn or c0 <= 0 or cn <= 0 or c0 > 1000000000000 or cn > 1000000000000 then
        return roots, p
    end
    local ps = gen_divisors(c0, 1024)
    local qs = gen_divisors(cn, 1024)
    if #ps * #qs > 200000 then return roots, p end
    local tried = {}
    for _, pv in ipairs(ps) do
        for _, qv in ipairs(qs) do
            if gcd_int(pv, qv) == 1 then
                for _, sgn in ipairs({ 1, -1 }) do
                    local key = sgn .. "/" .. pv .. "/" .. qv
                    if not tried[key] then
                        tried[key] = true
                        local cand = R.rat(sgn * pv, qv)
                        if #p > 1 and R.is_zero(peval_rat(p, cand)) then
                            add_root(cand)
                        end
                    end
                end
            end
        end
        if #p <= 1 then break end
    end
    return roots, p
end

------------------------------------------------------------------------------
-- 平方自由分解 (Yun)
------------------------------------------------------------------------------

-- Yun 平方自由分解 (p_in -> { {poly=, mult=}, ... })
local function squarefree_decomp(p_in)
    local p = pmonic(ptrim(copy_table(p_in)))
    local out = {}
    if #p <= 1 then return out end
    local dp = pderiv(p)
    if #dp == 0 then
        out[#out + 1] = { poly = p, mult = 1 }
        return out
    end
    local c = pgcd(p, dp)
    local w = pdiv_exact(p, c)
    if not w then return { { poly = p, mult = 1 } } end
    local i = 1
    local guard = 0
    while #w > 1 and guard < 200 do
        guard = guard + 1
        local y = pgcd(w, c)
        local z = pdiv_exact(w, y)
        if z and #z > 1 then
            out[#out + 1] = { poly = pmonic(z), mult = i }
        end
        w = y
        local c2 = pdiv_exact(c, y)
        c = c2 or { ONE_R }
        i = i + 1
    end
    if #w > 1 then
        out[#out + 1] = { poly = pmonic(w), mult = i }
    end
    return out
end

------------------------------------------------------------------------------
-- 实数多项式数值求根 (导数递归隔离 + 二分)
------------------------------------------------------------------------------

-- 浮点系数多项式求值, 霍纳法 (c, x -> number)
local function fpoly_eval(c, x)
    local s = 0.0
    for i = #c, 1, -1 do s = s * x + c[i] end
    return s
end

-- 实系数多项式全部实根: 递归导数隔离临界区间后逐个二分 (c_in -> 数值数组)
local function real_poly_roots(c_in)
    local c = copy_table(c_in)
-- 递归求导降次隔离单调区间后求根 (cc -> 根数组)
    local function solve(cc)
        local m = #cc - 1
        if m < 1 then return {} end
        if m == 1 then return { -cc[1] / cc[2] } end
        local dc = {}
        for i = 2, #cc do dc[i - 1] = cc[i] * (i - 1) end
        local crit = solve(dc)
        table.sort(crit)
        local lead = cc[#cc]
        local Rr = 0.0
        for i = 1, m do
            local v = math.abs(cc[i] / lead)
            if v > Rr then Rr = v end
        end
        Rr = 1.0 + Rr
        local pts = { -Rr }
        for _, x in ipairs(crit) do
            if x > -Rr and x < Rr and x == x and math.abs(x) < math.huge then
                pts[#pts + 1] = x
            end
        end
        pts[#pts + 1] = Rr
        local roots = {}
-- 求值简写 (x -> number)
        local function f(x) return fpoly_eval(cc, x) end
        for i = 1, #pts - 1 do
            local a, b = pts[i], pts[i + 1]
            local fa, fb = f(a), f(b)
            if fa == 0 then
                roots[#roots + 1] = a
            elseif fb == 0 then
                roots[#roots + 1] = b
            elseif (fa < 0) ~= (fb < 0) then
                local lo, hi, flo = a, b, fa
                for _ = 1, 200 do
                    local mid = 0.5 * (lo + hi)
                    if mid == lo or mid == hi then break end
                    local fmid = f(mid)
                    if fmid == 0 then lo, hi = mid, mid; break end
                    if (flo < 0) ~= (fmid < 0) then hi = mid else lo = mid; flo = fmid end
                    if math.abs(hi - lo) <= 1e-15 * (1 + math.abs(mid)) then break end
                end
                roots[#roots + 1] = 0.5 * (lo + hi)
            end
        end
        table.sort(roots)
        local out = {}
        for _, r in ipairs(roots) do
            if #out == 0 or math.abs(r - out[#out]) > 1e-9 * math.max(1, math.abs(r)) then
                out[#out + 1] = r
            end
        end
        return out
    end
    return solve(c)
end

------------------------------------------------------------------------------
-- Durand-Kerner 复根
------------------------------------------------------------------------------

-- Durand-Kerner 迭代求全部复根 (c_in -> { {实部, 虚部}, ... })
local function durand_kerner(c_in)
    local c = copy_table(c_in)
    local n = #c - 1
    if n < 1 then return {} end
    local lead = c[#c]
    local a = {}
    for i = 1, #c do a[i] = c[i] / lead end
    if n == 1 then return { { -a[1], 0.0 } } end
    local rad = 0.0
    for i = 1, n do
        local v = math.abs(a[i])
        if v > rad then rad = v end
    end
    rad = 1.0 + rad
    local zr, zi = {}, {}
    for k = 0, n - 1 do
        local ang = 2 * math.pi * k / n + 0.4
        zr[k + 1] = rad * math.cos(ang)
        zi[k + 1] = rad * math.sin(ang)
    end
    for _ = 1, 1000 do
        local maxd = 0.0
        for i = 1, n do
            local pr, pim = a[#a], 0.0
            for j = #a - 1, 1, -1 do
                local nr = pr * zr[i] - pim * zi[i] + a[j]
                local ni = pr * zi[i] + pim * zr[i]
                pr, pim = nr, ni
            end
            local dr, di = 1.0, 0.0
            for j = 1, n do
                if j ~= i then
                    local xr, xi = zr[i] - zr[j], zi[i] - zi[j]
                    dr, di = dr * xr - di * xi, dr * xi + di * xr
                end
            end
            local den = dr * dr + di * di
            if den == 0 then den = 1e-300 end
            local qr = (pr * dr + pim * di) / den
            local qi = (pim * dr - pr * di) / den
            zr[i] = zr[i] - qr
            zi[i] = zi[i] - qi
            local mag = math.sqrt(qr * qr + qi * qi)
            if mag > maxd then maxd = mag end
        end
        if maxd < 1e-15 then break end
    end
    local roots = {}
    for i = 1, n do roots[i] = { zr[i], zi[i] } end
    return roots
end

------------------------------------------------------------------------------
-- 二次方程精确解
------------------------------------------------------------------------------

-- 虚部为零时返回实节点, 否则构造 complex 调用 (re, im -> node)
local function make_complex(re, im)
    if is_zero_like(im) then return re end
    return E.call("complex", re, im)
end

------------------------------------------------------------------------------
-- 规避核心 simplify 的 1/sqrt(r) 错误化简(核心已冻结): 自行有理化
------------------------------------------------------------------------------

-- 节点取负, 尽量直接翻转符号项 (n -> node)
local function neg_node(n)
    if n.k == "add" then
        local args = {}
        for i = 1, #n.args do args[i] = neg_node(n.args[i]) end
        return E.add(args)
    elseif n.k == "num" then
        return Nd.num(R.neg(n.r))
    elseif n.k == "float" then
        return Nd.float(-n.v)
    elseif n.k == "mul" and n.args[1] and n.args[1].k == "num" then
        local args = { Nd.num(R.neg(n.args[1].r)) }
        for i = 2, #n.args do args[#args + 1] = n.args[i] end
        return E.mul(args)
    end
    return E.neg(n)
end

-- 若 b = c*sqrt(r) (c 有理, r 正有理数) 返回 c, r; 否则 nil
-- @param b 分母节点
-- @return 有理系数 c, 被开方数 r (均为 Rat); 不匹配返回 nil
local function sqrt_den(b)
    if b.k == "pow" and b.e.k == "num" and R.cmp(b.e.r, HALF_R) == 0 and b.b.k == "num" then
        if R.cmp(b.b.r, ZERO_R) > 0 and not R.is_one(b.b.r) then
            return ONE_R, b.b.r
        end
        return nil
    elseif b.k == "mul" then
        local c = ONE_R
        local rr = nil
        for _, f in ipairs(b.args) do
            if f.k == "num" then
                c = R.mul(c, f.r)
            elseif f.k == "pow" and f.e.k == "num" and R.cmp(f.e.r, HALF_R) == 0 and f.b.k == "num" then
                if rr or R.cmp(f.b.r, ZERO_R) <= 0 or R.is_one(f.b.r) then return nil end
                rr = f.b.r
            else
                return nil
            end
        end
        if rr and not R.is_zero(c) then return c, rr end
    end
    return nil
end

-- a / b, 对 b 含 sqrt(有理数) 的情形做有理化, 避免核心 1/sqrt(r) -> sqrt(r) 的错误
-- @param a 被除节点
-- @param b 除数节点
-- @return 商节点
local function div_node(a, b)
    local c, r = sqrt_den(b)
    if c and r then
        local inv = R.inv(R.mul(c, r))
        return E.mul(a, E.sqrt(Nd.num(r)), Nd.num(inv))
    end
    return E.div(a, b)
end

-- base^k (k 为有理数), 避免负的非整数指数作用在有理数上触发核心缺陷
-- @param base 底数节点
-- @param k 有理指数 (Rat)
-- @return 幂节点
local function rat_pow_node(base, k)
    if R.cmp(k, ZERO_R) < 0 and not R.is_int(k) and base.k == "num" then
        return div_node(E.num(1), E.pow(base, Nd.num(R.neg(k))))
    end
    return E.pow(base, Nd.num(k))
end

-- 线性方程 A*x + B = 0 的根, 规范化符号
-- @param A 一次项系数节点
-- @param B 常数项节点
-- @return A*x + B = 0 的根节点
local function linear_root(A, B)
    if A.k == "num" and R.cmp(A.r, ZERO_R) < 0 then
        return div_node(B, Nd.num(R.neg(A.r)))
    end
    return div_node(neg_node(B), A)
end

-- exp(rhs) 的简化: exp(c*ln(g)) = g^c
-- @param rhs 指数上的表达式节点
-- @return 化简后的 exp(rhs) 节点
local function exp_of(rhs)
    if rhs.k == "call" and rhs.name == "ln" and #rhs.args == 1 then
        return rhs.args[1]
    end
    if rhs.k == "mul" then
        local c = nil
        local g = nil
        local ok = true
        for _, f in ipairs(rhs.args) do
            if f.k == "num" then
                c = c and R.mul(c, f.r) or f.r
            elseif f.k == "call" and f.name == "ln" and #f.args == 1 and not g then
                g = f.args[1]
            else
                ok = false
                break
            end
        end
        if ok and g and c then
            if R.is_zero(c) then return E.num(1) end
            return rat_pow_node(g, c)
        end
    end
    return E.call("exp", rhs)
end

local solve_quadratic
-- 有理系数二次方程精确解
-- @param p 多项式系数数组, p[i] 为 x^(i-1) 的系数
-- @param var 求解变量名
-- @param domain 数域, "real" 或 "complex"
-- @return 根节点数组
solve_quadratic = function(p, var, domain)
    local a = p[3] or ZERO_R
    local b = p[2] or ZERO_R
    local c = p[1] or ZERO_R
    local out = {}
    local D = R.sub(R.mul(b, b), R.mul(R.rat(4, 1), R.mul(a, c)))
    local twoa = R.mul(R.rat(2, 1), a)
    local negb = R.neg(b)
    if R.is_zero(D) then
        out[#out + 1] = Nd.num(R.div(negb, twoa))
    elseif R.cmp(D, ZERO_R) > 0 then
        local s = R.sqrt(D)
        if s then
            out[#out + 1] = Nd.num(R.div(R.add(negb, s), twoa))
            out[#out + 1] = Nd.num(R.div(R.sub(negb, s), twoa))
        else
            local rad = E.sqrt(Nd.num(D))
            local bnode = Nd.num(negb)
            local anode = Nd.num(twoa)
            out[#out + 1] = E.div(E.add(bnode, rad), anode)
            out[#out + 1] = E.div(E.sub(bnode, rad), anode)
        end
    else
        if domain == "complex" then
            local re = E.div(Nd.num(negb), Nd.num(twoa))
            local rad = E.sqrt(Nd.num(R.neg(D)))
            local im = E.div(rad, Nd.num(twoa))
            out[#out + 1] = make_complex(re, E.neg(im))
            out[#out + 1] = make_complex(re, im)
        end
    end
    return out
end

------------------------------------------------------------------------------
-- 多项式求根
------------------------------------------------------------------------------

-- 判断多项式是否只含偶次幂 (p -> boolean)
local function is_even_poly(p)
    for i = 2, #p, 2 do
        if not R.is_zero(p[i]) then return false end
    end
    return true
end

-- 取节点实数值, 虚部相对显著时返回 nil (node -> number|nil)
local function real_value_of(node)
    local zr, zi = node_num_pair(node)
    if zr == nil then return nil end
    if math.abs(zi) > 1e-12 * math.max(1, math.abs(zr)) then return nil end
    return zr
end

-- 双二次 (偶多项式次数 4): q(y) = a y^2 + b y + c, y = x^2
-- @param rem 四次偶多项式系数
-- @param var 变量名
-- @param domain 数域
-- @return 成功标志 ok, 根节点数组 (无法精确处理时 ok=false)
local function solve_biquadratic(rem, var, domain)
    local q = { rem[1], rem[3] or ZERO_R, rem[5] or ZERO_R }
    local ynodes = solve_quadratic(q, var, "complex")
    local out = {}
    for _, y in ipairs(ynodes) do
        local yval = real_value_of(y)
        if yval == nil then return false, nil end
        if is_zero_like(y) then
            out[#out + 1] = Nd.num(ZERO_R)
        elseif yval > 1e-14 then
            local s = E.sqrt(y)
            out[#out + 1] = s
            out[#out + 1] = E.neg(s)
        elseif yval < -1e-14 then
            if domain == "complex" then
                local s = E.sqrt(E.neg(y))
                out[#out + 1] = E.call("complex", Nd.num(ZERO_R), s)
                out[#out + 1] = E.call("complex", Nd.num(ZERO_R), E.neg(s))
            end
        else
            -- y 数值近似 0 但非精确零: 用数值根
            return false, nil
        end
    end
    return true, out
end

-- 剩余因子的数值求根 (rem, var, domain -> 节点数组)
local function numeric_poly_roots(rem, var, domain)
    local c = {}
    for i = 1, #rem do c[i] = R.to_number(rem[i]) end
    while #c > 1 and c[#c] == 0 do c[#c] = nil end
    local out = {}
    if #c <= 1 then return out end
    if domain == "real" then
        local xs = real_poly_roots(c)
        for _, x in ipairs(xs) do
            if x == 0 then x = 0.0 end
            out[#out + 1] = Nd.float(x)
        end
    else
        local zs = durand_kerner(c)
        for _, z in ipairs(zs) do
            local re, im = z[1], z[2]
            local mag = math.max(math.abs(re), math.abs(im), 1.0)
            if math.abs(im) <= 1e-10 * mag then
                out[#out + 1] = Nd.float(re)
            else
                out[#out + 1] = E.call("complex", Nd.float(re), Nd.float(im))
            end
        end
    end
    return out
end

-- 对一个平方自由因子求全部互异根 (不重复)
-- @param f 平方自由因子多项式
-- @param var 变量名
-- @param domain 数域
-- @return 互异根节点数组
local function solve_factor_roots(f, var, domain)
    local out = {}
    local rroots, rem = extract_rational_roots(f)
    for _, rr in ipairs(rroots) do out[#out + 1] = Nd.num(rr.root) end
    rem = ptrim(rem)
-- 把列表中的节点追加到 out (list -> 无返回值)
    local function append(list)
        for _, n in ipairs(list) do out[#out + 1] = n end
    end
    while #rem > 1 do
        local d = #rem - 1
        if d == 1 then
            out[#out + 1] = Nd.num(R.div(R.neg(rem[1]), rem[2]))
            rem = {}
        elseif d == 2 then
            append(solve_quadratic(rem, var, domain))
            rem = {}
        elseif d == 4 and is_even_poly(rem) then
            local ok, nodes = solve_biquadratic(rem, var, domain)
            if ok then
                append(nodes)
                rem = {}
            else
                break
            end
        else
            break
        end
    end
    if #rem > 1 then
        append(numeric_poly_roots(rem, var, domain))
    end
    return out
end

-- 按数值比较节点 (先实部后虚部), 近似相等返回 nil (a, b -> boolean|nil)
local function node_numeric_cmp(a, b)
    local ar, ai = node_num_pair(a)
    local br, bi = node_num_pair(b)
    if ar and br then
        local tol = 1e-12 * math.max(1, math.abs(ar), math.abs(br))
        if math.abs(ar - br) > tol then return ar < br end
        local toli = 1e-12 * math.max(1, math.abs(ai), math.abs(bi))
        if math.abs(ai - bi) > toli then return ai < bi end
        return nil
    end
    if ar then return true end
    if br then return false end
    return nil
end

-- 对 entries ({node=, mult=}) 按数值升序排序
-- @param entries { node=, mult= } 数组
-- @return 按数值升序排序后的新数组
local function sort_entries(entries)
    local idx = {}
    for i = 1, #entries do idx[i] = i end
    table.sort(idx, function(i, j)
        local c = node_numeric_cmp(entries[i].node, entries[j].node)
        if c ~= nil then return c end
        local ka, kb = Nd.key(entries[i].node), Nd.key(entries[j].node)
        if ka ~= kb then return ka < kb end
        return i < j
    end)
    local out = {}
    for k, i in ipairs(idx) do out[k] = entries[i] end
    return out
end

-- 去重 (按结构 key; 或数值近似相同的近似解)
-- @param nodes 根节点数组
-- @return 按结构键与数值容差去重后的数组
local function dedupe_nodes(nodes)
    local out, seen = {}, {}
    for _, n in ipairs(nodes) do
        local k = Nd.key(n)
        if not seen[k] then
            local dup = false
            local is_approx = (n.k == "float") or (n.k == "call" and n.name == "complex")
            if is_approx then
                local zr, zi = node_num_pair(n)
                if zr then
                    for _, m in ipairs(out) do
                        local mr, mi = node_num_pair(m)
                        if mr then
                            local tol = 1e-10 * math.max(1, math.abs(zr), math.abs(mr))
                            local toli = 1e-10 * math.max(1, math.abs(zi), math.abs(mi))
                            if math.abs(zr - mr) <= tol and math.abs(zi - mi) <= toli then
                                dup = true
                                break
                            end
                        end
                    end
                end
            end
            if not dup then
                seen[k] = true
                out[#out + 1] = n
            end
        end
    end
    return out
end

-- 多项式 p 的全部互异根及重数, 按升序: 返回 entries = { {node=, mult=}, ... }
-- @param p_in 多项式系数
-- @param var 变量名
-- @param domain 数域
-- @return { {node=, mult=}, ... } 按升序排列的全部互异根及重数
local function distinct_poly_roots(p_in, var, domain)
    local p = ptrim(copy_table(p_in))
    if #p <= 1 then return {} end
    local sqf = squarefree_decomp(p)
    local entries = {}
    for _, item in ipairs(sqf) do
        local nodes = solve_factor_roots(item.poly, var, domain)
        for _, nd in ipairs(nodes) do
            entries[#entries + 1] = { node = nd, mult = item.mult }
        end
    end
    entries = sort_entries(entries)
    local merged = {}
    for _, e in ipairs(entries) do
        local last = merged[#merged]
        local isdup = false
        if last then
            local c = node_numeric_cmp(last.node, e.node)
            if c == nil then
                local ar, ai = node_num_pair(last.node)
                local br, bi = node_num_pair(e.node)
                if ar and br then
                    local tol = 1e-9 * math.max(1, math.abs(ar), math.abs(br))
                    if math.abs(ar - br) <= tol and math.abs(ai - bi) <= tol then isdup = true end
                end
            end
        end
        if not isdup then merged[#merged + 1] = e end
    end
    return merged
end

------------------------------------------------------------------------------
-- 多项式/有理函数方程
------------------------------------------------------------------------------

-- 复数点霍纳求值, 用于判断分母是否为零 (den, zr, zi -> 模长, 缩放量)
local function peval_complex_float(den, zr, zi)
    local dr, di = 0.0, 0.0
    local scale = 0.0
    local az = math.sqrt(zr * zr + zi * zi)
    local pw = 1.0
    for i = 1, #den do
        local c = R.to_number(den[i])
        dr, di = dr * zr - di * zi + c, dr * zi + di * zr
        scale = scale + math.abs(c) * pw
        pw = pw * az
    end
    if scale == 0 then scale = 1 end
    return math.sqrt(dr * dr + di * di), scale
end

-- 检验候选根代入分母是否非零 (有理根用精确有理判别)
-- @param den 分母多项式
-- @param node 候选根节点
-- @return 分母在该点非零为 true
local function root_den_ok(den, node)
    if #den <= 1 then return true end
    if node.k == "num" then
        return not R.is_zero(peval_rat(den, node.r))
    end
    local zr, zi = node_num_pair(node)
    if zr == nil then return true end
    local mag, scale = peval_complex_float(den, zr, zi)
    return mag > 1e-8 * scale
end

-- 解有理方程 num/den = 0: 约去公因式后求分子根并剔除分母零点 (num, den, var, domain -> 节点数组或 "all")
local function solve_rational(num, den, var, domain)
    if #num == 0 then return "all" end
    local g = pgcd(num, den)
    local num2 = num
    if #g > 1 then
        local q = pdiv_exact(num, g)
        if q then num2 = q end
    end
    local entries = distinct_poly_roots(num2, var, domain)
    local out = {}
    for _, en in ipairs(entries) do
        if root_den_ok(den, en.node) then
            out[#out + 1] = en.node
        end
    end
    return out
end

------------------------------------------------------------------------------
-- 数值检验 (对原方程)
------------------------------------------------------------------------------

-- 代入 rootnode 后数值求值 (node, var, rootnode -> 实部, 虚部 或 nil)
local function eval_expr_at(node, var, rootnode)
    local ok, sub = pcall(E.subs, node, var, rootnode)
    if not ok then return nil end
    local ok1, v = pcall(numeric.evaluate_number, sub)
    if ok1 then return v, 0.0 end
    local ok2, z = pcall(numeric.evaluate_complex, sub)
    if ok2 then return z[1], z[2] end
    return nil
end

-- 判断 F(root) 是否 (数值) 为 0
-- @param F 原方程左端节点
-- @param var 变量名
-- @param rootnode 候选根
-- @return 数值为零 true, 明显非零 false, 无法求值 nil
local function verify_root(F, var, rootnode)
    local terms = (F.k == "add") and F.args or { F }
    local sr, si = 0.0, 0.0
    local scale = 0.0
    for i = 1, #terms do
        local r, im = eval_expr_at(terms[i], var, rootnode)
        if r == nil then return nil end   -- 无法数值求值 (含符号参数): 不判定
        sr = sr + r
        si = si + im
        scale = scale + math.sqrt(r * r + im * im)
    end
    local mag = math.sqrt(sr * sr + si * si)
    return mag <= 1e-6 * math.max(1.0, scale)
end

-- 只保留数值检验通过或无法检验的根 (Forig, var, nodes -> 节点数组)
local function filter_verified(Forig, var, nodes)
    local out = {}
    for _, n in ipairs(nodes) do
        local v = verify_root(Forig, var, n)
        if v == nil or v then out[#out + 1] = n end
    end
    return out
end

------------------------------------------------------------------------------
-- 局部展开 (用于根式消去)
------------------------------------------------------------------------------

-- 两已展开项相乘并展开成和, 项数超限时退回未展开形式 (a, b -> node)
local function mul_expanded(a, b)
    -- a, b 已展开; 返回乘积的展开和
    local al = (a.k == "add") and a.args or { a }
    local bl = (b.k == "add") and b.args or { b }
    local terms = {}
    for i = 1, #al do
        for j = 1, #bl do
            local p = E.mul(al[i], bl[j])
            if p.k == "add" then
                for _, t in ipairs(p.args) do terms[#terms + 1] = t end
            else
                terms[#terms + 1] = p
            end
            if #terms > 400 then return E.mul(a, b) end
        end
    end
    return E.add(terms)
end

-- 局部展开乘方与乘积, 用于根式消去 (e -> node)
local function expand_local(e)
    local k = e.k
    if k == "add" then
        local args = {}
        for i = 1, #e.args do
            local ea = expand_local(e.args[i])
            if ea.k == "add" then
                for j = 1, #ea.args do args[#args + 1] = ea.args[j] end
            else
                args[#args + 1] = ea
            end
        end
        return E.add(args)
    elseif k == "mul" then
        local acc = nil
        for i = 1, #e.args do
            local ef = expand_local(e.args[i])
            if acc == nil then acc = ef else acc = mul_expanded(acc, ef) end
        end
        return acc or E.num(1)
    elseif k == "pow" then
        local ex = e.e
        if ex.k == "num" and R.is_int(ex.r) then
            local n = BI.to_int(R.num(ex.r))
            if n and n >= 2 and n <= 6 then
                local base = expand_local(e.b)
                if base.k ~= "add" then return E.pow(base, ex) end
                local acc = base
                for _ = 2, n do acc = mul_expanded(acc, base) end
                return acc
            end
        end
        return e
    end
    return e
end

------------------------------------------------------------------------------
-- 通用线性提取: F = A*var + B (A, B 与 var 无关)
------------------------------------------------------------------------------

-- 提取 F = A*var + B 中的系数, 非线性时返回 nil (F, var -> A, B|nil)
local function linear_coeffs(F, var)
    local ok, B = pcall(E.subs, F, var, E.num(0))
    if not ok then return nil end
    local ok2, F1 = pcall(E.subs, F, var, E.num(1))
    if not ok2 then return nil end
    local A = E.sub(F1, B)
    local diff = simp(E.sub(F, E.add(E.mul(A, E.sym(var)), B)))
    if not (diff.k == "num" and R.is_zero(diff.r)) then return nil end
    return A, B
end

------------------------------------------------------------------------------
-- 根式方程 / 对数方程 / 指数方程 辅助
------------------------------------------------------------------------------

-- 是否为 1/2 次幂节点 (e -> boolean)
local function is_sqrt_pow(e)
    return e.k == "pow" and e.e.k == "num" and R.cmp(e.e.r, HALF_R) == 0
end

-- 表达式中是否含依赖 var 的平方根 (e, var -> boolean)
local function contains_var_sqrt(e, var)
    if is_sqrt_pow(e) and Nd.depends(e, var) then return true end
    for _, c in ipairs(Nd.children(e)) do
        if contains_var_sqrt(c, var) then return true end
    end
    return false
end

-- 是否含除平方根外的分数次幂 (e, var -> boolean)
local function has_other_frac_pow(e, var)
    if e.k == "pow" and e.e.k == "num" and not R.is_int(e.e.r) then
        if R.cmp(e.e.r, HALF_R) ~= 0 and Nd.depends(e, var) then return true end
    end
    for _, c in ipairs(Nd.children(e)) do
        if has_other_frac_pow(c, var) then return true end
    end
    return false
end

-- 逐次移项平方消去根式, 最多 12 轮; 失败返回 nil (F, var -> node|nil)
local function eliminate_radicals(F, var)
    local cur = simp(F)
    for _ = 1, 12 do
        cur = expand_local(simp(cur))
        if not contains_var_sqrt(cur, var) then return cur end
        local terms = (cur.k == "add") and cur.args or { cur }
        local idx
        for i = 1, #terms do
            if contains_var_sqrt(terms[i], var) then idx = i; break end
        end
        if not idx then return nil end
        local S = terms[idx]
        local Rr = E.sub(cur, S)
        cur = E.sub(E.pow(S, E.num(2)), E.pow(Rr, E.num(2)))
    end
    return nil
end

-- 表达式中是否含依赖 var 的 ln/log10 (e, var -> boolean)
local function contains_log(e, var)
    if e.k == "call" and (e.name == "ln" or e.name == "log10") and #e.args == 1 and Nd.depends(e, var) then
        return true
    end
    for _, c in ipairs(Nd.children(e)) do
        if contains_log(c, var) then return true end
    end
    return false
end

-- 把加项 t 分解为 c*ln(g) / c*log10(g); 返回 c(Rat), g 或 nil
-- @param t 加项节点
-- @param var 变量名
-- @param fname 对数函数名, "ln" 或 "log10"
-- @return 系数 c (Rat), 真数 g; 不匹配返回 nil
local function log_term_split(t, var, fname)
    if t.k == "call" and t.name == fname and #t.args == 1 then
        return ONE_R, t.args[1]
    end
    if t.k == "mul" then
        local coeff = ONE_R
        local logarg = nil
        for i = 1, #t.args do
            local f = t.args[i]
            if f.k == "num" then
                coeff = R.mul(coeff, f.r)
            elseif f.k == "call" and f.name == fname and #f.args == 1 then
                if logarg ~= nil then return nil end
                logarg = f.args[1]
            else
                return nil
            end
        end
        if logarg then return coeff, logarg end
    end
    return nil
end

-- 取出顶层加项列表 (F -> 节点数组)
local function split_top_add(F)
    if F.k == "add" then return F.args end
    return { F }
end

-- 表达式中是否含依赖 var 的 abs (e, var -> boolean)
local function contains_abs(e, var)
    if e.k == "call" and e.name == "abs" and #e.args == 1 and Nd.depends(e, var) then return true end
    for _, c in ipairs(Nd.children(e)) do
        if contains_abs(c, var) then return true end
    end
    return false
end

-- 提取单项为 coeff*|g| 形式 (t, var -> coeff, g 或 nil)
local function abs_term_split(t, var)
    if t.k == "call" and t.name == "abs" and #t.args == 1 and Nd.depends(t.args[1], var) then
        return ONE_R, t.args[1]
    end
    if t.k == "mul" then
        local coeff = ONE_R
        local arg = nil
        for i = 1, #t.args do
            local f = t.args[i]
            if f.k == "num" then
                coeff = R.mul(coeff, f.r)
            elseif f.k == "call" and f.name == "abs" and #f.args == 1 and Nd.depends(f.args[1], var) then
                if arg ~= nil then return nil end
                arg = f.args[1]
            else
                return nil
            end
        end
        if arg then return coeff, arg end
    end
    return nil
end

------------------------------------------------------------------------------
-- 前向声明
------------------------------------------------------------------------------
local solve_F
local try_exp_eq
local try_exp_two_term
local try_log_eq
local try_abs_eq
local try_binomial_eq
local linear_rat

------------------------------------------------------------------------------
-- 指数方程换元
------------------------------------------------------------------------------

-- 有理数 a 的 k 次幂, 仅处理 a>0 且分母不超过 64 (a, k: Rat -> Rat|nil)
local function rational_pow_rat(a, k)
    if R.is_zero(k) then return ONE_R end
    if R.cmp(a, ZERO_R) <= 0 then return nil end
    local p = BI.to_int(R.num(k))
    local q = BI.to_int(R.den(k))
    if not p or not q or q > 64 then return nil end
    if q == 1 then return R.pow(a, p) end
    local rt = R.nthroot(a, q)
    if not rt then return nil end
    return R.pow(rt, p)
end

-- 若存在有理数 r 使 b^r = A (b, A 正有理数) 返回 r, 否则 nil
-- @param b 底数 (Rat, 正数)
-- @param A 幂值 (Rat, 正数)
-- @return 有理数 r 使 b^r = A; 否则 nil
local function rational_log(b, A)
    if R.is_one(A) then return ZERO_R end
    if R.is_one(b) then return nil end
    if R.cmp(b, A) == 0 then return ONE_R end
    local bv = R.to_number(b)
    local av = R.to_number(A)
    if bv <= 0 or av <= 0 then return nil end
    local rv = math.log(av) / math.log(bv)
    if rv ~= rv or math.abs(rv) > 1e6 then return nil end
    for q = 1, 64 do
        local p = math.floor(rv * q + 0.5)
        if p ~= 0 and math.abs(rv - p / q) < 1e-10 then
            if R.cmp(R.pow(b, p), R.pow(A, q)) == 0 then return R.rat(p, q) end
        end
    end
    return nil
end

-- 线性有理表达式: 返回 k, m (Rat) 使 expr = k*x + m; 否则 nil
-- @param expr 表达式节点
-- @param var 变量名
-- @return 斜率 k, 截距 m (Rat); 非一次有理式返回 nil
linear_rat = function(expr, var)
    local num, den = to_ratfunc(expr, var)
    if not num then return nil end
    if #den ~= 1 then return nil end
    local dv = den[1]
    if R.is_zero(dv) then return nil end
    if #num > 2 then return nil end
    local m = num[1] and R.div(num[1], dv) or ZERO_R
    local k = num[2] and R.div(num[2], dv) or ZERO_R
    return k, m
end

-- 分解一个加项为 coeff * (A^x 或 exp(K x) 或常数)
-- 返回 ok, coeff(Rat), kind("rat"|"e"|"none"), info
-- @param term 单个加项节点
-- @param var 变量名
-- @return ok, 系数 coeff (Rat), 类型 kind ("rat"/"e"/"none"), 附加信息 info (底数 A 或指数斜率 K)
local function decompose_exp_term(term, var)
    local factors
    if term.k == "mul" then factors = term.args else factors = { term } end
    local coeff = ONE_R
    local hasRat, hasE = false, false
    local A = ONE_R
    local K = ZERO_R
    for i = 1, #factors do
        local f = factors[i]
        if f.k == "num" then
            coeff = R.mul(coeff, f.r)
        elseif f.k == "float" then
            return false
        elseif f.k == "call" and f.name == "exp" and #f.args == 1 then
            local k, m = linear_rat(f.args[1], var)
            if not k then return false end
            if not R.is_zero(m) then return false end
            if not R.is_zero(k) then
                hasE = true
                K = R.add(K, k)
            end
        elseif f.k == "pow" then
            local base = const_rat(f.b)
            if not base or R.cmp(base, ZERO_R) <= 0 then return false end
            if not R.is_one(base) then
                local k, m = linear_rat(f.e, var)
                if not k then return false end
                if R.is_zero(k) then
                    local am = rational_pow_rat(base, m)
                    if not am then return false end
                    coeff = R.mul(coeff, am)
                else
                    local am = rational_pow_rat(base, m)
                    if not am then return false end
                    local ak = rational_pow_rat(base, k)
                    if not ak then return false end
                    coeff = R.mul(coeff, am)
                    hasRat = true
                    A = R.mul(A, ak)
                end
            end
        else
            return false
        end
    end
    if hasRat and hasE then return false end
    if hasRat then
        if R.is_one(A) then return true, coeff, "none" end
        return true, coeff, "rat", A
    elseif hasE then
        if R.is_zero(K) then return true, coeff, "none" end
        return true, coeff, "e", K
    else
        return true, coeff, "none"
    end
end

-- 同底指数方程换元: 把 A^(k*x) 各项合并为关于公共底的多项式
-- @param F 方程左端节点
-- @param var 变量名
-- @param domain 数域
-- @param depth 递归深度
-- @return 根节点数组; 不适用或失败返回 nil
try_exp_eq = function(F, var, domain, depth)
    local terms = split_top_add(F)
    local parsed = {}
    local anyExp = false
    local hasRatBase, hasEBase = false, false
    for i = 1, #terms do
        local ok, coeff, kind, info = decompose_exp_term(terms[i], var)
        if not ok then return nil end
        parsed[#parsed + 1] = { coeff = coeff, kind = kind, info = info }
        if kind == "rat" then hasRatBase = true; anyExp = true
        elseif kind == "e" then hasEBase = true; anyExp = true end
    end
    if not anyExp then return nil end
    if hasRatBase and hasEBase then return nil end
    local b
    local rlist = {}
    if hasEBase then
        b = "e"
        for _, pt in ipairs(parsed) do
            if pt.kind == "e" then rlist[#rlist + 1] = pt.info
            elseif pt.kind == "none" then rlist[#rlist + 1] = ZERO_R
            else return nil end
        end
    else
        local bases, seen = {}, {}
        for _, pt in ipairs(parsed) do
            if pt.kind == "rat" then
                local k = R.tostring(pt.info)
                if not seen[k] then seen[k] = true; bases[#bases + 1] = pt.info end
            end
        end
        table.sort(bases, function(x, y) return R.cmp(x, y) < 0 end)
        for _, cand in ipairs(bases) do
            local rs = {}
            local okall = true
            for _, pt in ipairs(parsed) do
                if pt.kind == "rat" then
                    local r = rational_log(cand, pt.info)
                    if not r then okall = false; break end
                    rs[#rs + 1] = r
                else
                    rs[#rs + 1] = ZERO_R
                end
            end
            if okall then b = cand; rlist = rs; break end
        end
        if not b then return nil end
    end
    local L = 1
    for _, r in ipairs(rlist) do
        local q = BI.to_int(R.den(r))
        if not q or q > 1000 then return nil end
        L = lcm_int(L, q)
    end
    if L > 1000 then return nil end
    local exps, minE = {}, 0
    for i, r in ipairs(rlist) do
        local e = BI.to_int(R.num(R.mul(r, R.rat(L, 1))))
        if not e then return nil end
        exps[i] = e
        if e < minE then minE = e end
    end
    local deg = 0
    for _, e in ipairs(exps) do if e - minE > deg then deg = e - minE end end
    if deg > 60 then return nil end
    local q = {}
    for i = 1, #parsed do
        local k = exps[i] - minE
        q[k + 1] = R.add(q[k + 1] or ZERO_R, parsed[i].coeff)
    end
    q = ptrim(q)
    if #q == 0 then return nil end
    local uentries = distinct_poly_roots(q, var, "complex")
    local out = {}
    for _, en in ipairs(uentries) do
        local zr, zi = node_num_pair(en.node)
        if zr ~= nil then
            local Lr
            if L == 1 then Lr = en.node else Lr = E.pow(en.node, E.num(L)) end
            local tr, ti = node_num_pair(Lr)
            if tr ~= nil then
                local isreal = math.abs(ti) <= 1e-11 * math.max(1, math.abs(tr))
                if isreal and tr > 0 then
                    local xnode
                    if b == "e" then
                        xnode = E.call("ln", Lr)
                    else
                        local r = (Lr.k == "num") and rational_log(b, Lr.r) or nil
                        if r then
                            xnode = Nd.num(r)
                        else
                            xnode = E.div(E.call("ln", Lr), E.call("ln", Nd.num(b)))
                        end
                    end
                    out[#out + 1] = xnode
                elseif domain == "complex" and not (isreal and tr == 0) then
                    local tval_r, tval_i = tr, ti
                    local eps = 1e-14 * math.max(1, math.abs(tval_r), math.abs(tval_i))
                    if math.abs(tval_r) > eps or math.abs(tval_i) > eps then
                        local logr = 0.5 * math.log(tval_r * tval_r + tval_i * tval_i)
                        local logi = math.atan(tval_i, tval_r)
                        local lr, li
                        if b == "e" then
                            lr, li = logr, logi
                        else
                            local lb = math.log(R.to_number(b))
                            lr, li = logr / lb, logi / lb
                        end
                        local imax = math.max(math.abs(lr), math.abs(li), 1)
                        if math.abs(li) <= 1e-12 * imax then
                            out[#out + 1] = Nd.float(lr)
                        else
                            out[#out + 1] = E.call("complex", Nd.float(lr), Nd.float(li))
                        end
                    end
                end
            end
        end
    end
    return out
end

-- 把项分解为 c*exp(g) (g 为关于 var 的线性有理式, 可为 0); 否则返回 nil
-- 提取项为 c*exp(g) 形式, g 为线性有理式 (t, var -> c, g 或 nil)
local function term_exp_split(t, var)
    if t.k == "num" then return t.r, Nd.num(ZERO_R) end
    if t.k == "call" and t.name == "exp" and #t.args == 1 then
        if linear_rat(t.args[1], var) then return ONE_R, t.args[1] end
        return nil
    end
    if t.k == "mul" then
        local c = ONE_R
        local g = nil
        for _, f in ipairs(t.args) do
            if f.k == "num" then
                c = R.mul(c, f.r)
            elseif f.k == "call" and f.name == "exp" and #f.args == 1 then
                if g or not linear_rat(f.args[1], var) then return nil end
                g = f.args[1]
            else
                return nil
            end
        end
        if g then return c, g end
    end
    return nil
end

-- 两项指数式: c1*exp(g1) + c2*exp(g2) = 0
-- 两项指数式 c1*exp(g1) + c2*exp(g2) = 0 直接取对数降为线性
-- @param F 方程左端节点
-- @param var 变量名
-- @param domain 数域
-- @param depth 递归深度
-- @return 根节点数组; 不适用返回 nil
try_exp_two_term = function(F, var, domain, depth)
    local terms = split_top_add(F)
    if #terms ~= 2 then return nil end
    local c1, g1 = term_exp_split(terms[1], var)
    local c2, g2 = term_exp_split(terms[2], var)
    if not c1 or not c2 then return nil end
    if R.is_zero(c1) or R.is_zero(c2) then return nil end
    local r = R.div(R.neg(c2), c1)
    if R.cmp(r, ZERO_R) <= 0 then
        if domain == "complex" then return nil end
        return {}
    end
    local lhs = E.sub(g1, g2)
    local rhs = E.call("ln", Nd.num(r))
    local F2 = E.sub(lhs, rhs)
    local inner = solve_F(F2, var, domain, depth + 1)
    if type(inner) == "table" then return filter_verified(F, var, inner) end
    return nil
end

-- 对数方程: 把 c*ln(g) 合并到单一对数后去对数, 再按原式验根
-- @param F 方程左端节点
-- @param var 变量名
-- @param domain 数域
-- @param depth 递归深度
-- @return 根节点数组; 不适用返回 nil
try_log_eq = function(F, var, domain, depth)
    local terms = split_top_add(F)
    local fname = nil
    local logparts = {}
    local Rterms = {}
    for _, t in ipairs(terms) do
        if not Nd.depends(t, var) then
            Rterms[#Rterms + 1] = t
        else
            local c1, g1 = log_term_split(t, var, "ln")
            local c2, g2 = log_term_split(t, var, "log10")
            if c1 then
                if fname and fname ~= "ln" then return nil end
                fname = "ln"; logparts[#logparts + 1] = { coeff = c1, g = g1 }
            elseif c2 then
                if fname and fname ~= "log10" then return nil end
                fname = "log10"; logparts[#logparts + 1] = { coeff = c2, g = g2 }
            else
                if contains_log(t, var) then return nil end
                Rterms[#Rterms + 1] = t
            end
        end
    end
    if not fname or #logparts == 0 then return nil end
    local Rsum = E.add(Rterms)
    local Gnode, rhs
    if #logparts == 1 then
        local c = logparts[1].coeff
        if R.is_zero(c) then return nil end
        Gnode = logparts[1].g
        rhs = E.div(neg_node(Rsum), Nd.num(c))
    else
        Gnode = E.num(1)
        for _, lp in ipairs(logparts) do
            Gnode = E.mul(Gnode, rat_pow_node(lp.g, lp.coeff))
        end
        rhs = neg_node(Rsum)
    end
    local F2
    if fname == "ln" then
        F2 = E.sub(Gnode, exp_of(rhs))
    else
        local p10
        if rhs.k == "num" then
            p10 = rat_pow_node(E.num(10), rhs.r)
        else
            p10 = E.pow(E.num(10), rhs)
        end
        F2 = E.sub(Gnode, p10)
    end
    local inner = solve_F(F2, var, domain, depth + 1)
    if type(inner) == "table" then
        return filter_verified(F, var, inner)
    end
    return nil
end

-- 绝对值方程: 单绝对值按 ±H 拆分, 多绝对值枚举 2^n 符号组合后按原式验根
-- @param F 方程左端节点
-- @param var 变量名
-- @param domain 数域
-- @param depth 递归深度
-- @return 根节点数组; 不适用返回 nil
try_abs_eq = function(F, var, domain, depth)
    if not contains_abs(F, var) then return nil end
    local terms = split_top_add(F)
    local abslist = {}
    local others = {}
    for _, t in ipairs(terms) do
        local c, g = abs_term_split(t, var)
        if c then
            abslist[#abslist + 1] = { c = c, g = g }
        else
            if contains_abs(t, var) then return nil end
            others[#others + 1] = t
        end
    end
    if #abslist == 0 or #abslist > 3 then return nil end
    local Rsum = E.add(others)
    if #abslist == 1 then
        -- coeff*|g| + Rsum = 0  -> |g| = -Rsum/coeff = H
        local ab = abslist[1]
        local H = E.div(neg_node(Rsum), Nd.num(ab.c))
        local out = {}
        for _, sgn in ipairs({ 1, -1 }) do
            local F2 = E.sub(ab.g, E.mul(Nd.num(R.rat(sgn, 1)), H))
            local inner = solve_F(F2, var, domain, depth + 1)
            if type(inner) == "table" then
                for _, n in ipairs(inner) do out[#out + 1] = n end
            end
        end
        return filter_verified(F, var, out)
    end
    -- 多个绝对值: 按每个 |g_i| 的符号组合展开 (|g_i| = s_i * g_i), 合并后按原式验根
    local n = #abslist
    local out = {}
    local seen = {}
    for mask = 0, (1 << n) - 1 do
        local parts = {}
        for _, t in ipairs(others) do parts[#parts + 1] = t end
        for i = 1, n do
            local sgn = (((mask >> (i - 1)) & 1) == 0) and 1 or -1
            local coef = R.mul(R.rat(sgn, 1), abslist[i].c)
            parts[#parts + 1] = E.mul(Nd.num(coef), abslist[i].g)
        end
        local F2 = E.add(parts)
        local inner = solve_F(F2, var, domain, depth + 1)
        if type(inner) == "table" then
            for _, node in ipairs(inner) do
                local k = Nd.key(node)
                if not seen[k] then seen[k] = true; out[#out + 1] = node end
            end
        end
    end
    if #out == 0 then
        return {}
    end
    return filter_verified(F, var, out)
end

-- 二项方程 c*x^n + H = 0 直接开方求解
-- @param F 方程左端节点
-- @param var 变量名
-- @param domain 数域
-- @return 根节点数组; 不适用返回 nil
try_binomial_eq = function(F, var, domain)
    local terms = split_top_add(F)
    local varTerms = {}
    local rest = {}
    for _, t in ipairs(terms) do
        if Nd.depends(t, var) then varTerms[#varTerms + 1] = t else rest[#rest + 1] = t end
    end
    if #varTerms ~= 1 then return nil end
    local t = varTerms[1]
    local c, n
    if t.k == "sym" and t.name == var then
        c = ONE_R; n = 1
    elseif t.k == "pow" and t.b.k == "sym" and t.b.name == var and t.e.k == "num" and R.is_int(t.e.r) then
        local ni = BI.to_int(R.num(t.e.r))
        if not ni or ni <= 0 then return nil end
        c = ONE_R; n = ni
    elseif t.k == "mul" then
        local cc = ONE_R
        local nn = nil
        for _, f in ipairs(t.args) do
            if f.k == "num" then
                cc = R.mul(cc, f.r)
            elseif f.k == "sym" and f.name == var then
                if nn then return nil end
                nn = 1
            elseif f.k == "pow" and f.b.k == "sym" and f.b.name == var and f.e.k == "num" and R.is_int(f.e.r) then
                local ni = BI.to_int(R.num(f.e.r))
                if not ni or ni <= 0 or nn then return nil end
                nn = ni
            else
                return nil
            end
        end
        if not nn then return nil end
        c = cc; n = nn
    else
        return nil
    end
    local H = E.add(rest)
    local rhs = E.div(neg_node(H), Nd.num(c))
    if n == 1 then return { rhs } end
    if n == 2 then
        local val = node_num_pair(rhs)
        if val ~= nil then
            if val > 1e-14 then
                local s = E.sqrt(rhs)
                return { s, E.neg(s) }
            elseif val < -1e-14 then
                if domain == "complex" then
                    local s = E.sqrt(E.neg(rhs))
                    return {
                        E.call("complex", Nd.num(ZERO_R), s),
                        E.call("complex", Nd.num(ZERO_R), E.neg(s)),
                    }
                end
                return {}
            else
                return { Nd.num(ZERO_R) }
            end
        else
            local s = E.sqrt(rhs)
            return { s, E.neg(s) }
        end
    end
    -- n >= 3: 只处理实域
    if domain ~= "real" then return nil end
    local val = node_num_pair(rhs)
    if val == nil then return nil end
    local inv = E.pow(rhs, E.num(R.rat(1, n)))
    if n % 2 == 1 then
        if val >= 0 then return { inv } end
        return { E.neg(E.pow(E.neg(rhs), E.num(R.rat(1, n)))) }
    else
        if val > 0 then return { inv, E.neg(inv) } end
        return {}
    end
end

-- 一般二次方程 (系数可含参数/无理常数): A x^2 + B x + C = 0
-- @param F 方程左端节点
-- @param var 变量名
-- @param domain 数域
-- @return 根节点数组; 非二次返回 nil
local function try_general_quadratic_impl(F, var, domain)
    local ok1, C = pcall(E.subs, F, var, E.num(0))
    if not ok1 then return nil end
    local ok2, F1 = pcall(E.subs, F, var, E.num(1))
    local ok3, Fm1 = pcall(E.subs, F, var, E.num(-1))
    if not (ok2 and ok3) then return nil end
    local S1 = E.sub(F1, C)
    local S2 = E.sub(Fm1, C)
    local A = E.div(E.add(S1, S2), E.num(2))
    local B = E.div(E.sub(S1, S2), E.num(2))
    if is_zero_like(A) then return nil end
    local x2 = E.pow(E.sym(var), E.num(2))
    local diff = simp(E.sub(F, E.add(E.mul(A, x2), E.mul(B, E.sym(var)), C)))
    if not (diff.k == "num" and R.is_zero(diff.r)) then return nil end
    local D = simp(E.sub(E.mul(B, B), E.mul(E.num(4), A, C)))
    local twoA = E.mul(E.num(2), A)
    -- 由根的分子构造求根公式节点 (rad -> node)
    local function root_of(rad)
        return div_node(E.add(neg_node(B), rad), twoA)
    end
    if is_zero_like(D) then
        return { div_node(neg_node(B), twoA) }
    end
    if is_zero_like(B) then
        -- A x^2 + C = 0 → x^2 = -C/A
        local q = simp(div_node(neg_node(C), A))
        local qr, qi = node_num_pair(q)
        if qr ~= nil then
            if math.abs(qi) > 1e-13 * math.max(1, math.abs(qr)) then return nil end
            if qr > 1e-14 then
                local s = E.sqrt(q)
                return { s, neg_node(s) }
            elseif qr < -1e-14 then
                if domain == "complex" then
                    local s = E.sqrt(neg_node(q))
                    return {
                        make_complex(Nd.num(ZERO_R), s),
                        make_complex(Nd.num(ZERO_R), neg_node(s)),
                    }
                end
                return {}
            else
                return { Nd.num(ZERO_R) }
            end
        end
        if domain == "complex" then
            local s = E.sqrt(q)
            return { s, neg_node(s) }
        end
        local sg = AS.sign_of(q)
        if sg == 1 then
            local s = E.sqrt(q)
            return { s, neg_node(s) }
        elseif sg == 0 then
            return { Nd.num(ZERO_R) }
        elseif sg == -1 then
            return {}
        end
        --  Radicand 符号未知: x = ±sqrt(q) 仅在 q >= 0 时有效
        local s = E.sqrt(q)
        local cond = rel0(">=", q)
        local out = {}
        for _, rn in ipairs({ s, neg_node(s) }) do
            local br = mk_branch(rn, { cond })
            if br ~= nil then out[#out + 1] = br end
        end
        return out
    end
    local dr, di = node_num_pair(D)
    if dr ~= nil then
        if math.abs(di) > 1e-13 * math.max(1, math.abs(dr)) then return nil end
        if dr > 1e-14 then
            local rad = E.sqrt(D)
            return { root_of(rad), root_of(neg_node(rad)) }
        elseif dr < -1e-14 then
            if domain == "complex" then
                local rad = E.sqrt(neg_node(D))
                local re = div_node(neg_node(B), twoA)
                local im = div_node(rad, twoA)
                return { make_complex(re, neg_node(im)), make_complex(re, im) }
            end
            return {}
        else
            return { div_node(neg_node(B), twoA) }
        end
    end
    -- D 为符号/超越常数
    if is_zero_like(B) then
        local q = simp(div_node(neg_node(C), A))
        if domain == "real" then
            local sg = AS.sign_of(q)
            if sg == 1 then
                local s = E.sqrt(q)
                return { s, neg_node(s) }
            elseif sg == 0 then
                return { Nd.num(ZERO_R) }
            elseif sg == -1 then
                return {}
            end
            local s = E.sqrt(q)
            local cond = rel0(">=", q)
            local out = {}
            for _, rn in ipairs({ s, neg_node(s) }) do
                local br = mk_branch(rn, { cond })
                if br ~= nil then out[#out + 1] = br end
            end
            return out
        end
        local s = E.sqrt(q)
        return { s, neg_node(s) }
    end
    if domain == "real" then
        local sg = AS.sign_of(D)
        if sg == 1 then
            local rad = E.sqrt(D)
            return { root_of(rad), root_of(neg_node(rad)) }
        elseif sg == 0 then
            return { div_node(neg_node(B), twoA) }
        elseif sg == -1 then
            return {}
        end
        local rad = E.sqrt(D)
        local cond = rel0(">=", D)
        local out = {}
        for _, rn in ipairs({ root_of(rad), root_of(neg_node(rad)) }) do
            local br = mk_branch(rn, { cond })
            if br ~= nil then out[#out + 1] = br end
        end
        return out
    end
    local rad = E.sqrt(D)
    return { root_of(rad), root_of(neg_node(rad)) }
end

-- 带异常保护的二次方程入口 (F, var, domain -> 根数组|nil)
local function try_general_quadratic(F, var, domain)
    local ok, res = pcall(try_general_quadratic_impl, F, var, domain)
    if not ok then return nil end
    return res
end

------------------------------------------------------------------------------
-- 三角方程: 单一线性角的三角多项式 (sin/cos/tan 等) 与齐次 sin/cos 线性组合
-- 输出约定: 周期族用向量中的表达式表示, 其中 k 为任意整数 (k in Z)
------------------------------------------------------------------------------

-- 三角函数名集合
local TRIG_NAMES = { sin = true, cos = true, tan = true, cot = true, sec = true, csc = true }
local PI_NODE = E.sym("pi")

-- 有理数乘 pi 构造节点 (a: Rat -> node)
local function pi_mul(a)
    if R.is_zero(a) then return Nd.num(ZERO_R) end
    return E.mul(Nd.num(a), PI_NODE)
end

-- 浮点近似相等比较 (v, target -> boolean)
local function near_val(v, target)
    return math.abs(v - target) <= 1e-11 * math.max(1, math.abs(target))
end

-- asin 特殊值 -> pi 的有理倍数; 无则 nil
-- @param val 数值
-- @return pi 的有理倍数 (Rat) 或 nil
local function special_asin(val)
    local tbl = {
        { 0.5, R.rat(1, 6) },
        { math.sqrt(2) / 2, R.rat(1, 4) },
        { math.sqrt(3) / 2, R.rat(1, 3) },
        { 1, R.rat(1, 2) },
    }
    if near_val(val, 0) then return ZERO_R end
    for _, pr in ipairs(tbl) do
        if near_val(val, pr[1]) then return pr[2] end
        if near_val(val, -pr[1]) then return R.neg(pr[2]) end
    end
    return nil
end

-- tan 特殊值 -> pi 的有理倍数
-- @param val 数值
-- @return pi 的有理倍数 (Rat) 或 nil
local function special_tan(val)
    local tbl = {
        { 1, R.rat(1, 4) },
        { math.sqrt(3), R.rat(1, 3) },
        { 1 / math.sqrt(3), R.rat(1, 6) },
        { 0, ZERO_R },
    }
    for _, pr in ipairs(tbl) do
        if near_val(val, pr[1]) then return pr[2] end
        if near_val(val, -pr[1]) then return R.neg(pr[2]) end
    end
    return nil
end

-- 在表达式树中查找所有依赖 var 的三角调用 (sin/cos/tan/cot/sec/csc)
-- @param e 根节点
-- @param var 变量名
-- @param out 收集结果数组, 会被追加
local function collect_trig_calls(e, var, out)
    if type(e) ~= "table" or type(e.k) ~= "string" then return end
    if e.k == "call" and TRIG_NAMES[e.name] and #e.args == 1 then
        if Nd.depends(e.args[1], var) then
            out[#out + 1] = e
        end
        return
    end
    if e.k == "pow" then
        collect_trig_calls(e.b, var, out)
        return
    elseif e.args then
        for _, c in ipairs(e.args) do collect_trig_calls(c, var, out) end
    end
end

-- 节点系数多项式加法 (a, b -> 系数节点数组)
local function poly_add_nodes(a, b)
    local n = math.max(#a, #b)
    local r = {}
    for i = 1, n do
        local x = a[i] or Nd.num(ZERO_R)
        local y = b[i] or Nd.num(ZERO_R)
        r[i] = E.add(x, y)
    end
    return r
end

-- 节点系数多项式乘法 (a, b -> 系数节点数组)
local function poly_mul_nodes(a, b)
    local r = {}
    for i = 1, #a do
        for j = 1, #b do
            local term = E.mul(a[i], b[j])
            local idx = i + j - 1
            r[idx] = r[idx] and E.add(r[idx], term) or term
        end
    end
    for i = 1, #a + #b - 1 do
        if r[i] == nil then r[i] = Nd.num(ZERO_R) end
    end
    return r
end

-- 节点是否为 var 的三角多项式; 返回关于 y 的系数数组 (元素为与 var 无关的节点) 或 nil
-- @param F 表达式节点
-- @param var 变量名
-- @param call_key 目标三角调用的结构键
-- @return 关于该三角函数的系数节点数组, 非多项式返回 nil
local function trig_poly_coeffs(F, var, call_key)
    local ONE_N = Nd.num(ONE_R)
    local ZERO_N = Nd.num(ZERO_R)
-- 递归把节点写成目标三角函数的多项式系数 (node -> 系数数组|nil)
    local function go(node)
        if not Nd.depends(node, var) then return { node } end
        local k = node.k
        if Nd.key(node) == call_key then return { ZERO_N, ONE_N } end
        if k == "add" then
            local acc = { ZERO_N }
            for _, t in ipairs(node.args) do
                local sub = go(t)
                if not sub then return nil end
                acc = poly_add_nodes(acc, sub)
                if #acc > 12 then return nil end
            end
            return acc
        elseif k == "mul" then
            local acc = { ONE_N }
            for _, t in ipairs(node.args) do
                local sub = go(t)
                if not sub then return nil end
                acc = poly_mul_nodes(acc, sub)
                if #acc > 12 then return nil end
            end
            return acc
        elseif k == "pow" then
            local ex = node.e
            if ex.k ~= "num" or not R.is_int(ex.r) then return nil end
            local n = BI.to_int(R.num(ex.r))
            if not n or n < 0 or n > 10 then return nil end
            local base = go(node.b)
            if not base then return nil end
            local acc = { ONE_N }
            for _ = 1, n do
                acc = poly_mul_nodes(acc, base)
                if #acc > 12 then return nil end
            end
            return acc
        end
        return nil
    end
    local cs = go(F)
    if not cs then return nil end
    local d = #cs
    while d > 1 and is_zero_like(cs[d]) do cs[d] = nil; d = d - 1 end
    for i = 1, d do
        if Nd.depends(cs[i], var) then return nil end
    end
    return cs
end

-- 齐次 a*sin(U) + b*cos(U) + c 分解; 返回 {A,B,C} 或 nil
-- @param F 表达式节点
-- @param var 变量名
-- @param call_sin_key sin 调用的结构键
-- @param call_cos_key cos 调用的结构键
-- @return { A, B, C } 或 nil
local function trig_sc_split(F, var, call_sin_key, call_cos_key)
    local ONE_N = Nd.num(ONE_R)
    local ZERO_N = Nd.num(ZERO_R)
-- 递归分解为 A*sin(U) + B*cos(U) + C (node -> 表或 nil)
    local function go(node)
        if not Nd.depends(node, var) then
            return { A = ZERO_N, B = ZERO_N, C = node }
        end
        local k = Nd.key(node)
        if k == call_sin_key then
            return { A = ONE_N, B = ZERO_N, C = ZERO_N }
        elseif k == call_cos_key then
            return { A = ZERO_N, B = ONE_N, C = ZERO_N }
        elseif node.k == "add" then
            local acc = { A = ZERO_N, B = ZERO_N, C = ZERO_N }
            for _, t in ipairs(node.args) do
                local sub = go(t)
                if not sub then return nil end
                acc.A = E.add(acc.A, sub.A); acc.B = E.add(acc.B, sub.B); acc.C = E.add(acc.C, sub.C)
            end
            return acc
        elseif node.k == "mul" then
            local acc = { A = ZERO_N, B = ZERO_N, C = ONE_N }
            for _, t in ipairs(node.args) do
                local s2 = go(t)
                if not s2 then return nil end
                if not is_zero_like(s2.A) and not is_zero_like(acc.A) then return nil end
                if not is_zero_like(s2.B) and not is_zero_like(acc.B) then return nil end
                local cross = E.add(E.mul(acc.A, s2.B), E.mul(acc.B, s2.A))
                if not is_zero_like(cross) then return nil end
                local nA = E.add(E.mul(acc.A, s2.C), E.mul(s2.A, acc.C))
                local nB = E.add(E.mul(acc.B, s2.C), E.mul(s2.B, acc.C))
                local nC = E.mul(acc.C, s2.C)
                acc = { A = nA, B = nB, C = nC }
            end
            return acc
        elseif node.k == "pow" then
            local ex = node.e
            if ex.k == "num" and R.is_int(ex.r) then
                local n = BI.to_int(R.num(ex.r))
                if n == 0 then return { A = ZERO_N, B = ZERO_N, C = ONE_N } end
                if n == 1 then return go(node.b) end
            end
            return nil
        end
        return nil
    end
    return go(F)
end

------------------------------------------------------------------------------
-- 三角扩展: 二次相位 / 积化和差 / 万能代换 t=tan(u/2)
------------------------------------------------------------------------------

-- 生成不与表达式已有符号冲突的自由整数参数 k, 返回其符号节点 (F, var -> node)
local function fresh_k(F, var)
    local fs = Nd.free_symbols(F)
    local kname = "k"
    local tries = 0
    while fs[kname] or kname == var do
        tries = tries + 1
        kname = "k" .. tostring(tries)
    end
    return E.sym(kname)
end

-- 二次相位: sin(x^2)=0 / cos(x^2)=0 等特殊值 -> x = ±sqrt(base + period*k)
-- @param F 表达式节点
-- @param var 变量名
-- @param domain 数域
-- @param depth 递归深度
-- @return 根族数组或 nil
local function try_quadratic_phase(F, var, domain, depth)
    if domain ~= "real" then return nil end
    local calls = {}
    collect_trig_calls(F, var, calls)
    if #calls == 0 then return nil end
    local nm = calls[1].name
    if nm ~= "sin" and nm ~= "cos" then return nil end
    local U = calls[1].args[1]
    for _, c in ipairs(calls) do
        if c.name ~= nm or Nd.key(c.args[1]) ~= Nd.key(U) then return nil end
    end
    -- 仅处理 U = x^2
    if not (U.k == "pow" and U.b.k == "sym" and U.b.name == var and U.e.k == "num"
        and R.is_int(U.e.r) and R.cmp(U.e.r, R.rat(2, 1)) == 0) then
        return nil
    end
    local call_key = Nd.key(E.call(nm, U))
    local cs = trig_poly_coeffs(F, var, call_key)
    if not cs then return nil end
    if #cs == 1 then return nil end
    if #cs > 2 then return nil end
    -- 系数须为有理常数
    local c0, c1 = const_rat(cs[1] or Nd.num(ZERO_R)), const_rat(cs[2])
    if c0 == nil or c1 == nil or R.is_zero(c1) then return nil end
    local yv = R.div(R.neg(c0), c1)
    local ynum = R.to_number(yv)
    -- 特殊值表: {base/pi, period/pi}
    local base_rat, period_rat = nil, nil
    local tol = 1e-12
    if nm == "sin" then
        if math.abs(ynum) <= tol then base_rat, period_rat = R.rat(0, 1), R.rat(1, 1)
        elseif math.abs(ynum - 1) <= tol then base_rat, period_rat = R.rat(1, 2), R.rat(2, 1)
        elseif math.abs(ynum + 1) <= tol then base_rat, period_rat = R.rat(-1, 2), R.rat(2, 1)
        elseif math.abs(ynum) > 1 + tol then return {} end
    else
        if math.abs(ynum) <= tol then base_rat, period_rat = R.rat(1, 2), R.rat(1, 1)
        elseif math.abs(ynum - 1) <= tol then base_rat, period_rat = R.rat(0, 1), R.rat(2, 1)
        elseif math.abs(ynum + 1) <= tol then base_rat, period_rat = R.rat(1, 1), R.rat(2, 1)
        elseif math.abs(ynum) > 1 + tol then return {} end
    end
    if not base_rat then return nil end
    local knode = fresh_k(F, var)
    local base_u = pi_mul(base_rat)
    local period_u = pi_mul(period_rat)
    local radicand = E.add(base_u, E.mul(period_u, knode))
    -- k 整数下 radicand>=0 / >0 的阈值
    local ratio = R.to_number(R.div(R.neg(base_rat), period_rat))
    local kmin = math.ceil(ratio - 1e-9)
    local kmin_neg = math.floor(ratio + 1e-9) + 1
    local root = E.sqrt(radicand)
    local out = {}
    local cpos = rel0(">=", E.sub(knode, Nd.num(R.rat(kmin, 1))))
    local b1 = mk_branch(root, { cpos })
    if b1 ~= nil then out[#out + 1] = b1 end
    local cneg = rel0(">=", E.sub(knode, Nd.num(R.rat(kmin_neg, 1))))
    local b2 = mk_branch(neg_node(root), { cneg })
    if b2 ~= nil then out[#out + 1] = b2 end
    return out
end

-- 积化和差型: sin(A)±sin(B), cos(A)±cos(B) -> 两个线性角因子之积
-- @param F 表达式节点
-- @param var 变量名
-- @param domain 数域
-- @param depth 递归深度
-- @return 根节点数组; 不适用返回 nil
local function try_trig_sumfactor(F, var, domain, depth)
    if domain ~= "real" then return nil end
    if F.k ~= "add" or #F.args ~= 2 then return nil end
-- 拆分单个加项为三角函数名, 角度, 系数 (t -> name, arg, coeff 或 nil)
    local function split_term(t)
        local factors = (t.k == "mul") and t.args or { t }
        local c = ONE_R
        local callnode = nil
        for _, f in ipairs(factors) do
            if f.k == "num" then
                c = R.mul(c, f.r)
            elseif f.k == "float" then
                local r = const_rat(f)
                if not r then return nil end
                c = R.mul(c, r)
            elseif f.k == "call" and (f.name == "sin" or f.name == "cos") and #f.args == 1 then
                if callnode then return nil end
                callnode = f
            else
                return nil
            end
        end
        if not callnode or R.is_zero(c) then return nil end
        return callnode.name, callnode.args[1], c
    end
    local n1, A, c1 = split_term(F.args[1])
    local n2, B, c2 = split_term(F.args[2])
    if not n1 or not n2 or n1 ~= n2 then return nil end
    local same_amp = R.cmp(c1, c2) == 0
    local neg_amp = R.cmp(c1, R.neg(c2)) == 0
    if not (same_amp or neg_amp) then return nil end
    -- 角度须为线性 (数值斜率)
    for _, U in ipairs({ A, B }) do
        local a, b = linear_coeffs(U, var)
        if not a then return nil end
        local ar, ai = node_num_pair(a)
        local br, bi = node_num_pair(b)
        if ar == nil or br == nil or math.abs(ar) < 1e-14 or math.abs(ai) > 1e-12 or math.abs(bi) > 1e-12 then
            return nil
        end
    end
    local half = Nd.num(R.rat(1, 2))
    local sumU = E.div(E.add(A, B), Nd.num(R.rat(2, 1)))
    local diffU = E.div(E.sub(A, B), Nd.num(R.rat(2, 1)))
    local factors = {}
    if n1 == "sin" then
        if same_amp then
            factors = { E.call("sin", sumU), E.call("cos", diffU) }
        else
            factors = { E.call("cos", sumU), E.call("sin", diffU) }
        end
    else
        if same_amp then
            factors = { E.call("cos", sumU), E.call("cos", diffU) }
        else
            factors = { E.call("sin", sumU), E.call("sin", diffU) }
        end
    end
    local out = {}
    for _, fac in ipairs(factors) do
        if Nd.key(fac) == Nd.key(F) then return nil end
        local r = solve_F(fac, var, domain, depth + 1)
        if r == nil then return nil end
        if r ~= "all" then
            for _, n in ipairs(r) do out[#out + 1] = n end
        end
    end
    if #out == 0 then return {} end
    return out
end

-- 通用三角多项式/有理式: 万能代换 t = tan(u/2), u = x + c
-- @param F 表达式节点
-- @param var 变量名
-- @param domain 数域
-- @param depth 递归深度
-- @return 根族数组; 不适用返回 nil
local function try_trig_weierstrass(F, var, domain, depth)
    if domain ~= "real" then return nil end
    local calls = {}
    collect_trig_calls(F, var, calls)
    if #calls == 0 then return nil end
    local cnode, cval = nil, nil
    for _, call in ipairs(calls) do
        if not TRIG_NAMES[call.name] then return nil end
        local an, bn = linear_coeffs(call.args[1], var)
        if not an then return nil end
        local ar, ai = node_num_pair(an)
        local br, bi = node_num_pair(bn)
        if ar == nil or br == nil or math.abs(ai) > 1e-12 or math.abs(bi) > 1e-12 then return nil end
        if math.abs(ar) < 1e-14 then return nil end
        local kint = math.floor(ar + 0.5)
        if math.abs(ar - kint) > 1e-10 or kint == 0 or math.abs(kint) > 12 then return nil end
        local ci = br / ar
        if cval == nil then
            cval = ci
            if math.abs(ci) < 1e-14 then
                cnode = Nd.num(ZERO_R)
            else
                cnode = E.div(bn, an)
            end
        elseif math.abs(ci - cval) > 1e-9 then
            return nil
        end
    end
    -- 调用点 -> {kind, k}
    local callmap = {}
    for _, call in ipairs(calls) do
        local an = linear_coeffs(call.args[1], var)
        local ar = node_num_pair(an)
        callmap[Nd.key(call)] = { kind = call.name, k = math.floor(ar + 0.5) }
    end

-- 组合数 (n, j -> integer)
    local function binom(n, j)
        local r = 1
        for i = 1, j do r = (r * (n - j + i)) // i end
        return r
    end
-- sin(k*u), cos(k*u) 的有理函数表示 (k -> ns, ds, nc, dc)
    local function sin_cos_poly(k)
        local kk = math.abs(k)
        local neg = k < 0
        local N = 2 * kk
        local re, im = {}, {}
        for j = 0, N do
            re[j + 1] = ZERO_R
            im[j + 1] = ZERO_R
            local c = binom(N, j)
            local r4 = j % 4
            if r4 == 0 then re[j + 1] = R.rat(c, 1)
            elseif r4 == 2 then re[j + 1] = R.rat(-c, 1)
            elseif r4 == 1 then im[j + 1] = R.rat(c, 1)
            else im[j + 1] = R.rat(-c, 1) end
        end
        local den = ppow({ ONE_R, ZERO_R, ONE_R }, kk)
        local sn = im
        if neg then sn = pneg(im) end
        return ptrim(sn), den, ptrim(re), den
    end

-- 有理函数相加 (n1, d1, n2, d2 -> n, d)
    local function rp_add(n1, d1, n2, d2)
        return padd(pmul(n1, d2), pmul(n2, d1)), pmul(d1, d2)
    end
-- 有理函数相乘 (n1, d1, n2, d2 -> n, d)
    local function rp_mul(n1, d1, n2, d2)
        return pmul(n1, n2), pmul(d1, d2)
    end
-- 有理函数整数次幂 (n, d, e -> n, d; 失败返回 nil)
    local function rp_pow(n, d, e)
        if e == 0 then return { ONE_R }, { ONE_R } end
        if e > 0 then return ppow(n, e), ppow(d, e) end
        if #n == 0 then return nil end
        return ppow(d, -e), ppow(n, -e)
    end

    local build
-- 把节点写成 t 的有理函数 (node -> 分子, 分母 或 nil)
    build = function(node)
        if not Nd.depends(node, var) then
            local r = const_rat(node)
            if not r then return nil end
            return pconst(r), { ONE_R }
        end
        local sc = callmap[Nd.key(node)]
        if sc then
            local ns, ds, nc, dc = sin_cos_poly(sc.k)
            local kind = sc.kind
            if kind == "sin" then return ns, ds
            elseif kind == "cos" then return nc, dc
            elseif kind == "tan" then return pmul(ns, dc), pmul(ds, nc)
            elseif kind == "cot" then return pmul(nc, ds), pmul(dc, ns)
            elseif kind == "sec" then return dc, nc
            elseif kind == "csc" then return ds, ns end
            return nil
        end
        if node.k == "sym" and node.name == var then return nil end
        if node.k == "add" then
            local N, D = { ZERO_R }, { ONE_R }
            for _, ch in ipairs(node.args) do
                local cn, cd = build(ch)
                if not cn then return nil end
                N, D = rp_add(N, D, cn, cd)
            end
            return N, D
        elseif node.k == "mul" then
            local N, D = { ONE_R }, { ONE_R }
            for _, ch in ipairs(node.args) do
                local cn, cd = build(ch)
                if not cn then return nil end
                N, D = rp_mul(N, D, cn, cd)
            end
            return N, D
        elseif node.k == "pow" then
            local ex = node.e
            if ex.k == "num" and R.is_int(ex.r) then
                local ei = BI.to_int(R.num(ex.r))
                if ei and math.abs(ei) <= 12 then
                    local bn, bd = build(node.b)
                    if not bn then return nil end
                    return rp_pow(bn, bd, ei)
                end
            end
            return nil
        end
        return nil
    end

    local Nr, Dr = build(F)
    if not Nr or not Dr then return nil end
    Nr = ptrim(copy_table(Nr)); Dr = ptrim(copy_table(Dr))
    if #Nr == 0 or #Dr == 0 then return nil end
    -- 约去公因子后再求分子根 (原 Dr 仍用于排除分母零点)
    local gg = pgcd(Nr, Dr)
    local Dred = Dr
    if #gg > 1 then
        local red = pdiv_exact(Nr, gg)
        if red then Nr = ptrim(red) end
        local dred = pdiv_exact(Dr, gg)
        if dred then Dred = ptrim(dred) end
    end
    if #Nr == 0 then return nil end

    -- 仅显式可解的次数 (有理根 + 一次/二次); 高次保持未求值
-- 求 t 多项式的根, 仅支持一次/二次/有理根 (P -> 根节点数组|nil)
    local function solve_t_poly(P)
        local roots = {}
        local rr, rem = extract_rational_roots(P)
        for _, x in ipairs(rr) do roots[#roots + 1] = Nd.num(x.root) end
        rem = ptrim(rem)
        local d = #rem - 1
        if d <= 0 then return roots end
        if d == 1 then
            roots[#roots + 1] = Nd.num(R.div(R.neg(rem[1]), rem[2]))
            return roots
        end
        if d == 2 then
            local q = solve_quadratic(rem, "t", "real")
            for _, n in ipairs(q) do roots[#roots + 1] = n end
            return roots
        end
        return nil
    end
    local troots = solve_t_poly(Nr)
    if troots == nil then return nil end

    local knode = fresh_k(F, var)
    local TWO_PI = E.mul(Nd.num(R.rat(2, 1)), PI_NODE)
    local out = {}
-- 登记解族 u = base_u - c + 2*k*pi (base_u -> 无返回值)
    local function add_family_angle(base_u)
        local start = base_u
        if not is_zero_like(cnode) then start = E.sub(base_u, cnode) end
        local fam = E.add(start, E.mul(TWO_PI, knode))
        out[#out + 1] = fam
    end
-- 判断角是否为 pi 的简单有理倍数 (ang -> Rat|nil)
    local function pi_multiple_of(ang)
        for q = 1, 24 do
            local p = math.floor(ang / math.pi * q + 0.5)
            if math.abs(ang - (p / q) * math.pi) <= 1e-9 * math.max(1, math.abs(ang)) then
                return R.rat(p, q)
            end
        end
        return nil
    end
    local seen = {}
    for _, t in ipairs(troots) do
        local tr, ti = node_num_pair(t)
        if tr ~= nil and math.abs(ti) <= 1e-8 * math.max(1, math.abs(tr)) then
            if root_den_ok(Dr, t) then
                local ang = 2 * math.atan(tr)
                local rr = pi_multiple_of(ang)
                local base
                if rr ~= nil then
                    base = pi_mul(rr)
                else
                    base = E.mul(Nd.num(R.rat(2, 1)), E.call("atan", t))
                end
                local key = Nd.key(base)
                if not seen[key] then
                    seen[key] = true
                    add_family_angle(base)
                end
            end
        end
    end
    -- t = ∞ 即 u = π + 2kπ: 需分母在 x=π-c 处非零
    if (#Nr - 1) < (#Dred - 1) then
        local xpoint = is_zero_like(cnode) and PI_NODE or E.sub(PI_NODE, cnode)
        local dens = {}
-- 收集表达式中负次幂的底作为分母因子 (node -> 无返回值, 追加到 dens)
        local function collect_den(node)
            if node.k == "pow" and node.e.k == "num" and R.is_int(node.e.r) and R.cmp(node.e.r, ZERO_R) < 0 then
                dens[#dens + 1] = node.b
                collect_den(node.b)
            elseif node.k == "add" or node.k == "mul" then
                for _, ch in ipairs(node.args) do collect_den(ch) end
            elseif node.k == "call" then
                for _, ch in ipairs(node.args) do collect_den(ch) end
            end
        end
        collect_den(F)
        local ok_inf = true
        for _, d in ipairs(dens) do
            if Nd.depends(d, var) then
                local oks, sub = pcall(E.subs, d, var, xpoint)
                if oks then
                    local okz, z = pcall(numeric.evaluate_complex, sub)
                    if okz and z[1] == z[1] and z[2] == z[2] then
                        if math.sqrt(z[1] * z[1] + z[2] * z[2]) <= 1e-8 then ok_inf = false; break end
                    end
                end
            end
        end
        if ok_inf then add_family_angle(PI_NODE) end
    end
    if #out == 0 then return {} end
    return out
end

-- 主三角求解
-- @param F 表达式节点
-- @param var 变量名
-- @param domain 数域
-- @param depth 递归深度
-- @return 周期解族数组; 不适用返回 nil
local function try_trig_eq(F, var, domain, depth)
    if domain ~= "real" then return nil end
    local calls = {}
    collect_trig_calls(F, var, calls)
    if #calls == 0 then return nil end
    -- 所有三角调用必须为同一线性角 u = a*x + b (a,b 数值)
    local U = nil
    local names = {}
    for _, c in ipairs(calls) do
        local a, b = linear_coeffs(c.args[1], var)
        if a == nil then return nil end
        local ar, ai = node_num_pair(a)
        local br, bi = node_num_pair(b)
        if ar == nil or math.abs(ai) > 1e-12 or math.abs(ar) < 1e-14 then return nil end
        if br == nil or math.abs(bi) > 1e-12 then return nil end
        if U == nil then U = c.args[1]
        elseif Nd.key(c.args[1]) ~= Nd.key(U) then return nil end
        names[c.name] = true
    end
    local a_node, b_node = linear_coeffs(U, var)
    if a_node == nil then return nil end

    local fs = Nd.free_symbols(F)
    local kname = "k"
    local tries = 0
    while fs[kname] or kname == var do
        tries = tries + 1
        kname = "k" .. tostring(tries)
    end
    local knode = E.sym(kname)

    local nnames = 0
    local only_nm = nil
    for nm in pairs(names) do nnames = nnames + 1; only_nm = nm end

    local xfamilies = {}
-- 登记解族 x = (base_u - b + period_u*k) / a (base_u, period_u, conds -> 无返回值)
    local function add_family(base_u, period_u, conds)
        local num = E.add(E.sub(base_u, b_node), E.mul(period_u, knode))
        local fnode = div_node(num, a_node)
        if conds and #conds > 0 then
            fnode = mk_branch(fnode, conds)
            if fnode == nil then return end
        end
        xfamilies[#xfamilies + 1] = fnode
    end

    local TWO_PI = E.mul(Nd.num(R.rat(2, 1)), PI_NODE)

    -- 参数值域条件: |y| <= 1  <=>  y - 1 <= 0 且 y + 1 >= 0
-- 参数 y 取值在 [-1, 1] 的条件 (y0 -> 条件数组)
    local function unit_range_conds(y0)
        return {
            rel0("<=", E.sub(y0, Nd.num(ONE_R))),
            rel0(">=", E.add(y0, Nd.num(ONE_R))),
        }
    end

    if nnames == 1 and only_nm ~= nil then
        local nm = only_nm
        local call_node = E.call(nm, U)
        local call_key = Nd.key(call_node)
        local cs = trig_poly_coeffs(F, var, call_key)
        if not cs then return nil end
        if #cs == 1 then return nil end
        local yname = "y"
        local ytries = 0
        while fs[yname] do ytries = ytries + 1; yname = "y" .. ytries end
        local ysym = E.sym(yname)
        local gterms = {}
        for i = 1, #cs do
            local c = cs[i]
            if not is_zero_like(c) then
                local p = (i == 1) and Nd.num(ONE_R) or E.pow(ysym, Nd.num(R.rat(i - 1, 1)))
                gterms[#gterms + 1] = E.mul(c, p)
            end
        end
        local Gnode = E.add(gterms)
        local yroots = solve_F(Gnode, yname, "real", depth + 1)
        if yroots == nil or yroots == "all" then return nil end

        -- 基础函数: cot->tan, sec->cos, csc->sin (取倒数)
        local base = nm
        if nm == "cot" then base = "tan"
        elseif nm == "sec" then base = "cos"
        elseif nm == "csc" then base = "sin" end
        local vals = {}
        local cot_zero = false
        for _, yr in ipairs(yroots) do
            local node = yr
            if base ~= nm then
                local zr, zi = node_num_pair(node)
                if zr ~= nil and math.abs(zi) <= 1e-12 and math.abs(zr) < 1e-12 then
                    if nm == "cot" then cot_zero = true end
                    node = nil
                elseif zr ~= nil and math.abs(zi) > 1e-12 then
                    node = nil
                else
                    node = div_node(Nd.num(ONE_R), node)
                end
            end
            if node ~= nil then vals[#vals + 1] = node end
        end
        if cot_zero then
            -- cot(u)=0 <=> cos(u)=0
            add_family(pi_mul(R.rat(1, 2)), PI_NODE)
        end

-- 取节点实数值, 非实数返回 nil (node -> number|nil)
        local function realval(node)
            local r, im = node_num_pair(node)
            if r == nil or math.abs(im) > 1e-11 then return nil end
            return r
        end
        if base == "tan" then
            for _, y0 in ipairs(vals) do
                local v = realval(y0)
                local ang
                if v ~= nil and special_tan(v) then
                    ang = pi_mul(special_tan(v))
                elseif v ~= nil then
                    ang = E.call("atan", y0)
                else
                    ang = E.call("atan", y0)
                end
                add_family(ang, PI_NODE)
            end
        else
            -- sin/cos: 配对 ±y 以合并为周期 pi 的族
            local n = #vals
            local used = {}
-- 登记 sin 单支解族 (y0, v -> 无返回值)
            local function add_sin_single(y0, v)
                if v ~= nil and near_val(v, 0) then add_family(Nd.num(ZERO_R), PI_NODE); return end
                if v ~= nil and special_asin(v) then
                    local a = special_asin(v)
                    add_family(pi_mul(a), TWO_PI)
                    -- 另一支 (1-a)*pi; 若与 a*pi 模 2pi 同余则不重复添加
                    local diff = R.sub(R.rat(1, 1), R.mul(R.rat(2, 1), a))
                    if not (R.is_int(diff) and R.is_int(R.div(diff, R.rat(2, 1)))) then
                        add_family(pi_mul(R.sub(R.rat(1, 1), a)), TWO_PI)
                    end
                else
                    local ang = E.call("asin", y0)
                    local conds = (v == nil) and unit_range_conds(y0) or nil
                    add_family(ang, TWO_PI, conds)
                    add_family(E.sub(PI_NODE, ang), TWO_PI, conds)
                end
            end
-- 登记 cos 单支解族 (y0, v -> 无返回值)
            local function add_cos_single(y0, v)
                if v ~= nil and near_val(v, 0) then add_family(pi_mul(R.rat(1, 2)), PI_NODE); return end
                if v ~= nil and special_asin(v) then
                    local ac = R.sub(R.rat(1, 2), special_asin(v))
                    add_family(pi_mul(ac), TWO_PI)
                    local twice = R.mul(R.rat(2, 1), ac)
                    if not (R.is_int(twice) and R.is_int(R.div(twice, R.rat(2, 1)))) then
                        add_family(pi_mul(R.neg(ac)), TWO_PI)
                    end
                else
                    local ang = E.call("acos", y0)
                    local conds = (v == nil) and unit_range_conds(y0) or nil
                    add_family(ang, TWO_PI, conds)
                    add_family(E.neg(ang), TWO_PI, conds)
                end
            end
            for i = 1, n do
                if not used[i] then
                    local y0 = vals[i]
                    local v = realval(y0)
                    local paired = nil
                    if v ~= nil and math.abs(v) > 1e-12 then
                        for j = i + 1, n do
                            if not used[j] then
                                local v2 = realval(vals[j])
                                if v2 ~= nil and near_val(v, -v2) then paired = j; break end
                            end
                        end
                    end
                    if paired and base == "sin" then
                        used[i] = true; used[paired] = true
                        local ang
                        if special_asin(v) then ang = pi_mul(special_asin(v))
                        else ang = E.call("asin", y0) end
                        add_family(ang, PI_NODE)
                        if special_asin(v) then
                            if not R.is_int(R.mul(R.rat(2, 1), special_asin(v))) then
                                add_family(pi_mul(R.neg(special_asin(v))), PI_NODE)
                            end
                        else
                            add_family(E.neg(ang), PI_NODE)
                        end
                    elseif paired and base == "cos" then
                        used[i] = true; used[paired] = true
                        local ang
                        if special_asin(v) then ang = pi_mul(R.sub(R.rat(1, 2), special_asin(v)))
                        else ang = E.call("acos", y0) end
                        add_family(ang, PI_NODE)
                        if special_asin(v) then
                            local ac = R.sub(R.rat(1, 2), special_asin(v))
                            if not R.is_int(R.mul(R.rat(2, 1), ac)) then
                                add_family(pi_mul(R.neg(ac)), PI_NODE)
                            end
                        else
                            add_family(E.neg(ang), PI_NODE)
                        end
                    else
                        used[i] = true
                        if v ~= nil and math.abs(v) > 1 + 1e-12 then
                            -- 超出 [-1,1]: 无实解
                        elseif base == "sin" then
                            add_sin_single(y0, v)
                        else
                            add_cos_single(y0, v)
                        end
                    end
                end
            end
        end
    elseif nnames == 2 and names.sin and names.cos then
        -- 齐次线性组合: A sin(U) + B cos(U) = 0 -> tan(U) = -A/B
        local sc = trig_sc_split(F, var, Nd.key(E.call("sin", U)), Nd.key(E.call("cos", U)))
        if not sc then return nil end
        if not is_zero_like(sc.C) then return nil end
        local A, B = sc.A, sc.B
        if is_zero_like(A) and is_zero_like(B) then return nil end
        if is_zero_like(B) then
            add_family(Nd.num(ZERO_R), PI_NODE)
        elseif is_zero_like(A) then
            add_family(pi_mul(R.rat(1, 2)), PI_NODE)
        else
            local ratio = simp(E.div(neg_node(A), B))
            local rv = node_num_pair(ratio)
            local ang
            if rv ~= nil and special_tan(rv) then ang = pi_mul(special_tan(rv))
            else ang = E.call("atan", ratio) end
            add_family(ang, PI_NODE)
        end
    else
        return nil
    end

    if #xfamilies == 0 then return {} end
    local seen, out = {}, {}
    for _, fnode in ipairs(xfamilies) do
        local kk = Nd.key(fnode)
        if not seen[kk] then seen[kk] = true; out[#out + 1] = fnode end
    end
    return out
end

------------------------------------------------------------------------------
-- 简单指数方程 (系数可为参数): c * exp(u) = R 或 c * b^u = R (u 线性, b>0 数值)
------------------------------------------------------------------------------
-- 简单指数方程 c*exp(u) = R 或 c*b^u = R, u 为线性, b 为正数值底
-- @param F 方程左端节点
-- @param var 变量名
-- @param domain 数域
-- @param depth 递归深度
-- @return 根节点数组; 不适用返回 nil
local function try_simple_exp_eq(F, var, domain, depth)
    local terms = split_top_add(F)
    local expterm, Rterms = nil, {}
    for _, t in ipairs(terms) do
        if Nd.depends(t, var) then
            if expterm then return nil end
            expterm = t
        else
            Rterms[#Rterms + 1] = t
        end
    end
    if not expterm then return nil end
    local factors = (expterm.k == "mul") and expterm.args or { expterm }
    local ef, others = nil, {}
    local base_num = nil
    for _, f in ipairs(factors) do
        if f.k == "call" and f.name == "exp" and #f.args == 1 and Nd.depends(f.args[1], var) then
            if ef then return nil end
            ef = f; base_num = nil
        elseif f.k == "pow" and f.e.k ~= "num" and f.b.k == "num" and R.cmp(f.b.r, ZERO_R) > 0
            and not R.is_one(f.b.r) and Nd.depends(f.e, var) then
            if ef then return nil end
            ef = f; base_num = f.b.r
        else
            others[#others + 1] = f
        end
    end
    if not ef then return nil end
    local U = (ef.k == "call") and ef.args[1] or ef.e
    local a = linear_coeffs(U, var)
    if a == nil then return nil end
    local c = (#others == 0) and Nd.num(ONE_R) or E.mul(others)
    if Nd.depends(c, var) then return nil end
    local R = E.add(Rterms)
    local K = simp(E.div(neg_node(R), c))
    if Nd.depends(K, var) then return nil end
    -- 指数/正底数幂恒正, 等于 0 无解
    if is_zero_like(K) then return {} end
    -- 需要 c*base^u = R -> base^u = K
    local rhs
    if base_num == nil then
        rhs = E.call("ln", K)
    else
        rhs = E.div(E.call("ln", K), E.call("ln", Nd.num(base_num)))
    end
    local F2 = E.sub(U, rhs)
    local inner = solve_F(F2, var, domain, depth + 1)
    if type(inner) == "table" then
        -- 实域要求 K>0 (复域 K!=0); 参数未知时作为条件附在根上
        local kr, ki = node_num_pair(K)
        local impossible = false
        local cond = nil
        if kr ~= nil then
            if domain == "real" then
                if math.abs(ki) > 1e-12 * math.max(1, math.abs(kr)) or kr <= 0 then impossible = true end
            else
                if math.abs(kr) <= 1e-14 and math.abs(ki) <= 1e-14 then impossible = true end
            end
        else
            local sg = AS.sign_of(K)
            if domain == "real" then
                if sg == 1 then cond = nil
                elseif sg == 0 or sg == -1 then impossible = true
                else cond = rel0(">", K) end
            else
                if sg == 0 then impossible = true
                elseif sg ~= nil then cond = nil
                else cond = rel0("!=", K) end
            end
        end
        if impossible then return {} end
        local verified = filter_verified(F, var, inner)
        if cond == nil then return verified end
        local out = {}
        for _, n in ipairs(verified) do
            local b = mk_branch(n, { cond })
            if b ~= nil then out[#out + 1] = b end
        end
        return out
    end
    return nil
end

------------------------------------------------------------------------------
-- 符号底指数方程: b^u = K (b 为符号参数, 实域要求 b>0, b!=1, K>0)
------------------------------------------------------------------------------
-- 符号底指数方程 b^u = K: 实域附 b>0, b!=1, K>0 条件
-- @param F 方程左端节点
-- @param var 变量名
-- @param domain 数域
-- @param depth 递归深度
-- @return 根节点数组; 不适用返回 nil
local function try_symbolic_base_exp(F, var, domain, depth)
    if domain ~= "real" then return nil end
    local terms = split_top_add(F)
    local expterm, Rterms = nil, {}
    for _, t in ipairs(terms) do
        if Nd.depends(t, var) then
            if expterm then return nil end
            expterm = t
        else
            Rterms[#Rterms + 1] = t
        end
    end
    if not expterm then return nil end
    local factors = (expterm.k == "mul") and expterm.args or { expterm }
    local powf, others = nil, {}
    for _, f in ipairs(factors) do
        if f.k == "pow" and Nd.depends(f.e, var) and not Nd.depends(f.b, var)
            and not (f.b.k == "num") then
            if powf then return nil end
            powf = f
        else
            others[#others + 1] = f
        end
    end
    if not powf then return nil end
    local c = (#others == 0) and Nd.num(ONE_R) or E.mul(others)
    if Nd.depends(c, var) then return nil end
    local a, b0 = linear_coeffs(powf.e, var)
    if a == nil then return nil end
    local ar = node_num_pair(a)
    if ar == nil or math.abs(ar) < 1e-14 then return nil end
    local Rsum = E.add(Rterms)
    local K = simp(E.div(neg_node(Rsum), c))
    if Nd.depends(K, var) then return nil end
    if is_zero_like(K) then return {} end
    local bnode = powf.b
    local conds = {
        rel0(">", bnode),
        rel0("!=", E.sub(bnode, Nd.num(ONE_R))),
        rel0(">", K),
    }
    local rhs = E.div(E.call("ln", K), E.call("ln", bnode))
    local val = div_node(E.sub(rhs, b0), a)
    local branch = mk_branch(val, conds)
    if branch == nil then return {} end
    return { branch }
end

------------------------------------------------------------------------------
-- Lambert W 型: q*(a*x+b)*exp(a*x+b) + R = 0  (R, q 与 x 无关)
------------------------------------------------------------------------------
-- Lambert W 型 q*(a*x+b)*exp(a*x+b) + R = 0, R 与 q 与变量无关
-- @param F 方程左端节点
-- @param var 变量名
-- @param domain 数域
-- @param depth 递归深度
-- @return 根节点数组; 不适用返回 nil
local function try_lambert(F, var, domain, depth)
    if domain ~= "real" then return nil end
    local terms = split_top_add(F)
    local expkey, U = nil, nil
    local Hparts, Rterms = {}, {}
    for _, t in ipairs(terms) do
        if not Nd.depends(t, var) then
            Rterms[#Rterms + 1] = t
        else
            local factors = (t.k == "mul") and t.args or { t }
            local found, others = false, {}
            for _, f in ipairs(factors) do
                if f.k == "call" and f.name == "exp" and #f.args == 1 and Nd.depends(f.args[1], var) then
                    local a = linear_coeffs(f.args[1], var)
                    if a == nil then return nil end
                    if expkey == nil then
                        expkey = Nd.key(f); U = f.args[1]
                    elseif Nd.key(f) ~= expkey then
                        return nil
                    end
                    found = true
                else
                    others[#others + 1] = f
                end
            end
            if not found then return nil end
            Hparts[#Hparts + 1] = (#others == 0) and Nd.num(ONE_R) or E.mul(others)
        end
    end
    if U == nil then return nil end
    local a, b = linear_coeffs(U, var)
    if a == nil then return nil end
    local ar = node_num_pair(a)
    if ar == nil or math.abs(ar) < 1e-14 then return nil end
    local Hnode = E.add(Hparts)
    -- 要求 Hnode = q * U (q 与 x 无关)
    local q = simp(E.div(Hnode, U))
    if Nd.depends(q, var) then return nil end
    local Rsum = E.add(Rterms)
    local K = simp(E.div(neg_node(Rsum), q))
    if Nd.depends(K, var) then return nil end
    -- 解 u*exp(u) = K
    local branches = {}
    local kr, ki = node_num_pair(K)
    if kr ~= nil then
        if math.abs(ki) > 1e-12 then return {} end
        local edge = -1 / math.exp(1)
        if kr < edge - 1e-12 then return {} end
        if math.abs(kr - edge) <= 1e-12 then
            branches = { Nd.num(R.neg(ONE_R)) }
        elseif math.abs(kr) <= 1e-14 then
            branches = { Nd.num(ZERO_R) }
        else
            branches = { E.call("lambert_w", K) }
            if kr < 0 then
                branches[2] = E.call("lambert_w_minus_one", K)
            end
        end
    else
        -- 符号 K: 按实参数取值分支
        local out = {}
        -- 回代 x = (u - b) / a 并按条件登记分支 (u, conds -> 无返回值)
        local function addu(u, conds)
            local xval = div_node(E.sub(u, b), a)
            local br = mk_branch(xval, conds)
            if br ~= nil then out[#out + 1] = br end
        end
        local cPos = rel0(">", K)
        local cNeg = rel0("<", K)
        local cZero = rel0("=", K)
        local invE = E.div(Nd.num(ONE_R), E.call("exp", Nd.num(ONE_R)))
        local Kshift = E.add(K, invE)
        local cGt = rel0(">", Kshift)   -- K > -1/e  <=>  K + 1/e > 0
        local cEq = rel0("=", Kshift)   -- K = -1/e
        addu(E.call("lambert_w", K), { cPos })
        addu(E.call("lambert_w", K), { cNeg, cGt })
        addu(E.call("lambert_w_minus_one", K), { cNeg, cGt })
        addu(Nd.num(R.neg(ONE_R)), { cEq })
        addu(Nd.num(ZERO_R), { cZero })
        return out
    end
    local out = {}
    for _, w in ipairs(branches) do
        local xval = div_node(E.sub(w, b), a)
        out[#out + 1] = xval
    end
    return out
end

------------------------------------------------------------------------------
-- 主求解入口 (内部)
------------------------------------------------------------------------------

-- 主求解分派: 有理式 -> 一般二次 -> 线性 -> 零乘积 -> 对数 -> 根式 -> 指数 -> 绝对值 -> 三角 -> 二项式
-- @param F 方程左端节点 (已化为 F = 0)
-- @param var 变量名
-- @param domain 数域 "real"/"complex"
-- @param depth 递归深度, 超过 8 层放弃
-- @return 根节点数组; "all" 表示恒等式; {} 无解; nil 未求出
solve_F = function(F, var, domain, depth)
    if depth > 8 then return nil end
    F = simp(F)
    if not Nd.depends(F, var) then
        if F.k == "num" then
            if R.is_zero(F.r) then return "all" end
            return {}
        elseif F.k == "float" then
            if F.v == 0 then return "all" end
            return {}
        elseif F.k == "inf" or F.k == "bool" then
            return nil
        end
        local zr, zi = node_num_pair(F)
        if zr then
            if math.abs(zr) <= 1e-12 and math.abs(zi) <= 1e-12 then return "all" end
            return {}
        end
        return nil
    end

    -- 1. 有理函数/多项式
    local num, den = to_ratfunc(F, var)
    if num then
        return solve_rational(num, den, var, domain)
    end

    -- 1.5 一般二次 (系数含参数/无理常数)
    local gq = try_general_quadratic(F, var, domain)
    if gq ~= nil then return gq end

    -- 2. 线性 (系数可为任意不含 var 的表达式)
    local okL, A, B = pcall(function()
        local a, b = linear_coeffs(F, var)
        return a, b
    end)
    if okL and A and not Nd.depends(A, var) then
        if not is_zero_like(A) then
            local root = linear_root(A, B)
            if root.k ~= "inf" then
                return { root }
            end
        end
    end

    -- 2.5 零乘积: A*B = 0 -> A=0 或 B=0 (如 sin(x)*cos(x)=0)
    if F.k == "mul" then
        local facs, cstzero = {}, false
        for _, f in ipairs(F.args) do
            local is_recip = f.k == "pow" and f.e.k == "num" and R.is_int(f.e.r) and R.cmp(f.e.r, ZERO_R) < 0
            if is_recip then
                -- 分母因子 (1/g) 不会使乘积为零, 跳过由后续分母过滤处理
            elseif Nd.depends(f, var) then facs[#facs + 1] = f
            elseif is_zero_like(f) then cstzero = true end
        end
        if cstzero then return "all" end
        if #facs >= 2 then
            local out = {}
            local allok = true
            for _, f in ipairs(facs) do
                local r = solve_F(f, var, domain, depth + 1)
                if r == "all" then return "all" end
                if r == nil then allok = false; break end
                for _, n in ipairs(r) do out[#out + 1] = n end
            end
            if allok then return out end
        end
    end

    -- 3. 对数方程
    if contains_log(F, var) then
        local r = try_log_eq(F, var, domain, depth)
        if r ~= nil then return r end
    end

    -- 4. 根式方程
    if contains_var_sqrt(F, var) then
        if has_other_frac_pow(F, var) then return nil end
        local G = eliminate_radicals(F, var)
        if G then
            local inner = solve_F(G, var, domain, depth + 1)
            if type(inner) == "table" then
                return filter_verified(F, var, inner)
            end
        end
        return nil
    end

    -- 5. 指数方程
    if not has_other_frac_pow(F, var) then
        local r = try_exp_two_term(F, var, domain, depth)
        if r == nil then r = try_exp_eq(F, var, domain, depth) end
        if r ~= nil then
            return filter_verified(F, var, r)
        end
    end

    -- 5.4 简单指数型 (含符号参数系数): c*exp(u) = R, c*b^u = R
    local sexp = try_simple_exp_eq(F, var, domain, depth)
    if sexp ~= nil then return sexp end
    -- 5.45 符号底指数方程 b^u = K
    local sexp2 = try_symbolic_base_exp(F, var, domain, depth)
    if sexp2 ~= nil then return sexp2 end

    -- 5.5 Lambert W 型超越方程: u*exp(u) = c
    local lam = try_lambert(F, var, domain, depth)
    if lam ~= nil then
        return filter_verified(F, var, lam)
    end

    -- 6. 绝对值方程
    local absr = try_abs_eq(F, var, domain, depth)
    if absr ~= nil then return absr end

    -- 6.4 二次相位 / 积化和差型三角方程
    local qpr = try_quadratic_phase(F, var, domain, depth)
    if qpr ~= nil then return qpr end
    local sfr = try_trig_sumfactor(F, var, domain, depth)
    if sfr ~= nil then return sfr end

    -- 6.5 三角方程 (周期族)
    local trigr = try_trig_eq(F, var, domain, depth)
    if trigr ~= nil then return trigr end

    -- 6.6 通用三角多项式/有理式: 万能代换
    local weir = try_trig_weierstrass(F, var, domain, depth)
    if weir ~= nil then return weir end

    -- 7. 简单单项式 = 常数 (含超越常数, 如 x^2 = exp(2))
    local binr = try_binomial_eq(F, var, domain)
    if binr ~= nil then return binr end

    return nil
end

------------------------------------------------------------------------------
-- 定义域分析: 从原始 (未化简) 表达式提取分母因子与参数非零条件
------------------------------------------------------------------------------

-- 极简原始解析器 (保留除法/分母结构, 不做任何化简), 仅用于字符串输入的 solve
-- @param src 方程字符串
-- @return 原始解析出的节点 (保留除法结构, 未化简)
local function raw_parse(src)
    local P = require("cas.parser")
    local toks = P.tokenize(src)
    local i = 1
-- 查看当前 token (无参 -> token)
    local function peek() return toks[i] end
-- 读取并前移一个 token (无参 -> token)
    local function nextt() local t = toks[i]; i = i + 1; return t end
-- 当前 token 是否为指定运算符 (v -> boolean)
    local function isop(v) local t = toks[i]; return t.t == "op" and t.v == v end
-- 断言当前为指定运算符并前移 (v -> 无返回值)
    local function expect(v)
        if not isop(v) then error("raw parse: expected " .. v) end
        i = i + 1
    end
    local parse_add, parse_mul, parse_unary, parse_power, parse_primary
-- 一元负号节点 (a -> node)
    local function neg_raw(a) return Nd.mul_raw({ Nd.num(R.neg(ONE_R)), a }) end
-- 数字文本转节点, 含小数点或指数时用浮点 (text -> node)
    local function num_node(text)
        if text:find("[%.eE]") then return Nd.float(tonumber(text) + 0.0) end
        local ok, r = pcall(R.from_string, text)
        if ok then return Nd.num(r) end
        return Nd.float(tonumber(text) + 0.0)
    end
-- 解析原子: 数字/标识符/调用/括号 (无参 -> node)
    function parse_primary()
        local t = peek()
        if t.t == "num" then nextt(); return num_node(t.v) end
        if t.t == "id" then
            nextt()
            local name = t.v
            if isop("(") then
                nextt()
                local args = {}
                if not isop(")") then
                    while true do
                        args[#args + 1] = parse_add()
                        if isop(",") then nextt()
                        elseif isop(")") then break
                        else error("raw parse: bad call args") end
                    end
                end
                expect(")")
                return Nd.call_raw(name, args)
            end
            if name == "e" then return Nd.call_raw("exp", { Nd.num(ONE_R) }) end
            if name == "true" then return Nd.bool(true) end
            if name == "false" then return Nd.bool(false) end
            return Nd.sym(name)
        end
        if isop("(") then
            nextt()
            local e = parse_add()
            expect(")")
            return e
        end
        error("raw parse: unexpected token " .. tostring(t.v))
    end
-- 解析幂: 原子后跟 ^ 一元表达式 (无参 -> node)
    function parse_power()
        local base = parse_primary()
        if isop("^") then
            nextt()
            local ex = parse_unary()
            return Nd.pow_raw(base, ex)
        end
        return base
    end
-- 解析一元正负号 (无参 -> node)
    function parse_unary()
        if isop("-") then nextt(); return neg_raw(parse_unary()) end
        if isop("+") then nextt(); return parse_unary() end
        return parse_power()
    end
-- 解析乘除与隐式乘法 (无参 -> node)
    function parse_mul()
        local lhs = parse_unary()
        while true do
            if isop("*") then nextt(); lhs = Nd.mul_raw({ lhs, parse_unary() })
            elseif isop("/") then
                nextt()
                local rhs = parse_unary()
                lhs = Nd.mul_raw({ lhs, Nd.pow_raw(rhs, Nd.num(R.neg(ONE_R))) })
            elseif peek().t == "id" or isop("(") then
                lhs = Nd.mul_raw({ lhs, parse_power() })
            else break end
        end
        return lhs
    end
-- 解析加减并拼成顶层和式 (无参 -> node)
    function parse_add()
        local lhs = parse_mul()
        while true do
            if isop("+") then nextt(); lhs = Nd.add_raw({ lhs, parse_mul() })
            elseif isop("-") then nextt(); lhs = Nd.add_raw({ lhs, neg_raw(parse_mul()) })
            else break end
        end
        return lhs
    end
    local e = parse_add()
    if peek().t == "op" and peek().v == "=" then
        nextt()
        local rhs = parse_add()
        e = Nd.rel("=", e, rhs)
    elseif peek().t == "op" and (peek().v == "==" or peek().v == "!=" or peek().v == "<"
        or peek().v == "<=" or peek().v == ">" or peek().v == ">=") then
        local op = nextt().v
        if op == "==" then op = "=" end
        local rhs = parse_add()
        e = Nd.rel(op, e, rhs)
    end
    if peek().t ~= "eof" then error("raw parse: trailing tokens") end
    return e
end

-- 等号关系转成 lhs - rhs, 其他关系返回 nil (node -> node|nil)
local function raw_sub_relation(node)
    if node == nil then return nil end
    if node.k == "rel" and node.op == "=" then
        return Nd.add_raw({ node.lhs, Nd.mul_raw({ Nd.num(R.neg(ONE_R)), node.rhs }) })
    end
    if node.k ~= "rel" and node.k ~= "vector" and node.k ~= "bool" then return node end
    return nil
end

-- 将表达式拆成 N/D (节点形式, 不约分): 仅处理 +,-,*,整数次幂
-- @param F 表达式节点
-- @return 分子节点 N, 分母节点 D; 失败返回 nil, nil
local function split_fraction(F)
-- 构造正整数次幂节点, 超范围返回 nil (base, n -> node|nil)
    local function pownode(base, n)
        if n == 1 then return base end
        if n <= 0 or n > 12 then return nil end
        return Nd.pow_raw(base, Nd.num(R.rat(n, 1)))
    end
-- 递归拆分, 返回 N, D 或 nil (e -> node, node|nil)
    local function go(e)
        local k = e.k
        if k == "pow" and e.e.k == "num" and R.is_int(e.e.r) then
            local ei = BI.to_int(R.num(e.e.r))
            if ei then
                if ei < 0 then
                    local bn, bd = go(e.b)
                    if not bn then return nil end
                    local nn, dd = pownode(bd, -ei), pownode(bn, -ei)
                    if not nn or not dd then return nil end
                    return nn, dd
                elseif ei > 0 then
                    local bn, bd = go(e.b)
                    if not bn then return nil end
                    local nn, dd = pownode(bn, ei), pownode(bd, ei)
                    if not nn or not dd then return nil end
                    return nn, dd
                else
                    return Nd.num(ONE_R), Nd.num(ONE_R)
                end
            end
        end
        if k == "mul" then
            local N, D = Nd.num(ONE_R), Nd.num(ONE_R)
            for _, f in ipairs(e.args) do
                local n2, d2 = go(f)
                if not n2 then return nil end
                N = Nd.mul_raw({ N, n2 })
                D = Nd.mul_raw({ D, d2 })
            end
            return N, D
        end
        if k == "add" then
            local N, D = Nd.num(ZERO_R), Nd.num(ONE_R)
            for _, f in ipairs(e.args) do
                local n2, d2 = go(f)
                if not n2 then return nil end
                N = Nd.add_raw({ Nd.mul_raw({ N, d2 }), Nd.mul_raw({ n2, D }) })
                D = Nd.mul_raw({ D, d2 })
            end
            return N, D
        end
        return e, Nd.num(ONE_R)
    end
    local ok, N, D = pcall(go, F)
    if not ok or not N then return nil, nil end
    return N, D
end

-- 把乘法的嵌套因子摊平追加到 out (node, out -> 无返回值)
local function flatten_mul(node, out)
    if node.k == "mul" then
        for _, f in ipairs(node.args) do flatten_mul(f, out) end
    else
        out[#out + 1] = node
    end
end

-- 分析原方程 rawF 的定义域: 参数分母 -> nonzero 条件; 含 var 分母 -> 根过滤
-- @param rawF 原始未化简方程节点
-- @param var 变量名
-- @return info 表: guards 参数条件, dens 含变量分母, varconds 值域条件, undefined 是否恒无定义, num_const_nonzero 分子是否非零常数
local function analyze_domain(rawF, var)
    local info = { guards = {}, dens = {}, varconds = {}, undefined = false, num_const_nonzero = false }
    if not rawF then return info end
    local N, D = split_fraction(rawF)
    if not N then return info end
    local okN, Ns = pcall(simp, N); if not okN then Ns = N end
    local okD, Ds = pcall(simp, D); if not okD then Ds = D end
    if Ns.k == "num" and not R.is_zero(Ns.r) then info.num_const_nonzero = true end
    if Ns.k == "float" and Ns.v ~= 0 then info.num_const_nonzero = true end
    local factors = {}
    flatten_mul(Ds, factors)
    for _, f in ipairs(factors) do
        if is_zero_like(f) then
            info.undefined = true
        elseif not (f.k == "num" and R.is_one(f.r)) then
            if Nd.depends(f, var) then
                info.dens[#info.dens + 1] = f
            else
                local sg = AS.sign_of(f)
                if sg == 0 then
                    info.undefined = true
                elseif sg == nil then
                    local vr, vi = node_num_pair(f)
                    if vr ~= nil then
                        if math.abs(vr) <= 1e-14 and math.abs(vi) <= 1e-14 then
                            info.undefined = true
                        end
                    else
                        local c = rel0("!=", f)
                        if c.k == "bool" then
                            if not c.v then info.undefined = true end
                        else
                            info.guards[#info.guards + 1] = c
                        end
                    end
                end
            end
        end
    end
    return info
end

-- 分母在根处是否非零 (f, var, rootnode -> boolean)
local function den_nonzero_at(f, var, rootnode)
    local ok, sub = pcall(E.subs, f, var, rootnode)
    if not ok then return true end
    local okz, z = pcall(numeric.evaluate_complex, sub)
    if okz and z[1] == z[1] and z[2] == z[2] then
        return math.sqrt(z[1] * z[1] + z[2] * z[2]) > 1e-8
    end
    return true
end

-- 在根处数值求值 (expr, var, rootnode -> 实部, 虚部 或 nil)
local function eval_node_at(expr, var, rootnode)
    local ok, sub = pcall(E.subs, expr, var, rootnode)
    if not ok then return nil end
    local okz, z = pcall(numeric.evaluate_complex, sub)
    if okz and z[1] == z[1] and z[2] == z[2] then return z[1], z[2] end
    return nil
end

-- 谓词名到复数数值判定函数的映射 (r, i, tol -> boolean)
local PRED_CHECK = {
    nonzero = function(r, i, tol) return math.sqrt(r * r + i * i) > tol end,
    zero = function(r, i, tol) return math.sqrt(r * r + i * i) <= tol end,
    positive = function(r, i, tol) return math.abs(i) <= tol and r > tol end,
    negative = function(r, i, tol) return math.abs(i) <= tol and r < -tol end,
    nonnegative = function(r, i, tol) return math.abs(i) <= tol and r >= -tol end,
    nonpositive = function(r, i, tol) return math.abs(i) <= tol and r <= tol end,
    real = function(r, i, tol) return math.abs(i) <= tol end,
}

-- 按值域条件过滤根 (nodes, var, varconds -> 节点数组)
local function filter_range_conds(nodes, var, varconds)
    if #varconds == 0 then return nodes end
    local out = {}
    for _, n in ipairs(nodes) do
        local ok = true
        for _, vc in ipairs(varconds) do
            local r, im = eval_node_at(vc.arg, var, n)
            if r ~= nil then
                local chk = PRED_CHECK[vc.pred]
                if chk and not chk(r, im, 1e-8 * math.max(1, math.abs(r))) then ok = false; break end
            end
        end
        if ok then out[#out + 1] = n end
    end
    return out
end

-- 剔除使原方程分母为零的根 (nodes, dens, var -> 节点数组)
local function filter_domain_roots(nodes, dens, var)
    if #dens == 0 then return nodes end
    local out = {}
    for _, n in ipairs(nodes) do
        local ok = true
        for _, d in ipairs(dens) do
            if not den_nonzero_at(d, var, n) then ok = false; break end
        end
        if ok then out[#out + 1] = n end
    end
    return out
end

------------------------------------------------------------------------------
-- 结果整理
------------------------------------------------------------------------------

-- 去重并按数值升序整理结果节点 (nodes -> 节点数组)
local function finalize_nodes(nodes)
    local uniq = dedupe_nodes(nodes)
    local entries = {}
    for _, n in ipairs(uniq) do entries[#entries + 1] = { node = n } end
    entries = sort_entries(entries)
    local out = {}
    for _, e in ipairs(entries) do out[#out + 1] = e.node end
    return out
end

------------------------------------------------------------------------------
-- solve
------------------------------------------------------------------------------

-- 解方程 (等式、表达式或字符串输入), 自动判定数域并按原方程定义域过滤
-- @param eq 方程字符串或节点; vector 输入转交 M.solve_system
-- @param var 变量名或符号节点, 省略时自动推断
-- @param opts 选项表或数域字符串, opts.domain 为 "real"/"complex"
-- @return 解向量节点; 恒等式返回 all_values; 无法求解返回 solve_unevaluated; 无解返回空向量
function M.solve(eq, var, opts)
    opts = opts or {}
    if type(opts) == "string" then opts = { domain = opts } end
    local domain = (opts.domain == "complex") and "complex" or "real"
    local rawF = nil
    if type(eq) == "string" then
        local okr, rawrel = pcall(raw_parse, eq)
        if okr then rawF = raw_sub_relation(rawrel) end
    end
    local orig_eq = type(eq) == "string" and eq or nil
    eq = coerce(eq)
    -- E.parse / simp 可能返回 conditional(value, cond...) 包装: 拆出条件
    local extra_conds = {}
    local unwrap_guard = 0
    while eq.k == "call" and eq.name == "conditional" and #eq.args >= 2 and unwrap_guard < 16 do
        unwrap_guard = unwrap_guard + 1
        for i = 2, #eq.args do extra_conds[#extra_conds + 1] = eq.args[i] end
        eq = eq.args[1]
    end
    if eq.k == "vector" then return M.solve_system(eq, opts) end
    local vname = var and varname(var) or nil
    local F
    if eq.k == "rel" then
        if eq.op == "=" then
            F = E.sub(eq.lhs, eq.rhs)
            if rawF == nil then
                rawF = Nd.add_raw({ eq.lhs, Nd.mul_raw({ Nd.num(R.neg(ONE_R)), eq.rhs }) })
            end
        elseif eq.op == "<" or eq.op == "<=" or eq.op == ">" or eq.op == ">=" then
            return M.inequality(eq, vname, nil, opts)
        else
            return E.call("solve_unevaluated", eq)
        end
    elseif eq.k == "bool" then
        if eq.v then return E.call("all_values") end
        return E.vector()
    else
        F = eq
        if rawF == nil then rawF = eq end
    end
    if not vname then vname = infer_var(F) end
    local info = analyze_domain(rawF, vname)
    -- 合并 conditional 包装携带的条件
    local seen_guard = {}
    for _, g in ipairs(info.guards) do seen_guard[Nd.key(g)] = true end
    -- 去重追加参数条件 (c -> 无返回值)
    local function add_guard(c)
        local k = Nd.key(c)
        if not seen_guard[k] then seen_guard[k] = true; info.guards[#info.guards + 1] = c end
    end
    local cond_impossible = false
    for _, c in ipairs(extra_conds) do
        local pred, arg = nil, nil
        if c.k == "bool" then
            if not c.v then cond_impossible = true end
        elseif c.k == "call" and #c.args == 1 then
            pred, arg = c.name, c.args[1]
        elseif c.k == "rel" then
            local opmap = { [">"] = "positive", [">="] = "nonnegative", ["<"] = "negative",
                ["<="] = "nonpositive", ["!="] = "nonzero", ["="] = "zero" }
            pred = opmap[c.op]
            arg = E.sub(c.lhs, c.rhs)
        end
        if pred and arg then
            if PRED_CHECK[pred] and Nd.depends(arg, vname) then
                info.varconds[#info.varconds + 1] = { pred = pred, arg = arg }
            else
                add_guard(c)
            end
        end
    end
    if cond_impossible or info.undefined then return E.vector() end
    local res
    if info.num_const_nonzero then
        res = {}
    else
        F = apply_zero_assumptions(F, vname)
        res = solve_F(F, vname, domain, 0)
    end
    if res == "all" then
        local av = E.call("all_values")
        if #info.guards > 0 then
            local br = mk_branch(av, info.guards)
            return br or E.vector()
        end
        return av
    end
    if res == nil then return E.call("solve_unevaluated", orig_eq or eq) end
    local nodes = filter_domain_roots(finalize_nodes(res), info.dens, vname)
    nodes = filter_range_conds(nodes, vname, info.varconds)
    local vec = E.vector(nodes)
    if #info.guards > 0 then
        local br = mk_branch(vec, info.guards)
        if br == nil then return E.vector() end
        return br
    end
    return vec
end

------------------------------------------------------------------------------
-- roots
------------------------------------------------------------------------------

-- 求多项式/有理函数的全部根, 按重数重复列出
-- @param e 表达式节点或字符串
-- @param var 变量名或符号节点, 省略时自动推断
-- @param opts 选项表或数域字符串
-- @return 根向量节点; 非有理函数返回 roots_unevaluated
function M.roots(e, var, opts)
    opts = opts or {}
    if type(opts) == "string" then opts = { domain = opts } end
    local domain = (opts.domain == "complex") and "complex" or "real"
    e = coerce(e)
    if e.k == "rel" and e.op == "=" then e = E.sub(e.lhs, e.rhs) end
    local vname = var and varname(var) or nil
    if not vname then vname = infer_var(e) end
    local F = simp(e)
    local num, den = to_ratfunc(F, vname)
    if not num then
        return E.call("roots_unevaluated", F, E.sym(vname))
    end
    if #num == 0 then return E.call("all_values") end
    local g = pgcd(num, den)
    local num2 = num
    if #g > 1 then
        local q = pdiv_exact(num, g)
        if q then num2 = q end
    end
    local entries = distinct_poly_roots(num2, vname, domain)
    local out = {}
    for _, en in ipairs(entries) do
        if root_den_ok(den, en.node) then
            for _ = 1, en.mult do out[#out + 1] = en.node end
        end
    end
    return E.vector(out)
end

------------------------------------------------------------------------------
-- truth
------------------------------------------------------------------------------

-- 常数表达式数值化 (e -> 实部, 虚部; 失败返回 nil)
local function const_double(e)
    local ok, v = pcall(numeric.evaluate_number, e)
    if ok then return v, 0.0 end
    local ok2, z = pcall(numeric.evaluate_complex, e)
    if ok2 then return z[1], z[2] end
    return nil, nil
end

-- 判定单个关系式的真假 (e -> bool 节点或 nil)
local function truth_rel(e)
    local l, r, op = e.lhs, e.rhs, e.op
    -- 先看差化简
    local d = simp(E.sub(l, r))
    if d.k == "num" then
        local c = R.cmp(d.r, ZERO_R)
        if op == "=" then return Nd.bool(c == 0) end
        if op == "!=" then return Nd.bool(c ~= 0) end
        if op == "<" then return Nd.bool(c < 0) end
        if op == "<=" then return Nd.bool(c <= 0) end
        if op == ">" then return Nd.bool(c > 0) end
        if op == ">=" then return Nd.bool(c >= 0) end
    end
    -- 数值比较
    local lr, li = const_double(l)
    local rr, ri = const_double(r)
    if lr == nil or rr == nil then return nil end
    if math.abs(li) > 1e-12 or math.abs(ri) > 1e-12 then
        -- 复数不比较大小; 仅支持相等判断
        if op == "=" then
            return Nd.bool(math.abs(lr - rr) <= 1e-9 * math.max(1, math.abs(lr), math.abs(rr))
                and math.abs(li - ri) <= 1e-9 * math.max(1, math.abs(li), math.abs(ri)))
        elseif op == "!=" then
            local eq = math.abs(lr - rr) <= 1e-9 * math.max(1, math.abs(lr), math.abs(rr))
                and math.abs(li - ri) <= 1e-9 * math.max(1, math.abs(li), math.abs(ri))
            return Nd.bool(not eq)
        end
        return nil
    end
    local diff = lr - rr
    local tol = 1e-12 * math.max(1, math.abs(lr), math.abs(rr))
    if op == "=" then return Nd.bool(math.abs(diff) <= tol) end
    if op == "!=" then return Nd.bool(math.abs(diff) > tol) end
    if math.abs(diff) <= tol then diff = 0 end
    if op == "<" then return Nd.bool(diff < 0) end
    if op == "<=" then return Nd.bool(diff <= 0) end
    if op == ">" then return Nd.bool(diff > 0) end
    if op == ">=" then return Nd.bool(diff >= 0) end
    return nil
end

-- 判定布尔/关系/常数表达式的真值
-- @param e 布尔、关系或逻辑节点, 或字符串
-- @return 布尔节点; 无法判定返回 nil
function M.truth(e)
    if type(e) == "string" then e = E.parse(e) end
    if e == nil then return nil end
    if e.k == "bool" then return e end
    if e.k == "rel" then return truth_rel(e) end
    if e.k == "logic" then
        if e.op == "not" then
            local t = M.truth(e.args[1])
            if t == nil then return nil end
            return Nd.bool(not t.v)
        elseif e.op == "and" then
            local hasnil = false
            for _, a in ipairs(e.args) do
                local t = M.truth(a)
                if t == nil then hasnil = true
                elseif not t.v then return Nd.bool(false) end
            end
            if hasnil then return nil end
            return Nd.bool(true)
        else -- or
            local hasnil = false
            for _, a in ipairs(e.args) do
                local t = M.truth(a)
                if t == nil then hasnil = true
                elseif t.v then return Nd.bool(true) end
            end
            if hasnil then return nil end
            return Nd.bool(false)
        end
    end
    -- 常数表达式: 非零为真
    if not Nd.depends_any(e) or #Nd.free_symbols(e) == 0 then
        local v = const_double(e)
        if v ~= nil then return Nd.bool(v ~= 0) end
    end
    return nil
end

------------------------------------------------------------------------------
-- inequality
------------------------------------------------------------------------------

-- 关系运算符别名归一化 (r -> 运算符字符串|nil)
local function relop_alias(r)
    if r == nil then return nil end
    r = tostring(r)
    if r == ">" or r == "gt" or r == "greater" then return ">" end
    if r == ">=" or r == "ge" or r == "gte" or r == "geq" then return ">=" end
    if r == "<" or r == "lt" or r == "less" then return "<" end
    if r == "<=" or r == "le" or r == "lte" or r == "leq" then return "<=" end
    return nil
end

-- 符号函数 (v -> -1/0/1)
local function sgn(v)
    if v > 0 then return 1 elseif v < 0 then return -1 else return 0 end
end

-- 解有理不等式: 取分子分母实根作分界点, 逐区间取样判定符号并合并
-- @param e 关系节点、表达式节点或字符串
-- @param var 变量名或符号节点, 省略时自动推断
-- @param rel 关系运算符, 可覆盖表达式自带的关系
-- @param opts 选项表
-- @return 区间并集节点; 含参数时可能返回 interval_cases; 无法求解返回 inequality_unevaluated
function M.inequality(e, var, rel, opts)
    e = coerce(e)
    local vname = var and varname(var) or nil
    local op, F
    if e.k == "rel" then
        op = relop_alias(rel) or e.op
        F = E.sub(e.lhs, e.rhs)
    else
        F = e
        op = relop_alias(rel) or ">"
    end
    if op ~= ">" and op ~= ">=" and op ~= "<" and op ~= "<=" then
        return E.call("inequality_unevaluated", E.sym(vname or "x"))
    end
    if not vname then vname = infer_var(F) end
    F = simp(F)
    local num, den = to_ratfunc(F, vname)
    if not num then
        -- 含符号参数时委托 cas.parametric (interval_cases 守卫格式)
        local has_param = false
        for name in pairs(Nd.free_symbols(F)) do
            if name ~= vname and not CONST_SYMS[name] then has_param = true end
        end
        if has_param then
            local okp, PM = pcall(require, "cas.parametric")
            if okp and PM and PM.parametric_inequality then
                local okr, pres = pcall(PM.parametric_inequality, F, vname, op, nil)
                if okr and pres and pres.k == "call" and pres.name == "interval_cases" then
                    return pres
                end
            end
        end
        return E.call("inequality_unevaluated", F, E.sym(vname))
    end
    -- 收集分子/分母的实根作为分界点
    local bounds = {}
-- 把多项式实根并入分界点并标记极点 (p, isden -> 无返回值)
    local function collect(p, isden)
        if #p <= 1 then return end
        local entries = distinct_poly_roots(p, vname, "real")
        for _, en in ipairs(entries) do
            local zr = node_num_pair(en.node)
            if zr then
                local found = nil
                for _, b in ipairs(bounds) do
                    if math.abs(b.val - zr) <= 1e-9 * math.max(1, math.abs(b.val), math.abs(zr)) then
                        found = b; break
                    end
                end
                if found then
                    if isden then found.pole = true end
                else
                    bounds[#bounds + 1] = { val = zr, node = en.node, pole = isden and true or false }
                end
            end
        end
    end
    collect(num, false)
    collect(den, true)
    table.sort(bounds, function(a, b) return a.val < b.val end)
    local k = #bounds
    local nonstrict = (op == ">=" or op == "<=")
    local ranges = {}   -- { node=interval节点, lo=数值下界, hi=数值上界 }
    for j = 0, k do
        -- 抽样点
        local sample
        local lo = j >= 1 and bounds[j].val or nil
        local hi = j < k and bounds[j + 1].val or nil
        if lo and hi then
            sample = 0.5 * (lo + hi)
        elseif hi then
            sample = hi - math.max(1, math.abs(hi))
        elseif lo then
            sample = lo + math.max(1, math.abs(lo))
        else
            sample = 0.0
        end
        local nv = peval_float(num, sample)
        local dv = peval_float(den, sample)
        local s = sgn(nv) * sgn(dv)
        local ok
        if op == ">" then ok = s > 0
        elseif op == ">=" then ok = s >= 0
        elseif op == "<" then ok = s < 0
        else ok = s <= 0 end
        if ok then
            local lo_node = (j >= 1) and bounds[j].node or E.inf(-1)
            local hi_node = (j < k) and bounds[j + 1].node or E.inf(1)
            local lo_closed = (j >= 1) and nonstrict and not bounds[j].pole
            local hi_closed = (j < k) and nonstrict and not bounds[j + 1].pole
            ranges[#ranges + 1] = {
                node = E.interval(lo_node, hi_node, lo_closed, hi_closed),
                lo = lo or -math.huge, hi = hi or math.huge,
            }
        end
    end
    -- 偶重根等孤立点: 分子在该点为零 (非极点) 且非严格不等式时, 单点成立
    if nonstrict then
        for j = 1, k do
            local b = bounds[j]
            if not b.pole then
                local pv = b.val
                local nv = peval_float(num, pv)
                local dv = peval_float(den, pv)
                local nscale, dscale = 1.0, 1.0
                for i = 1, #num do nscale = math.max(nscale, math.abs(R.to_number(num[i]))) end
                for i = 1, #den do dscale = math.max(dscale, math.abs(R.to_number(den[i]))) end
                if math.abs(nv) <= 1e-7 * nscale and math.abs(dv) > 1e-7 * dscale then
                    -- 该点是否已被已有区间覆盖
                    local covered = false
                    local eps = 1e-9 * math.max(1, math.abs(pv))
                    for _, rg in ipairs(ranges) do
                        local iv = rg.node
                        if pv > rg.lo + eps and pv < rg.hi - eps then covered = true; break end
                        if math.abs(pv - rg.lo) <= eps and iv.lo_c then covered = true; break end
                        if math.abs(pv - rg.hi) <= eps and iv.hi_c then covered = true; break end
                    end
                    if not covered then
                        ranges[#ranges + 1] = {
                            node = E.interval(b.node, b.node, true, true),
                            lo = pv, hi = pv,
                        }
                    end
                end
            end
        end
    end
    table.sort(ranges, function(x, y)
        if x.lo ~= y.lo then return x.lo < y.lo end
        return x.hi < y.hi
    end)
    -- 合并相邻/重叠区间
    local merged = {}
    for _, rg in ipairs(ranges) do
        local last = merged[#merged]
        if last then
            local ln, iv = last.node, rg.node
            local eps = 1e-12 * math.max(1, math.abs(last.hi), math.abs(rg.lo))
            local adjacent = rg.lo <= last.hi + eps
            local shared_key = (iv.lo.k ~= "inf") and Nd.key(ln.hi) == Nd.key(iv.lo)
            local overlap = rg.lo < last.hi - eps
            if adjacent and (overlap or (shared_key and (ln.hi_c or iv.lo_c))) then
                local new_hi, new_hi_c = rg.hi, iv.hi_c
                local new_hi_node, new_hi_c_node = iv.hi, iv.hi_c
                if last.hi > rg.hi or (last.hi == rg.hi and ln.hi_c) then
                    new_hi, new_hi_c = last.hi, ln.hi_c
                    new_hi_node, new_hi_c_node = ln.hi, ln.hi_c
                end
                merged[#merged] = {
                    node = E.interval(ln.lo, new_hi_node, ln.lo_c, new_hi_c_node),
                    lo = last.lo, hi = new_hi,
                }
            else
                merged[#merged + 1] = rg
            end
        else
            merged[#merged + 1] = rg
        end
    end
    local intervals = {}
    for i = 1, #merged do intervals[i] = merged[i].node end
    return E.interval_union(intervals)
end

------------------------------------------------------------------------------
-- 方程组 (vector)
------------------------------------------------------------------------------

-- 代入解映射后检验方程左端是否为零 (F, map -> boolean)
local function verify_subs_zero(F, map)
    local ok, sub = pcall(E.subs, F, map)
    if not ok then return false end
    local ok1, v = pcall(numeric.evaluate_number, sub)
    if ok1 then return math.abs(v) <= 1e-6 * math.max(1, math.abs(v)) end
    local ok2, z = pcall(numeric.evaluate_complex, sub)
    if ok2 then return math.sqrt(z[1] * z[1] + z[2] * z[2]) <= 1e-6 end
    return true
end

-- 解方程组 (1 至 4 个变量): 线性走矩阵消元, 2x2 走消元/双二次/代入, 其余递归代入
-- @param vec 方程组的 vector 节点
-- @param opts 选项表或数域字符串
-- @return 解向量的向量, 每个解按变量名升序排成 vector; 无法求解返回 solve_unevaluated
function M.solve_system(vec, opts)
    opts = opts or {}
    if type(opts) == "string" then opts = { domain = opts } end
    local domain = (opts.domain == "complex") and "complex" or "real"
    local eqs = {}
    for i = 1, #vec.items do
        local it = vec.items[i]
        if it.k == "rel" then
            if it.op ~= "=" then return E.call("solve_unevaluated", vec) end
            eqs[#eqs + 1] = E.sub(it.lhs, it.rhs)
        elseif it.k == "vector" then
            return E.call("solve_unevaluated", vec)
        else
            eqs[#eqs + 1] = it
        end
    end
    local vset = {}
    for _, F in ipairs(eqs) do
        for name in pairs(Nd.free_symbols(F)) do
            if not CONST_SYMS[name] then vset[name] = true end
        end
    end
    local vars = {}
    for name in pairs(vset) do vars[#vars + 1] = name end
    table.sort(vars)
    local nv, ne = #vars, #eqs
    if nv < 1 or ne < 1 or ne > nv or nv > 4 then
        return E.call("solve_unevaluated", vec)
    end

-- 把解映射列表转成按 vars 顺序排列的解向量并排序 (maps -> vector 节点)
    local function make_result(maps)
        local tuples = {}
        for _, map in ipairs(maps) do
            local vals = {}
            for j = 1, nv do vals[j] = map[vars[j]] end
            tuples[#tuples + 1] = { node = E.vector(vals) }
        end
        tuples = sort_entries(tuples)
        local items = {}
        for _, t in ipairs(tuples) do items[#items + 1] = t.node end
        return E.vector(items)
    end

-- 检验一组解是否满足全部方程 (map -> boolean)
    local function verify_map(map)
        for k = 1, ne do
            if not verify_subs_zero(eqs[k], map) then return false end
        end
        return true
    end

    -- (1) 线性方程组: 矩阵消元 (任意 n x n, n<=4)
-- 线性方程组矩阵消元求解 (无参 -> 解映射数组|nil)
    local function try_linear_matrix()
        if ne ~= nv then return nil end
        local rows, rhs = {}, {}
        for i = 1, ne do
            local F = eqs[i]
            local map0 = {}
            for _, v in ipairs(vars) do map0[v] = E.num(0) end
            local ok0, c0 = pcall(E.subs, F, map0)
            if not ok0 then return nil end
            local row = {}
            for j, v in ipairs(vars) do
                local m1 = {}
                for _, w in ipairs(vars) do m1[w] = (w == v) and E.num(1) or E.num(0) end
                local ok1, f1 = pcall(E.subs, F, m1)
                if not ok1 then return nil end
                row[j] = simp(E.sub(f1, c0))
            end
            -- 验证确为线性 (高阶项消失)
            local recon = { c0 }
            for j, v in ipairs(vars) do
                if not is_zero_like(row[j]) then
                    recon[#recon + 1] = E.mul(row[j], E.sym(v))
                end
            end
            local residual = simp(E.sub(F, E.add(recon)))
            if not (residual.k == "num" and R.is_zero(residual.r)) then return nil end
            rows[i] = row
            rhs[i] = simp(E.neg(c0))
        end
        local okm, Mx = pcall(require, "cas.matrix")
        if not okm or not Mx or not Mx.solve_linear then return nil end
        local A = E.matrix(rows)
        local bvec = E.vector(rhs)
        local ok, sol = pcall(Mx.solve_linear, A, bvec)
        if not ok or sol == nil then return nil end
        if sol.k == "call" and sol.name == "no_solution" then return {} end
        if sol.k == "vector" and #sol.items == nv then
            local map = {}
            for j = 1, nv do map[vars[j]] = sol.items[j] end
            if not verify_map(map) then return {} end
            return { map }
        end
        return nil
    end

    -- (2) 线性代入消元 (含非线性): 找一条关于某变量一次的方程, 解出后代入其余方程
-- 选一条对某变量一次的方程解出后代入其余方程, 递归处理剩余子系统 (depth -> 解映射数组|nil)
    local function try_substitute(depth)
        if depth > 2 then return nil end
        for i = 1, ne do
            for l = 1, nv do
                local v = vars[l]
                local okc, A, B = pcall(linear_coeffs, eqs[i], v)
                if okc and A and not is_zero_like(A) then
                    -- A 不能依赖任何求解变量 (参数允许)
                    local depv = false
                    for _, w in ipairs(vars) do
                        if Nd.depends(A, w) then depv = true; break end
                    end
                    if not depv then
                        local expr = div_node(neg_node(B), A)
                        local rem_eqs2, rem_vars2 = {}, {}
                        for j = 1, nv do
                            if vars[j] ~= v then rem_vars2[#rem_vars2 + 1] = vars[j] end
                        end
                        local bad = false
                        for k = 1, ne do
                            if k ~= i then
                                local ok2, Fk = pcall(E.subs, eqs[k], v, expr)
                                if not ok2 then bad = true; break end
                                Fk = simp(Fk)
                                -- Fk 只能含 rem_vars2 中的变量
                                local okv = true
                                for name in pairs(Nd.free_symbols(Fk)) do
                                    if not CONST_SYMS[name] then
                                        local isvar = false
                                        for _, w in ipairs(rem_vars2) do if w == name then isvar = true; break end end
                                        if not isvar then okv = false; break end
                                    end
                                end
                                if not okv then bad = true; break end
                                rem_eqs2[#rem_eqs2 + 1] = Fk
                            end
                        end
                        if not bad and #rem_eqs2 == #rem_vars2 then
                            local maps = {}
                            if #rem_vars2 == 1 then
                                local other = rem_vars2[1]
                                local roots = solve_F(rem_eqs2[1], other, domain, depth + 1)
                                if type(roots) == "table" then
                                    for _, root in ipairs(roots) do
                                        local map = {}
                                        map[other] = root
                                        local ok3, vv = pcall(E.subs, expr, other, root)
                                        if ok3 then
                                            map[v] = vv
                                            if verify_map(map) then maps[#maps + 1] = map end
                                        end
                                    end
                                    return maps
                                end
                            else
                                -- 递归求解剩余子系统
                                local subvec = {}
                                for k = 1, #rem_eqs2 do subvec[k] = rem_eqs2[k] end
                                local okr, subres = pcall(M.solve_system, E.vector(subvec), { domain = domain })
                                if okr and subres and subres.k == "vector" then
                                    for _, tup in ipairs(subres.items) do
                                        if tup.k == "vector" and #tup.items == #rem_vars2 then
                                            local map = {}
                                            for j = 1, #rem_vars2 do map[rem_vars2[j]] = tup.items[j] end
                                            local ok3, vv = pcall(E.subs, expr, map)
                                            if ok3 then
                                                map[v] = vv
                                                if verify_map(map) then maps[#maps + 1] = map end
                                            end
                                        end
                                    end
                                    return maps
                                end
                            end
                        end
                    end
                end
            end
        end
        return nil
    end

    -- (2.5) 双二次型方程组: 仅含 x^2, y^2 (以及常数) 时按 X=x^2, Y=y^2 线性求解
-- 双二次方程组: 以 X=x^2, Y=y^2 作线性求解 (无参 -> 解映射数组|nil)
    local function try_biquadratic()
        if nv ~= 2 or ne ~= 2 then return nil end
        local x, y = vars[1], vars[2]
        local X, Y = E.sym("__X"), E.sym("__Y")
        -- 把方程中 x/y 的偶次幂替换为 X/Y 的幂, 改写后不应再含 x, y (F -> 节点|nil)
        local function evenize(F)
            -- 递归改写节点中的偶次幂 (n -> node)
            local function rewrite(n)
                if type(n) ~= "table" or n.k == nil then return n end
                if n.k == "pow" and n.b.k == "sym" and n.e.k == "num" and R.is_int(n.e.r) then
                    local ei = BI.to_int(R.num(n.e.r))
                    if ei and ei >= 2 and ei % 2 == 0 then
                        if n.b.name == x then return E.pow(X, E.num(ei // 2)) end
                        if n.b.name == y then return E.pow(Y, E.num(ei // 2)) end
                    end
                end
                if n.k == "sym" then return n end
                return Nd.rebuild(n, function(c) return rewrite(c) end)
            end
            local ok, r = pcall(rewrite, F)
            if not ok then return nil end
            if Nd.depends(r, x) or Nd.depends(r, y) then return nil end
            return r
        end
        local F1, F2 = evenize(eqs[1]), evenize(eqs[2])
        if not F1 or not F2 then return nil end
        -- 关于 X,Y 线性?
-- 提取关于 X, Y 的一次式系数 (F -> A, B, C|nil)
        local function lin2(F)
            local ok0, c0 = pcall(E.subs, F, { __X = E.num(0), __Y = E.num(0) })
            if not ok0 then return nil end
            local okx, fx = pcall(E.subs, F, { __X = E.num(1), __Y = E.num(0) })
            local oky, fy = pcall(E.subs, F, { __X = E.num(0), __Y = E.num(1) })
            if not (okx and oky) then return nil end
            local A = simp(E.sub(fx, c0))
            local B = simp(E.sub(fy, c0))
            local res = simp(E.sub(F, E.add(E.mul(A, X), E.mul(B, Y), c0)))
            if not (res.k == "num" and R.is_zero(res.r)) then return nil end
            return A, B, c0
        end
        local A1, B1, C1 = lin2(F1)
        if not A1 then return nil end
        local A2, B2, C2 = lin2(F2)
        if not A2 then return nil end
        local D = simp(E.sub(E.mul(A1, B2), E.mul(A2, B1)))
        if is_zero_like(D) then return nil end
        local Xv = div_node(E.sub(E.mul(E.neg(B1), C2), E.mul(B2, E.neg(C1))), D)
        -- 更稳妥: 用克拉默公式 X = (C2*B1 - C1*B2)? 解 A1 X + B1 Y = -C1, A2 X + B2 Y = -C2
        Xv = div_node(E.sub(E.mul(B1, C2), E.mul(B2, C1)), D)
        local Yv = div_node(E.sub(E.mul(C1, A2), E.mul(C2, A1)), D)
        -- 解 x^2 = Xv, y^2 = Yv (实域)
-- 解 z^2 = val, 实域下负值无解; 复域不支持返回 nil (val -> 根数组|nil)
        local function sq_roots(val)
            if domain == "complex" then return nil end
            local vr, vi = node_num_pair(val)
            if vr ~= nil then
                if math.abs(vi) > 1e-12 then return {} end
                if vr < -1e-12 then return {} end
                if vr <= 1e-12 then return { Nd.num(ZERO_R) } end
            end
            local s = E.sqrt(val)
            return { s, neg_node(s) }
        end
        local xs = sq_roots(Xv)
        local ys = sq_roots(Yv)
        if xs == nil or ys == nil then return nil end
        local maps = {}
        for _, xv in ipairs(xs) do
            for _, yv in ipairs(ys) do
                local map = { [x] = xv, [y] = yv }
                if verify_map(map) then maps[#maps + 1] = map end
            end
        end
        return maps
    end

    local maps = nil
    if nv == 2 and ne == 2 then
        local x, y = vars[1], vars[2]
-- 2x2 非线性消元: 对 v1 取线性系数后消去 v1 得 v2 的方程 (v1, v2 -> 解映射数组|nil)
        local function try_elim(v1, v2)
            local A1, B1 = linear_coeffs(eqs[1], v1)
            local A2, B2 = linear_coeffs(eqs[2], v1)
            if not (A1 and A2) then return nil end
            if is_zero_like(A1) or is_zero_like(A2) then return nil end
            local G = simp(E.sub(E.mul(A1, B2), E.mul(A2, B1)))
            local ysols = solve_F(G, v2, domain, 0)
            if ysols == nil or ysols == "all" then return nil end
            local out = {}
            for _, yv in ipairs(ysols) do
                local A1v = E.subs(A1, v2, yv)
                local B1v = E.subs(B1, v2, yv)
                if not is_zero_like(A1v) then
                    local xv = linear_root(A1v, B1v)
                    if xv.k ~= "inf" then
                        local map = {}
                        map[v1] = xv
                        map[v2] = yv
                        if verify_subs_zero(eqs[1], map) and verify_subs_zero(eqs[2], map) then
                            out[#out + 1] = map
                        end
                    end
                end
            end
            return out
        end
        maps = try_elim(x, y)
        if maps == nil then maps = try_elim(y, x) end
        if maps == nil then maps = try_biquadratic() end
        if maps == nil then maps = try_substitute(0) end
    else
        maps = try_linear_matrix()
        if maps == nil then maps = try_substitute(0) end
    end
    if maps == nil then return E.call("solve_unevaluated", vec) end
    return make_result(maps)
end

return M
