-- cas.summation: 求和 summation(e, var, lower, upper)
--
-- 能力:
--   * 有限整数上下限: 直接累加 (项数不大时)
--   * 常数被加项: c*(upper-lower+1)
--   * 等比数列: c*r^k (通过 e(k+1)/e(k) 是否为常数检测)
--   * 多项式被加项: Faulhaber / 差分反演 (F(k)-F(k-1)=p(k), F(0)=0)
--   * 有理函数: 多项式部分 + 裂项 (待定系数 ansatz g=c(k)/b(k), g(k+1)-g(k)=e(k))
--   * 无穷上下限: 等比级数 (|r|<1) 与裂项 (通过 limit 求 g(∞))
-- 求不出时返回未求值 Nd.sum(...)
--
-- 主要导出:
--   M.summation(e, var, lower, upper) -> 节点 (求值结果或未求值 Nd.sum)
--   M._dbg -> 内部多项式/裂项辅助函数的调试引用表

local E = require("cas.expr")
local Nd = require("cas.node")
local N = require("cas.numbers")
local R = N.R

local M = {}

local RZERO, RONE = R.zero, R.one

-- 提取求和变量的名称（字符串/符号节点/其它 -> 字符串）
local function varname(v)
    if type(v) == "string" then return v end
    if type(v) == "table" and v.k == "sym" then return v.name end
    return tostring(v)
end

-- 把数或字符串转成表达式节点，已是节点则原样返回（数|字符串|节点 -> 节点）
local function to_node(x)
    if type(x) == "number" then return E.num(x) end
    if type(x) == "string" then return E.parse(x) end
    return x
end

-- 判断节点是否为有理数 0（节点 -> boolean）
local function is_zero(e)
    return e.k == "num" and R.is_zero(e.r)
end

-- 判断表达式是否依赖指定变量名（节点, 变量名 -> boolean）
local function depends_on(e, name) return Nd.depends(e, name) end

-- 尝试把上下限取为整数；非整数或非数值返回 nil（数|节点 -> integer|nil）
local function int_of(x)
    if type(x) == "number" then return math.tointeger(x) end
    if type(x) == "table" and x.k == "num" and R.is_int(x.r) then return N.I.to_int(R.num(x.r)) end
    if type(x) == "table" and x.k == "float" then return math.tointeger(x.v) end
    return nil
end

-- 取节点的浮点数值用于收敛性判断，只认 num/float/pi/e（节点 -> number|nil）
local function numval(e)
    if e.k == "num" then return R.to_number(e.r) end
    if e.k == "float" then return e.v end
    if e.k == "sym" then
        if e.name == "pi" then return math.pi end
        if e.name == "e" then return math.exp(1) end
    end
    return nil
end

------------------------------------------------------------------------------
-- 一元有理系数多项式: { c0, c1, ... } (c_i 为 k^i 的系数, Rat)
------------------------------------------------------------------------------

-- 补洞并去掉高次零系数，原地规范化后返回（系数数组 -> 系数数组）
local function ptrim(a)
    for i = 1, #a do
        if a[i] == nil then a[i] = RZERO end
    end
    while #a > 0 and R.is_zero(a[#a]) do a[#a] = nil end
    return a
end

-- 由常数构造常数多项式，零返回空表（有理数 -> 系数数组）
local function pconst(r)
    if R.is_zero(r) then return {} end
    return { r }
end

-- 多项式加法（系数数组, 系数数组 -> 系数数组）
local function padd(a, b)
    local n = math.max(#a, #b)
    local c = {}
    for i = 1, n do c[i] = R.add(a[i] or RZERO, b[i] or RZERO) end
    return ptrim(c)
end

-- 多项式取负（系数数组 -> 系数数组）
local function pneg(a)
    local c = {}
    for i = 1, #a do c[i] = R.neg(a[i]) end
    return ptrim(c)
end

-- 多项式减法（系数数组, 系数数组 -> 系数数组）
local function psub(a, b) return padd(a, pneg(b)) end

-- 多项式数乘（系数数组, 有理数 -> 系数数组）
local function pscale(a, r)
    if R.is_zero(r) then return {} end
    local c = {}
    for i = 1, #a do c[i] = R.mul(a[i], r) end
    return ptrim(c)
end

-- 多项式乘法（系数数组, 系数数组 -> 系数数组）
local function pmul(a, b)
    if #a == 0 or #b == 0 then return {} end
    local c = {}
    for i = 1, #a do
        for j = 1, #b do
            local idx = i + j - 1
            local t = R.mul(a[i], b[j])
            c[idx] = c[idx] and R.add(c[idx], t) or t
        end
    end
    return ptrim(c)
end

-- 多项式长除法，返回商与余式（被除式, 除式 -> 商数组, 余式数组）
local function pdivmod(a, b)
    if #b == 0 then error("poly division by zero") end
    local r = {}
    for i = 1, #a do r[i] = a[i] end
    local q = {}
    local db = #b
    local lead = b[db]
    local maxq = #a - db + 1
    for i = 1, maxq do q[i] = RZERO end
    -- 每轮消去当前最高次项，直到余式次数低于除式
    while #r >= db do
        local dr = #r
        local shift = dr - db
        local coef = R.div(r[dr], lead)
        q[shift + 1] = coef
        for i = 1, db do
            local idx = shift + i
            r[idx] = R.sub(r[idx] or RZERO, R.mul(coef, b[i]))
        end
        ptrim(r)
    end
    return ptrim(q), ptrim(r)
end

-- 多项式最大公因式，结果首一化（系数数组, 系数数组 -> 系数数组）
local function pgcd(a, b)
    while #b > 0 do
        local _, r = pdivmod(a, b)
        a, b = b, r
    end
    if #a > 0 then
        -- 首一化
        a = pscale(a, R.inv(a[#a]))
    end
    return a
end

-- 多项式平移，计算 p(k+s) 的系数（系数数组, 有理数 s -> 系数数组）
local function pshift(a, s)
    -- 返回 a(k+s)
    local res = {}
    -- 霍纳形式: 从高次项起反复乘 (k+s) 再加常数项
    for i = #a, 1, -1 do
        res = pmul(res, { s, RONE })
        res = padd(res, { a[i] })
    end
    return ptrim(res)
end

-- 用霍纳法在有理点 r 处求多项式的值（系数数组, 有理数 -> 有理数）
local function peval_num(a, r)
    local acc = RZERO
    for i = #a, 1, -1 do
        acc = R.add(R.mul(acc, r), a[i])
    end
    return acc
end

-- 把系数数组还原为关于 xnode 的表达式节点（系数数组, 节点 -> 节点）
local function pnode(a, xnode)
    local args = {}
    for i = 1, #a do
        local c = a[i]
        if not R.is_zero(c) then
            if i == 1 then
                args[#args + 1] = E.num(c)
            else
                args[#args + 1] = E.mul(E.num(c), E.pow(xnode, E.num(i - 1)))
            end
        end
    end
    if #args == 0 then return E.num(0) end
    return E.add(args)
end

-- 把表达式识别为关于 v 的多项式（节点, 变量名 -> 系数数组或 nil）
local function to_poly(e, v)
    local k = e.k
    if k == "num" then return pconst(e.r) end
    if k == "sym" then
        if e.name == v then return { RZERO, RONE } end
        return nil
    end
    if k == "add" then
        local acc = {}
        for i = 1, #e.args do
            local p = to_poly(e.args[i], v)
            if not p then return nil end
            acc = padd(acc, p)
        end
        return acc
    elseif k == "mul" then
        local acc = pconst(RONE)
        for i = 1, #e.args do
            local p = to_poly(e.args[i], v)
            if not p then return nil end
            acc = pmul(acc, p)
        end
        return acc
    elseif k == "pow" then
        -- 只展开非负整数次幂，且限制次数防止符号计算爆炸
        if e.e.k == "num" and R.is_int(e.e.r) then
            local n = N.I.to_int(R.num(e.e.r))
            if n and n >= 0 and n <= 300 then
                local b = to_poly(e.b, v)
                if not b then return nil end
                local res = pconst(RONE)
                for _ = 1, n do res = pmul(res, b) end
                return res
            end
        end
        return nil
    end
    return nil
end

-- 把表达式识别为关于 v 的有理函数，返回分子、分母系数数组（节点, 变量名 -> 分子数组, 分母数组或 nil）
local function to_ratfunc(e, v)
    local k = e.k
    if k == "num" then return pconst(e.r), pconst(RONE) end
    if k == "sym" then
        if e.name == v then return { RZERO, RONE }, pconst(RONE) end
        return nil
    end
    if k == "add" then
        local accn, accd = {}, pconst(RONE)
        for i = 1, #e.args do
            local n, d = to_ratfunc(e.args[i], v)
            if not n then return nil end
            -- accn/accd + n/d
            accn = padd(pmul(accn, d), pmul(n, accd))
            accd = pmul(accd, d)
        end
        return accn, accd
    elseif k == "mul" then
        local accn, accd = pconst(RONE), pconst(RONE)
        for i = 1, #e.args do
            local n, d = to_ratfunc(e.args[i], v)
            if not n then return nil end
            accn = pmul(accn, n)
            accd = pmul(accd, d)
        end
        return accn, accd
    elseif k == "pow" then
        -- 限制指数绝对值，负次幂交换分子分母
        if e.e.k == "num" and R.is_int(e.e.r) then
            local n = N.I.to_int(R.num(e.e.r))
            if n and math.abs(n) <= 100 then
                local bn, bd = to_ratfunc(e.b, v)
                if not bn then return nil end
                local nn, dd = pconst(RONE), pconst(RONE)
                for _ = 1, math.abs(n) do
                    nn = pmul(nn, bn)
                    dd = pmul(dd, bd)
                end
                if n >= 0 then return nn, dd end
                return dd, nn
            end
        end
        return nil
    end
    return nil
end

-- 组合数 C(n,k) 作为 Rat (n 小整数)
-- 计算二项式系数 C(n, k)（整数 n, 整数 k -> 有理数）
local function binom_rat(n, k)
    if k < 0 or k > n then return RZERO end
    local rr = RONE
    for i = 1, k do
        rr = R.mul(rr, R.rat(n - k + i, 1))
        rr = R.div(rr, R.rat(i, 1))
    end
    return rr
end

-- 递归检查表达式树中是否含无穷节点（节点 -> boolean）
local function has_inf_node(e)
    if e.k == "inf" then return true end
    local ch = Nd.children(e)
    for i = 1, #ch do if has_inf_node(ch[i]) then return true end end
    return false
end

------------------------------------------------------------------------------
-- 多项式求和: F(k)-F(k-1)=p(k), F(0)=0
------------------------------------------------------------------------------

-- 求多项式 p 的离散原函数 F 使 F(k)-F(k-1)=p(k) 且 F(0)=0（系数数组 -> 系数数组）
local function poly_antidiff(p)
    local d = #p - 1
    if d < 0 then return {} end
    local c = {}
    -- 从最高次到常数项逐次比较系数，靠二项式展开回代求 F 的系数
    for j = d, 0, -1 do
        local s = p[j + 1] or RZERO
        -- 已知项: i = j+2 .. d+1 (F 的系数 c[i+1] 是 k^i 的系数)
        for i = j + 2, d + 1 do
            local sgn = ((i - j + 1) % 2 == 0) and 1 or -1
            local coef = R.mul(c[i + 1] or RZERO, binom_rat(i, j))
            if sgn < 0 then coef = R.neg(coef) end
            s = R.sub(s, coef)
        end
        -- 未知项 i = j+1 的系数为 (j+1)
        c[j + 2] = R.div(s, R.rat(j + 1, 1))
    end
    c[1] = RZERO
    return ptrim(c)
end

-- 用离散原函数计算多项式从 lo 到 hi 的和（系数数组, 下界节点, 上界节点, 变量节点 -> 节点）
local function poly_sum(p, lo, hi, xnode)
    local F = poly_antidiff(p)
    if #F == 0 then return E.num(0) end
    local v = xnode.name
    local Fsym = pnode(F, E.sym(v))
    -- sum_{k=lo}^{hi} p(k) = F(hi) - F(lo - 1)
    local at_hi = E.simplify(E.subs(Fsym, v, hi))
    local at_lo = E.simplify(E.subs(Fsym, v, E.sub(lo, E.num(1))))
    return E.sub(at_hi, at_lo)
end

------------------------------------------------------------------------------
-- 线性方程组 (Gauss, 有理数)
------------------------------------------------------------------------------

-- 有理数域上的 Gauss-Jordan 消元解线性方程组（系数矩阵 A, 常数向量 b, 未知数个数 n -> 解数组或 nil）
local function solve_linear(A, b, n)
    -- A: m x n (rows 1..m), b: m; 返回解数组或 nil
    local m = #A
    local M = {}
    for i = 1, m do
        local row = {}
        for j = 1, n do row[j] = A[i][j] or RZERO end
        row[n + 1] = b[i] or RZERO
        M[i] = row
    end
    local pivots = {}
    local rowi = 1
    for col = 1, n do
        local piv = nil
        for i = rowi, m do
            if not R.is_zero(M[i][col]) then piv = i break end
        end
        if piv then
            M[rowi], M[piv] = M[piv], M[rowi]
            local pv = M[rowi][col]
            -- 主元行归一化，再用它消去其它所有行该列
            for j = col, n + 1 do M[rowi][j] = R.div(M[rowi][j], pv) end
            for i = 1, m do
                if i ~= rowi and not R.is_zero(M[i][col]) then
                    local f = M[i][col]
                    for j = col, n + 1 do
                        M[i][j] = R.sub(M[i][j], R.mul(f, M[rowi][j]))
                    end
                end
            end
            pivots[col] = rowi
            rowi = rowi + 1
        end
    end
    -- 检查矛盾行
    for i = rowi, m do
        if not R.is_zero(M[i][n + 1]) then return nil end
    end
    local x = {}
    -- 自由变量取 0，只回填主元变量
    for col = 1, n do
        if pivots[col] then
            x[col] = M[pivots[col]][n + 1]
        else
            x[col] = RZERO
        end
    end
    return x
end

------------------------------------------------------------------------------
-- 裂项: g(k)=c(k)/b(k), g(k+1)-g(k) = a(k)/b(k)
------------------------------------------------------------------------------

-- 求待定分子 c 使 g(k)=c(k)/b(k) 满足 g(k+1)-g(k)=a(k)/b(k)（真分式分子, 分母, 变量节点 -> c 系数数组或 nil）
local function telescoping_ansatz(a, b, xnode)
    local m = #b
    if m == 0 then return nil end
    local b1 = pshift(b, RONE) -- b(k+1)
    -- 未知 c_0..c_{m-1}; 方程: c(k+1) b(k) - c(k) b(k+1) = a(k) b(k+1)
    local rhs = pmul(a, b1)
    local cols = {}
    local maxdeg = #rhs - 1
    -- 对每个待定系数构造其贡献列（k^i 对应的多项式），再按次数展开成线性方程组
    for i = 0, m - 1 do
        local mi = {}
        for t = 1, i do mi[t] = RZERO end
        mi[i + 1] = RONE -- k^i (稠密)
        local mi1 = pshift(mi, RONE) -- (k+1)^i
        local col = psub(pmul(mi1, b), pmul(mi, b1))
        cols[i + 1] = col
        if #col - 1 > maxdeg then maxdeg = #col - 1 end
    end
    local rows = maxdeg + 1
    local A, bb = {}, {}
    for j = 0, maxdeg do
        A[j + 1] = {}
        for i = 1, m do
            A[j + 1][i] = cols[i][j + 1] or RZERO
        end
        bb[j + 1] = rhs[j + 1] or RZERO
    end
    local sol = solve_linear(A, bb, m)
    if not sol then return nil end
    return ptrim(sol)
end

------------------------------------------------------------------------------
-- 等比
------------------------------------------------------------------------------

-- 尝试按等比数列求有限和，e = c*r^v 时返回闭合形式（被加项, 变量名, 下限, 上限, 变量节点 -> 节点或 nil）
local function try_geometric(e, v, lower, upper, xnode)
    if is_zero(e) then return E.num(0) end
    local v1 = E.add(E.sym(v), E.num(1))
    -- 用 e(v+1)/e(v) 化简后是否与 v 无关来判断等比，失败则返回 nil 交给后续分支
    local ok, e1 = pcall(function() return E.simplify(Nd.subs_raw(e, { [v] = v1 })) end)
    if not ok then return nil end
    local ok2, ratio = pcall(function() return E.simplify(E.div(e1, e)) end)
    if not ok2 then return nil end
    if depends_on(ratio, v) then return nil end
    if ratio.k == "num" and R.is_zero(ratio.r) then return nil end
    -- e = c * r^v
    local ok3, c = pcall(function() return E.simplify(E.div(e, E.pow(ratio, E.sym(v)))) end)
    if not ok3 then return nil end
    if depends_on(c, v) then return nil end
    if ratio.k == "num" and R.is_one(ratio.r) then
        -- 常数项(已被常数分支处理, 这里兜底)
        return E.mul(c, E.sub(upper, E.add(lower, E.num(-1))))
    end
    -- 有限上下限
    local num_node = E.sub(E.pow(ratio, E.add(upper, E.num(1))), E.pow(ratio, lower))
    local den_node = E.sub(ratio, E.num(1))
    return E.mul(c, E.div(num_node, den_node))
end

------------------------------------------------------------------------------
-- 主函数
------------------------------------------------------------------------------

-- 返回未求值的求和节点，保留原上下限（被加项, 变量名, 下限节点, 上限节点 -> 节点）
local function unevaluated(e, v, lower, upper)
    return Nd.sum(e, v, lower, upper)
end

-- 尝试按等比级数求无穷和（被加项, 变量名, 下限, 上限, 变量节点 -> 节点或 nil）
local function try_geometric_infinite(e, v, lower, upper, xnode)
    local v1 = E.add(E.sym(v), E.num(1))
    local ok, e1 = pcall(function() return E.simplify(Nd.subs_raw(e, { [v] = v1 })) end)
    if not ok then return nil end
    local ok2, ratio = pcall(function() return E.simplify(E.div(e1, e)) end)
    if not ok2 or depends_on(ratio, v) then return nil end
    local r = numval(ratio)
    if r == nil then return nil end
    local ok3, c = pcall(function() return E.simplify(E.div(e, E.pow(ratio, E.sym(v)))) end)
    if not ok3 or depends_on(c, v) then return nil end
    local lower_inf = lower.k == "inf"
    local upper_inf = upper.k == "inf"
    if upper_inf and not lower_inf then
        if upper.s < 0 then return nil end
        -- 向上无穷求和要求 |r| < 1 才收敛
        if math.abs(r) >= 1 then return nil end
        -- c r^lower/(1-r)
        return E.mul(c, E.div(E.pow(ratio, lower), E.sub(E.num(1), ratio)))
    elseif lower_inf and not upper_inf then
        if lower.s > 0 then return nil end
        -- 向下无穷求和需 |r| > 1 才收敛
        if math.abs(r) <= 1 then return nil end
        -- sum_{k=-inf}^{upper} c r^k = c r^{upper+1}/(1-r)? 验证: sum_{k=-inf}^{U} c r^k = c r^{U+1} * sum_{j>=1} r^{-j}
        -- sum_{j=1}^inf r^{-j} = 1/(r-1).  => c r^{U+1}/(r-1)
        return E.mul(c, E.div(E.pow(ratio, E.add(upper, E.num(1))), E.sub(ratio, E.num(1))))
    end
    return nil
end

-- 求和主入口：依次尝试常数、有限累加、等比、多项式、有理函数裂项（被加项, 变量, 下限, 上限 -> 节点）
function M.summation(e, var, lower, upper)
    local v = varname(var)
    local lo, hi = to_node(lower), to_node(upper)
    local xnode = E.sym(v)

    -- 空区间 (有限整数)
    local ilo, ihi = int_of(lo), int_of(hi)
    if ilo and ihi and ilo > ihi then return E.num(0) end

    -- 1) 被加项与变量无关
    if not depends_on(e, v) then
        if ilo and ihi then
            -- 直接累加(常数) 或公式
            if ihi - ilo <= 2000 then
                return E.mul(e, E.num(ihi - ilo + 1))
            end
            return E.mul(e, E.sub(E.add(hi, E.num(1)), lo))
        end
        if lo.k == "inf" or hi.k == "inf" then return unevaluated(e, v, lo, hi) end
        return E.simplify(E.mul(e, E.sub(E.add(hi, E.num(1)), lo)))
    end

    -- 2) 有限整数上下限且项数不多: 直接累加
    if ilo and ihi then
        local count = ihi - ilo + 1
        if count <= 500 then
            local acc = E.num(0)
            local ok = true
            -- 任一项化简失败就放弃直接累加，回退到符号求和分支
            for k = ilo, ihi do
                local okk, term = pcall(function() return E.simplify(E.subs(e, v, E.num(k))) end)
                if not okk then ok = false break end
                acc = E.add(acc, term)
            end
            if ok then return acc end
        end
    end

    local has_inf = (lo.k == "inf") or (hi.k == "inf")

    -- 3) 等比
    do
        local r
        if has_inf then
            r = try_geometric_infinite(e, v, lo, hi, xnode)
        else
            r = try_geometric(e, v, lo, hi, xnode)
        end
        if r then return E.simplify(r) end
    end

    if has_inf then
        -- 裂项 + 无穷: 仅当多项式部分为 0
        local n, d = to_ratfunc(e, v)
        if n and #d > 0 then
            -- 先约去公因式并首一化分母，保证待定系数方程组规模最小
            local g = pgcd(n, d)
            if #g > 0 then
                n = select(1, pdivmod(n, g))
                d = select(1, pdivmod(d, g))
            end
            local lead = d[#d]
            if lead and not R.is_one(lead) then
                n = pscale(n, R.inv(lead))
                d = pscale(d, R.inv(lead))
            end
            local q, rem = pdivmod(n, d)
            -- 多项式部分 q 非零时无穷端发散/无法裂项，不处理
            if #q == 0 and #rem > 0 then
                local c = telescoping_ansatz(rem, d, xnode)
                if c then
                    local gnode = E.div(pnode(c, xnode), pnode(d, xnode))
                    local okL, LIM = pcall(require, "cas.limit")
                    if okL and LIM and LIM.limit then
                        local okv, g_lo = pcall(function()
                            return E.simplify(E.subs(gnode, v, lo))
                        end)
                        local okv2, g_hi = pcall(function()
                            return E.simplify(E.subs(gnode, v, E.add(hi, E.num(1))))
                        end)
                        -- 用 limit 取 g 在无穷端
                        local oklim, glim
                        if hi.k == "inf" then
                            oklim, glim = pcall(LIM.limit, gnode, v, hi, { dir = "both" })
                        else
                            oklim, glim = pcall(LIM.limit, gnode, v, lo, { dir = "both" })
                        end
                        -- 极限必须真正求出且不含未消去的无穷
                        if oklim and glim and glim.k ~= "limit" and not has_inf_node(glim) and okv2 then
                            if hi.k == "inf" then
                                return E.simplify(E.sub(glim, g_lo))
                            elseif lo.k == "inf" and okv2 then
                                return E.simplify(E.sub(g_hi, glim))
                            end
                        end
                    end
                end
            end
        end
        return unevaluated(e, v, lo, hi)
    end

    -- 4) 多项式 (Faulhaber / 差分反演)
    do
        local p = to_poly(e, v)
        if p then
            return E.simplify(poly_sum(p, lo, hi, xnode))
        end
    end

    -- 5) 有理函数: 多项式部分 + 裂项
    do
        local n, d = to_ratfunc(e, v)
        if n and #d > 0 then
            local g = pgcd(n, d)
            if #g > 0 then
                n = select(1, pdivmod(n, g))
                d = select(1, pdivmod(d, g))
            end
            -- 首一化分母
            local lead = d[#d]
            if not R.is_one(lead) then
                n = pscale(n, R.inv(lead))
                d = pscale(d, R.inv(lead))
            end
            local q, rem = pdivmod(n, d)
            local total = E.num(0)
            local okall = true
            -- 假分式先对商多项式用离散原函数求和，余下的真分式再裂项
            if #q > 0 then
                total = poly_sum(q, lo, hi, xnode)
            end
            if #rem > 0 then
                local c = telescoping_ansatz(rem, d, xnode)
                if c then
                    local gnode = E.div(pnode(c, xnode), pnode(d, xnode))
                    local g_hi = E.simplify(E.subs(gnode, v, E.add(hi, E.num(1))))
                    local g_lo = E.simplify(E.subs(gnode, v, lo))
                    total = E.add(total, E.sub(g_hi, g_lo))
                else
                    okall = false
                end
            end
            if okall then return E.simplify(total) end
        end
    end

    return unevaluated(e, v, lo, hi)
end

M._dbg = {
    to_ratfunc = to_ratfunc, pgcd = pgcd, telescoping_ansatz = telescoping_ansatz,
    pdivmod = pdivmod, ptrim = ptrim, pshift = pshift,
    pmul = pmul, padd = padd, psub = psub, pscale = pscale,
}

return M
