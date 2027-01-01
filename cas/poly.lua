-- cas.poly: 稀疏多元多项式引擎（系数域 Q）
-- 表示: Poly = { terms = { [mono_key] = { c = Rat, e = { [var] = exp(int>0) } } } }
-- 单项式键为规范字符串, 例如 "x^2*y"; 常数项键为 ""。
-- 导出: P.const / P.from_var / P.add / P.sub / P.mul / P.pow / P.div_exact /
--       P.gcd / P.factor_list / P.resultant / P.from_node / P.to_node / P.cancel_expr 等
local N = require("cas.numbers")
local R = N.R
local E = require("cas.expr")
local Nd = require("cas.node")

local P = {}

local RZERO, RONE = R.zero, R.one
local MAX_TERMS = 20000

------------------------------------------------------------------------------
-- 内部辅助
------------------------------------------------------------------------------

-- 取变量名（符号节点或字符串 -> 字符串）
local function vname(v)
    if type(v) == "table" then return v.name end
    return v
end
P.varname = vname

-- 转为有理数（已是 Rat 则原样返回，否则走 N.to_rat）
local function to_rat(x)
    if type(x) == "table" and x.n and x.d then return x end
    return N.to_rat(x)
end

-- 项数超限时抛出带标记的异常，由 P.from_node 捕获并转为 nil
local function poly_limit() error({ poly_limit = true }, 0) end

-- 新建空多项式
local function newpoly() return { terms = {} } end

-- 复制指数表，仅保留正指数项（e: {var=exp} -> 新表）
local function copy_e(e)
    local t = {}
    for k, v in pairs(e) do if v and v > 0 then t[k] = v end end
    return t
end

-- 由指数表生成规范单项式键（如 "x^2*y"，常数项为 ""）（e: {var=exp} -> string）
local function mono_key(e)
    local names = {}
    for n, v in pairs(e) do if v and v > 0 then names[#names + 1] = n end end
    if #names == 0 then return "" end
    table.sort(names)
    local parts = {}
    for i = 1, #names do
        local n = names[i]
        local v = e[n]
        if v == 1 then parts[i] = n else parts[i] = n .. "^" .. v end
    end
    return table.concat(parts, "*")
end

-- 向 terms 表累加一项 c * x^e；系数清零时删除该项（terms: 项表, e: 指数表, c: Rat）
local function add_term(terms, e, c)
    if c == nil or R.is_zero(c) then return end
    local key = mono_key(e)
    local t = terms[key]
    if t then
        local nc = R.add(t.c, c)
        if R.is_zero(nc) then terms[key] = nil else t.c = nc end
    else
        terms[key] = { c = c, e = copy_e(e) }
    end
end

-- 统计多项式项数（p: Poly -> 整数）
local function term_count(p)
    local n = 0
    for _ in pairs(p.terms) do n = n + 1 end
    return n
end

------------------------------------------------------------------------------
-- 基本构造
------------------------------------------------------------------------------

-- 常数多项式（r: Rat 或可转有理数的值 -> Poly）
function P.const(r)
    r = to_rat(r)
    local p = newpoly()
    if not R.is_zero(r) then p.terms[""] = { c = r, e = {} } end
    return p
end

-- 单变量多项式 x（name: 变量名或符号节点 -> Poly）
function P.from_var(name)
    if type(name) == "table" then name = name.name end
    local p = newpoly()
    p.terms[name] = { c = RONE, e = { [name] = 1 } }
    return p
end

-- 深拷贝多项式（p: Poly -> Poly）
function P.copy(p)
    local q = newpoly()
    for k, t in pairs(p.terms) do
        q.terms[k] = { c = t.c, e = copy_e(t.e) }
    end
    return q
end

-- 若 p 为常数多项式则返回其有理数值，否则返回 nil（p: Poly -> Rat 或 nil）
function P.constant_value(p)
    -- 仅当 p 为常数多项式时返回 Rat, 否则 nil
    if P.is_zero(p) then return RZERO end
    if P.total_degree(p) <= 0 then return p.terms[""].c end
    return nil
end

-- 是否零多项式（p: Poly -> boolean）
function P.is_zero(p) return next(p.terms) == nil end

-- 全次数（各项次数最大值；零多项式返回 -1）（p: Poly -> 整数）
function P.total_degree(p)
    local best = -1
    for _, t in pairs(p.terms) do
        local d = 0
        for _, v in pairs(t.e) do d = d + v end
        if d > best then best = d end
    end
    return best
end

-- 是否为常数（次数 <= 0）（p: Poly -> boolean）
function P.is_const(p) return P.total_degree(p) <= 0 end

-- 对指定变量的次数（p: Poly, var: 变量名 -> 整数）
function P.degree(p, var)
    var = vname(var)
    local best = -1
    for _, t in pairs(p.terms) do
        local d = t.e[var] or 0
        if d > best then best = d end
    end
    return best
end

-- 列出出现的变量名（按字典序排序）（p: Poly -> string 数组）
function P.vars(p)
    local set = {}
    for _, t in pairs(p.terms) do
        for n, v in pairs(t.e) do if v > 0 then set[n] = true end end
    end
    local out = {}
    for n in pairs(set) do out[#out + 1] = n end
    table.sort(out)
    return out
end

-- 合并两个多项式的变量名集合并排序（a, b: Poly 或 nil -> string 数组）
local function union_vars(a, b)
    local set = {}
    if a then for _, t in pairs(a.terms) do for n in pairs(t.e) do set[n] = true end end end
    if b then for _, t in pairs(b.terms) do for n in pairs(t.e) do set[n] = true end end end
    local out = {}
    for n in pairs(set) do out[#out + 1] = n end
    table.sort(out)
    return out
end

-- 比较两个指数表的大小：先比全次数，再按 vars 顺序做字典序比较（e1, e2: 指数表 -> -1/0/1）
local function compare_exp(e1, e2, vars)
    local d1, d2 = 0, 0
    for _, v in pairs(e1) do d1 = d1 + v end
    for _, v in pairs(e2) do d2 = d2 + v end
    if d1 ~= d2 then return d1 < d2 and -1 or 1 end
    for _, v in ipairs(vars) do
        local a, b = e1[v] or 0, e2[v] or 0
        if a ~= b then return a < b and -1 or 1 end
    end
    return 0
end

-- 求分次字典序下的首项（p: Poly, vars: 变量顺序 -> 首项 {c,e}, 首项键）
local function leading_term(p, vars)
    local best, bestt = nil, nil
    for k, t in pairs(p.terms) do
        if bestt == nil or compare_exp(t.e, bestt.e, vars) > 0 then
            best, bestt = k, t
        end
    end
    return bestt, best
end

-- 多项式的规范字符串键，用于因子去重与排序（p: Poly -> string）
local function poly_key(p)
    local ks = {}
    for k in pairs(p.terms) do ks[#ks + 1] = k end
    table.sort(ks)
    local parts = {}
    for i, k in ipairs(ks) do
        parts[i] = k .. ":" .. R.tostring(p.terms[k].c)
    end
    return table.concat(parts, ";")
end
P.key = poly_key

------------------------------------------------------------------------------
-- 运算
------------------------------------------------------------------------------

-- 多项式加法（a, b: Poly -> Poly）
function P.add(a, b)
    local res = P.copy(a)
    for _, t in pairs(b.terms) do add_term(res.terms, t.e, t.c) end
    return res
end

-- 多项式取负（p: Poly -> Poly）
function P.neg(p)
    local res = newpoly()
    for _, t in pairs(p.terms) do res.terms[mono_key(t.e)] = { c = R.neg(t.c), e = copy_e(t.e) } end
    return res
end

-- 多项式减法（a, b: Poly -> Poly）
function P.sub(a, b) return P.add(a, P.neg(b)) end

-- 多项式数乘：p * r（p: Poly, r: Rat -> Poly）
function P.scale(p, r)
    r = to_rat(r)
    local res = newpoly()
    if R.is_zero(r) then return res end
    for _, t in pairs(p.terms) do
        local nc = R.mul(t.c, r)
        if not R.is_zero(nc) then res.terms[mono_key(t.e)] = { c = nc, e = copy_e(t.e) } end
    end
    return res
end

-- 多项式乘法，项数超过 MAX_TERMS 时抛出 poly_limit（a, b: Poly -> Poly）
function P.mul(a, b)
    local res = newpoly()
    if P.is_zero(a) or P.is_zero(b) then return res end
    local cnt = 0
    for _, ta in pairs(a.terms) do
        for _, tb in pairs(b.terms) do
            local e = {}
            for k, v in pairs(ta.e) do e[k] = v end
            for k, v in pairs(tb.e) do e[k] = (e[k] or 0) + v end
            add_term(res.terms, e, R.mul(ta.c, tb.c))
            cnt = cnt + 1
            -- 每 128 次乘法检查一次项数上限，避免中途产物爆炸
            if cnt % 128 == 0 and term_count(res) > MAX_TERMS then poly_limit() end
        end
    end
    if term_count(res) > MAX_TERMS then poly_limit() end
    return res
end

-- 非负整数次幂（二进制平方乘）（p: Poly, n: 非负整数 -> Poly；n 非法返回 nil）
function P.pow(p, n)
    n = math.tointeger(n)
    if n == nil or n < 0 then return nil end
    if n == 0 then return P.const(1) end
    local result = nil
    local base = p
    while n > 0 do
        if n % 2 == 1 then
            if result == nil then result = base else result = P.mul(result, base) end
        end
        n = n // 2
        if n > 0 then base = P.mul(base, base) end
    end
    return result or P.const(1)
end

-- 乘以单项式 c * x^e_shift（p: Poly, e_shift: 指数表, c: Rat -> Poly）
function P.mul_term(p, e_shift, c)
    local res = newpoly()
    for _, t in pairs(p.terms) do
        local e = {}
        for k, v in pairs(t.e) do e[k] = v end
        for k, v in pairs(e_shift) do
            if v and v ~= 0 then e[k] = (e[k] or 0) + v end
        end
        add_term(res.terms, e, R.mul(t.c, c))
    end
    return res
end

-- 取指定单项式的系数（p: Poly, exps: {var=exp} -> Rat，缺项返回 0）
function P.coeff(p, exps)
    -- exps: {x=2, y=1}
    local e = {}
    for k, v in pairs(exps or {}) do if v and v > 0 then e[k] = v end end
    local t = p.terms[mono_key(e)]
    if t then return t.c end
    return RZERO
end

-- 对变量求偏导（p: Poly, var: 变量名 -> Poly）
function P.diff(p, var)
    var = vname(var)
    local res = newpoly()
    for _, t in pairs(p.terms) do
        local e = t.e[var] or 0
        if e > 0 then
            local ne = copy_e(t.e)
            if e == 1 then ne[var] = nil else ne[var] = e - 1 end
            add_term(res.terms, ne, R.mul(t.c, R.rat(e, 1)))
        end
    end
    return res
end

-- 代入求值（p: Poly, vals: {var=Rat/数值} -> Rat；缺变量值时报错）
function P.eval(p, vals)
    local vals2 = {}
    for k, v in pairs(vals or {}) do vals2[k] = to_rat(v) end
    local acc = RZERO
    for _, t in pairs(p.terms) do
        local prod = t.c
        for n, e in pairs(t.e) do
            local v = vals2[n]
            if v == nil then error("poly.eval: missing value for variable '" .. tostring(n) .. "'") end
            prod = R.mul(prod, R.pow(v, e))
        end
        acc = R.add(acc, prod)
    end
    return acc
end

-- 本原整系数化: 清除分母、除以系数 gcd、首项系数取正（p: Poly -> Poly）
function P.content(p)
    -- 本原整系数化: 清除分母、除以系数 gcd、首项系数取正
    if P.is_zero(p) then return newpoly() end
    local L = N.I.ONE
    for _, t in pairs(p.terms) do
        L = N.I.lcm(L, R.den(t.c))
    end
    local g = nil
    local ints = {}
    for k, t in pairs(p.terms) do
        local n = N.I.mul(R.num(t.c), N.I.div(L, R.den(t.c)))
        ints[k] = n
        local a = N.I.abs(n)
        if g == nil then g = a else g = N.I.gcd(g, a) end
    end
    local vars = P.vars(p)
    local lt = leading_term(p, vars)
    local sign = 1
    if lt and R.cmp(lt.c, RZERO) < 0 then sign = -1 end
    local res = newpoly()
    for k, t in pairs(p.terms) do
        local n = N.I.div(ints[k], g)
        if sign < 0 then n = N.I.neg(n) end
        res.terms[k] = { c = R.rat(n, N.I.ONE), e = copy_e(t.e) }
    end
    return res
end

-- 本原部分，等同于 content（p: Poly -> Poly）
function P.primitive_part(p) return P.content(p) end

------------------------------------------------------------------------------
-- 精确除法 (多元, 按分次字典序的单项式除法)
------------------------------------------------------------------------------

-- 精确整除：p / q，不能整除时返回 nil（p, q: Poly -> Poly 或 nil）
function P.div_exact(p, q)
    if P.is_zero(q) then return nil end
    if P.is_zero(p) then return newpoly() end
    if P.is_const(q) then
        local qc = P.constant_value(q)
        return P.scale(p, R.inv(qc))
    end
    local vars = union_vars(p, q)
    local ltq = leading_term(q, vars)
    local rem = P.copy(p)
    local quot = newpoly()
    local guard = 0
    while not P.is_zero(rem) do
        guard = guard + 1
        if guard > 200000 then return nil end
        local ltr = leading_term(rem, vars)
        local diff = {}
        local ok = true
        for v, exp in pairs(ltq.e) do
            local a = ltr.e[v] or 0
            if a < exp then ok = false; break end
            if a - exp > 0 then diff[v] = a - exp end
        end
        if not ok then return nil end
        for v, exp in pairs(ltr.e) do
            if diff[v] == nil and ltq.e[v] == nil then diff[v] = exp end
        end
        local c = R.div(ltr.c, ltq.c)
        add_term(quot.terms, diff, c)
        local sub = P.mul_term(q, diff, c)
        rem = P.sub(rem, sub)
    end
    return quot
end

------------------------------------------------------------------------------
-- 单变量稠密辅助
------------------------------------------------------------------------------

-- 去掉稠密系数数组尾部的零项（a: Rat 数组，下标 1 为常数项 -> 同一数组）
local function dense_trim(a)
    local n = #a
    while n > 0 and R.is_zero(a[n]) do a[n] = nil; n = n - 1 end
    return a
end

-- 多项式按 var 转为稠密系数数组（p: Poly, var: 变量名 -> Rat 数组，下标 1 为常数项）
local function upoly_dense(p, var)
    local maxk = 0
    for _, t in pairs(p.terms) do
        local k = t.e[var] or 0
        if k > maxk then maxk = k end
    end
    local arr = {}
    for i = 1, maxk + 1 do arr[i] = RZERO end
    for _, t in pairs(p.terms) do
        local k = (t.e[var] or 0) + 1
        arr[k] = R.add(arr[k], t.c)
    end
    return dense_trim(arr)
end

-- 稠密系数数组转回多项式（arr: Rat 数组, var: 变量名 -> Poly）
local function dense_to_poly(arr, var)
    local p = newpoly()
    for i = 1, #arr do
        if not R.is_zero(arr[i]) then
            local e = {}
            if i - 1 > 0 then e[var] = i - 1 end
            add_term(p.terms, e, arr[i])
        end
    end
    return p
end

-- 稠密多项式带余除法，返回余式数组（a, b: Rat 数组，b 非零 -> Rat 数组）
local function dense_rem(a, b)
    local r = {}
    for i = 1, #a do r[i] = a[i] end
    local db = #b - 1
    local lb = b[#b]
    while #r > 0 and #r - 1 >= db do
        local d = #r - 1 - db
        local factor = R.div(r[#r], lb)
        -- 用商的首项消去当前最高次项，再裁剪尾部零
        for i = 0, db do
            local idx = i + d + 1
            r[idx] = R.sub(r[idx] or RZERO, R.mul(factor, b[i + 1]))
        end
        dense_trim(r)
    end
    return r
end

-- 稠密多项式在 x 处求值（Horner）（arr: Rat 数组, x: Rat -> Rat）
local function dense_eval(arr, x)
    local acc = RZERO
    for i = #arr, 1, -1 do acc = R.add(R.mul(acc, x), arr[i]) end
    return acc
end

------------------------------------------------------------------------------
-- GCD
------------------------------------------------------------------------------

local content_in_var, primitive_in_var, prem_x, gcd_multi

-- 单变量多项式欧几里得 GCD（a, b: Poly, var: 变量名 -> Poly）
local function gcd_univariate(a, b, var)
    local ra = upoly_dense(a, var)
    local rb = upoly_dense(b, var)
    while #rb > 0 do
        local rr = dense_rem(ra, rb)
        ra, rb = rb, rr
    end
    local g = dense_to_poly(ra, var)
    return P.content(g)
end

-- 把 p 按 x 的次数拆成系数多项式数组 cs[k]（x^k 的系数），并返回最高次数（p: Poly, x: 变量名 -> cs, d）
local function split_var(p, x)
    local cs, d = {}, 0
    for _, t in pairs(p.terms) do
        local k = t.e[x] or 0
        local q = cs[k]
        if not q then q = newpoly(); cs[k] = q end
        local e = {}
        for n, v in pairs(t.e) do if n ~= x then e[n] = v end end
        add_term(q.terms, e, t.c)
        if k > d then d = k end
    end
    for k = 0, d do if not cs[k] then cs[k] = newpoly() end end
    return cs, d
end

-- 多项式乘 x^k（p: Poly, x: 变量名, k: 整数次数偏移 -> Poly）
local function shift_x(p, x, k)
    if k == 0 then return P.copy(p) end
    local res = newpoly()
    for _, t in pairs(p.terms) do
        local e = copy_e(t.e)
        e[x] = (e[x] or 0) + k
        add_term(res.terms, e, t.c)
    end
    return res
end

-- 将 p 视为 x 的多项式时各系数多项式的最大公因式（p: Poly, x: 变量名 -> Poly）
content_in_var = function(p, x)
    local cs, d = split_var(p, x)
    local g = nil
    for k = 0, d do
        if not P.is_zero(cs[k]) then
            if g == nil then g = P.copy(cs[k]) else g = P.gcd(g, cs[k]) end
        end
    end
    if g == nil then return P.const(1) end
    return g
end

-- 将 p 视为 x 的多项式的本原部分：除以系数内容（p: Poly, x: 变量名 -> Poly）
primitive_in_var = function(p, x)
    if P.is_zero(p) then return P.copy(p) end
    local c = content_in_var(p, x)
    if P.is_zero(c) then return P.copy(p) end
    if P.total_degree(c) <= 0 then
        local cv = P.constant_value(c)
        if R.is_one(cv) then return P.copy(p) end
        return P.scale(p, R.inv(cv))
    end
    local q = P.div_exact(p, c)
    if q then return q end
    return P.copy(p)
end

-- 关于 x 的伪余式：用 B 的首项系数乘 A 消去高次项，避免引入分式（A, B: Poly, x: 变量名 -> Poly）
prem_x = function(A, B, x)
    local Rr = P.copy(A)
    local dB = P.degree(B, x)
    local csB = split_var(B, x)
    local lcB = csB[dB]
    local guard = 0
    while not P.is_zero(Rr) do
        guard = guard + 1
        if guard > 5000 then break end
        local dR = P.degree(Rr, x)
        if dR < dB then break end
        local csR = split_var(Rr, x)
        local lcR = csR[dR]
        local shift = dR - dB
        local t1 = P.mul(lcB, Rr)
        local t2 = shift_x(P.mul(lcR, B), x, shift)
        Rr = P.sub(t1, t2)
        if P.is_zero(Rr) then break end
        Rr = primitive_in_var(Rr, x)
    end
    return Rr
end

-- 多元多项式 GCD：选次数最低的变量作主变量，先在系数环中取内容，再做伪余式欧几里得（a, b: Poly -> Poly）
gcd_multi = function(a, b)
    local vars = union_vars(a, b)
    local best, bestv
    for _, v in ipairs(vars) do
        local d = math.max(P.degree(a, v), P.degree(b, v))
        if best == nil or d < best then best = d; bestv = v end
    end
    local x = bestv
    local ca = content_in_var(a, x)
    local cb = content_in_var(b, x)
    local c = P.gcd(ca, cb)
    local pa = P.div_exact(a, ca)
    if not pa then pa = P.copy(a) end
    local pb = P.div_exact(b, cb)
    if not pb then pb = P.copy(b) end
    if P.degree(pa, x) < P.degree(pb, x) then pa, pb = pb, pa end
    local guard = 0
    while true do
        guard = guard + 1
        if guard > 5000 then break end
        local dB = P.degree(pb, x)
        if dB <= 0 then break end
        if P.degree(pa, x) < dB then pa, pb = pb, pa end
        local r = prem_x(pa, pb, x)
        if P.is_zero(r) then break end
        pa = pb
        pb = primitive_in_var(r, x)
    end
    local gpart = primitive_in_var(pb, x)
    local res = P.mul(c, gpart)
    if P.is_zero(res) then return P.const(1) end
    return P.content(res)
end

-- 多项式最大公因式，结果本原化（a, b: Poly -> Poly）
function P.gcd(a, b)
    if P.is_zero(a) and P.is_zero(b) then return P.const(0) end
    if P.is_zero(a) then return P.content(b) end
    if P.is_zero(b) then return P.content(a) end
    if P.total_degree(a) <= 0 or P.total_degree(b) <= 0 then return P.const(1) end
    local vars = union_vars(a, b)
    if #vars <= 1 then
        local var = vars[1]
        if not var then return P.const(1) end
        return gcd_univariate(a, b, var)
    end
    return gcd_multi(a, b)
end

-- 无平方因子部分：单变量时 p / gcd(p, p')，否则仅取内容（p: Poly -> Poly）
function P.squarefree(p)
    if P.is_zero(p) then return P.const(0) end
    local vs = P.vars(p)
    if #vs ~= 1 then return P.content(p) end
    local v = vs[1]
    local dp = P.diff(p, v)
    if P.is_zero(dp) then return P.content(p) end
    local g = P.gcd(p, dp)
    if P.is_const(g) then return P.content(p) end
    local q = P.div_exact(p, g)
    if not q then return P.content(p) end
    return P.content(q)
end

------------------------------------------------------------------------------
-- 结式 (Sylvester 矩阵 + Bareiss 无分数消元)
------------------------------------------------------------------------------

-- 结式 Res(a, b, var)，视 a, b 为 var 的多项式（a, b: Poly, var: 变量名 -> Poly 或 nil）
function P.resultant(a, b, var)
    var = vname(var)
    if P.is_zero(a) or P.is_zero(b) then return P.const(0) end
    local m = P.degree(a, var)
    local n = P.degree(b, var)
    if m < 0 or n < 0 then return P.const(0) end
    local ca = split_var(a, var)
    local cb = split_var(b, var)
    if m == 0 then return P.pow(ca[0], n) end
    if n == 0 then return P.pow(cb[0], m) end
    local Nn = m + n
    local M = {}
    for i = 1, Nn do
        M[i] = {}
        for j = 1, Nn do M[i][j] = P.const(0) end
    end
    -- 填充 Sylvester 矩阵：上方 n 行为 a 的平移，下方 m 行为 b 的平移
    for i = 0, n - 1 do
        for k = 0, m do
            local col = i + (m - k) + 1
            M[i + 1][col] = ca[k]
        end
    end
    for i = 0, m - 1 do
        for k = 0, n do
            local col = i + (n - k) + 1
            M[n + i + 1][col] = cb[k]
        end
    end
    local sign = 1
    local prev = P.const(1)
    -- Bareiss 消元：每步用上一主元精确除，保证中间结果仍为多项式
    for k = 1, Nn - 1 do
        if P.is_zero(M[k][k]) then
            local piv = nil
            for r = k + 1, Nn do
                if not P.is_zero(M[r][k]) then piv = r; break end
            end
            if not piv then return P.const(0) end
            M[k], M[piv] = M[piv], M[k]
            sign = -sign
        end
        local pivot = M[k][k]
        for i = k + 1, Nn do
            for j = k + 1, Nn do
                local num = P.sub(P.mul(M[i][j], pivot), P.mul(M[i][k], M[k][j]))
                local q = P.div_exact(num, prev)
                if not q then
                    -- 理论上不会发生; 回退: 用有理函数域消元不现实, 返回 nil 由调用者处理
                    return nil
                end
                M[i][j] = q
            end
        end
        for i = k + 1, Nn do M[i][k] = P.const(0) end
        prev = pivot
    end
    local det = M[Nn][Nn]
    if sign < 0 then det = P.neg(det) end
    return det
end

------------------------------------------------------------------------------
-- 有理根
------------------------------------------------------------------------------

-- 列举正整数的所有正因子（升序）（n: 正 Lua 整数 -> 整数数组）
local function divisors_small(n) -- n: 正 Lua 整数
    local out = {}
    local i = 1
    while i * i <= n do
        if n % i == 0 then
            out[#out + 1] = i
            local j = n // i
            if j ~= i then out[#out + 1] = j end
        end
        i = i + 1
    end
    table.sort(out)
    return out
end

local ROOT_DIVISOR_LIMIT = 10000000

-- 有理根搜索：返回 { {root=Rat, mult=次数}, ... }（p: Poly, var: 可选变量名 -> 数组）
function P.roots_rational(p, var)
    local res = {}
    if P.is_zero(p) then return res end
    if var ~= nil then
        var = vname(var)
        -- 不允许其它变量
        for _, t in pairs(p.terms) do
            for n in pairs(t.e) do if n ~= var then return res end end
        end
    else
        local vs = P.vars(p)
        if #vs == 0 then return res end
        if #vs > 1 then return res end
        var = vs[1]
    end
    local arr, d = upoly_dense(p, var)
    if #arr == 0 then return res end
    -- 清除分母 → 整数系数 (BI 数组, 索引 i = 次数 i-1)
    local function to_int_array(a)
        local L = N.I.ONE
        for i = 1, #a do L = N.I.lcm(L, R.den(a[i])) end
        local out = {}
        for i = 1, #a do out[i] = N.I.mul(R.num(a[i]), N.I.div(L, R.den(a[i]))) end
        return out
    end
    local ints = to_int_array(arr)
    -- 提取 x 因子
    local k0 = 0
    while k0 < #ints and N.I.is_zero(ints[k0 + 1]) do k0 = k0 + 1 end
    if k0 > 0 then
        res[#res + 1] = { root = RZERO, mult = k0 }
        local ni = {}
        for i = k0 + 1, #ints do ni[#ni + 1] = ints[i] end
        ints = ni
    end
    -- 除以系数 gcd
    local g = nil
    for i = 1, #ints do
        local a = N.I.abs(ints[i])
        if g == nil then g = a else g = N.I.gcd(g, a) end
    end
    if g then for i = 1, #ints do ints[i] = N.I.div(ints[i], g) end end
    local guard = 0
    while #ints >= 2 do
        guard = guard + 1
        if guard > 200 then break end
        local a0 = N.I.to_int(N.I.abs(ints[1]))
        local an = N.I.to_int(N.I.abs(ints[#ints]))
        if not a0 or not an or a0 == 0 or an == 0 then break end
        -- 候选根数量过大时放弃搜索，避免枚举爆炸
        if a0 > ROOT_DIVISOR_LIMIT or an > ROOT_DIVISOR_LIMIT then break end
        local d0 = divisors_small(a0)
        local dn = divisors_small(an)
        if #d0 * #dn * 2 > 200000 then break end
        -- 转回 Rat 稠密数组
        local cur = {}
        for i = 1, #ints do cur[i] = R.rat(ints[i], N.I.ONE) end
        -- 有理根定理: 候选 p/q，p 整除常数项，q 整除首项系数，取正负
        local found = nil
        for _, dp in ipairs(d0) do
            for _, dq in ipairs(dn) do
                for _, sg in ipairs({ 1, -1 }) do
                    local cand = R.rat(sg * dp, dq)
                    if R.is_zero(dense_eval(cur, cand)) then found = cand; break end
                end
                if found then break end
            end
            if found then break end
        end
        if not found then break end
        -- 反复除以 (x - found)
        local mult = 0
        while true do
            local val = dense_eval(cur, found)
            if not R.is_zero(val) then break end
            local n = #cur - 1
            if n < 1 then break end
            -- 合成除法
            local q = {}
            q[n] = cur[n + 1]
            for i = n - 1, 1, -1 do
                q[i] = R.add(cur[i + 1], R.mul(found, q[i + 1]))
            end
            cur = dense_trim(q)
            mult = mult + 1
            if mult > 100 then break end
        end
        if mult == 0 then break end
        res[#res + 1] = { root = found, mult = mult }
        ints = to_int_array(cur)
        local gg = nil
        for i = 1, #ints do
            local a = N.I.abs(ints[i])
            if gg == nil then gg = a else gg = N.I.gcd(gg, a) end
        end
        if gg then for i = 1, #ints do ints[i] = N.I.div(ints[i], gg) end end
    end
    return res
end

------------------------------------------------------------------------------
-- 因式分解
------------------------------------------------------------------------------

-- 拆出数值内容 unit 与本原整系数部分 prim，使 p = unit * prim（p: Poly -> unit:Rat, prim:Poly）
local function split_primitive(p)
    if P.is_zero(p) then return RZERO, newpoly() end
    local L = N.I.ONE
    for _, t in pairs(p.terms) do L = N.I.lcm(L, R.den(t.c)) end
    local g = nil
    local ints = {}
    for k, t in pairs(p.terms) do
        local n = N.I.mul(R.num(t.c), N.I.div(L, R.den(t.c)))
        ints[k] = n
        local a = N.I.abs(n)
        if g == nil then g = a else g = N.I.gcd(g, a) end
    end
    local vars = P.vars(p)
    local lt = leading_term(p, vars)
    local sign = 1
    if lt and R.cmp(lt.c, RZERO) < 0 then sign = -1 end
    local unit = R.rat(sign > 0 and g or N.I.neg(g), L)
    local prim = newpoly()
    for k, t in pairs(p.terms) do
        local n = N.I.div(ints[k], g)
        if sign < 0 then n = N.I.neg(n) end
        prim.terms[k] = { c = R.rat(n, N.I.ONE), e = copy_e(t.e) }
    end
    return unit, prim
end

-- 合并相同因子的重数并按规范键排序（list: { {poly, mult}, ... } -> 新数组）
local function merge_factors(list)
    local map, order = {}, {}
    for _, e in ipairs(list) do
        local k = poly_key(e.poly)
        if not map[k] then map[k] = { poly = e.poly, mult = 0 }; order[#order + 1] = k end
        map[k].mult = map[k].mult + e.mult
    end
    local out = {}
    for _, k in ipairs(order) do out[#out + 1] = map[k] end
    table.sort(out, function(a, b) return poly_key(a.poly) < poly_key(b.poly) end)
    return out
end

-- 插值: 给定 x=0,1,...,n-1 处的值 vals[1..n], 返回以 0..n-1 为节点的多项式 (Poly, 变量 var)
-- @param vals Rat 数组（节点处的取值）
-- @param var 变量名
-- @return 多项式 Poly, 次数, 是否所有系数均为整数
local function interpolate_consecutive(vals, var)
    local n = #vals
    local diffs = {}
    local cur = {}
    for i = 1, n do cur[i] = vals[i] end
    -- 逐阶差分表：diffs[k] 为第 k 阶差分的首项
    for k = 1, n do
        diffs[k] = cur[1]
        local nxt = {}
        for i = 1, n - k do nxt[i] = R.sub(cur[i + 1], cur[i]) end
        cur = nxt
    end
    -- g(x) = sum_k diffs[k] * C(x, k-1)
    local g = { [0] = RZERO }
    local gmax = 0
    local basis = { [0] = RONE }
    local bmax = 0
    for k = 1, n do
        local ck = diffs[k]
        if not R.is_zero(ck) then
            for i = 0, bmax do
                local addv = R.mul(ck, basis[i] or RZERO)
                g[i] = R.add(g[i] or RZERO, addv)
                if i > gmax then gmax = i end
            end
        end
        if k < n then
            -- 更新基函数: C(x,k) = C(x,k-1) * (x - (k-1)) / k
            local cst = R.neg(R.rat(k - 1, 1))
            local nb = {}
            for i = 0, bmax do
                local v1 = R.mul(cst, basis[i] or RZERO)
                nb[i] = R.add(nb[i] or RZERO, v1)
                nb[i + 1] = R.add(nb[i + 1] or RZERO, basis[i] or RZERO)
            end
            local kk = R.rat(k, 1)
            for i = 0, bmax + 1 do nb[i] = R.div(nb[i] or RZERO, kk) end
            basis = nb
            bmax = bmax + 1
        end
    end
    local deg = gmax
    while deg > 0 and R.is_zero(g[deg] or RZERO) do deg = deg - 1 end
    local all_int = true
    local p = newpoly()
    for i = 0, deg do
        local gi = g[i] or RZERO
        if not R.is_int(gi) then all_int = false end
        if not R.is_zero(gi) then
            local e = {}
            if i > 0 then e[var] = i end
            add_term(p.terms, e, gi)
        end
    end
    return p, deg, all_int
end

local KRONECKER_VAL_LIMIT = 1000000
local KRONECKER_MAX_CANDIDATES = 4000

-- Kronecker 分解：在 0..d/2 处枚举整值并插值，尝试找到真因子（Rp: 本原整系数 Poly, var: 变量名 -> 两因子 Poly 或 nil）
local function kronecker_split(Rp, var)
    local arr = upoly_dense(Rp, var)
    local d = #arr - 1
    if d < 4 or d > 8 then return nil end
    local dd = d // 2
    local choices = {}
    for i = 0, dd do
        local v = dense_eval(arr, R.rat(i, 1))
        if R.is_zero(v) then return nil end
        if not R.is_int(v) then return nil end
        local id = N.I.to_int(N.I.abs(R.num(v)))
        if not id or id > KRONECKER_VAL_LIMIT then return nil end
        local ds = divisors_small(id)
        local signed = {}
        for _, e in ipairs(ds) do
            signed[#signed + 1] = e
            if i > 0 then signed[#signed + 1] = -e end
        end
        choices[i + 1] = signed
        if #signed > 128 then return nil end
    end
    local total = 0
    local curvals = {}
    local result = nil
    -- 深度优先枚举各点处因子的取值组合，插值后检验是否真的整除 Rp
    local function dfs(i)
        if result then return true end
        if i > dd + 1 then
            total = total + 1
            if total > KRONECKER_MAX_CANDIDATES then return false end
            local cand, cd, all_int = interpolate_consecutive(curvals, var)
            if all_int and cd >= 1 and cd <= d - 1 then
                local cp = P.content(cand)
                if P.total_degree(cp) >= 1 then
                    local q = P.div_exact(Rp, cp)
                    if q and not P.is_zero(q) and not P.is_const(q) then
                        result = { cp, q }
                        return true
                    end
                end
            end
            return false
        end
        for _, v in ipairs(choices[i]) do
            curvals[i] = R.rat(v, 1)
            if dfs(i + 1) then return true end
            if total > KRONECKER_MAX_CANDIDATES then return false end
        end
        return false
    end
    if dfs(1) then return result[1], result[2] end
    return nil
end

-- 分解整系数单变量多项式：先取有理根，剩余高次部分尝试 Kronecker 分裂，结果追加到 out
-- @param Rp 本原整系数 Poly
-- @param var 变量名
-- @param out 输出数组 { {poly, mult}, ... }，可省略
-- @return out 数组
local function factor_int_univariate(Rp, var, out)
    out = out or {}
    local arr = upoly_dense(Rp, var)
    local d = #arr - 1
    if d <= 0 then return out end
    local roots = P.roots_rational(Rp, var)
    local cur = Rp
    for _, rr in ipairs(roots) do
        local r = rr.root
        local pn = R.num(r)
        local pd = R.den(r)
        -- 根 r = pn/pd 对应因子 pd*x - pn（整系数）
        local L = newpoly()
        add_term(L.terms, { [var] = 1 }, R.rat(pd, N.I.ONE))
        add_term(L.terms, {}, R.rat(N.I.neg(pn), N.I.ONE))
        local cnt = 0
        for _ = 1, rr.mult do
            local q = P.div_exact(cur, L)
            if not q then break end
            cur = q
            cnt = cnt + 1
        end
        if cnt > 0 then out[#out + 1] = { poly = L, mult = cnt } end
    end
    local cd = P.degree(cur, var)
    if cd <= 0 then return out end
    if cd >= 4 then
        local g, h = kronecker_split(cur, var)
        if g then
            factor_int_univariate(g, var, out)
            factor_int_univariate(h, var, out)
            return out
        end
    end
    out[#out + 1] = { poly = cur, mult = 1 }
    return out
end

local factor_prim_any -- forward

-- 若 prim 对某个变量线性，尝试用系数 gcd 拆出一个因子（prim: Poly, vs: 变量名数组 -> 两因子 Poly 或 nil）
local function try_linear_split(prim, vs)
    for _, v in ipairs(vs) do
        if P.degree(prim, v) == 1 then
            local cs = split_var(prim, v)
            local A = cs[1]
            local B = cs[0]
            if not P.is_zero(A) and not P.is_zero(B) then
                local g = P.gcd(A, B)
                if not P.is_const(g) and P.total_degree(g) > 0 then
                    local q = P.div_exact(prim, g)
                    if q and not P.is_const(q) then
                        return g, q
                    end
                end
            end
        end
    end
    return nil
end

-- 二元齐次多项式分解：化为单变量 q(t) = prim(t,1) 分解后再齐次化（prim: Poly, vs: 变量名数组 -> 常数, 因子列表 或 nil）
local function try_homogeneous_2var(prim, vs)
    if #vs ~= 2 then return nil end
    local x, y = vs[1], vs[2]
    local d = P.total_degree(prim)
    if d < 1 then return nil end
    -- 检查齐次
    for _, t in pairs(prim.terms) do
        local s = 0
        for _, e in pairs(t.e) do s = s + e end
        if s ~= d then return nil end
    end
    -- q(t) = prim(t, 1) in var x
    local q = newpoly()
    for _, t in pairs(prim.terms) do
        local i = t.e[x] or 0
        local e = {}
        if i > 0 then e[x] = i end
        add_term(q.terms, e, t.c)
    end
    local uq, qprim = split_primitive(q)
    if P.degree(qprim, x) ~= d then return nil end
    local qlist = factor_int_univariate(qprim, x, {})
    local flist = {}
    local prod = P.const(1)
    for _, e in ipairs(qlist) do
        local f = e.poly
        local di = P.degree(f, x)
        -- 齐次化：x^i -> x^i * y^(di - i)
        local F = newpoly()
        for _, t in pairs(f.terms) do
            local i = t.e[x] or 0
            local ne = {}
            if i > 0 then ne[x] = i end
            if di - i > 0 then ne[y] = di - i end
            add_term(F.terms, ne, t.c)
        end
        flist[#flist + 1] = { poly = F, mult = e.mult }
        prod = P.mul(prod, P.pow(F, e.mult))
    end
    local chk = P.div_exact(prim, prod)
    if not (chk and P.is_const(chk)) then return nil end
    local cv = P.constant_value(chk)
    if R.is_zero(cv) then return nil end
    return cv, flist
end

-- 本原多项式分解主函数：返回 unit(Rat), list，使 p = unit * prod factors
-- @param p 本原 Poly
-- @return unit 有理数, list { {poly, mult}, ... }
factor_prim_any = function(p)
    -- 返回 unit(Rat), list, 使得 p = unit * prod factors
    if P.is_zero(p) then return RZERO, {} end
    if P.is_const(p) then return P.constant_value(p), {} end
    local unit, prim = split_primitive(p)
    local list = {}
    if P.is_const(prim) then return unit, list end
    -- 提取单项式公因子
    local vs = P.vars(prim)
    for _, v in ipairs(vs) do
        local mine = nil
        for _, t in pairs(prim.terms) do
            local e = t.e[v] or 0
            if mine == nil or e < mine then mine = e end
        end
        if mine and mine > 0 then
            list[#list + 1] = { poly = P.from_var(v), mult = mine }
            prim = shift_x(prim, v, -mine)
        end
    end
    if P.is_const(prim) then return unit, list end
    vs = P.vars(prim)
    if #vs <= 1 then
        local l = factor_int_univariate(prim, vs[1], {})
        for _, e in ipairs(l) do list[#list + 1] = e end
        return unit, list
    end
    -- 多变量: 线性于某变量
    local g, q = try_linear_split(prim, vs)
    if g then
        local u1, l1 = factor_prim_any(g)
        local u2, l2 = factor_prim_any(q)
        local all = {}
        for _, e in ipairs(l1) do all[#all + 1] = e end
        for _, e in ipairs(l2) do all[#all + 1] = e end
        -- unit 与 l1/l2 的 unit 合并
        unit = R.mul(unit, R.mul(u1, u2))
        for _, e in ipairs(all) do list[#list + 1] = e end
        return unit, list
    end
    -- 多变量: 二元齐次
    local cv, fl = try_homogeneous_2var(prim, vs)
    if cv then
        unit = R.mul(unit, cv)
        for _, e in ipairs(fl) do list[#list + 1] = e end
        return unit, list
    end
    list[#list + 1] = { poly = prim, mult = 1 }
    return unit, list
end

-- 因式分解入口：返回 { unit = Rat, factors = { {poly, mult}, ... } }（p: Poly -> factor_list）
function P.factor_list(p)
    if P.is_zero(p) then return { unit = RZERO, factors = {} } end
    if P.is_const(p) then return { unit = P.constant_value(p), factors = {} } end
    local unit, list = factor_prim_any(p)
    return { unit = unit, factors = merge_factors(list) }
end

------------------------------------------------------------------------------
-- 节点互转
------------------------------------------------------------------------------

-- 表达式节点转多项式（仅支持 num/sym/add/mul/非负整数幂，其余返回 nil）（e: 节点 -> Poly 或 nil）
local function from_node_inner(e)
    local k = e.k
    if k == "num" then return P.const(e.r) end
    if k == "sym" then return P.from_var(e.name) end
    if k == "add" then
        local res = newpoly()
        for i = 1, #e.args do
            local q = from_node_inner(e.args[i])
            if not q then return nil end
            res = P.add(res, q)
        end
        return res
    end
    if k == "mul" then
        local res = P.const(1)
        for i = 1, #e.args do
            local q = from_node_inner(e.args[i])
            if not q then return nil end
            res = P.mul(res, q)
        end
        return res
    end
    if k == "pow" then
        local ex = e.e
        if ex.k ~= "num" then return nil end
        if not R.is_int(ex.r) then return nil end
        local n = N.I.to_int(R.num(ex.r))
        if not n or n < 0 or n > 100000 then return nil end
        local b = from_node_inner(e.b)
        if not b then return nil end
        -- 高次多变量幂极易爆炸，超过阈值直接放弃
        if n > 512 and not P.is_const(b) and #P.vars(b) > 1 then return nil end
        return P.pow(b, n)
    end
    return nil
end

-- 表达式节点转多项式，项数超限或结构不支持时返回 nil（e: 节点 -> Poly 或 nil）
function P.from_node(e)
    if type(e) ~= "table" then return nil end
    local ok, res = pcall(from_node_inner, e)
    if ok then return res end
    if type(res) == "table" and res.poly_limit then return nil end
    error(res)
end

-- 多项式转表达式节点，按变量名字典序输出（p: Poly -> 节点）
function P.to_node(p)
    if P.is_zero(p) then return E.num(0) end
    local keys = {}
    for k in pairs(p.terms) do keys[#keys + 1] = k end
    local list = {}
    for i, k in ipairs(keys) do
        local t = p.terms[k]
        local factors = {}
        local c = t.c
        local names = {}
        for n, e in pairs(t.e) do if e > 0 then names[#names + 1] = n end end
        table.sort(names)
        if #names == 0 then
            list[#list + 1] = E.num(c)
        else
            if not R.is_one(c) then factors[#factors + 1] = E.num(c) end
            for _, n in ipairs(names) do
                local e = t.e[n]
                local s = E.sym(n)
                if e == 1 then factors[#factors + 1] = s
                else factors[#factors + 1] = E.pow(s, E.num(e)) end
            end
            if #factors == 1 then list[#list + 1] = factors[1]
            else list[#list + 1] = E.mul(factors) end
        end
    end
    if #list == 1 then return list[1] end
    return E.add(list)
end

------------------------------------------------------------------------------
-- 有理函数约分钩子
------------------------------------------------------------------------------

local ATOM_PREFIX = "\1"

-- 把表达式转成有理式 N/D（Poly），函数调用等原子替换为独立变量记录在 atoms（e: 节点, atoms: 原子表 -> N, D 或 nil）
local function rat_convert(e, atoms)
    -- 返回 N, D (Poly) 或 nil; 函数调用等原子按独立变量处理
    local k = e.k
    if k == "num" or k == "sym" then
        local p = P.from_node(e)
        if not p then return nil end
        return p, P.const(1)
    end
    if k == "call" or k == "float" then
        local key = Nd.key(e)
        atoms.__bykey = atoms.__bykey or {}
        local nm = atoms.__bykey[key]
        if not nm then
            atoms.__n = (atoms.__n or 0) + 1
            nm = ATOM_PREFIX .. atoms.__n
            atoms.__bykey[key] = nm
            atoms[nm] = e
        end
        return P.from_var(nm), P.const(1)
    end
    if k == "add" then
        local Np, Dp = P.const(0), P.const(1)
        for i = 1, #e.args do
            local n2, d2 = rat_convert(e.args[i], atoms)
            if not n2 then return nil end
            -- N1/D1 + N2/D2 = (N1*D2 + N2*D1) / (D1*D2)
            Np = P.add(P.mul(Np, d2), P.mul(n2, Dp))
            Dp = P.mul(Dp, d2)
        end
        return Np, Dp
    end
    if k == "mul" then
        local Np, Dp = P.const(1), P.const(1)
        for i = 1, #e.args do
            local n2, d2 = rat_convert(e.args[i], atoms)
            if not n2 then return nil end
            Np = P.mul(Np, n2)
            Dp = P.mul(Dp, d2)
        end
        return Np, Dp
    end
    if k == "pow" then
        local ex = e.e
        if ex.k ~= "num" or not R.is_int(ex.r) then return nil end
        local n = N.I.to_int(R.num(ex.r))
        if not n then return nil end
        local m = math.abs(n)
        if m > 64 then return nil end
        local bn, bd = rat_convert(e.b, atoms)
        if not bn then return nil end
        -- 负幂交换分子分母
        if n >= 0 then
            return P.pow(bn, m), P.pow(bd, m)
        else
            return P.pow(bd, m), P.pow(bn, m)
        end
    end
    return nil
end

-- 把临时原子变量还原为原表达式节点（node: 节点, atoms: 原子表 -> 节点）
local function restore_atoms(node, atoms)
    if next(atoms) == nil then return node end
    local function rec(x)
        if x.k == "sym" and atoms[x.name] then return atoms[x.name] end
        return Nd.rebuild(x, rec)
    end
    return rec(node)
end

-- 有理函数约分：对 e 通分求 N/D，约去 GCD 后重建节点（e: 节点 -> 节点或 nil）
function P.cancel_expr(e)
    if type(e) ~= "table" or e.k == nil then return nil end
    local atoms = {}
    local Np, Dp = rat_convert(e, atoms)
    if not Np or not Dp then return nil end
    if P.is_zero(Np) then return E.num(0) end
    if P.is_zero(Dp) then return nil end
    local g = P.gcd(Np, Dp)
    if P.is_zero(g) or P.total_degree(g) <= 0 then return nil end
    local qn = P.div_exact(Np, g)
    local qd = P.div_exact(Dp, g)
    if not qn or not qd then return nil end
    if P.is_const(qd) then
        local c = P.constant_value(qd)
        if R.is_zero(c) then return nil end
        qn = P.scale(qn, R.inv(c))
        local r = restore_atoms(P.to_node(qn), atoms)
        -- 含原子代换时再化简一次，恢复原子间可能的结构
        if next(atoms) ~= nil then r = E.simplify(r) end
        return r
    end
    local num = restore_atoms(P.to_node(qn), atoms)
    local den = restore_atoms(P.to_node(qd), atoms)
    local r = E.div(num, den)
    if next(atoms) ~= nil then r = E.simplify(r) end
    return r
end

return P
