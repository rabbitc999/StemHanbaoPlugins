-- cas.limit: 极限
--
-- 主算法: 直接代入(带数值校验) -> 级数展开 (有限点 t=x-p, 无穷处 t=1/x 或 -1/x, 从右侧 t->0+)
--          单侧分别展开; 双侧要求左右结果一致。
-- 回退: 洛必达 (pcall 依赖 cas.diff, 若存在).
-- 有理化/等价无穷小/约分本质上由精确级数展开自动完成 (精确有理数系数, 不会丢项).
--
-- 主要导出:
--   M.limit(e, var, point, opts)  求极限，返回结果节点
--   M.ev(e, env)                  浮点求值器（供其他模块做数值校验使用）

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

-- 变量名归一化：字符串/符号节点/其他 -> 字符串变量名
-- @param v 变量名或符号节点
-- @return string 变量名字符串
local function varname(v)
    if type(v) == "string" then return v end
    if type(v) == "table" and v.k == "sym" then return v.name end
    return tostring(v)
end

-- 判断节点是否为数值 0（nil 视为 false）
-- @param c 表达式节点或 nil
-- @return boolean 是否为 0
local function is_zero_node(c)
    if c == nil then return false end
    if c.k == "num" then return R.is_zero(c.r) end
    if c.k == "float" then return c.v == 0 end
    return false
end

------------------------------------------------------------------------------
-- 浮点求值 (用于校验)
------------------------------------------------------------------------------

-- 表达式在给定环境下的浮点数值（用于直接代入结果的数值校验）
--   自由符号取 env 中的伪随机值；pi/e 取真值；gamma/erf 用近似公式；无法求值返回 nan
-- @param e 表达式节点
-- @param env 符号名 -> 数的映射表（可为 nil）
-- @return number 浮点值（可能为 nan 或 ±inf）
local function ev(e, env)
    local k = e.k
    if k == "num" then return R.to_number(e.r)
    elseif k == "float" then return e.v
    elseif k == "inf" then return e.s > 0 and math.huge or -math.huge
    elseif k == "bool" then return nil
    elseif k == "sym" then
        if e.name == "pi" then return math.pi end
        if e.name == "e" then return math.exp(1) end
        if env and env[e.name] ~= nil then return env[e.name] end
        -- 无环境的自由符号取固定伪随机常数：仅用于数值校验，避免符号互相抵消
        return 0.731
    elseif k == "add" then
        local s = 0
        for i = 1, #e.args do s = s + ev(e.args[i], env) end
        return s
    elseif k == "mul" then
        local s = 1
        for i = 1, #e.args do s = s * ev(e.args[i], env) end
        return s
    elseif k == "pow" then
        local b = ev(e.b, env)
        local x = ev(e.e, env)
        if b ~= b or x ~= x then return 0 / 0 end
        if b < 0 then
            local inv = 1 / x
            local ri = math.floor(inv + 0.5)
            if math.abs(inv - ri) < 1e-9 and ri % 2 == 1 then
                local r = (-b) ^ x
                -- (-b)^x = |b|^x, 符号
                local p = ri -- b = -|b|, b^x = (-1)^{1/x * x}... 用整数幂判断
                -- x = 1/ri, ri 奇 => (-|b|)^{1/ri} = -|b|^{1/ri}
                return -r
            end
            return 0 / 0
        end
        if b == 0 and x < 0 then return math.huge end
        return b ^ x
    elseif k == "call" then
        local n = e.name
        local a = e.args[1]
        local x = a and ev(a, env)
        if n == "sin" then return math.sin(x)
        elseif n == "cos" then return math.cos(x)
        elseif n == "tan" then return math.tan(x)
        elseif n == "cot" then return 1 / math.tan(x)
        elseif n == "sec" then return 1 / math.cos(x)
        elseif n == "csc" then return 1 / math.sin(x)
        elseif n == "asin" then return math.asin(x)
        elseif n == "acos" then return math.acos(x)
        elseif n == "atan" then return math.atan(x)
        elseif n == "sinh" then return math.sinh(x)
        elseif n == "cosh" then return math.cosh(x)
        elseif n == "tanh" then return math.tanh(x)
        elseif n == "asinh" then return math.asinh(x)
        elseif n == "acosh" then return math.acosh(x)
        elseif n == "atanh" then return math.atanh(x)
        elseif n == "exp" then return math.exp(x)
        elseif n == "ln" then return math.log(x)
        elseif n == "log10" then return math.log(x, 10)
        elseif n == "sqrt" then return math.sqrt(x)
        elseif n == "abs" then return math.abs(x)
        elseif n == "sign" then return x > 0 and 1 or (x < 0 and -1 or 0)
        elseif n == "floor" then return math.floor(x)
        elseif n == "ceil" then return math.ceil(x)
        elseif n == "gamma" then
            if x == math.floor(x) and x <= 0 then return math.huge end
            local r = 1
            if x < 0.5 then return math.pi / (math.sin(math.pi * x) * ev(E.call("gamma", E.sub(E.num(1), a)), env)) end
            local xx = x - 1
            -- Lanczos 近似
            local p = { 0.99999999999980993, 676.5203681218851, -1259.1392167224028, 771.32342877765313,
                -176.61502916214059, 12.507343278686905, -0.13857109526572012, 9.9843695780195716e-6,
                1.5056327351493116e-7 }
            xx = x - 1
            local sum = p[1]
            for i = 2, 9 do sum = sum + p[i] / (xx + i - 1) end
            local tt = xx + 7.5
            return math.sqrt(2 * math.pi) * tt ^ (xx + 0.5) * math.exp(-tt) * sum
        elseif n == "erf" then
            -- Abramowitz-Stegun 近似
            local s = x < 0 and -1 or 1
            x = math.abs(x)
            local t = 1 / (1 + 0.3275911 * x)
            local y = 1 - (((((1.061405429 * t - 1.453152027) * t) + 1.421413741) * t - 0.284496736) * t + 0.254829592) * t * math.exp(-x * x)
            return s * y
        elseif n == "factorial" then
            local r = 1
            for i = 2, math.floor(x + 0.5) do r = r * i end
            return r
        elseif n == "binomial" then
            local y = ev(e.args[2], env)
            return ev(E.call("gamma", E.add(a, E.num(1))), env) / (ev(E.call("gamma", E.add(e.args[2], E.num(1))), env) * ev(E.call("gamma", E.sub(E.add(a, E.num(1)), e.args[2])), env))
        end
        return 0 / 0
    end
    return 0 / 0
end

-- 提取节点对应的浮点数值（num/float 节点及 pi、e 符号）
-- @param e 表达式节点
-- @return number|nil 数值；无法直接取得时为 nil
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
-- 结果后处理: exp(log 和) -> 幂乘积, 合并同次根式
------------------------------------------------------------------------------

-- 把单项拆成 c*ln(u) 形式（允许一个 ln 因子与若干 num 系数）；不匹配返回 nil
-- @param t 表达式节点
-- @return number|nil, table|nil 成功返回系数 c（有理数）与 ln 的自变量 u
local function split_ln_term(t)
    if t.k == "call" and t.name == "ln" and #t.args == 1 then return RONE, t.args[1] end
    if t.k == "mul" then
        local u, found = nil, 0
        local c = RONE
        for i = 1, #t.args do
            local f = t.args[i]
            if f.k == "call" and f.name == "ln" and #f.args == 1 then
                found = found + 1
                u = f.args[1]
            elseif f.k == "num" then
                c = R.mul(c, f.r)
            else
                return nil
            end
        end
        if found == 1 then return c, u end
    end
    return nil
end

-- 把 exp(对数之和) 改写为幂的乘积（如 exp(2*ln(x) + ln(y)) -> x^2*y），
--   无法改写的部分仍留在 exp(...) 中；非 exp 节点原样返回
-- @param e 表达式节点
-- @return table 改写后的节点
local function exp_of_logs(e)
    if not (e.k == "call" and e.name == "exp" and #e.args == 1) then return e end
    local arg = e.args[1]
    local terms
    if arg.k == "add" then
        terms = {}
        for i = 1, #arg.args do terms[i] = arg.args[i] end
    elseif arg.k == "mul" then
        local c, rest = RONE, {}
        for i = 1, #arg.args do
            local f = arg.args[i]
            if f.k == "num" then c = R.mul(c, f.r) else rest[#rest + 1] = f end
        end
        if #rest == 1 and rest[1].k == "add" then
            terms = {}
            for i = 1, #rest[1].args do
                terms[i] = E.mul(E.num(c), rest[1].args[i])
            end
        else
            terms = { arg }
        end
    else
        terms = { arg }
    end
    local prod, rest = {}, {}
    for i = 1, #terms do
        local c, u = split_ln_term(terms[i])
        if c and u then
            if not R.is_zero(c) then prod[#prod + 1] = E.pow(u, E.num(c)) end
        else
            rest[#rest + 1] = terms[i]
        end
    end
    if #prod == 0 then return e end
    local pnode = (#prod == 1) and prod[1] or E.mul(prod)
    if #rest == 0 then return pnode end
    return E.mul(pnode, E.call("exp", E.add(rest)))
end

-- 乘法中的同次根式合并：a^(p) * b^(p) -> (a*b)^p（p 为同一正的非整数有理指数）
-- @param e 表达式节点
-- @return table 合并后的节点（非 mul 或无同次根式时原样返回）
local function collect_radicals(e)
    if e.k ~= "mul" then return e end
    local groups, order, out = {}, {}, {}
    for i = 1, #e.args do
        local f = e.args[i]
        if f.k == "pow" and f.e.k == "num" and not R.is_int(f.e.r) and R.cmp(f.e.r, R.zero) > 0 then
            local key = R.tostring(f.e.r)
            local g = groups[key]
            if g then
                g.bases[#g.bases + 1] = f.b
            else
                groups[key] = { e = f.e.r, bases = { f.b } }
                order[#order + 1] = key
            end
        else
            out[#out + 1] = f
        end
    end
    if #order == 0 then return e end
    for _, key in ipairs(order) do
        local g = groups[key]
        local base = (#g.bases == 1) and g.bases[1] or E.mul(g.bases)
        out[#out + 1] = E.pow(base, E.num(g.e))
    end
    return E.mul(out)
end

-- 结果后处理流水线：化简 -> exp(对数之和) 改写 -> 合并同次根式，各步有变化才继续化简
-- @param node 结果节点
-- @return table 处理后节点
local function postprocess(node)
    local r = E.simplify(node)
    local r2 = exp_of_logs(r)
    if r2 ~= r then r = E.simplify(r2) end
    local r3 = collect_radicals(r)
    if r3 ~= r then r = E.simplify(r3) end
    return r
end

------------------------------------------------------------------------------
-- 代入与直接求值
------------------------------------------------------------------------------

-- 判断节点是否含“不可信”成分：inf、nan、undefined/limit/series 调用、
--   tan/sec/csc/cot 在 cos(参数)≈0 处（数值上落入极点），或递归子节点含此类情况
-- @param e 表达式节点
-- @return boolean 是否含不可信成分
local function has_bad(e)
    local k = e.k
    if k == "inf" then return true end
    if k == "float" then return e.v ~= e.v or e.v == math.huge or e.v == -math.huge end
    if k == "call" then
        if e.name == "undefined" or e.name == "limit" or e.name == "series" then return true end
        if (e.name == "tan" or e.name == "sec" or e.name == "csc" or e.name == "cot") and e.args[1] then
            local ok, a = pcall(ev, e.args[1], {})
            if ok and type(a) == "number" and a == a and math.abs(a) < 1e12 then
                local c = math.cos(a)
                if math.abs(c) < 1e-9 then return true end
            end
        end
        for i = 1, #e.args do if has_bad(e.args[i]) then return true end end
        return false
    end
    if k == "add" or k == "mul" or k == "logic" then
        for i = 1, #e.args do if has_bad(e.args[i]) then return true end end
        return false
    end
    if k == "pow" then return has_bad(e.b) or has_bad(e.e) end
    return false
end

-- 检测 pow(0,0) 型未定式 (避免直接代入误判)
--   在 x = pnode 处数值评估每个 pow 子节点，底数与指数同时接近 0 即视为未定式
-- @param e 表达式节点
-- @param v 极限变量名
-- @param pnode 趋近点节点
-- @return boolean 是否含 0^0 型未定式
local function has_indeterminate(e, v, pnode)
    local pv = numval(pnode)
    if pv == nil then return false end
    -- 按 v = pv 求子表达式数值；求值失败返回 nan
    local function at(e2)
        if not Nd.depends(e2, v) then return ev(e2, {}) end
        local ok, r = pcall(ev, e2, { [v] = pv })
        if ok then return r end
        return 0 / 0
    end
    local found = false
    -- 深度优先找 pow 子节点；0^0 型即令 found 为真（提前剪枝）
    local function walk(x)
        if found then return end
        if x.k == "pow" then
            local b = at(x.b)
            local ex = at(x.e)
            if b == b and ex == ex and math.abs(b) < 1e-12 and math.abs(ex) < 1e-12 then found = true end
        end
        local ch = Nd.children(x)
        for i = 1, #ch do walk(ch[i]) end
    end
    walk(e)
    return found
end

-- 趋近点归一化为节点：数字转 num，字符串解析为表达式，节点原样返回
-- @param p 数字、字符串或节点
-- @return table 趋近点节点
local function normalize_point(p)
    if type(p) == "number" then return E.num(p) end
    if type(p) == "string" then return E.parse(p) end
    return p
end

-- 由符号名确定性地生成伪随机常数（0.37 ~ 1.58），用于给参数符号赋值做数值校验
-- @param name 符号名字符串
-- @return number 伪随机值
local function pseudo_val(name)
    local h = 0
    for i = 1, #name do h = (h * 31 + string.byte(name, i)) % 1000 end
    return 0.37 + (h % 97) / 97 * 1.21
end

-- 直接代入点值求极限结果（带数值校验）
--   若含 0^0 型未定式、代入后出现 inf/nan/undefined 或极点相关函数、或精确点求值为非实数，
--   一律返回 nil 交由级数法；最后用伪随机环境比较 p±h 处函数值与代入值，偏差过大也返回 nil
-- @param e 表达式节点
-- @param v 极限变量名
-- @param pnode 趋近点节点
-- @return table|nil 代入得到的节点；不可信时为 nil
local function try_direct(e, v, pnode)
    if has_indeterminate(e, v, pnode) then return nil end
    local ok, val = pcall(function() return E.simplify(E.subs(e, v, pnode)) end)
    if not ok then return nil end
    if type(val) ~= "table" or not val.k then return nil end
    if has_bad(val) then return nil end
    -- 数值校验: 给参数符号赋伪随机值, 在 p±h 处比较函数值与代入值
    local env = {}
    for name in pairs(Nd.free_symbols(e)) do
        if name ~= v and env[name] == nil then env[name] = pseudo_val(name) end
    end
    for name in pairs(Nd.free_symbols(pnode)) do
        if env[name] == nil then env[name] = pseudo_val(name) end
    end
    local pv = nil
    if pnode.k == "num" then pv = R.to_number(pnode.r)
    elseif pnode.k == "float" then pv = pnode.v
    elseif pnode.k == "sym" and pnode.name == "pi" then pv = math.pi
    else
        local okp, p2 = pcall(ev, pnode, env)
        if okp and type(p2) == "number" then pv = p2 end
    end
    if pv == nil or pv ~= pv or math.abs(pv) == math.huge then return val end
    -- 精确点处若出现 nan/inf/0*inf 等未定形态, 说明代入路径经过了消去/奇点, 必须走级数
    do
        local env0 = {}
        for kk, v2 in pairs(env) do env0[kk] = v2 end
        env0[v] = pv
        local oke, f0 = pcall(ev, e, env0)
        if oke and type(f0) == "number" and (f0 ~= f0 or math.abs(f0) == math.huge) then return nil end
    end
    local okv, vv = pcall(ev, val, env)
    if not (okv and type(vv) == "number" and vv == vv and math.abs(vv) < 1e150) then return val end
    local h = 1e-5 * math.max(1, math.abs(pv))
    for _, s in ipairs({ 1, -1 }) do
        local env2 = {}
        for kk, v2 in pairs(env) do env2[kk] = v2 end
        env2[v] = pv + s * h
        local okf, f = pcall(ev, e, env2)
        if okf and type(f) == "number" then
            if f ~= f then return nil end        -- 单侧函数值非实数(定义域外) -> 走级数
            if math.abs(f) == math.huge then return nil end
            if math.abs(f) < 1e150 then
                if math.abs(f - vv) > 2e-2 * (1 + math.abs(vv)) then return nil end
            end
        end
    end
    return val
end

------------------------------------------------------------------------------
-- 级数法
------------------------------------------------------------------------------

-- 系数符号判定：假设系统可判时优先用其结论，否则递归判定数值/mul/pow/call 节点的符号
-- @param c 系数节点
-- @return integer|nil 1 / -1 / 0 / nil（未知）
local function sign_of_coeff(c)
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
            local t = sign_of_coeff(c.args[i])
            if t == nil then return nil end
            if t == 0 then return 0 end
            s = s * t
        end
        return s
    end
    if k == "pow" then
        local b = sign_of_coeff(c.b)
        if b == nil then return nil end
        if b >= 0 then return 1 end
        if c.e.k == "num" then
            local p = N.I.to_int(R.num(c.e.r))
            local q = N.I.to_int(R.den(c.e.r))
            if p and q and q % 2 == 1 then return (p % 2 == 0) and 1 or -1 end
        end
        return nil
    end
    if k == "call" then
        if c.name == "exp" or c.name == "abs" then return 1 end
    end
    return nil
end

------------------------------------------------------------------------------
-- 结构化渐近主导阶分析 (级数无法展开时的回退, 如 tanh(1/x)、exp(-exp(1/x))
--
-- 表示: 符号轮廓 p = { s = 1|-1|0|nil, c = 正系数(number|nil), mag = 量级, cx = 复数标记 }
--   量级 mag = { exp = 符号轮廓(对数量级中的指数贡献), a = t 的指数, n = L^n 指数,
--                ll = (ln L) 的指数 }, 其中 L = ln(1/t).
--   比较两个量级即比较 log 量级: exp 贡献 > (-a)*L > n*ln(L) > ll*ln(ln L).
------------------------------------------------------------------------------

-- 浮点 -> 有理数（经 %.17g 字符串精确往返 R.from_string）；nan/inf 返回 nil
local rat_from_num
do
    -- 浮点数按最短往返十进制串转有理数（nan/inf -> nil）
    local function to_rat_float(x)
        if x ~= x or x == math.huge or x == -math.huge then return nil end
        return R.from_string(string.format("%.17g", x))
    end
    rat_from_num = to_rat_float
end

-- 量级单位元：exp 贡献、t 指数 a、ln(1/t) 指数 n、(ln ln(1/t)) 指数 ll 全为零（-> 量级结构）
local function mag_unit() return { exp = nil, a = R.zero, n = R.zero, ll = R.zero } end
-- 零轮廓：值恒为 0（-> 轮廓结构）
local function sp_zero() return { s = 0, c = 0, mag = mag_unit() } end
-- 一轮廓：值恒为 1（-> 轮廓结构）
local function sp_one() return { s = 1, c = 1, mag = mag_unit() } end

local sp_add, sp_scale, sp_pow, mag_cmp

-- 比较两个量级的大小（先比 exp 贡献的符号，再依次比 a、n、ll 的指数）
-- @param m1, m2 量级结构 { exp, a, n, ll }
-- @return integer 1 / 0 / -1；exp 部分符号未知时按 0（同阶）处理
mag_cmp = function(m1, m2)
    local e1, e2 = m1.exp, m2.exp
    if e1 or e2 then
        local diff
        if e1 and e2 then
            diff = sp_add(e1, sp_scale(e2, -1))
        elseif e1 then
            diff = e1
        else
            diff = sp_scale(e2, -1)
        end
        if diff.s == nil then return 0 end
        if diff.s ~= 0 then return diff.s end
    end
    local d = R.cmp(R.sub(m2.a, m1.a), R.zero)
    if d ~= 0 then return d end
    d = R.cmp(R.sub(m1.n, m2.n), R.zero)
    if d ~= 0 then return d end
    d = R.cmp(R.sub(m1.ll, m2.ll), R.zero)
    if d ~= 0 then return d end
    return 0
end

-- 量级相对于单位量级的类别：> 0 表示趋于无穷，< 0 表示趋于 0，0 表示有界（同阶）
-- @param m 量级结构 { exp, a, n, ll }
-- @return integer 1 / 0 / -1
local function mag_class(m)
    return mag_cmp(m, mag_unit())
end

-- 比较两个轮廓的绝对值大小：先比量级，同量级再比系数 c（任一系数未知视为相等）
-- @param p, q 轮廓 { s, c, mag }
-- @return integer 1 / 0 / -1
local function sp_abs_cmp(p, q)
    local cmp = mag_cmp(p.mag, q.mag)
    if cmp ~= 0 then return cmp end
    local cp, cq = p.c, q.c
    if cp == nil or cq == nil then return 0 end
    if cp > cq then return 1 elseif cp < cq then return -1 else return 0 end
end

-- 轮廓取负（等价于乘 -1）
-- @param p 轮廓或 nil
-- @return table|nil 取负后的轮廓
local function sp_neg(p)
    if p == nil then return nil end
    return sp_scale(p, -1)
end

-- 轮廓乘以数值因子 f：更新符号 s 与系数 c，量级不变（f 应为正数，负数只翻符号）
-- @param p 轮廓或 nil
-- @param f Lua 数
-- @return table|nil 缩放后的轮廓
sp_scale = function(p, f)
    if p == nil then return nil end
    if p.s == 0 or f == 0 then return sp_zero() end
    if f ~= f then f = 1 end
    local s = p.s
    if s ~= nil then s = s * (f > 0 and 1 or -1) end
    local c = p.c
    if c ~= nil then c = c * math.abs(f) end
    return { s = s, c = c, mag = p.mag, cx = p.cx }
end

-- 轮廓相加：取绝对值较大者为主导；同量级同号合并系数，异号相减；
--   系数未知且同阶时可能相消出更高阶，返回 nil 表示无法判定
-- @param p, q 轮廓或 nil（nil 视为零）
-- @return table|nil 和的轮廓
sp_add = function(p, q)
    if p == nil then return q end
    if q == nil then return p end
    if p.s == 0 then return q end
    if q.s == 0 then return p end
    local cmp = sp_abs_cmp(p, q)
    if cmp > 0 then return p end
    if cmp < 0 then return q end
    local cp, cq = p.c, q.c
    local cx = p.cx or q.cx
    if cp == nil or cq == nil then
        -- 系数未知且同阶: 可能相消为更高阶, 无法可靠判定
        return nil
    end
    if p.s == q.s then
        return { s = p.s, c = cp + cq, mag = p.mag, cx = cx }
    end
    if p.s == nil or q.s == nil then
        return { s = nil, c = nil, mag = p.mag, cx = cx }
    end
    if cp > cq then
        return { s = p.s, c = cp - cq, mag = p.mag, cx = p.cx }
    elseif cq > cp then
        return { s = q.s, c = cq - cp, mag = q.mag, cx = q.cx }
    end
    return sp_zero()
end

-- 轮廓相乘：符号与系数相乘，量级各分量相加且 exp 贡献复合相加
-- @param p, q 轮廓或 nil
-- @return table|nil 积的轮廓
local function sp_mul(p, q)
    if p == nil or q == nil then return nil end
    if p.s == 0 or q.s == 0 then
        local other = (p.s == 0) and q or p
        if mag_class(other.mag) ~= 0 then return nil end
        return sp_zero()
    end
    local s
    if p.s ~= nil and q.s ~= nil then s = p.s * q.s end
    local c
    if p.c ~= nil and q.c ~= nil then c = p.c * q.c end
    local exp = nil
    if p.mag.exp and q.mag.exp then
        exp = sp_add(p.mag.exp, q.mag.exp)
    elseif p.mag.exp then
        exp = p.mag.exp
    elseif q.mag.exp then
        exp = q.mag.exp
    end
    return {
        s = s, c = c,
        mag = {
            exp = exp,
            a = R.add(p.mag.a, q.mag.a),
            n = R.add(p.mag.n, q.mag.n),
            ll = R.add(p.mag.ll, q.mag.ll),
        },
        cx = p.cx or q.cx,
    }
end

-- 轮廓的有理数次幂：符号按奇偶规则处理（负底数偶次根返回 nil），量级各分量乘 r
-- @param p 轮廓或 nil
-- @param r 有理指数 Rat
-- @return table|nil 幂的轮廓
sp_pow = function(p, r)
    if p == nil then return nil end
    if p.s == 0 then return sp_zero() end
    if R.cmp(r, R.zero) == 0 then return sp_one() end
    local s = nil
    local cx = p.cx
    if p.s == 1 then
        s = 1
    elseif p.s == -1 then
        if R.is_int(r) then
            local n = N.I.to_int(R.num(r))
            if n then s = (n % 2 == 0) and 1 or -1 end
        else
            local q = N.I.to_int(R.den(r))
            local a = N.I.to_int(R.num(r))
            if q and a and q % 2 == 1 then
                s = (a % 2 == 0) and 1 or -1
            else
                return nil   -- 负底数的偶次根: 复值/非实数, 交给级数判定定义域
            end
        end
    elseif p.s == nil and cx then
        return nil
    end
    local fr = R.to_number(r)
    local c = nil
    if p.c ~= nil then
        local ok, v = pcall(function() return p.c ^ fr end)
        if ok and v == v then c = v end
    end
    local exp = p.mag.exp and sp_scale(p.mag.exp, fr) or nil
    return {
        s = s, c = c, cx = cx,
        mag = {
            exp = exp,
            a = R.mul(p.mag.a, r),
            n = R.mul(p.mag.n, r),
            ll = R.mul(p.mag.ll, r),
        },
    }
end

local prof

-- 对轮廓取 exp：自变量有界或趋于 0 时结果为正有界常数（符号 +1，具体值留给级数）；
--   自变量趋于无穷时结果量级以该轮廓作为 exp 贡献；符号未知的发散返回 nil
-- @param ap 指数的轮廓或 nil
-- @return table|nil exp 值的轮廓
local function exp_of_prof(ap)
    if ap == nil then return nil end
    if ap.s == 0 then return sp_one() end
    local cls = mag_class(ap.mag)
    if cls <= 0 then
        -- exp(有界/趋于0) → 正有界常数 (具体值留给级数)
        return { s = 1, c = nil, mag = mag_unit(), cx = ap.cx }
    end
    if ap.s == nil then return nil end   -- exp(符号未知的发散量): 0 或 ∞ 不定
    return { s = 1, c = 1, mag = { exp = ap, a = R.zero, n = R.zero, ll = R.zero }, cx = ap.cx }
end

-- 量级的对数轮廓：取量级中最高层的贡献（exp > t^a > L^n > ln^n L）作为新轮廓；
--   仅剩 ln ln 层或仅有零次项时返回单位/零轮廓
-- @param m 量级结构 { exp, a, n, ll }
-- @return table|nil 对数轮廓
local function log_of_mag(m)
    if m.exp ~= nil and m.exp.s ~= nil and m.exp.s ~= 0 then
        return m.exp
    end
    if R.cmp(m.a, R.zero) ~= 0 then
        local neg = R.neg(m.a)
        local s = (R.cmp(neg, R.zero) > 0) and 1 or -1
        return {
            s = s, c = math.abs(R.to_number(m.a)),
            mag = { exp = nil, a = R.zero, n = R.one, ll = R.zero },
        }
    end
    if R.cmp(m.n, R.zero) ~= 0 then
        local s = (R.cmp(m.n, R.zero) > 0) and 1 or -1
        return {
            s = s, c = math.abs(R.to_number(m.n)),
            mag = { exp = nil, a = R.zero, n = R.zero, ll = R.one },
        }
    end
    if R.cmp(m.ll, R.zero) ~= 0 then
        return nil   -- ln ln L 层: 忽略
    end
    return { s = 0, c = 0, mag = mag_unit() }
end

-- 对轮廓取 ln：有界情形符号未知（系数保留），发散情形量级降至低一层（对数量级）；
--   自变量为负时标记复数；趋于 0 的对数（-inf）无法表示返回 nil
-- @param ap 自变量的轮廓或 nil
-- @return table|nil ln 值的轮廓
local function prof_ln(ap)
    if ap == nil then return nil end
    local cls = mag_class(ap.mag)
    if cls == 0 then
        if ap.s == 0 then
            -- ln(0) → -∞: 用符号 -inf 轮廓表示? 返回常量 -inf 不可表; 标为未知
            return nil
        end
        return { s = nil, c = 1, mag = mag_unit(), cx = ap.cx }
    end
    local lg = log_of_mag(ap.mag)
    if lg == nil then return nil end
    local cx = ap.cx
    if ap.s == -1 then cx = true end   -- 负数取对数 → 复数
    if lg.s == 0 then return { s = nil, c = 1, mag = mag_unit(), cx = cx } end
    return { s = lg.s, c = lg.c, mag = lg.mag, cx = cx }
end

-- 安全浮点求值：结果为有限实数时返回该数，否则（异常/nan/inf）返回 nil
-- @param e 表达式节点
-- @param env 环境表或 nil
-- @return number|nil 有限浮点值
local function safe_num(e, env)
    local ok, v = pcall(ev, e, env or {})
    if ok and type(v) == "number" and v == v and math.abs(v) ~= math.huge then return v end
    return nil
end

-- 幂节点的轮廓：指数不依赖 t 时按常数指数缩放；指数依赖 t 时
--   先特判 exp(g)^h = exp(h*g)，再对正底数走 u^v = exp(v ln u)
-- @param e pow 节点
-- @param v 极限变量名
-- @return table|nil 轮廓
local function prof_pow(e, v)
    local bp = prof(e.b, v)
    if bp == nil then return nil end
    local ex = e.e
    local r = nil
    if not Nd.depends(ex, v) then
        local val = safe_num(ex, {})
        if val ~= nil then r = rat_from_num(val) end
        if r == nil and ex.k == "num" then r = ex.r end
        if r == nil and ex.k == "float" then r = rat_from_num(ex.v) end
        if r == nil then return nil end
        return sp_pow(bp, r)
    end
    -- 指数依赖 t
    local ep = prof(ex, v)
    if ep == nil then return nil end
    -- exp(g)^h = exp(h*g)
    if e.b.k == "call" and e.b.name == "exp" and #e.b.args == 1 then
        local gp = prof(e.b.args[1], v)
        if gp == nil then return nil end
        local prod = sp_mul(ep, gp)
        if prod == nil then return nil end
        return exp_of_prof(prod)
    end
    -- 正底数: u^v = exp(v ln u)
    if bp.s == 1 or (bp.s == nil and not Nd.depends(e.b, v)) then
        if mag_class(bp.mag) == 0 and not Nd.depends(e.b, v) then
            local bval = safe_num(e.b, {})
            if bval ~= nil and bval > 0 then
                local lv = math.log(bval)
                if lv == 0 then return sp_one() end
                local prod = sp_scale(ep, lv)
                return exp_of_prof(prod)
            end
            return nil
        end
        local lb = prof_ln(bp)
        if lb == nil then return nil end
        local prod = sp_mul(ep, lb)
        if prod == nil then return nil end
        return exp_of_prof(prod)
    end
    return nil
end

-- 函数调用的轮廓：按函数名分派 exp/ln/log10/sqrt/abs/tanh/sinh/cosh/atan/erf/
--   sin/cos/tan/sign；不支持或有界非零的情形返回 nil（留给级数）
-- @param e call 节点
-- @param v 极限变量名
-- @return table|nil 轮廓
local function prof_call(e, v)
    local name = e.name
    local a = e.args[1]
    if a == nil then return nil end
    if name == "exp" then
        local ap = prof(a, v)
        if ap == nil then return nil end
        return exp_of_prof(ap)
    elseif name == "ln" then
        local ap = prof(a, v)
        if ap == nil then return nil end
        return prof_ln(ap)
    elseif name == "log10" then
        local ap = prof(a, v)
        if ap == nil then return nil end
        local lp = prof_ln(ap)
        if lp == nil then return nil end
        return sp_scale(lp, 1 / math.log(10))
    elseif name == "sqrt" then
        local ap = prof(a, v)
        if ap == nil then return nil end
        if ap.s == -1 then return nil end
        return sp_pow(ap, R.rat(1, 2))
    elseif name == "abs" then
        local ap = prof(a, v)
        if ap == nil then return nil end
        if ap.s == 0 then return ap end
        return { s = 1, c = ap.c, mag = ap.mag, cx = ap.cx }
    elseif name == "tanh" then
        local ap = prof(a, v)
        if ap == nil then return nil end
        if mag_class(ap.mag) == 0 then return { s = nil, c = 1, mag = mag_unit(), cx = ap.cx } end
        if ap.s == nil then return { s = nil, c = 1, mag = mag_unit() } end
        return { s = ap.s, c = 1, mag = mag_unit() }
    elseif name == "sinh" or name == "cosh" then
        local ap = prof(a, v)
        if ap == nil then return nil end
        if mag_class(ap.mag) == 0 then return { s = nil, c = 1, mag = mag_unit() } end
        local absmag = { exp = (ap.s == 1 or ap.s == nil) and ap or sp_neg(ap) }
        if absmag.exp.s == nil then return nil end
        local emag = { exp = absmag.exp, a = R.zero, n = R.zero, ll = R.zero }
        if name == "cosh" then return { s = 1, c = 1, mag = emag, cx = ap.cx } end
        if ap.s == nil then return { s = nil, c = 1, mag = emag } end
        return { s = ap.s, c = 1, mag = emag, cx = ap.cx }
    elseif name == "atan" or name == "erf" then
        local ap = prof(a, v)
        if ap == nil then return nil end
        if mag_class(ap.mag) == 0 then return { s = nil, c = 1, mag = mag_unit() } end
        if name == "atan" then
            if ap.s == nil then return { s = nil, c = 1, mag = mag_unit() } end
            return { s = ap.s, c = math.pi / 2, mag = mag_unit() }
        end
        if ap.s == nil then return { s = nil, c = 1, mag = mag_unit() } end
        return { s = ap.s, c = 1, mag = mag_unit() }
    elseif name == "sin" or name == "cos" or name == "tan" then
        local ap = prof(a, v)
        if ap == nil then return nil end
        if mag_class(ap.mag) ~= 0 then return nil end   -- 有界参数的振荡: 有界
        if ap.s == 0 then
            if name == "sin" or name == "tan" then return sp_zero() end
            return sp_one()
        end
        return { s = nil, c = 1, mag = mag_unit(), cx = ap.cx }
    elseif name == "sign" then
        local ap = prof(a, v)
        if ap == nil then return nil end
        if mag_class(ap.mag) == 0 and ap.s ~= 0 then return { s = 1, c = 1, mag = mag_unit() } end
        if ap.s == nil then return { s = nil, c = 1, mag = mag_unit() } end
        return { s = ap.s, c = 1, mag = mag_unit() }
    end
    return nil
end

-- 结构化轮廓求值：把表达式在 t -> 0+ 下的行为抽象为轮廓 { s, c, mag, cx }
--   （符号/系数/量级/复数标记），用于级数无法展开时的渐近主导阶判定
-- @param e 表达式节点
-- @param v 极限变量名
-- @return table|nil 轮廓；无法分析时为 nil
prof = function(e, v)
    local k = e.k
    -- 假设系统: 不依赖极限变量且符号可判定的子表达式直接作为常数轮廓
    if A.active() and k ~= "num" and k ~= "float"
        and not (k == "sym" and (e.name == "pi" or e.name == "e"))
        and not Nd.depends(e, v) then
        local sa = A.sign_of(e)
        if sa ~= nil then
            if sa == 0 then return sp_zero() end
            return { s = sa, c = nil, mag = mag_unit() }
        end
    end
    if k == "num" then
        local s = R.cmp(e.r, R.zero)
        if s == 0 then return sp_zero() end
        return { s = s > 0 and 1 or -1, c = math.abs(R.to_number(e.r)), mag = mag_unit() }
    elseif k == "float" then
        if e.v == 0 then return sp_zero() end
        if e.v ~= e.v then return nil end
        return { s = e.v > 0 and 1 or -1, c = math.abs(e.v), mag = mag_unit() }
    elseif k == "sym" then
        if e.name == v then
            return { s = 1, c = 1, mag = { exp = nil, a = R.one, n = R.zero, ll = R.zero } }
        elseif e.name == "pi" then
            return { s = 1, c = math.pi, mag = mag_unit() }
        elseif e.name == "e" then
            return { s = 1, c = math.exp(1), mag = mag_unit() }
        elseif e.name == "I" then
            return nil
        end
        return { s = nil, c = nil, mag = mag_unit() }
    elseif k == "add" then
        local acc = sp_zero()
        local start, stop = 1, #e.args
        if A.active() then
            -- 分离不依赖 v 的项, 若其符号可由假设判定则合并为常数轮廓
            local const_terms, dep_terms = {}, {}
            for i = 1, #e.args do
                if Nd.depends(e.args[i], v) then dep_terms[#dep_terms + 1] = e.args[i]
                else const_terms[#const_terms + 1] = e.args[i] end
            end
            if #const_terms > 0 and #dep_terms > 0 then
                local okc, cnode = pcall(function() return E.add(const_terms) end)
                local sa = okc and A.sign_of(cnode) or nil
                if sa ~= nil then
                    if sa ~= 0 then
                        acc = { s = sa, c = nil, mag = mag_unit() }
                    end
                    for i = 1, #dep_terms do
                        local p = prof(dep_terms[i], v)
                        if p == nil then return nil end
                        acc = sp_add(acc, p)
                        if acc == nil then return nil end
                    end
                    return acc
                end
            end
        end
        for i = start, stop do
            local p = prof(e.args[i], v)
            if p == nil then return nil end
            acc = sp_add(acc, p)
            if acc == nil then return nil end
        end
        return acc
    elseif k == "mul" then
        local acc = sp_one()
        if A.active() then
            local const_f, dep_f = {}, {}
            for i = 1, #e.args do
                if Nd.depends(e.args[i], v) then dep_f[#dep_f + 1] = e.args[i]
                else const_f[#const_f + 1] = e.args[i] end
            end
            if #const_f > 0 and #dep_f > 0 then
                local okc, cnode = pcall(function() return E.mul(const_f) end)
                local sa = okc and A.sign_of(cnode) or nil
                if sa ~= nil then
                    if sa == 0 then return sp_zero() end
                    acc = { s = sa, c = nil, mag = mag_unit() }
                    for i = 1, #dep_f do
                        local p = prof(dep_f[i], v)
                        if p == nil then return nil end
                        acc = sp_mul(acc, p)
                        if acc == nil then return nil end
                    end
                    return acc
                end
            end
        end
        for i = 1, #e.args do
            local p = prof(e.args[i], v)
            if p == nil then return nil end
            acc = sp_mul(acc, p)
            if acc == nil then return nil end
        end
        return acc
    elseif k == "pow" then
        return prof_pow(e, v)
    elseif k == "call" then
        return prof_call(e, v)
    end
    return nil
end

-- 由结构化分析给出单侧极限结果; 无法判定返回 nil
--   轮廓为 0 或有界（量级与单位同阶）返回 nil 或 0 节点；发散时给出 inf 符号，
--   复数/负底数对数视为定义域外，符号未知标 unsupported
-- @param e2 代换后的表达式节点（变量已换成 t）
-- @param tv 新变量名
-- @return table|nil 单侧结果 { kind = "value"|"inf"|"domain"|"unsupported", ... }
local function struct_side(e2, tv)
    local ok, p = pcall(prof, e2, tv)
    if not ok or p == nil then return nil end
    if p.s == 0 then return { kind = "value", value = E.num(0) } end
    local cls = mag_class(p.mag)
    if cls < 0 then
        -- 趋于 0
        return { kind = "value", value = E.num(0) }
    elseif cls > 0 then
        -- 发散
        if p.cx then return { kind = "domain", reason = "ln_negative" } end
        if p.s == nil then return { kind = "unsupported", reason = "sign_unknown" } end
        return { kind = "inf", sign = p.s }
    end
    -- 有界非零常数: 交给级数
    return nil
end

-- 级数展开返回的定义域类失败原因集合：归为 domain 而非 unsupported
local DOMAIN_REASONS = {
    neg_root = true, ln_negative = true, zero_pow = true, log_recip = true, recip_zero = true,
    ln_zero = true, log_pow = true, ln_log = true,
}

-- 求单侧极限：把变量替换为趋近点 ± t（无穷处为 ±1/t），在 t -> 0+ 做级数展开，
--   按首项（经精度过滤后的可信项）指数判断结果 0 / 有限值 / ±inf；
--   级数失败时尝试结构化渐近分析；精度不足时逐步提高截断阶 T（上限 MAXP）
-- @param e 表达式节点
-- @param v 极限变量名
-- @param pnode 趋近点节点
-- @param sign 1 表示右侧(+)，-1 表示左侧(-)
-- @param isinf 趋近点是否为无穷
-- @return table 单侧结果 { kind = "value"|"inf"|"dne"|"domain"|"unsupported"|"inf_unknown", ... }
local function side_limit(e, v, pnode, sign, isinf)
    local SE = require("cas.series")
    local tv = "__t"
    local used = Nd.free_symbols(e)
    while used[tv] do tv = tv .. "_" end
    local t = E.sym(tv)
    local repl
    if isinf then
        repl = E.div(E.num(pnode.s), t)
    else
        repl = (sign > 0) and E.add(pnode, t) or E.sub(pnode, t)
    end
    local ok, e2 = pcall(function() return E.simplify(Nd.subs_raw(e, { [v] = repl })) end)
    if not ok then return { kind = "unsupported", reason = "subs" } end
    local T = 3
    local MAXP = 40
    local last_reason = nil
    for _ = 1, 7 do
        local terms, P = SE.series_terms(e2, tv, T)
        if terms == nil then
            local reason = P
            local struct_ok = (type(reason) == "table" and reason.kind == "inf")
                or reason == "ln_negative"
                or (type(reason) == "string" and reason:sub(1, 6) == "unsupported")
            if struct_ok then
                local sr = struct_side(e2, tv)
                if sr ~= nil then
                    if sr.kind ~= "unsupported" or sr.reason == "sign_unknown" then
                        return sr
                    end
                end
            end
            if type(reason) == "table" and reason.kind == "inf" then
                return { kind = "inf", sign = reason.sign }
            end
            if reason == "oscillate" then return { kind = "dne" } end
            if type(reason) == "string" and (DOMAIN_REASONS[reason] or reason:sub(1, 8) == "domain:") then
                return { kind = "domain", reason = reason }
            end
            return { kind = "unsupported", reason = tostring(reason) }
        end
        local trust = {}
        for _, tt in ipairs(terms) do
            if R.cmp(tt.e, P) < 0 then trust[#trust + 1] = tt end
        end
        if #trust == 0 then
            if R.cmp(P, R.rat(MAXP, 1)) >= 0 or T >= MAXP then
                return { kind = "value", value = E.num(0) }
            end
            T = T + math.max(2, math.floor(T / 2))
            if T > MAXP then T = MAXP end
        else
            local t0 = trust[1]
            local e0 = t0.e
            local s = sign_of_coeff(t0.c)
            if R.cmp(e0, RZERO) > 0 then
                return { kind = "value", value = E.num(0) }
            elseif R.cmp(e0, RZERO) == 0 then
                if t0.l == 0 then
                    return { kind = "value", value = t0.c }
                end
                if s == nil then
                    local sr = struct_side(e2, tv)
                    if sr ~= nil then return sr end
                    return { kind = "unsupported", reason = "sign_unknown" }
                end
                if t0.l % 2 == 1 then s = -s end
                return { kind = "inf", sign = s }
            else
                -- t^e0 -> +inf (t->0+); ln^l 符号 (-1)^l
                if s == nil then
                    local sr = struct_side(e2, tv)
                    if sr ~= nil then return sr end
                    return { kind = "unsupported", reason = "sign_unknown" }
                end
                if t0.l % 2 == 1 then s = -s end
                return { kind = "inf", sign = s }
            end
        end
    end
    return { kind = "unsupported", reason = "maxprec" }
end

-- 双侧合并: 返回结果节点, 或 nil + reason("undefined"/"unsupported")
--   任一侧 unsupported 整体 unsupported；dne/domain 矛盾/无穷符号不一致为 undefined；
--   两侧值相等（或数值误差内接近）才接受
-- @param sr 右侧结果
-- @param sl 左侧结果
-- @return table|nil, string|nil 合并后的结果节点，或 nil 与原因
local function combine_sides(sr, sl)
    local kr, kl = sr.kind, sl.kind
    if kr == "unsupported" or kl == "unsupported" then return nil, "unsupported" end
    if kr == "dne" or kl == "dne" then return nil, "undefined" end
    if kr == "domain" and kl == "domain" then return nil, "undefined" end
    if kr == "domain" then
        if kl == "value" then return sl.value end
        return nil, "undefined"
    end
    if kl == "domain" then
        if kr == "value" then return sr.value end
        return nil, "undefined"
    end
    if kr == "inf_unknown" or kl == "inf_unknown" then return nil, "undefined" end
    if kr == "value" and kl == "value" then
        local a = E.simplify(sr.value)
        local b = E.simplify(sl.value)
        if E.equals(a, b) then return a end
        -- 数值上非常接近?
        local ok1, va = pcall(ev, a, {})
        local ok2, vb = pcall(ev, b, {})
        if ok1 and ok2 and type(va) == "number" and type(vb) == "number" and va == va and vb == vb
            and math.abs(va - vb) < 1e-12 * (1 + math.abs(va)) then
            return a
        end
        return nil, "undefined"
    end
    if kr == "inf" and kl == "inf" then
        if sr.sign == sl.sign then return E.inf(sr.sign) end
        return nil, "undefined"
    end
    return nil, "undefined"
end

-- 级数法求极限：按方向求单侧或双侧结果并合并；无穷远处只有一个方向（t -> 0+）
-- @param e 表达式节点
-- @param v 极限变量名
-- @param pnode 趋近点节点
-- @param dir 方向 "both" / "left" / "right"
-- @param isinf 趋近点是否为无穷
-- @return table|nil, string|nil 结果节点（undefined 节点表示不存在），或 nil 与原因
local function series_limit(e, v, pnode, dir, isinf)
    local sides
    if isinf then
        sides = { "+" }   -- 只有一个方向 (t->0+)
    elseif dir == "both" then
        sides = { "+", "-" }
    elseif dir == "left" then
        sides = { "-" }
    else
        sides = { "+" }
    end
    if #sides == 1 then
        local s = sides[1]
        local r = side_limit(e, v, pnode, s == "+" and 1 or -1, isinf)
        if r.kind == "value" then return r.value end
        if r.kind == "inf" then return E.inf(r.sign) end
        if r.kind == "dne" or r.kind == "domain" or r.kind == "inf_unknown" then return E.call("undefined") end
        return nil, "unsupported"
    end
    local sr = side_limit(e, v, pnode, 1, false)
    local sl = side_limit(e, v, pnode, -1, false)
    local val, why = combine_sides(sr, sl)
    if val ~= nil then return val end
    if why == "undefined" then return E.call("undefined") end
    return nil, "unsupported"
end

------------------------------------------------------------------------------
-- 洛必达回退
------------------------------------------------------------------------------

-- 把表达式拆成分子与分母：负指数幂移入分母，mul 因子递归展开；无分母时返回 e, nil
-- @param e 表达式节点
-- @return table, table|nil 分子节点与分母节点（无分母时为 nil）
local function split_frac(e)
    local numf, denf = {}, {}
    -- 收集因子：负指数幂放进 denf（指数取正），其余放进 numf
    local function push(f)
        if f.k == "pow" and f.e.k == "num" then
            if R.cmp(f.e.r, RZERO) < 0 then
                denf[#denf + 1] = E.pow(f.b, E.num(R.neg(f.e.r)))
            else
                numf[#numf + 1] = f
            end
        elseif f.k == "mul" then
            for _, g in ipairs(f.args) do push(g) end
        else
            numf[#numf + 1] = f
        end
    end
    if e.k == "mul" then
        for _, g in ipairs(e.args) do push(g) end
    elseif e.k == "pow" and e.e.k == "num" and R.cmp(e.e.r, RZERO) < 0 then
        denf[1] = E.pow(e.b, E.num(R.neg(e.e.r)))
    else
        return e, nil
    end
    if #denf == 0 then return e, nil end
    local nn = (#numf == 0) and E.num(1) or ((#numf == 1) and numf[1] or E.mul(numf))
    local dd = (#denf == 1) and denf[1] or E.mul(denf)
    return nn, dd
end

-- 洛必达回退：仅当 0/0 或 inf/inf 型时对分子分母分别求导再递归求极限（最多 4 层）
--   依赖可选模块 cas.diff，不存在时返回 nil
-- @param e 表达式节点
-- @param v 极限变量名
-- @param pnode 趋近点节点
-- @param dir 方向
-- @param depth 当前递归深度
-- @return table|nil 极限结果节点；不适用或失败时为 nil
local function try_lhopital(e, v, pnode, dir, depth)
    if depth > 4 then return nil end
    if pnode.k == "inf" then return nil end
    local okd, D = pcall(require, "cas.diff")
    if not (okd and type(D) == "table" and type(D.diff) == "function") then return nil end
    local num, den = split_frac(e)
    if not den then return nil end
    -- 在点 pnode 处试代入，判断是 0、inf 还是其他（求值失败记为 unknown）
    local function probe(x)
        local ok, val = pcall(function() return E.simplify(E.subs(x, v, pnode)) end)
        if not ok then return "unknown" end
        if is_zero_node(val) then return "zero" end
        if val.k == "inf" then return "inf" end
        return "other"
    end
    local pn, pd = probe(num), probe(den)
    if not ((pn == "zero" and pd == "zero") or (pn == "inf" and pd == "inf")) then return nil end
    local ok1, dn = pcall(D.diff, num, v)
    if not ok1 then return nil end
    local ok2, dd = pcall(D.diff, den, v)
    if not ok2 then return nil end
    local ok3, q = pcall(function() return E.simplify(E.div(E.simplify(dn), E.simplify(dd))) end)
    if not ok3 then return nil end
    local res = M.limit(q, v, pnode, { dir = dir, _depth = depth + 1 })
    if type(res) ~= "table" or res.k == "limit" or has_bad(res) then return nil end
    return res
end

------------------------------------------------------------------------------
-- 公开入口
------------------------------------------------------------------------------

-- 求极限（模块主入口）：有限点先直接代入（带数值校验），否则走级数法；
--   级数法不支持时尝试洛必达回退，最后退回节点层的 Nd.limit 构造未求值结果
-- @param e 表达式节点
-- @param var 极限变量（字符串或符号节点）
-- @param point 趋近点（数字、字符串或节点，可为 infinity）
-- @param opts 选项表 { dir = "both"|"left"|"right", _depth = 内部递归深度 }
-- @return table 极限结果节点（undefined 节点表示极限不存在）
function M.limit(e, var, point, opts)
    opts = opts or {}
    local dir = opts.dir or "both"
    local v = varname(var)
    local pnode = normalize_point(point)
    local isinf = (pnode.k == "inf")
    if not isinf then
        local dv = try_direct(e, v, pnode)
        if dv ~= nil then return postprocess(dv) end
    end
    local res, why = series_limit(e, v, pnode, dir, isinf)
    if res ~= nil then return postprocess(res) end
    local depth = opts._depth or 0
    if why == "unsupported" or why == nil then
        local lh = try_lhopital(e, v, pnode, dir, depth)
        if lh ~= nil then return lh end
    end
    return Nd.limit(e, v, pnode, dir)
end

-- 导出浮点求值器（供其他模块做数值校验）
M.ev = ev

return M
