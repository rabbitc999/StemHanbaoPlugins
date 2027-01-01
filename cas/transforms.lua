-- cas.transforms: 积分变换（Laplace / Fourier / Z）与卷积、傅里叶级数
--
-- 导出函数（所有返回值为 AST 节点；无法求值时返回同名 call 节点，如
-- laplace(<expr>, t, s)，不会静默给出错误结果）:
--   laplace(expr, t, s)                    单边拉普拉斯 L{f(t)}(s) = ∫_0^∞ f(t) e^{-s t} dt
--   inverse_laplace(expr, s, t)            反拉普拉斯（有理函数部分分式 / 线性因子 / 二次因子 / 移位）
--   fourier(expr, t, w)                    连续傅里叶变换 ∫_{-∞}^{∞} f(t) e^{-I w t} dt
--   inverse_fourier(expr, w, t)            逆傅里叶变换 (1/(2*pi)) ∫ F(w) e^{I w t} dw
--   z_transform(expr, n, z)                单边 Z 变换 Σ_{n>=0} f(n) z^{-n}
--   convolve(f, g, x)                      单边卷积 (f*g)(x) = ∫_0^x f(u) g(x-u) du
--   fourier_series(expr, x, period, order) 周期函数在 [-period/2, period/2] 上的三角 Fourier 级数
--                                          截断到 order 次谐波: a0/2 + Σ_{k=1..order} (a_k cos(2πkx/period) + b_k sin(...))
--                                          支持 sign(sin/cos), abs(sin/cos) 等标准方波/整流波形
--   conditions_of(value)                   取回变换结果上的条件列表（非 conditional 节点返回 {}）
--
-- 约定:
--   * 变量参数可为字符串 "x" 或符号节点 E.sym("x")。period/order 中 order 为整数谐波数。
--   * 只返回表达式本身；参考实现中的收敛域 region(...) 与条件 premises 不在返回值中
--     （不做假设系统；如 L{exp(a t)} = 1/(s-a) 隐含 Re(s)>Re(a)）。
--   * 拉普拉斯支持: 线性、多项式、t^a、t^a*ln(t)、exp(线性)、sin/cos/sinh/cosh(线性参数)、
--     指数移位定理、多项式×初等函数（P(-d/ds) 公式）。
--   * 反拉普拉斯支持: 有理函数（含符号参数）部分分式；线性和二次因子及重根；
--     exp(线性 in s) 延迟/超前定理（见下）。
--   * Fourier 支持: 线性、高斯 exp(-a t^2) (a>0)、双边指数 exp(-a|t|) (a>0)、
--     冲激 delta、常数、sign、heaviside、erf/erfc、多项式×{高斯/双边指数/erf}
--     （F{P(t)g} = P(I d/dw)G）；逆变换额外支持 Lorentzian 1/(a^2+w^2) 及常数倍、
--     常数(->delta)、delta(->指数)、1/w 与 exp(-b w^2)/w (->erf)、指数平移。
--     其他返回未求值。
--   * Z 变换采用 z^{-1} 约定: Z{a^n}=z/(z-a), Z{1}=z/(z-1), Z{n}=z/(z-1)^2,
--     Z{n^k a^n} 用 Eulerian 多项式 A_k(a/z)/(1-a/z)^{k+1} 计算；支持 exp(a n) 与多项式因子。
--     Z{a^n sin(b n + c)}、Z{a^n cos(b n + c)} 及多项式因子（n -> -z d/dz）；
--     离散阶跃/符号/斜坡/冲激/piecewise 见下。
--   * fourier_series 计算 a_k=(2/T)∫ f cos(2πkx/T), b_k=(2/T)∫ f sin(...), a0/2=(1/T)∫ f；
--     积分依赖 cas.integrate 的定积分能力。常数函数的投影即其自身。
--     特判波形: sign(sin/cos), abs(sin/cos), heaviside(sin/cos) (step 同义)。
--   * convolve 使用单边卷积定义（与 Laplace 卷积定理一致），通过
--     inverse_laplace(L{f} L{g}) 实现；也支持多项式/指数/三角及其组合，
--     以及 heaviside/step/dirac_delta 因子。
--
-- 扩展支持 (heaviside / delta / piecewise / sign / ramp / erf 等):
--   * heaviside(t)/step(t): 单位阶跃, 约定 H(0)=1 (右连续)；H(t<0)=0。
--     Laplace: H(t-a) -> exp(-a s)/s; H(a-t) (a>0) -> (1-exp(-a s))/s;
--       H(-t) 在 [0,∞) 上几乎处处为 0 -> 0; 符号参数 a 按 a>0 约定。
--     Fourier (分布意义): H(t-a) -> pi*delta(w)+exp(-I a w)/(I w);
--       H(a-t) -> pi*delta(w)-exp(-I a w)/(I w)；H(t)*exp(p t+q) (p<0) -> 单边指数。
--     Z: H(n) -> z/(z-1); H(n-a) -> z^{1-a}/(z-1) (a 按非负整数约定);
--       H(a-n) 等由整数区间求和给出; 支持与多项式/指数/三角/H 的乘积。
--   * dirac_delta(t)/delta(t): Dirac delta (Fourier 双边, Laplace 单边);
--     Laplace: delta(t) -> 1, delta(t-a) -> exp(-a s) (a<0 数值时在 t>=0 无支撑 -> 0);
--       delta(t-a)*g(t) -> g(a) exp(-a s); delta(a t+b) 缩放按 1/|a| 处理。
--     Fourier: delta(t-a) -> exp(-I w a); 逆变换 delta(w-r) -> exp(I r t)/(2 pi)。
--     Z: delta(n) 按 Kronecker 序列 delta_{n,0}=1; delta(n-a) -> z^{-a} (a>=0),
--       a<0 或非整数常数为 0; 仅支持斜率 ±1 的参数。
--   * sign(t): sign(0)=0。Laplace: sign(t) -> 1/s, sign(t-a) -> (2 exp(-a s)-1)/s;
--     Fourier: sign(t) -> 2/(I w) = -2 I/w, sign(t-a) -> 2 exp(-I a w)/(I w)。
--     Z: sign(n) -> 1/(z-1) (离散 sign(0)=0 由整数区间/补点自动给出)。
--   * ramp(t)=max(0,t), max(0,u) 与 max(u,0) 等价于 ramp(u); 也识别 abs(u)。
--     ramp(t) 的 Laplace 为 1/s^2, Z 为 z/(z-1)^2。
--   * piecewise(v1,c1,v2,c2,...,[default]): 交替的 值/条件 对, 末尾可选默认值
--     (缺省默认值为 0)。条件为 t 的线性关系 (<,<=,>,>=,=,!=), 支持 AST 层的
--     logic "and"/"or" 组合；连续变换按各分支“先到先得”划分区间后再积分
--     （Laplace 用延迟定理 e^{-lo s}L{g(t+lo)} 逐段计算; Fourier 的 piecewise/heaviside
--     组合一般不对应可积函数，除上列分布表项外保持未求值）。
--     注意: 当前 cas 解析器把 `a and b` 解析为函数调用形式, 文本输入时请把每个
--     条件写成单一关系式, 或用嵌套/有序分支与默认值表达分段。
--     Z 版本在整数格点上按 [nlo,nhi] 区间求和（区间端点自动按闭/开取整）。
--   * erf(t)/erfc(t): Laplace L{erf(a t)} = (1/s) exp(s^2/(4a^2)) erfc(s/(2a)),
--     L{erfc(a t)} = (1/s) (1 - exp(s^2/(4a^2)) erfc(s/(2a))) (a>0, 符号 a 按正约定;
--     a<0 用 erf(-x)=-erf(x), erfc(-x)=2-erfc(x) 归约); 支持多项式因子
--     t^k*erf(a t) 由 -d/ds 生成。Fourier F{erf(a t)} = 2 exp(-w^2/(4a^2))/(I w)。
--     erf 的反 Laplace / Z 变换未支持（返回未求值）。
--   * 反 Laplace 延迟/超前: exp(-sigma s) F(s) -> f(t-sigma)*H(t-sigma) (sigma>0);
--     F=常数时为冲激 c*delta(t-sigma); 数值 sigma<0 时为超前 f(t+|sigma|);
--     符号 sigma 按 sigma>0 约定。延迟与原部分分式可同时出现于和式中的不同项。
--   * 无法判定/不支持的输入一律保持同名未求值 call（例如 heaviside(a*t) 斜率符号
--     未知、fourier(1/(1+t^2))、inverse_laplace(exp(-s)*cos(2s)/(s^2+4)) 等）。

------------------------------------------------------------------------------
-- 模块依赖与基础工具
------------------------------------------------------------------------------
local E = require("cas.expr")
local Nd = require("cas.node")
local N = require("cas.numbers")
local R = N.R
local S = require("cas.simplify")
-- 内部统一使用 raw simplify，避免公共 simp 的条件包装污染默认输出；
-- 变换自身的条件由 opts.conditions 显式收集与包装。
local simp = S.simplify

-- 剥离外层 `conditional(值, 条件...)` 包装，只取裸值（条件信息不在变换内部使用）。
-- @param e 节点
-- @return 去掉条件包装并化简后的节点
local function unwrap_conditional(e)
    local guard = 0
    while type(e) == "table" and e.k == "call" and e.name == "conditional" and #e.args >= 1 and guard < 16 do
        e = simp(e.args[1])
        guard = guard + 1
    end
    return e
end

local M = {}

-- 取变量名（字符串或符号节点 -> 字符串），其他类型直接抛错。
-- @param v 变量名，字符串或 sym 节点
-- @return 变量名字符串
local function varname(v)
    if type(v) == "string" then return v end
    if type(v) == "table" and v.k == "sym" then return v.name end
    error("transforms: variable must be a string or symbol node", 2)
end

-- 把外部输入归一化为节点：字符串解析、数字转节点、节点原样返回。
-- @param x 字符串、数字或节点
-- @return 节点
local function to_node(x)
    if type(x) == "string" then return E.parse(x) end
    if type(x) == "number" then return E.num(x) end
    return x
end

local ZERO = E.num(0)
local ONE = E.num(1)

-- 判断节点是否为零（节点 -> 布尔）
local function is_zero(e)
    if e == nil then return false end
    if e.k == "num" then return R.is_zero(e.r) end
    if e.k == "float" then return e.v == 0 end
    return false
end
-- 判断节点是否为数值 1（节点 -> 布尔）
local function is_one(e) return e.k == "num" and R.is_one(e.r) end

-- 判断表达式是否含指定变量（节点, 变量名 -> 布尔）
local function depends(e, name) return Nd.depends(e, name) end

-- 构造未求值的同名调用节点，用于无法变换时原样返回。
-- @param name 函数名（字符串）
-- @param ... 调用参数，字符串会自动转成符号节点
-- @return call 节点
local function uneval(name, ...)
    local args = { ... }
    for i = 1, #args do
        if type(args[i]) == "string" then args[i] = E.sym(args[i]) end
    end
    return Nd.call_raw(name, args)
end

-- 把节点列表相加，跳过零项并按数量退化为 0、单项或求和。
-- @param list 节点数组
-- @return 求和节点；空列表或全为零时返回 0
local function sum_nodes(list)
    local t = {}
    for i = 1, #list do
        if not is_zero(list[i]) then t[#t + 1] = list[i] end
    end
    if #t == 0 then return ZERO end
    if #t == 1 then return t[1] end
    return E.add(t)
end

-- 提取节点的整数值（节点 -> Lua 整数或 nil）
local function int_value(e)
    if type(e) ~= "table" then return nil end
    if e.k == "num" and R.is_int(e.r) then return N.I.to_int(R.num(e.r)) end
    if e.k == "float" then return math.tointeger(e.v) end
    return nil
end

-- 判定表达式的符号：数值直接比较，乘积逐项相乘，偶次幂非零视为正，exp/abs 等已知恒正。
-- @param e 节点
-- @return 1（正）/ -1（负）/ 0（零）/ nil（未知）
local function sign_of(e)
    if e == nil then return nil end
    if e.k == "num" then
        local c = R.cmp(e.r, R.zero)
        if c == 0 then return 0 end
        return c > 0 and 1 or -1
    end
    if e.k == "float" then
        if e.v == 0 then return 0 end
        return e.v > 0 and 1 or -1
    end
    if e.k == "mul" then
        local s = 1
        for i = 1, #e.args do
            local si = sign_of(e.args[i])
            if si == nil then return nil end
            if si == 0 then return 0 end
            s = s * si
        end
        return s
    end
    if e.k == "pow" then
        local sb = sign_of(e.b)
        local ex = int_value(e.e)
        if sb == nil then
            -- 偶次幂(非零) 视为正
            if ex and ex % 2 == 0 then return 1 end
            return nil
        end
        if sb == 0 then
            if ex and ex > 0 then return 0 end
            return nil
        end
        if ex and ex % 2 == 0 then return 1 end
        return sb
    end
    if e.k == "sym" then
        if e.name == "pi" or e.name == "e" or e.name == "phi" then return 1 end
        return nil
    end
    if e.k == "call" then
        if e.name == "exp" then return 1 end
        if e.name == "abs" then
            local s = sign_of(e.args[1])
            if s == 0 then return 0 end
            return 1
        end
        if e.name == "sqrt" then
            local s = sign_of(e.args[1])
            if s == 0 then return 0 end
            if s == 1 then return 1 end
            return nil
        end
    end
    return nil
end

-- 判断表达式是否为正：先看 sign_of，符号未知时退回数值求值。
-- @param e 节点
-- @return 布尔
local function is_positive(e)
    local s = sign_of(e)
    if s ~= nil then return s > 0 end
    -- 尝试数值求值
    local ok, v = pcall(function() return require("cas.numeric").evaluate_number(e) end)
    if ok and type(v) == "number" and v == v then return v > 0 end
    return false
end

------------------------------------------------------------------------------
-- 条件收集 (opts.conditions): 各变换在计算过程中把充分条件记录到 active_conds,
-- 顶层仅在 opts.conditions 为真时包装为 conditional(value, cond...)。
-- 默认 (无 opts) 不收集、不包装, 输出与旧版完全一致。
------------------------------------------------------------------------------
local active_conds = nil
-- 当前是否处于条件收集模式（无参 -> 布尔）
local function cond_mode() return active_conds ~= nil end
-- 在条件模式下记录谓词 `pred(arg)`，按节点 key 去重；非条件模式直接忽略。
-- @param pred 谓词名（字符串）
-- @param arg 谓词参数节点
-- @return 无
local function add_cond(pred, arg)
    if not active_conds or arg == nil then return end
    local c = Nd.call_raw(pred, { simp(arg) })
    local k = Nd.key(c)
    for i = 1, #active_conds do
        if Nd.key(active_conds[i]) == k then return end
    end
    active_conds[#active_conds + 1] = c
end

-- 判断 arg 是否为正，必要时记录 `positive(arg)` 假设。
-- 已知正为 true，已知非正或为零为 false；符号未知且在条件模式下记录条件并视为 true。
-- @param arg 节点，可为 nil
-- @return 布尔
local function assume_positive(arg)
    if arg == nil then return false end
    local s = sign_of(arg)
    if s == 1 then return true end
    if s ~= nil then return false end
    if cond_mode() then add_cond("positive", arg); return true end
    return false
end

-- 变换统一入口：运行 fn，并在 opts.conditions 为真时收集条件、包装为 conditional。
-- @param opts 选项表，可为 nil；opts.conditions 为真时启用条件收集
-- @param fn 无参函数，返回结果节点或 nil
-- @return 成功标志（布尔）, 结果节点（失败时为 nil）
local function run_transform(opts, fn)
    local want = type(opts) == "table" and opts.conditions and true or false
    if not want then
        local ok, res = pcall(fn)
        if ok and res then return true, simp(res) end
        return false
    end
    local prev = active_conds
    local conds = {}
    active_conds = conds
    local ok, res = pcall(fn)
    active_conds = prev
    if not (ok and res) then return false end
    local out = simp(res)
    if #conds > 0 then
        local A = require("cas.assumptions")
        out = A.conditional(out, conds)
    end
    return true, out
end

-- 把 mark 之后记录的关于 tname 的条件平移 u = t - delta，供延迟/超前定理使用。
-- @param mark 起始下标（从 1 开始，nil 表示不处理）
-- @param tname 变量名
-- @param delta 平移量节点
-- @return 无（原地改写条件列表）
local function shift_conds_since(mark, tname, delta)
    if not active_conds or not mark or is_zero(delta) then return end
    local tvar = E.sym(tname)
    for i = mark, #active_conds do
        local c = active_conds[i]
        if c.k == "call" and #c.args == 1 then
            local pred = c.name
            local arg = c.args[1]
            if depends(arg, tname) then
                local shifted = simp(E.subs(arg, tname, E.sub(E.sym(tname), delta)))
                active_conds[i] = Nd.call_raw(pred, { shifted })
            end
        end
    end
end

------------------------------------------------------------------------------
-- 线性 (affine) 拆分: e = slope*t + offset, 要求 slope/offset 与 t 无关
------------------------------------------------------------------------------
-- 把 e 拆成关于 t 的线性式 slope*t + offset，slope 与 offset 均不含 t。
-- @param e 节点
-- @param t 变量名
-- @return slope 节点, offset 节点；非线性时返回 nil
local function affine_in(e, t)
    if not depends(e, t) then return ZERO, simp(e) end
    if e.k == "sym" and e.name == t then return ONE, ZERO end
    if e.k == "add" then
        local a, b = ZERO, ZERO
        for i = 1, #e.args do
            local ai, bi = affine_in(e.args[i], t)
            if not ai then return nil end
            a = E.add(a, ai); b = E.add(b, bi)
        end
        return simp(a), simp(b)
    end
    if e.k == "mul" then
        local a, b = ZERO, ONE
        for i = 1, #e.args do
            local ai, bi = affine_in(e.args[i], t)
            if not ai then return nil end
            -- (a t+b)(ai t+bi)
            local quad = simp(E.mul(a, ai))
            if not is_zero(quad) then return nil end
            local na = E.add(E.mul(a, bi), E.mul(b, ai))
            local nb = E.mul(b, bi)
            a, b = na, nb
        end
        return simp(a), simp(b)
    end
    if e.k == "pow" then
        -- 仅处理 (affine)^0 / (affine)^1 / 常底数
        if not depends(e.b, t) then
            if depends(e.e, t) then return nil end
            return ZERO, simp(e)
        end
        local ex = int_value(e.e)
        if ex == 0 then return ZERO, ONE end
        if ex == 1 then return affine_in(e.b, t) end
        return nil
    end
    -- 其余依赖 t 的结构 (function call, 非整数幂等) 不是 affine
    return nil
end

------------------------------------------------------------------------------
-- 关于单变量 t 的多项式 (非负整数幂)，系数为任意节点表达式
------------------------------------------------------------------------------
-- 去掉系数表尾部的高次零项（系数数组 -> 系数数组）
local function poly_trim(p)
    while #p > 0 and is_zero(p[#p]) do p[#p] = nil end
    return p
end
-- 多项式加法，按系数表逐项相加（系数数组, 系数数组 -> 系数数组）
local function poly_add(p, q)
    local n = math.max(#p, #q)
    local r = {}
    for i = 1, n do
        local a, b = p[i] or ZERO, q[i] or ZERO
        r[i] = E.add(a, b)
    end
    return poly_trim(r)
end
-- 多项式数乘（系数数组, 系数节点 -> 系数数组）
local function poly_scale(p, c)
    if is_zero(c) then return {} end
    local r = {}
    for i = 1, #p do
        if is_zero(p[i]) then r[i] = ZERO else r[i] = E.mul(p[i], c) end
    end
    return poly_trim(r)
end
-- 多项式乘法（系数数组, 系数数组 -> 系数数组）
local function poly_mul(p, q)
    if #p == 0 or #q == 0 then return {} end
    local r = {}
    for i = 1, #p + #q - 1 do r[i] = ZERO end
    for i = 1, #p do
        if not is_zero(p[i]) then
            for j = 1, #q do
                if not is_zero(q[j]) then
                    r[i + j - 1] = E.add(r[i + j - 1], E.mul(p[i], q[j]))
                end
            end
        end
    end
    return poly_trim(r)
end
-- 多项式非负整数次幂，二进制快速幂（系数数组, 整数 -> 系数数组）
local function poly_pow(p, n)
    local r = { ONE }
    local b = p
    while n > 0 do
        if n % 2 == 1 then r = poly_mul(r, b) end
        n = n // 2
        if n > 0 then b = poly_mul(b, b) end
    end
    return r
end

local poly_coeffs_nodes

-- 把关于 t 的多项式展开为系数表（下标 i 对应 t^(i-1)），系数可以是任意表达式。
-- @param e 节点
-- @param t 变量名
-- @return 系数数组；不是多项式时返回 nil
function poly_coeffs_nodes(e, t)
    if not depends(e, t) then return { simp(e) } end
    if e.k == "sym" and e.name == t then return { ZERO, ONE } end
    if e.k == "add" then
        local r = {}
        for i = 1, #e.args do
            local pi = poly_coeffs_nodes(e.args[i], t)
            if not pi then return nil end
            r = poly_add(r, pi)
        end
        return r
    end
    if e.k == "mul" then
        local r = { ONE }
        for i = 1, #e.args do
            local pi = poly_coeffs_nodes(e.args[i], t)
            if not pi then return nil end
            r = poly_mul(r, pi)
        end
        return r
    end
    if e.k == "pow" then
        if not depends(e.b, t) then
            if depends(e.e, t) then return nil end
            return { simp(e) }
        end
        local ex = int_value(e.e)
        if not ex or ex < 0 then return nil end
        local p = poly_coeffs_nodes(e.b, t)
        if not p then return nil end
        if ex == 0 then return { ONE } end
        return poly_pow(p, ex)
    end
    return nil
end

------------------------------------------------------------------------------
-- 扩展基础: 常量比较、区间集合、分段表示
--   heaviside(u)/step(u) 单位阶跃 (约定 H(0)=1，右连续)
--   dirac_delta(u)/delta(u) Dirac delta (在 Z 变换中按 Kronecker 序列约定)
--   sign(u) 符号函数 (sign(0)=0)；ramp(u)=max(0,u)
--   piecewise(v1,c1,v2,c2,...,[default]) 交替的 值/条件 对，末尾可选默认值
--   erf/erfc 误差函数
-- 区间端点用节点表示，Nd.inf(-1)/Nd.inf(1) 表示 ±∞；lc/hc 为闭区间标志。
------------------------------------------------------------------------------
local PI_NODE = E.sym("pi")
local I_NODE = E.sym("I")
local NEG_INF_NODE = Nd.inf(-1)
local POS_INF_NODE = Nd.inf(1)

-- 尝试把节点转成 Lua 数值（数与浮点直接取，其余走数值求值）。
-- @param e 节点，可为 nil
-- @return Lua 数值；无法数值化时返回 nil
local function numval(e)
    if e == nil then return nil end
    if e.k == "num" then return R.to_number(e.r) end
    if e.k == "float" then return e.v end
    local ok, v = pcall(function() return require("cas.numeric").evaluate_number(e) end)
    if ok and type(v) == "number" and v == v then return v end
    return nil
end

-- 比较两个常量节点（支持 ±inf），数值比较带相对容差。
-- @param a 节点
-- @param b 节点
-- @return -1 / 0 / 1；无法判定返回 nil
local function cmp_const(a, b)
    if a.k == "inf" or b.k == "inf" then
        local sa = (a.k == "inf") and (a.s > 0 and 1 or -1) or 0
        local sb = (b.k == "inf") and (b.s > 0 and 1 or -1) or 0
        if sa ~= 0 and sb ~= 0 then
            if sa == sb then return 0 end
            return sa < sb and -1 or 1
        end
        if sa ~= 0 then return sa == -1 and -1 or 1 end
        return sb == -1 and 1 or -1
    end
    local x, y = numval(a), numval(b)
    if x and y then
        local scale = math.max(1, math.abs(x), math.abs(y))
        if math.abs(x - y) <= 1e-12 * scale then return 0 end
        return x < y and -1 or 1
    end
    local d = simp(E.sub(a, b))
    local s = sign_of(d)
    if s then return s end
    return nil
end

-- 全集区间 (-∞, +∞)（无参 -> 区间数组）
local function iv_all()
    return { { lo = NEG_INF_NODE, hi = POS_INF_NODE, lc = false, hc = false } }
end

-- 单点闭区间 [p, p]（端点节点 -> 区间数组）
local function iv_point(p)
    return { { lo = p, hi = p, lc = true, hc = true } }
end

-- 构造有界区间并检查非空。
-- @param lo 下端点节点
-- @param hi 上端点节点
-- @param lc 下端是否闭合（布尔）
-- @param hc 上端是否闭合（布尔）
-- @return 区间数组；空集返回 {}，端点不可比较返回 nil
local function iv_bounded(lo, hi, lc, hc)
    local c = cmp_const(lo, hi)
    if not c then return nil end
    if c > 0 then return {} end
    if c == 0 and not (lc and hc) then return {} end
    return { { lo = lo, hi = hi, lc = lc, hc = hc } }
end

-- 求两个单区间的交集。
-- @param a 区间 { lo, hi, lc, hc }
-- @param b 区间 { lo, hi, lc, hc }
-- @return 交集区间或 nil（空集）；端点不可比较时返回 nil, "unknown"
local function iv_pair_intersect(a, b)
    local cl = cmp_const(a.lo, b.lo)
    local ch = cmp_const(a.hi, b.hi)
    if not cl or not ch then return nil, "unknown" end
    local lo, lc, hi, hc
    if cl > 0 then lo, lc = a.lo, a.lc
    elseif cl < 0 then lo, lc = b.lo, b.lc
    else lo, lc = a.lo, (a.lc and b.lc) end
    if ch < 0 then hi, hc = a.hi, a.hc
    elseif ch > 0 then hi, hc = b.hi, b.hc
    else hi, hc = a.hi, (a.hc and b.hc) end
    local ce = cmp_const(lo, hi)
    if not ce then return nil, "unknown" end
    if ce > 0 then return nil end
    if ce == 0 and not (lc and hc) then return nil end
    return { lo = lo, hi = hi, lc = lc, hc = hc }
end

-- 求两个区间集合的交集（两两单区间求交）。
-- @param A 区间数组
-- @param B 区间数组
-- @return 区间数组；任一方为 nil 或不可判定返回 nil
local function iv_intersect(A, B)
    if A == nil or B == nil then return nil end
    local out = {}
    for i = 1, #A do
        for j = 1, #B do
            local r, err = iv_pair_intersect(A[i], B[j])
            if err then return nil end
            if r then out[#out + 1] = r end
        end
    end
    return out
end

-- 求两个区间集合的并集：按左端点插入排序，再合并重叠或端点相接的区间。
-- @param A 区间数组
-- @param B 区间数组
-- @return 排序且已合并的区间数组；不可判定返回 nil
local function iv_union(A, B)
    if A == nil or B == nil then return nil end
    local all = {}
    for i = 1, #A do all[#all + 1] = A[i] end
    for i = 1, #B do all[#all + 1] = B[i] end
    -- 插入排序 (比较端点 lo)
    for i = 2, #all do
        local x = all[i]
        local j = i - 1
        while j >= 1 do
            local c = cmp_const(all[j].lo, x.lo)
            if not c then return nil end
            if c <= 0 then break end
            all[j + 1] = all[j]
            j = j - 1
        end
        all[j + 1] = x
    end
    local out = {}
    for i = 1, #all do
        local iv = all[i]
        if #out > 0 then
            local last = out[#out]
            local c = cmp_const(iv.lo, last.hi)
            if not c then return nil end
            local merge = false
            if c < 0 then merge = true
            elseif c == 0 and (last.hc or iv.lc) then merge = true end
            if merge then
                local ch = cmp_const(iv.hi, last.hi)
                if not ch then return nil end
                if ch > 0 then last.hi, last.hc = iv.hi, iv.hc
                elseif ch == 0 then last.hc = last.hc or iv.hc end
            else
                out[#out + 1] = iv
            end
        else
            out[#out + 1] = iv
        end
    end
    return out
end

-- 从区间 a 中挖去区间 b。
-- @param a 被减区间
-- @param b 扣除区间
-- @return 剩余片段数组（可能为空）；不可判定返回 nil
local function iv_pair_subtract(a, b)
    local c1 = cmp_const(a.hi, b.lo)  -- a 在 b 左侧?
    local c2 = cmp_const(b.hi, a.lo)
    if not c1 or not c2 then return nil end
    -- a 完全在 b 左侧(仅在端点相接且均不含该点时保留 a)
    local left_disjoint = (c1 < 0) or (c1 == 0 and not (a.hc and b.lc))
    local right_disjoint = (c2 < 0) or (c2 == 0 and not (b.hc and a.lc))
    if left_disjoint or right_disjoint then return { a } end
    local out = {}
    -- 左侧剩余: [a.lo, b.lo)
    local cl = cmp_const(a.lo, b.lo)
    if not cl then return nil end
    if cl < 0 or (cl == 0 and a.lc and not b.lc) then
        if cl < 0 then
            out[#out + 1] = { lo = a.lo, hi = b.lo, lc = a.lc, hc = not b.lc }
        else
            out[#out + 1] = { lo = a.lo, hi = a.lo, lc = true, hc = true }
        end
    end
    -- 右侧剩余: (b.hi, a.hi]
    local ch = cmp_const(b.hi, a.hi)
    if not ch then return nil end
    if ch < 0 or (ch == 0 and a.hc and not b.hc) then
        if ch < 0 then
            out[#out + 1] = { lo = b.hi, hi = a.hi, lc = not b.hc, hc = a.hc }
        else
            out[#out + 1] = { lo = a.hi, hi = a.hi, lc = true, hc = true }
        end
    end
    return out
end

-- 从区间集合 A 中依次挖去 B 的每个区间。
-- @param A 区间数组
-- @param B 区间数组
-- @return 剩余区间数组；不可判定返回 nil
local function iv_subtract(A, B)
    if A == nil or B == nil then return nil end
    local cur = A
    for j = 1, #B do
        local nxt = {}
        for i = 1, #cur do
            local parts = iv_pair_subtract(cur[i], B[j])
            if parts == nil then return nil end
            for k = 1, #parts do nxt[#nxt + 1] = parts[k] end
        end
        cur = nxt
    end
    return cur
end

-- 条件节点 -> 区间集合; 不支持返回 nil
local rel_intervals
-- 把单个关系条件（op lhs rhs）在变量 var 上解成区间集合；要求差式为线性式。
-- @param op 关系运算符 "<"、"<="、">"、">="、"!="、"=="
-- @param lhs 左端节点
-- @param rhs 右端节点
-- @param var 变量名
-- @return 区间数组；非线性或符号不确定时返回 nil
rel_intervals = function(op, lhs, rhs, var)
    local d = E.sub(lhs, rhs)
    if not depends(d, var) then
        local c = cmp_const(lhs, rhs)
        if c == nil then return nil end
        local truth
        if op == "=" then truth = (c == 0)
        elseif op == "!=" then truth = (c ~= 0)
        elseif op == "<" then truth = (c < 0)
        elseif op == "<=" then truth = (c <= 0)
        elseif op == ">" then truth = (c > 0)
        elseif op == ">=" then truth = (c >= 0)
        else return nil end
        return truth and iv_all() or {}
    end
    local p, q = affine_in(d, var)
    if not p then return nil end
    local sp = sign_of(p)
    if sp == nil or sp == 0 then return nil end
    local r = simp(E.div(E.neg(q), p))
    -- 左半直线 (-∞, r) 或 (-∞, r]（closed 控制闭端；r 为端点节点 -> 区间数组或 nil）
    local function less(closed) return iv_bounded(NEG_INF_NODE, r, false, closed) end
    -- 右半直线 (r, +∞) 或 [r, +∞)（closed 控制闭端；r 为端点节点 -> 区间数组或 nil）
    local function greater(closed) return iv_bounded(r, POS_INF_NODE, closed, false) end
    local set
    if sp > 0 then
        if op == "<" then set = less(false)
        elseif op == "<=" then set = less(true)
        elseif op == ">" then set = greater(false)
        elseif op == ">=" then set = greater(true)
        elseif op == "=" then set = iv_point(r)
        elseif op == "!=" then
            local a, b = less(false), greater(false)
            if not a or not b then return nil end
            set = iv_union(a, b)
        else return nil end
    else
        -- 反转不等号: 交换两侧使斜率变正 (避免无限递归)
        local inv = ({ ["<"] = ">", ["<="] = ">=", [">"] = "<", [">="] = "<=", ["="] = "=", ["!="] = "!=" })[op]
        if not inv then return nil end
        return rel_intervals(inv, rhs, lhs, var)
    end
    return set
end

local cond_intervals
-- 把条件节点（关系、布尔常量、logic 或 And/Or/Not 调用）转成区间集合。
-- @param cond 条件节点
-- @param var 变量名
-- @return 区间数组；不支持返回 nil
cond_intervals = function(cond, var)
    if cond.k == "rel" then
        return rel_intervals(cond.op, cond.lhs, cond.rhs, var)
    elseif cond.k == "bool" then
        return cond.v and iv_all() or {}
    elseif (cond.k == "logic") or (cond.k == "call" and (cond.name == "And" or cond.name == "Or" or cond.name == "Not")) then
        local iscall = (cond.k == "call")
        local op = cond.op
        if iscall then
            op = (cond.name == "And") and "and" or ((cond.name == "Or") and "or" or "not")
        end
        if op == "not" and #cond.args == 1 then
            local s = cond_intervals(cond.args[1], var)
            if not s then return nil end
            return iv_subtract(iv_all(), s)
        end
        if op == "and" then
            local acc = iv_all()
            for i = 1, #cond.args do
                local s = cond_intervals(cond.args[i], var)
                if not s then return nil end
                acc = iv_intersect(acc, s)
                if not acc then return nil end
                if #acc == 0 then return {} end
            end
            return acc
        elseif op == "or" then
            local acc = {}
            for i = 1, #cond.args do
                local s = cond_intervals(cond.args[i], var)
                if not s then return nil end
                acc = iv_union(acc, s)
                if not acc then return nil end
            end
            return acc
        end
    end
    return nil
end

------------------------------------------------------------------------------
-- 特殊节点判定与分段
------------------------------------------------------------------------------
local STEP_NAMES = { heaviside = true, step = true }
local DELTA_NAMES = { dirac_delta = true, delta = true }

-- 判断节点是否为名字在集合 names 中的函数调用（节点, 名字表 -> 布尔）
local function is_call_named(e, names)
    return e.k == "call" and names[e.name] == true
end

-- 识别 max(0,u) 或 max(u,0) 并取出 u（节点 -> u 节点或 nil）
local function max_zero_arg(e)
    if e.k ~= "call" or e.name ~= "max" or #e.args ~= 2 then return nil end
    if is_zero(e.args[1]) then return e.args[2] end
    if is_zero(e.args[2]) then return e.args[1] end
    return nil
end

-- 判断 u 是否恒非负或恒非正：偶次幂、abs、max(0,*)、同号系数乘积、只含同号偶次项的多项式。
-- 用于 H(u) / sign(u) 在几乎处处意义下的降阶。
-- @param u 节点
-- @param var 变量名
-- @return 1（恒非负）/ -1（恒非正）/ nil（未知）
local function nonneg_arg(u, var)
    if u == nil then return nil end
    if u.k == "pow" then
        local ex = int_value(u.e)
        if ex and ex > 0 and ex % 2 == 0 and depends(u.b, var) then return 1 end
        if ex and ex > 0 and ex % 2 == 0 then
            -- 常底数: 直接按数值正负判断
            local s = sign_of(u)
            if s == 1 then return 1 end
        end
    end
    if u.k == "call" and #u.args == 1 then
        if u.name == "abs" and depends(u.args[1], var) then return 1 end
        if u.name == "max" and depends(u, var) then return 1 end
    end
    if u.k == "mul" then
        -- 常数因子 × 偶次幂/abs: 按常数符号决定
        local coef, odd = ONE, nil
        for i = 1, #u.args do
            local f = u.args[i]
            if not depends(f, var) then coef = E.mul(coef, f)
            else
                local sg = nonneg_arg(f, var)
                if sg == nil then return nil end
                odd = (odd == nil) and f or odd -- 仅支持一个非负因子
                if odd ~= f then return nil end
            end
        end
        if odd == nil then return nil end
        local sc = sign_of(coef)
        if sc == nil then return nil end
        return sc > 0 and 1 or -1
    end
    if u.k == "add" then
        -- 多项式: 所有偶次项系数同号且无奇次/负次数项时按首项符号判断
        local p = poly_coeffs_nodes(u, var)
        if p and #p > 0 then
            local sgn = nil
            for i = 1, #p do
                if not is_zero(p[i]) then
                    if (i - 1) % 2 ~= 0 then return nil end
                    local sc = sign_of(p[i])
                    if sc == nil or sc == 0 then return nil end
                    if sgn == nil then sgn = sc elseif sgn ~= sc then return nil end
                end
            end
            if sgn then return sgn end
        end
    end
    return nil
end

-- 单个特殊函数因子 -> 分段 { {iv=..., val=expr}, ... } ; 非特殊返回 nil; 无法处理返回 false
local factor_segments
-- 把单个特殊函数因子（阶跃、符号、斜坡、绝对值、delta、piecewise）展开为关于 var 的分段。
-- @param f 因子节点
-- @param var 变量名
-- @return 分段数组 { {iv=区间, val=表达式}, ... }；非特殊函数返回 nil，无法处理返回 false
factor_segments = function(f, var)
    local name = f.k == "call" and f.name or nil
    local u = nil
    if name and (STEP_NAMES[name] or DELTA_NAMES[name] or name == "sign" or name == "ramp" or name == "abs") and #f.args == 1 then
        u = f.args[1]
    elseif name == "max" then
        u = max_zero_arg(f)
        if u == nil then return nil end
        name = "ramp"
    elseif name ~= "piecewise" then
        return nil
    end
    if name == "piecewise" then
        local args = f.args
        local n = #args
        if n == 0 then return false end
        local branches = {}
        -- 支持两种写法: (值, 条件, 值, 条件, ...) 以及同一值带多个条件
        -- (值, 条件1, 条件2, ...): 关系节点/And/Or/Not 视为条件, 其余视为新的值;
        -- 最后一个无条件分支作为默认值。
        local cur = nil
        -- 判断节点是否为条件（关系/布尔/logic 或 And/Or/Not 调用）（节点 -> 布尔）
        local function is_cond(a)
            if a.k == "rel" or a.k == "logic" or a.k == "bool" then return true end
            if a.k == "call" and (a.name == "And" or a.name == "Or" or a.name == "Not") then return true end
            return false
        end
        for i = 1, n do
            local a = args[i]
            if is_cond(a) then
                if not cur then return false end
                if cur.cond == nil then cur.cond = a
                else cur.cond = Nd.call_raw("And", { cur.cond, a }) end
            else
                cur = { val = a, cond = nil }
                branches[#branches + 1] = cur
            end
        end
        local default = nil
        for bi = 1, #branches - 1 do
            if branches[bi].cond == nil then return false end
        end
        if #branches > 0 and branches[#branches].cond == nil then
            default = branches[#branches].val
            branches[#branches] = nil
        end
        local remaining = iv_all()
        local segs = {}
        for bi = 1, #branches do
            local br = branches[bi]
            local cset = cond_intervals(br.cond, var)
            if not cset then return false end
            local sel = iv_intersect(remaining, cset)
            if not sel then return false end
            for k = 1, #sel do segs[#segs + 1] = { iv = sel[k], val = br.val } end
            remaining = iv_subtract(remaining, cset)
            if not remaining then return false end
            if #remaining == 0 then break end
        end
        if default ~= nil then
            for k = 1, #remaining do segs[#segs + 1] = { iv = remaining[k], val = default } end
        end
        return segs
    end
    -- 其余单参数特殊函数
    if u == nil then return nil end
    if name == "sign" then
        -- sign(u) 端点处为 0: 两段均为开区间
        local a, b = affine_in(u, var)
        if not a then
            -- 恒非负/非正的偶次幂等: sign(u) = 1 或 -1 (a.e., 零点处差一个零测集)
            local sg = nonneg_arg(u, var)
            if sg == 1 then return { { iv = iv_all()[1], val = ONE } } end
            if sg == -1 then return { { iv = iv_all()[1], val = E.num(-1) } } end
            return nil -- 常数参数由外层当普通常量处理
        end
        local sa = sign_of(a)
        if sa == nil or sa == 0 then return false end
        local r = simp(E.div(E.neg(b), a))
        local neg_iv = iv_bounded(NEG_INF_NODE, r, false, false)
        local pos_iv = iv_bounded(r, POS_INF_NODE, false, false)
        if not neg_iv or not pos_iv then return false end
        local segs = {}
        local negv, posv = E.num(-1), ONE
        if sa > 0 then
            for k = 1, #neg_iv do segs[#segs + 1] = { iv = neg_iv[k], val = negv } end
            for k = 1, #pos_iv do segs[#segs + 1] = { iv = pos_iv[k], val = posv } end
        else
            for k = 1, #neg_iv do segs[#segs + 1] = { iv = neg_iv[k], val = posv } end
            for k = 1, #pos_iv do segs[#segs + 1] = { iv = pos_iv[k], val = negv } end
        end
        return segs
    end
    -- heaviside/step/delta/ramp/abs
    if not depends(u, var) then return nil end
    local a, b = affine_in(u, var)
    if not a then
        -- 偶次幂 / abs 等恒非负参数: H(u) = 1 a.e. (H(0)=1 时逐点也为 1); 恒非正 -> 0 a.e.
        if name == "heaviside" or name == "step" then
            local sg = nonneg_arg(u, var)
            if sg == 1 then return { { iv = iv_all()[1], val = ONE } } end
            if sg == -1 then return {} end
        end
        return false
    end
    local sa = sign_of(a)
    if sa == nil or sa == 0 then return false end
    local r = simp(E.div(E.neg(b), a))
    if name == "abs" then
        local lo_iv = iv_bounded(NEG_INF_NODE, r, false, true)
        local hi_iv = iv_bounded(r, POS_INF_NODE, true, false)
        if not lo_iv or not hi_iv then return false end
        local segs = {}
        if sa > 0 then
            for k = 1, #lo_iv do segs[#segs + 1] = { iv = lo_iv[k], val = E.neg(u) } end
            for k = 1, #hi_iv do segs[#segs + 1] = { iv = hi_iv[k], val = u } end
        else
            for k = 1, #lo_iv do segs[#segs + 1] = { iv = lo_iv[k], val = u } end
            for k = 1, #hi_iv do segs[#segs + 1] = { iv = hi_iv[k], val = E.neg(u) } end
        end
        return segs
    end
    if name == "ramp" then
        local half = sa > 0 and iv_bounded(r, POS_INF_NODE, true, false)
            or iv_bounded(NEG_INF_NODE, r, false, true)
        if not half then return false end
        local segs = {}
        for k = 1, #half do segs[#segs + 1] = { iv = half[k], val = u } end
        return segs
    end
    -- heaviside/step/dirac_delta/delta 的单参数形式由调用方处理(delta 单独提取)
    if name == "heaviside" or name == "step" then
        local iv
        if sa > 0 then iv = iv_bounded(r, POS_INF_NODE, true, false)
        else iv = iv_bounded(NEG_INF_NODE, r, false, true) end
        if not iv then return false end
        local segs = {}
        for k = 1, #iv do segs[#segs + 1] = { iv = iv[k], val = ONE } end
        return segs
    end
    return nil
end

-- 把关于 var 的分段/阶跃/符号/斜坡/绝对值/piecewise 表达式展开为分段列表
-- 返回 { {iv=区间, val=表达式}, ... } (未覆盖处视为 0)；无特殊结构返回 nil；
-- 有特殊结构但无法处理返回 false。
local segments_of
-- 把关于 var 的分段/阶跃/符号/斜坡/绝对值/piecewise 乘积展开为分段列表，同时支持 (特殊函数)^k 逐段提升。
-- @param e 节点
-- @param var 变量名
-- @return 分段数组（未覆盖处视为 0）；无特殊结构返回 nil，有特殊结构但无法处理返回 false
segments_of = function(e, var)
    local factors = {}
    if e.k == "mul" then factors = e.args else factors = { e } end
    local acc = { { iv = iv_all()[1], val = ONE } }
    local anyspecial = false
    for i = 1, #factors do
        local f = factors[i]
        local segs = factor_segments(f, var)
        if segs == false then return false end
        if segs == nil and f.k == "pow" then
            -- (特殊函数)^k: 逐段提升
            local base = factor_segments(f.b, var)
            if base == false then return false end
            if base then
                local ex = f.e
                segs = {}
                for k = 1, #base do
                    segs[#segs + 1] = { iv = base[k].iv, val = E.pow(base[k].val, ex) }
                end
            end
        end
        if segs then
            anyspecial = true
            local nxt = {}
            for a = 1, #acc do
                for b = 1, #segs do
                    if acc[a].val ~= ZERO then
                        local r, err = iv_pair_intersect(acc[a].iv, segs[b].iv)
                        if err then return false end
                        if r then
                            nxt[#nxt + 1] = { iv = r, val = E.mul(acc[a].val, segs[b].val) }
                        end
                    end
                end
            end
            acc = nxt
        else
            for a = 1, #acc do
                acc[a].val = E.mul(acc[a].val, f)
            end
        end
    end
    if not anyspecial then return nil end
    local out = {}
    for i = 1, #acc do
        local v = simp(acc[i].val)
        if not is_zero(v) then
            out[#out + 1] = { iv = acc[i].iv, val = v }
        end
    end
    return out
end

-- 提取乘积中的 delta 因子：由 δ(a t+b) = δ(t-r)/|a| 得到根 r 与缩放 1/|a|。
-- @param e 节点
-- @param var 变量名
-- @return delta 列表 { {r=根, w=1/|斜率|}, ... }, 余因子节点；无 delta 或参数非仿射时返回 nil
local function extract_deltas(e, var)
    local factors = (e.k == "mul") and e.args or { e }
    local deltas, rest = {}, {}
    for i = 1, #factors do
        local f = factors[i]
        if is_call_named(f, DELTA_NAMES) and #f.args == 1 then
            local u = f.args[1]
            if not depends(u, var) then return nil end
            local a, b = affine_in(u, var)
            if not a or is_zero(a) then return nil end
            local sa = sign_of(a)
            local absa
            if sa == 1 then absa = a
            elseif sa == -1 then absa = E.neg(a)
            elseif sa == nil then absa = E.call("abs", a)
            else return nil end
            local r = simp(E.div(E.neg(b), a))
            deltas[#deltas + 1] = { r = r, w = simp(E.div(ONE, absa)) }
        else
            rest[#rest + 1] = f
        end
    end
    if #deltas == 0 then return nil end
    local restnode
    if #rest == 0 then restnode = ONE
    elseif #rest == 1 then restnode = rest[1]
    else restnode = E.mul(rest) end
    return deltas, restnode
end

-- 将常量参数的特殊函数调用求值: heaviside(0)=1, sign(0)=0, delta(0) 失败返回 nil
local eval_special_const
-- 对常量参数的特殊函数求值（heaviside(0)=1, sign(0)=0, ramp, delta 除 0 点外为 0）并递归化简子节点。
-- @param e 节点
-- @return 求值后的节点；遇到 delta(0) 等无法求值的情形返回 nil
eval_special_const = function(e)
    if e.k == "call" then
        local name = e.name
        if (STEP_NAMES[name] or name == "sign" or DELTA_NAMES[name] or name == "ramp") and #e.args == 1 then
            local arg = simp(e.args[1])
            local v = numval(arg)
            if v ~= nil then
                if name == "sign" then
                    if v > 0 then return ONE elseif v < 0 then return E.num(-1) else return ZERO end
                elseif DELTA_NAMES[name] then
                    if math.abs(v) < 1e-12 then return nil end
                    return ZERO
                elseif name == "ramp" then
                    if v > 0 then return E.num(v) else return ZERO end
                else
                    if v >= 0 then return ONE else return ZERO end
                end
            end
            if arg ~= e.args[1] then
                return eval_special_const(Nd.call_raw(name, { arg }))
            end
        end
    end
    local children = Nd.children(e)
    if #children == 0 then return e end
    local failed = false
    local ne = Nd.rebuild(e, function(c)
        local r = eval_special_const(c)
        if r == nil then failed = true; return c end
        return r
    end)
    if failed then return nil end
    if ne ~= e then return simp(ne) end
    return e
end

-- 提取乘积中的指数线性因子 e^{a t+b} 与 a^{c t+d}（底数 a 为正或符号 e），得到移位与权重。
-- @param e 节点
-- @param t 变量名
-- @return rest 节点, shift 节点, weight 节点；无可提取因子时返回 nil
local function extract_shift(e, t)
    local factors = {}
    if e.k == "mul" then factors = e.args else factors = { e } end
    local rest = {}
    local shift, weight = ZERO, ONE
    local found = false
    for i = 1, #factors do
        local f = factors[i]
        local handled = false
        if f.k == "call" and f.name == "exp" and #f.args == 1 then
            local a, b = affine_in(f.args[1], t)
            if a then
                found = true; handled = true
                shift = E.add(shift, a)
                if not is_zero(b) then weight = E.mul(weight, E.call("exp", b)) end
            end
        elseif f.k == "pow" and depends(f.e, t) and not depends(f.b, t) then
            local a, b = affine_in(f.e, t)
            if a then
                local base = f.b
                local sb = sign_of(base)
                if sb == 1 or (base.k == "sym" and base.name == "e") then
                    found = true; handled = true
                    local lnb = E.call("ln", base)
                    shift = E.add(shift, E.mul(a, lnb))
                    if not is_zero(b) then weight = E.mul(weight, E.pow(base, b)) end
                end
            end
        end
        if not handled then rest[#rest + 1] = f end
    end
    if not found then return nil end
    local restnode
    if #rest == 0 then restnode = ONE
    elseif #rest == 1 then restnode = rest[1]
    else restnode = E.mul(rest) end
    return restnode, simp(shift), simp(weight)
end

-- 按 P(-d/ds) 把多项式 P 作用到表项 G：逐阶求导，偶数阶取正、奇数阶取负，并乘系数与阶乘无关的原始系数。
-- @param G 基函数的变换结果节点
-- @param coeffs 多项式 P 的系数数组
-- @param s 求导变量名
-- @return 求和节点；求导失败返回 nil
local function apply_poly_diff(G, coeffs, s)
    local D = require("cas.diff")
    local res = {}
    local cur = G
    for k = 0, #coeffs - 1 do
        local c = coeffs[k + 1]
        if not is_zero(c) then
            local term
            if k > 0 then
                local sign = (k % 2 == 0) and ONE or E.num(-1)
                term = E.mul(sign, c, cur)
            else
                term = E.mul(c, cur)
            end
            res[#res + 1] = term
        end
        if k < #coeffs - 1 then
            local ok, d = pcall(D.diff, cur, s)
            if not ok or not d then return nil end
            d = unwrap_conditional(d)
            cur = simp(d)
        end
    end
    return sum_nodes(res)
end

-- L{t^p}：p 为非负整数时用阶乘公式 n!/s^(n+1)，其余（含符号 p）用 Gamma 公式；裸 t 按 p=1 处理。
-- @param e 节点（应为 t 的幂或 t 本身）
-- @param t 原变量名
-- @param s 像变量名
-- @return 像函数节点；不适用或积分发散返回 nil
local function laplace_power_of_t(e, t, s)
    -- e = t^p, p 不依赖 t
    if e.k ~= "pow" then
        if e.k == "sym" and e.name == t then
            add_cond("positive", E.sym(s))
            return E.div(ONE, E.pow(s, 2))
        end
        return nil
    end
    if not (e.b.k == "sym" and e.b.name == t) then return nil end
    if depends(e.e, t) then return nil end
    local p = e.e
    if p.k == "num" then
        if R.is_int(p.r) and R.cmp(p.r, R.zero) < 0 then return nil end
        local pi = int_value(p)
        if pi and pi >= 0 then
            local fac = 1
            for i = 1, pi do fac = fac * i end
            add_cond("positive", E.sym(s))
            return E.div(E.num(fac), E.pow(s, pi + 1))
        end
        -- 非整数幂: 积分在 0 处收敛要求 Re(p) > -1
        local pv = numval(p)
        if pv and pv <= -1 then return nil end
    end
    add_cond("positive", E.sym(s))
    if sign_of(E.add(p, ONE)) ~= 1 then add_cond("positive", E.add(p, ONE)) end
    return E.div(E.call("gamma", E.add(p, ONE)), E.pow(s, E.add(p, ONE)))
end

-- L{sin/cos/sinh/cosh(w t+b)}，w 与 b 为 t 的线性参数；双曲型用 s^2-w^2 作分母，三角型用 s^2+w^2。
-- @param e 函数调用节点
-- @param t 原变量名
-- @param s 像变量名
-- @return 像函数节点；不适用返回 nil
local function laplace_trig(e, t, s)
    local name = e.name
    if name ~= "sin" and name ~= "cos" and name ~= "sinh" and name ~= "cosh" then return nil end
    local w, b = affine_in(e.args[1], t)
    if not w then return nil end
    if is_zero(w) then return nil end
    local hyp = (name == "sinh" or name == "cosh")
    if hyp then
        add_cond("positive", E.sub(E.sym(s), E.call("abs", w)))
    else
        add_cond("positive", E.sym(s))
    end
    local denom = hyp and E.sub(E.pow(s, 2), E.pow(w, 2)) or E.add(E.pow(s, 2), E.pow(w, 2))
    if is_zero(b) then
        if name == "sin" or name == "sinh" then return E.div(w, denom) end
        return E.div(s, denom)
    end
    -- 带初相 b: sin(wt+b)=sin wt cos b+cos wt sin b 等
    local cb = E.call(hyp and "cosh" or "cos", b)
    local sb = E.call(hyp and "sinh" or "sin", b)
    if name == "sin" or name == "sinh" then
        return E.div(E.add(E.mul(s, sb), E.mul(w, cb)), denom)
    else
        return E.div(E.sub(E.mul(s, cb), E.mul(w, sb)), denom)
    end
end

-- L{ln(t)} 与 L{t^p ln(t)}：由 Gamma 与 digamma 给出，整数阶按调和数显式展开。
-- @param en 节点
-- @param t 原变量名
-- @param s 像变量名
-- @return 像函数节点；不适用或发散返回 nil
local function laplace_ln(en, t, s)
    -- ln(t) 或 t^p * ln(t)
    local lnnode, powp = nil, ZERO
    local e = en
    if e.k == "call" and e.name == "ln" and #e.args == 1 then
        lnnode = e; powp = ZERO
    elseif e.k == "mul" then
        for i = 1, #e.args do
            local f = e.args[i]
            if f.k == "call" and f.name == "ln" and #f.args == 1 and f.args[1].k == "sym" and f.args[1].name == t then
                lnnode = f
            elseif depends(f, t) then
                if f.k == "pow" and f.b.k == "sym" and f.b.name == t and not depends(f.e, t) then
                    if not is_zero(powp) then return nil end
                    powp = f.e
                elseif f.k == "sym" and f.name == t then
                    powp = ONE
                else
                    return nil
                end
            else
                return nil -- 常数系数由外层线性处理
            end
        end
        if not lnnode then return nil end
    else
        return nil
    end
    if not (lnnode.args[1].k == "sym" and lnnode.args[1].name == t) then return nil end
    local order = E.add(powp, ONE)
    -- 收敛要求 Re(p+1) > 0; 数值非正时积分发散 -> 未求值
    local ov = numval(order)
    if order.k == "num" and R.cmp(order.r, R.zero) <= 0 then return nil end
    if ov and ov <= 0 then return nil end
    add_cond("positive", E.sym(s))
    if sign_of(order) ~= 1 then add_cond("positive", order) end
    local g = E.call("gamma", order)
    local dg = E.call("digamma", order)
    -- 正整数阶: digamma(n) = digamma(1) + H_{n-1}, 与旧输出形式一致
    local oi = int_value(order)
    if oi and oi >= 1 and oi <= 20 then
        local fac, h = 1, R.zero
        for k = 1, oi - 1 do
            fac = fac * k
            h = R.add(h, R.div(R.one, R.from_string(tostring(k))))
        end
        g = E.num(fac)
        dg = E.add(E.call("digamma", ONE), Nd.num(h))
    end
    local num = E.mul(g, E.sub(dg, E.call("ln", s)))
    return E.div(num, E.pow(s, order))
end

------------------------------------------------------------------------------
-- Laplace 变换
------------------------------------------------------------------------------
local laplace_core

-- erf/erfc 表项: L{erf(a t)} = (1/s) exp(s^2/(4 a^2)) erfc(s/(2a)) (a>0)
--              L{erfc(a t)} = (1/s) exp(s^2/(4 a^2)) erf(s/(2a))
-- 符号参数 a 按 a>0 约定; a<0 由 erf(-x)=-erf(x), erfc(-x)=2-erfc(x) 归约。
local laplace_erf
-- L{erf(a t)} 与 L{erfc(a t)} 表项：
-- L{erf(a t)} = (1/s) exp(s^2/(4 a^2)) erfc(s/(2a))；
-- L{erfc(a t)} = (1/s) (1 - exp(s^2/(4 a^2)) erfc(s/(2a)))。
-- 符号参数 a 按 a>0 约定；a<0 由 erf(-x)=-erf(x)、erfc(-x)=2-erfc(x) 归约。
-- @param e 函数调用节点
-- @param t 原变量名
-- @param s 像变量名
-- @return 像函数节点；不适用返回 nil
laplace_erf = function(e, t, s)
    if e.k ~= "call" or (e.name ~= "erf" and e.name ~= "erfc") or #e.args ~= 1 then return nil end
    local a, b = affine_in(e.args[1], t)
    if not a then return nil end
    if not is_zero(b) then return nil end
    if is_zero(a) then return nil end
    local sa = sign_of(a)
    if sa == nil then sa = 1 end -- 符号参数按正约定
    if sa < 0 then
        local inner = Nd.call_raw(e.name, { E.mul(E.neg(a), E.sym(t)) })
        local r = laplace_erf(inner, t, s)
        if not r then return nil end
        if e.name == "erf" then return E.neg(r) end
        return E.sub(E.div(E.num(2), E.sym(s)), r)
    end
    local a2 = E.mul(a, a)
    add_cond("positive", E.sym(s))
    local ex = E.call("exp", E.div(E.mul(s, s), E.mul(4, a2)))
    if e.name == "erf" then
        local g = E.call("erfc", E.div(s, E.mul(2, a)))
        return E.div(E.mul(ex, g), s)
    else
        -- L{erfc(a t)} = (1 - exp(s^2/(4a^2)) erfc(s/(2a)))/s
        local g = E.call("erfc", E.div(s, E.mul(2, a)))
        return E.div(E.sub(ONE, E.mul(ex, g)), s)
    end
end

local laplace_ext

-- 延迟片段：L{1_{[d,∞)}(t) val(t)} = e^{-d s} L{val(t+d)}。
-- @param val 片段上的表达式节点
-- @param d 延迟量节点（通常取区间左端点）
-- @param t 原变量名
-- @param s 像变量名
-- @return 像函数节点；无法变换返回 nil
local function laplace_delayed_piece(val, d, t, s)
    local body
    if is_zero(d) then
        body = val
    else
        body = simp(E.subs(val, t, E.add(E.sym(t), d)))
    end
    local r = laplace_ext(body, t, s)
    if not r then return nil end
    if is_zero(d) then return r end
    return E.mul(E.call("exp", E.mul(E.neg(d), E.sym(s))), r)
end

-- 分段积分：各段先与 [0,∞) 相交，再用延迟定理化为两个延迟片段之差，落在负半轴的段直接跳过。
-- @param segs 分段数组 { {iv=区间, val=表达式}, ... }
-- @param t 原变量名
-- @param s 像变量名
-- @return 求和节点；某段无法变换返回 nil
local function laplace_segments(segs, t, s)
    local out = {}
    for i = 1, #segs do
        local iv, val = segs[i].iv, segs[i].val
        local skip = false
        local lower = ZERO
        if iv.lo.k ~= "inf" then
            local c = cmp_const(iv.lo, ZERO)
            if c == nil or c >= 0 then lower = iv.lo end
        end
        local upper = nil
        if iv.hi.k ~= "inf" then
            local c = cmp_const(iv.hi, ZERO)
            if c and c <= 0 then skip = true else upper = iv.hi end
        end
        if not skip then
            local r = laplace_delayed_piece(val, lower, t, s)
            if not r then return nil end
            out[#out + 1] = r
            if upper then
                local r2 = laplace_delayed_piece(val, upper, t, s)
                if not r2 then return nil end
                out[#out + 1] = E.neg(r2)
            end
        end
    end
    return sum_nodes(out)
end

-- 处理含 delta 的乘积：δ(a t+b)g(t) 化为 g(r)/|a| 再乘 e^{-r s}，r 为根；r<0 时在单边变换下为 0。
-- @param e 节点
-- @param t 原变量名
-- @param s 像变量名
-- @return 结果节点或 nil, 是否已处理（布尔）
local function laplace_delta_case(e, t, s)
    local deltas, rest = extract_deltas(e, t)
    if not deltas then return nil, false end
    if #deltas > 1 then return nil, true end
    local d = deltas[1]
    local r = d.r
    local cr = cmp_const(r, ZERO)
    if cr and cr < 0 then return ZERO, true end
    local val = rest
    if depends(rest, t) then val = simp(E.subs(rest, t, r)) end
    val = eval_special_const(val)
    if val == nil then return nil, true end
    local res = E.mul(d.w, val)
    if not is_zero(r) then
        res = E.mul(res, E.call("exp", E.mul(E.neg(r), E.sym(s))))
    end
    return simp(res), true
end

-- Laplace 扩展入口：依次处理分段、delta、erf/erfc、常数系数提取与多项式乘 erf，最后交给 laplace_core。
-- @param e 节点
-- @param t 原变量名
-- @param s 像变量名
-- @return 像函数节点；无法变换返回 nil
laplace_ext = function(e, t, s)
    e = simp(e)
    if is_zero(e) then return ZERO end
    if e.k == "add" then
        local out = {}
        for i = 1, #e.args do
            local r = laplace_ext(e.args[i], t, s)
            if not r then return nil end
            out[#out + 1] = r
        end
        return sum_nodes(out)
    end
    local dr, handled = laplace_delta_case(e, t, s)
    if handled then return dr end
    local segs = segments_of(e, t)
    if segs == false then return nil end
    if segs then return laplace_segments(segs, t, s) end
    local er = laplace_erf(e, t, s)
    if er then return er end
    -- 常数系数提取 (使 c*erf(t) 等表项生效)
    if e.k == "mul" then
        local coeff, rest = ONE, {}
        for i = 1, #e.args do
            local f = e.args[i]
            if not depends(f, t) then coeff = E.mul(coeff, f) else rest[#rest + 1] = f end
        end
        if #rest > 0 and #rest < #e.args then
            local re = (#rest == 1) and rest[1] or E.mul(rest)
            local r = laplace_ext(re, t, s)
            if not r then return nil end
            return E.mul(coeff, r)
        elseif #rest == 0 then
            add_cond("positive", E.sym(s))
            return E.div(coeff, s)
        end
    end
    -- 多项式 P(t) × erf/erfc(a t): P(-d/ds) 作用于表项
    if e.k == "mul" then
        local poly_args, other = {}, {}
        for i = 1, #e.args do
            local f = e.args[i]
            if poly_coeffs_nodes(f, t) then poly_args[#poly_args + 1] = f
            else other[#other + 1] = f end
        end
        if #poly_args > 0 and #other == 1 then
            local base = other[1]
            local okbase = base.k == "call" and (base.name == "erf" or base.name == "erfc")
            if okbase then
                local G = laplace_erf(base, t, s)
                if G then
                    local P = { ONE }
                    for i = 1, #poly_args do
                        P = poly_mul(P, poly_coeffs_nodes(poly_args[i], t))
                    end
                    local pr = apply_poly_diff(G, P, s)
                    if pr then return pr end
                end
            end
        end
    end
    return laplace_core(e, t, s)
end

-- Laplace 核心递推：线性、乘积常数因子、指数移位定理、t^p、三角/双曲/ln，以及 P(t)g(t) 用 P(-d/ds) 生成。
-- @param e 节点
-- @param t 原变量名
-- @param s 像变量名
-- @return 像函数节点；无法变换返回 nil
laplace_core = function(e, t, s)
    e = simp(e)
    if is_zero(e) then return ZERO end
    if e.k == "add" then
        local out = {}
        for i = 1, #e.args do
            local r = laplace_core(e.args[i], t, s)
            if not r then return nil end
            out[#out + 1] = r
        end
        return sum_nodes(out)
    end
    if not depends(e, t) then
        add_cond("positive", E.sym(s))
        return E.div(e, s)
    end

    -- 乘积提取常数因子
    if e.k == "mul" then
        local coeff, rest = ONE, {}
        for i = 1, #e.args do
            local f = e.args[i]
            if not depends(f, t) then coeff = E.mul(coeff, f) else rest[#rest + 1] = f end
        end
        if #rest == 0 then
            add_cond("positive", E.sym(s))
            return E.div(coeff, s)
        end
        if #rest < #e.args then
            local re = (#rest == 1) and rest[1] or E.mul(rest)
            local r = laplace_core(re, t, s)
            if not r then return nil end
            return E.mul(coeff, r)
        end
    end

    -- 指数移位定理: exp(a t + b), a^{c t+d}
    local rest, shift, weight = extract_shift(e, t)
    if rest then
        local r = laplace_core(rest, t, s)
        if not r then return nil end
        if not is_zero(shift) then
            r = E.subs(r, s, E.sub(s, shift))
            add_cond("positive", E.sub(E.sym(s), shift))
        end
        return E.mul(weight, r)
    end

    -- t^p 或裸 t
    local tp = laplace_power_of_t(e, t, s)
    if tp then return tp end

    -- 三角 / 双曲 / ln
    if e.k == "call" then
        local tr = laplace_trig(e, t, s)
        if tr then return tr end
    end
    if e.k == "call" or e.k == "mul" then
        local lnr = laplace_ln(e, t, s)
        if lnr then return lnr end
    end
    if e.k == "call" then return nil end

    -- 乘积: 拆出关于 t 的多项式因子 P(t)，其余为单个/组合基函数 g(t)
    if e.k == "mul" then
        local poly_args, other_args = {}, {}
        for i = 1, #e.args do
            local f = e.args[i]
            if poly_coeffs_nodes(f, t) then poly_args[#poly_args + 1] = f else other_args[#other_args + 1] = f end
        end
        if #poly_args > 0 and #other_args > 0 then
            local P = { ONE }
            for i = 1, #poly_args do
                local pc = poly_coeffs_nodes(poly_args[i], t)
                P = poly_mul(P, pc)
            end
            local base
            if #other_args == 1 then base = other_args[1] else base = E.mul(other_args) end
            local G = laplace_core(base, t, s)
            if not G then return nil end
            return apply_poly_diff(G, P, s)
        elseif #poly_args == #e.args then
            add_cond("positive", E.sym(s))
            local P = { ONE }
            for i = 1, #poly_args do P = poly_mul(P, poly_coeffs_nodes(poly_args[i], t)) end
            local out = {}
            for k = 0, #P - 1 do
                local c = P[k + 1]
                if not is_zero(c) then
                    local fac = 1
                    for j = 1, k do fac = fac * j end
                    out[#out + 1] = E.div(E.mul(c, fac), E.pow(s, k + 1))
                end
            end
            return sum_nodes(out)
        end
    end

    return nil
end

-- 单边拉普拉斯变换 L{f(t)}(s)。
-- @param expr 时域表达式（节点、字符串或数字）
-- @param t 原变量名（字符串或符号节点）
-- @param s 像变量名（字符串或符号节点）
-- @param opts 可选选项表，opts.conditions 为真时返回带条件的 conditional 节点
-- @return 像函数节点；无法求值时返回未求值的 laplace(...) 调用节点
function M.laplace(expr, t, s, opts)
    local tn, sn = varname(t), varname(s)
    local e = to_node(expr)
    local ok, res = run_transform(opts, function() return laplace_ext(e, tn, sn) end)
    if ok then return res end
    return uneval("laplace", e, E.sym(tn), E.sym(sn))
end

------------------------------------------------------------------------------
-- 反 Laplace: 有理函数部分分式（支持符号系数）
------------------------------------------------------------------------------
-- 化简后节点的规范化键（节点 -> 字符串）
local function nkey(e) return Nd.key(simp(e)) end
-- 化简后判断是否为零（节点 -> 布尔）
local function node_is_zero(e) return is_zero(simp(e)) end

-- 多项式加法别名（系数数组, 系数数组 -> 系数数组）
local function p_add(p, q) return poly_add(p, q) end
-- 多项式乘法别名（系数数组, 系数数组 -> 系数数组）
local function p_mul(p, q) return poly_mul(p, q) end
-- 多项式数乘别名（系数数组, 系数节点 -> 系数数组）
local function p_scale(p, c) return poly_scale(p, c) end

-- 多项式长除，要求除式 F 首一。
-- @param P 被除式系数数组
-- @param F 除式系数数组（首一）
-- @return 商系数数组, 余式系数数组；除式为 0 时返回 nil, nil
local function p_divmod_monic(P, F)
    local n, m = #P - 1, #F - 1
    if m < 0 then return nil, nil end
    local R = {}
    for i = 1, #P do R[i] = P[i] end
    local Q = {}
    for i = 1, n - m + 1 do Q[i] = ZERO end
    for i = n, m, -1 do
        local c = R[i + 1]
        if not is_zero(c) then
            local shift = i - m
            Q[shift + 1] = c
            for j = 0, m do
                local idx = shift + j + 1
                R[idx] = E.sub(R[idx] or ZERO, E.mul(c, F[j + 1]))
            end
        end
    end
    for i = 1, #R do R[i] = simp(R[i]) end
    return poly_trim(Q), poly_trim(R)
end

-- 多项式取模（系数数组, 首一除式系数数组 -> 余式系数数组）
local function p_mod(P, F)
    local _, R = p_divmod_monic(P, F)
    return R or {}
end

-- 把关于 s 的多项式展开为系数表，系数为关于 s 的任意表达式（与 poly_coeffs_nodes 同构，供反 Laplace 有理函数路径使用）。
-- @param e 节点
-- @param s 变量名
-- @return 系数数组；不是多项式时返回 nil
function poly_in_s(e, s)
    if not depends(e, s) then return { simp(e) } end
    if e.k == "sym" and e.name == s then return { ZERO, ONE } end
    if e.k == "add" then
        local r = {}
        for i = 1, #e.args do
            local pi = poly_in_s(e.args[i], s)
            if not pi then return nil end
            r = poly_add(r, pi)
        end
        return r
    end
    if e.k == "mul" then
        local r = { ONE }
        for i = 1, #e.args do
            local pi = poly_in_s(e.args[i], s)
            if not pi then return nil end
            r = poly_mul(r, pi)
        end
        return r
    end
    if e.k == "pow" then
        if not depends(e.b, s) then
            if depends(e.e, s) then return nil end
            return { simp(e) }
        end
        local ex = int_value(e.e)
        if not ex or ex < 0 then return nil end
        local b = poly_in_s(e.b, s)
        if not b then return nil end
        if ex == 0 then return { ONE } end
        return poly_pow(b, ex)
    end
    return nil
end

-- 把系数表还原为关于 s 的多项式节点（系数数组, 变量名 -> 节点）
local function p_to_node(p, s)
    local terms = {}
    local sn = E.sym(s)
    for i = 0, #p - 1 do
        local c = p[i + 1]
        if not is_zero(c) then
            if i == 0 then terms[#terms + 1] = c
            else terms[#terms + 1] = E.mul(c, E.pow(sn, i)) end
        end
    end
    return sum_nodes(terms)
end

-- 把多项式化为首一，并返回首项系数（系数数组 -> 首一系数数组, 首项系数）
local function p_monic(p)
    p = poly_trim(p)
    if #p == 0 then return nil, nil end
    local lc = p[#p]
    local out = {}
    for i = 1, #p do out[i] = E.div(p[i], lc) end
    return poly_trim(out), lc
end

-- 系数表的规范化键，用于分母因子去重（系数数组 -> 字符串）
local function p_key(p)
    local keys = {}
    for i = 1, #p do keys[i] = nkey(p[i]) end
    return table.concat(keys, "|")
end

-- 把系数表多项式因式分解为 首一因子^重数 * 标量。
-- 仅支持有理系数（交给 cas.poly.factor_list）或次数不超过 2 的符号系数多项式。
-- @param p 系数数组
-- @return 因子数组 { {p=首一系数表, m=重数, lc=首项系数}, ... }, 标量节点；无法分解返回 nil
local function factor_dense_poly(p)
    p = poly_trim(p)
    if #p == 0 then return nil end
    if #p == 1 then
        return {}, p[1]
    end
    local all_rat = true
    for i = 1, #p do
        if p[i].k ~= "num" then all_rat = false; break end
    end
    if all_rat then
        local ok, facs, un = pcall(function()
            local P = require("cas.poly")
            local node = p_to_node(p, "s")
            local poly = P.from_node(node)
            if not poly then error("not poly") end
            local fl = P.factor_list(poly)
            local out = {}
            for _, fac in ipairs(fl.factors) do
                local fnode = P.to_node(fac.poly)
                local fd = poly_in_s(fnode, "s")
                if not fd then error("factor conversion") end
                local monic, lc = p_monic(fd)
                out[#out + 1] = { p = monic, m = fac.mult, lc = lc }
            end
            return out, fl.unit
        end)
        if ok and facs then
            local lead = p[#p]
            local scalar = lead
            for _, f in ipairs(facs) do
                scalar = E.div(scalar, E.pow(f.lc, f.m))
            end
            -- 因 factor_list 可能提取 unit: p = unit * ∏ f_i, fl.unit 是 Rat
            -- 但每条因子化为首一后: 原多项式 = unit * ∏ (lc_i * monic_i)^{m}；
            -- 实际首个因子可能已带 unit；以 lead 计算出的 scalar 已含全部系数，无需 unit。
            return facs, simp(scalar)
        end
    end
    if #p - 1 <= 2 then
        local monic, lc = p_monic(p)
        return { { p = monic, m = 1, lc = lc } }, lc
    end
    return nil
end

------------------------------------------------------------------------------
-- 有理函数运算: scalar * num(s) / ∏ f_i^{m_i}（分母为首一因子及其重数）
------------------------------------------------------------------------------
-- 构造常数有理函数 c/1（节点 -> 有理函数表）
local function rat_const(c)
    return { scalar = ONE, num = poly_trim({ c }), dens = {} }
end
-- 构造自变量有理函数 s/1（无参 -> 有理函数表）
local function rat_var()
    return { scalar = ONE, num = { ZERO, ONE }, dens = {} }
end
-- 合并两组分母因子并按因子键去重。
-- @param a 因子数组
-- @param b 因子数组
-- @param mode "mul" 时重数相加，其他（"lcm"）取最大重数
-- @return 合并后的因子数组
local function dens_merge(a, b, mode)
    local out = {}
    local seen = {}
    for _, f in ipairs(a) do
        local k = p_key(f.p)
        seen[k] = #out + 1
        out[#out + 1] = { p = f.p, m = f.m }
    end
    for _, f in ipairs(b) do
        local k = p_key(f.p)
        if seen[k] then
            local x = out[seen[k]]
            if mode == "mul" then x.m = x.m + f.m else x.m = math.max(x.m, f.m) end
        else
            seen[k] = #out + 1
            out[#out + 1] = { p = f.p, m = f.m }
        end
    end
    return out
end
-- 有理函数相乘：标量相乘、分子相乘、分母重数相加。
-- @param A 有理函数表
-- @param B 有理函数表
-- @return 有理函数表
local function rat_mul(A, B)
    local r = {}
    r.scalar = E.mul(A.scalar, B.scalar)
    r.num = poly_mul(A.num, B.num)
    r.dens = dens_merge(A.dens, B.dens, "mul")
    return r
end
-- 有理函数相加：通分到最小公倍分母后合并分子。
-- @param A 有理函数表
-- @param B 有理函数表
-- @return 有理函数表（scalar 归一为 1）
local function rat_add(A, B)
    local dens = dens_merge(A.dens, B.dens, "lcm")
    local QA = { ONE }
    local QB = { ONE }
    -- 查因子在 A 的分母中的重数，找不到视为 0（因子表 -> 整数）
    local function multA(f) for _, g in ipairs(A.dens) do if p_key(g.p) == p_key(f.p) then return g.m end end return 0 end
    -- 查因子在 B 的分母中的重数，找不到视为 0（因子表 -> 整数）
    local function multB(f) for _, g in ipairs(B.dens) do if p_key(g.p) == p_key(f.p) then return g.m end end return 0 end
    for _, f in ipairs(dens) do
        local ea = f.m - multA(f)
        local eb = f.m - multB(f)
        for _ = 1, ea do QA = poly_mul(QA, f.p) end
        for _ = 1, eb do QB = poly_mul(QB, f.p) end
    end
    local nA = poly_mul(poly_scale(A.num, A.scalar), QA)
    local nB = poly_mul(poly_scale(B.num, B.scalar), QB)
    return { scalar = ONE, num = poly_add(nA, nB), dens = dens }
end

local rat_inv
-- 有理函数取倒数：分子分解后移入分母，原分母移入分子。
-- @param A 有理函数表
-- @return 有理函数表；分子为零或无法分解时返回 nil
rat_inv = function(A)
    if #A.num == 0 then return nil end
    local facs, scalar_num = factor_dense_poly(A.num)
    if not facs then return nil end
    local inv = {}
    inv.scalar = E.div(ONE, E.mul(A.scalar, scalar_num))
    inv.num = { ONE }
    for _, f in ipairs(A.dens) do
        for _ = 1, f.m do inv.num = poly_mul(inv.num, f.p) end
    end
    inv.dens = {}
    for _, f in ipairs(facs) do
        inv.dens[#inv.dens + 1] = { p = f.p, m = f.m }
    end
    return inv
end

local rat_pow
-- 有理函数的整数次幂：负指数先取倒数，正指数用二进制快速幂。
-- @param A 有理函数表
-- @param n 整数指数
-- @return 有理函数表；负指数且无法取倒数时返回 nil
rat_pow = function(A, n)
    if n == 0 then return rat_const(ONE) end
    if n < 0 then
        local Inv = rat_inv(A)
        if not Inv then return nil end
        return rat_pow(Inv, -n)
    end
    local dens = {}
    for _, f in ipairs(A.dens) do dens[#dens + 1] = { p = f.p, m = f.m * n } end
    local sc, num = ONE, { ONE }
    local e = n
    local baseS, baseN = A.scalar, A.num
    while e > 0 do
        if e % 2 == 1 then
            sc = E.mul(sc, baseS)
            num = poly_mul(num, baseN)
        end
        e = e // 2
        if e > 0 then
            baseS = E.mul(baseS, baseS)
            baseN = poly_mul(baseN, baseN)
        end
    end
    return { scalar = sc, num = num, dens = dens }
end

local to_rat, node_inv_rat

-- 显式构造 1/e 的有理表示，按乘/幂结构递归分解，避免展开 (s-a)*(s-b) 这类因式。
-- @param e 节点
-- @param s 变量名
-- @return 有理函数表；不适用返回 nil
function node_inv_rat(e, s)
    if e.k == "mul" then
        local acc = rat_const(ONE)
        for i = 1, #e.args do
            local r = node_inv_rat(e.args[i], s)
            if not r then return nil end
            acc = rat_mul(acc, r)
        end
        return acc
    end
    if e.k == "pow" then
        local ex = int_value(e.e)
        if ex then
            local invb = node_inv_rat(e.b, s)
            if not invb then return nil end
            if ex >= 0 then return rat_pow(invb, ex) end
            local rb = to_rat(e.b, s)
            if not rb then return nil end
            return rat_pow(rb, -ex)
        end
    end
    local r = to_rat(e, s)
    if not r then return nil end
    return rat_inv(r)
end

-- 把节点转成有理函数表示（标量、分子系数表、首一分母因子列表）。
-- @param e 节点
-- @param s 变量名
-- @return 有理函数表；含 sin 等非有理结构或非整数负幂时返回 nil
function to_rat(e, s)
    if not depends(e, s) then return rat_const(simp(e)) end
    if e.k == "sym" and e.name == s then return rat_var() end
    if e.k == "add" then
        local acc = rat_const(ZERO)
        for i = 1, #e.args do
            local r = to_rat(e.args[i], s)
            if not r then return nil end
            acc = rat_add(acc, r)
        end
        return acc
    end
    if e.k == "mul" then
        local acc = rat_const(ONE)
        for i = 1, #e.args do
            local r = to_rat(e.args[i], s)
            if not r then return nil end
            acc = rat_mul(acc, r)
        end
        return acc
    end
    if e.k == "pow" then
        local ex = int_value(e.e)
        if ex then
            if ex < 0 then
                local invb = node_inv_rat(e.b, s)
                if not invb then return nil end
                return rat_pow(invb, -ex)
            else
                local rb = to_rat(e.b, s)
                if not rb then return nil end
                return rat_pow(rb, ex)
            end
        end
        if not depends(e.b, s) and not depends(e.e, s) then return rat_const(simp(e)) end
        return nil
    end
    return nil
end

------------------------------------------------------------------------------
-- 二次因子辅助: 配方、模环运算与 1/Q^m 的逆变换核（Q = s^2 + b s + c 首一）
------------------------------------------------------------------------------
-- 二次因子模环上的乘法：按 s^2 = -b s - c 把 (x0+x1 s)(y0+y1 s) 约简回一次式。
-- @param x 余式系数 {x0, x1}
-- @param y 余式系数 {y0, y1}
-- @param b 因子 s^2+b s+c 的一次项系数
-- @param c 因子 s^2+b s+c 的常数项
-- @return 乘积余式 {p0, p1}
local function quad_mul_mod(x, y, b, c)
    local x0, x1 = x[1] or ZERO, x[2] or ZERO
    local y0, y1 = y[1] or ZERO, y[2] or ZERO
    local p0 = E.sub(E.mul(x0, y0), E.mul(E.mul(x1, y1), c))
    local p1 = E.sub(E.add(E.mul(x0, y1), E.mul(x1, y0)), E.mul(E.mul(x1, y1), b))
    return { simp(p0), simp(p1) }
end
-- 二次因子模环上求逆：用共轭 x0-x1 s 乘出范数，再除以范数。
-- @param x 余式系数 {x0, x1}
-- @param b 一次项系数
-- @param c 常数项
-- @return 逆元系数 {r0, r1}；范数为零（不可逆）时返回 nil
local function quad_inv_mod(x, b, c)
    local x0, x1 = x[1] or ZERO, x[2] or ZERO
    local norm = E.add(E.sub(E.mul(x0, x0), E.mul(E.mul(b, x0), x1)), E.mul(E.mul(c, x1), x1))
    norm = simp(norm)
    if is_zero(norm) then return nil end
    local inv = E.div(ONE, norm)
    return {
        simp(E.mul(E.sub(x0, E.mul(b, x1)), inv)),
        simp(E.mul(E.neg(x1), inv)),
    }
end

-- 逐因子消去法求部分分式：对每个因子 f^m 从高次到低次求出分子系数 A，再把剩余分子除以 f 降重。
-- @param num 分子系数数组
-- @param dens 分母因子数组 { {p=首一因子, m=重数}, ... }
-- @return 项数组 { {A=系数多项式, f=因子, k=幂次}, ... }；仅支持一次/二次因子，分解失败返回 nil
local function partial_fractions(num, dens)
    local out = {}
    local curN = num
    for idx = 1, #dens do
        local f = dens[idx].p
        local degf = #f - 1
        if degf < 1 or degf > 2 then return nil end
        local m = dens[idx].m
        -- G = ∏_{j>idx} p_j^{m_j} (已处理因子已消去)
        local G = { ONE }
        for j = idx + 1, #dens do
            for _ = 1, dens[j].m do G = poly_mul(G, dens[j].p) end
        end
        local Gmod = p_mod(G, f)
        local invG
        if degf == 1 then
            local r = Gmod[1] or ZERO
            if is_zero(r) then return nil end
            invG = { E.div(ONE, r) }
        else
            invG = quad_inv_mod(Gmod, f[2] or ZERO, f[1] or ZERO)
            if not invG then return nil end
        end
        for k = m, 1, -1 do
            local Nmod = p_mod(curN, f)
            local A
            if degf == 1 then
                A = { E.mul(Nmod[1] or ZERO, invG[1]) }
            else
                A = quad_mul_mod(Nmod, invG, f[2] or ZERO, f[1] or ZERO)
            end
            out[#out + 1] = { A = A, f = f, k = k }
            local AG = poly_mul(A, G)
            local diff = poly_add(curN, poly_scale(AG, E.num(-1)))
            local q, r = p_divmod_monic(diff, f)
            if not q then return nil end
            local nz = false
            for _, c in ipairs(r) do if not node_is_zero(c) then nz = true; break end end
            if nz then return nil end
            curN = q
        end
    end
    for _, c in ipairs(curN) do
        if not node_is_zero(c) then return nil end
    end
    return out
end

-- 二次因子 s^2+b s+c 配方为 (s+h)^2+square，并给出对应的 sin/sinh 型基函数。
-- @param b 一次项系数
-- @param c 常数项
-- @param t 时间变量名
-- @return h 节点, square 节点, w 节点, sinL 节点, cosL 节点
local function quad_shift_basis(b, c, t)
    local h = E.div(b, E.num(2))
    local square = E.sub(c, E.mul(h, h))
    local sg = sign_of(square)
    local w, sinL, cosL
    if sg and sg < 0 then
        w = E.sqrt(E.neg(square))
        local phase = E.mul(w, t)
        sinL = E.div(E.call("sinh", phase), w)
        cosL = E.call("cosh", phase)
    else
        w = E.sqrt(square)
        local phase = E.mul(w, t)
        sinL = E.div(E.call("sin", phase), w)
        cosL = E.call("cos", phase)
    end
    return h, square, w, sinL, cosL
end

-- (s^2+b)^(-k-1) 的逆变换核（sinL=sin(wt)/w，cosL=cos(wt)），按 k 在偶/奇次幂之间递推系数。
-- @param k 幂次参数，对应分母 (s^2+b)^(k+1)
-- @param b 配方后的常数项
-- @param sinL 基函数 sin(wt)/w
-- @param cosL 基函数 cos(wt)
-- @param t 时间变量名
-- @return 像原函数节点
local function quad_power_inv(k, b, sinL, cosL, t)
    local order = k
    -- n! 阶乘（n 为非负整数 -> 整数）
    local function fac(n) local f = 1; for i = 2, n do f = f * i end; return f end
    local coef = E.div(ONE, E.num(fac(order)))
    local x = E.mul(E.neg(b), E.mul(t, t))
    local even, odd = ZERO, ZERO
    for j = k, 0, -1 do
        if j % 2 == 1 then
            odd = is_zero(odd) and coef or E.add(coef, E.mul(x, odd))
        else
            even = is_zero(even) and coef or E.add(coef, E.mul(x, even))
        end
        if j > 0 then
            local d = k - j + 1
            local ratio = E.div(E.mul(j, E.add(order, d)), E.mul(2, d))
            coef = E.mul(coef, ratio)
        end
    end
    local numerator = E.sub(E.mul(even, sinL), E.mul(odd, E.mul(t, cosL)))
    local denom = E.pow(E.mul(2, b), order)
    return E.div(numerator, denom)
end

-- 1/Q^m 的无移位逆变换核（配方后为 (s+h)^2+square，先忽略平移 h）。
-- @param m 幂次
-- @param b 一次项系数
-- @param c 常数项
-- @param t 时间变量名
-- @return 像原函数节点
local function quad_inv_one_noshift(m, b, c, t)
    local h, square, w, sinL, cosL = quad_shift_basis(b, c, t)
    if m == 1 then return sinL end
    return quad_power_inv(m - 1, square, sinL, cosL, t)
end

-- 1/Q^m 的逆变换：取无移位核，再乘 e^{-h t} 补回配方平移。
-- @param m 幂次
-- @param b 一次项系数
-- @param c 常数项
-- @param t 时间变量名
-- @return 像原函数节点
local function quad_inv_one(m, b, c, t)
    local h = E.div(b, E.num(2))
    local g = quad_inv_one_noshift(m, b, c, t)
    if not is_zero(h) then g = E.mul(E.call("exp", E.mul(E.neg(h), t)), g) end
    return g
end

-- s/Q^m 的逆变换：m=1 时为 cosL，m>1 时为 t/(2(m-1)) 倍 1/Q^{m-1} 核，最后乘 e^{-h t}。
-- @param m 幂次
-- @param b 一次项系数
-- @param c 常数项
-- @param t 时间变量名
-- @return 像原函数节点
local function quad_inv_s(m, b, c, t)
    local h = E.div(b, E.num(2))
    local g
    if m == 1 then
        local _, _, _, _, cosL = quad_shift_basis(b, c, t)
        g = cosL
    else
        g = E.mul(E.div(t, E.mul(2, m - 1)), quad_inv_one_noshift(m - 1, b, c, t))
    end
    if not is_zero(h) then g = E.mul(E.call("exp", E.mul(E.neg(h), t)), g) end
    return g
end

-- (A0 + A1 s)/Q^m 的逆变换：把 A1 s 项归到 s/Q^m，剩余常数 A0 - A1 h 项归到 1/Q^m。
-- @param A0 常数部分分子系数
-- @param A1 s 的一次部分分子系数
-- @param b 一次项系数
-- @param c 常数项
-- @param m 幂次
-- @param t 时间变量名
-- @return 像原函数节点
local function quad_term_inv(A0, A1, b, c, m, t)
    local h = E.div(b, E.num(2))
    local beta = E.sub(A0, E.mul(A1, h))
    local terms = {}
    if not is_zero(A1) then
        local v = quad_inv_s(m, b, c, t)
        terms[#terms + 1] = E.mul(A1, v)
    end
    if not is_zero(beta) then
        local v = quad_inv_one(m, b, c, t)
        terms[#terms + 1] = E.mul(beta, v)
    end
    return sum_nodes(terms)
end

-- 线性因子 (s-p)^k 的逆变换：A * t^{k-1}/(k-1)! * e^{p t}，其中 p 为因子常数项的相反数。
-- @param A 分子系数节点
-- @param f 首一线性因子系数表 {c0, 1}
-- @param k 幂次
-- @param t 时间变量名
-- @return 像原函数节点
local function linear_term_inv(A, f, k, t)
    local c0 = f[1] or ZERO
    local p = E.neg(c0)
    local deg = k - 1
    local val
    if deg == 0 then
        val = ONE
    else
        local fac = 1
        for i = 2, deg do fac = fac * i end
        val = E.div(E.pow(t, deg), fac)
    end
    if not is_zero(p) then
        val = E.mul(E.call("exp", E.mul(p, t)), val)
    end
    return E.mul(A, val)
end

-- 有理函数反 Laplace：真分式经部分分式分解后逐项逆变换，并记录 t 与收敛域的充分条件。
-- @param e 节点
-- @param s 像变量名
-- @param t 原变量名
-- @return 原函数节点；非有理函数、常数或假分式（需 delta 分布）返回 nil
local function inverse_laplace_rational(e, s, t)
    local R0 = to_rat(e, s)
    if not R0 then return nil end
    local dens, num = R0.dens, R0.num
    if #dens == 0 then
        if #num == 0 then return ZERO end
        return nil -- 多项式/常数需要 delta 分布
    end
    local dD = 0
    for _, f in ipairs(dens) do dD = dD + (#f.p - 1) * f.m end
    if (#num - 1) >= dD then
        return nil
    end
    local terms = partial_fractions(num, dens)
    if not terms then return nil end
    local out = {}
    for _, term in ipairs(terms) do
        local f = term.f
        local k = term.k
        local val
        if #f - 1 == 1 then
            val = linear_term_inv(term.A[1] or ZERO, f, k, t)
        else
            local b = f[2] or ZERO
            local c = f[1] or ZERO
            local A0 = term.A[1] or ZERO
            local A1 = term.A[2] or ZERO
            val = quad_term_inv(A0, A1, b, c, k, t)
        end
        out[#out + 1] = val
    end
    local res = sum_nodes(out)
    if not is_one(R0.scalar) then res = E.mul(R0.scalar, res) end
    -- 充分条件: t 为实数且非负; 收敛域 Re(s) 大于各奇点实部
    add_cond("real", E.sym(t))
    add_cond("nonnegative", E.sym(t))
    for _, f in ipairs(dens) do
        local deg = #f.p - 1
        if deg == 1 then
            local pole = E.neg(f.p[1] or ZERO)
            if is_zero(simp(pole)) then
                add_cond("positive", E.sym(s))
            else
                add_cond("positive", E.sub(E.sym(s), simp(pole)))
            end
        elseif deg == 2 then
            local b = f.p[2] or ZERO
            local c = f.p[1] or ZERO
            local h = E.div(b, E.num(2))
            local sq = simp(E.sub(c, E.mul(h, h)))
            local sgn = sign_of(sq)
            if sgn == nil and not is_zero(sq) then add_cond("nonzero", sq) end
            local bound
            if sgn and sgn > 0 then bound = h
            elseif sgn and sgn < 0 then bound = E.add(h, E.sqrt(E.neg(sq)))
            else bound = E.add(h, E.sqrt(E.call("abs", sq))) end
            if is_zero(simp(bound)) then
                add_cond("positive", E.sym(s))
            else
                add_cond("positive", E.sub(E.sym(s), simp(bound)))
            end
        end
    end
    return simp(res)
end

-- 识别 ln(s)*s^p（p 与 s 无关）；ln(s) 单独出现视为 p=0。
-- @param e 节点
-- @param s 变量名
-- @return p 节点；不是该结构返回 nil
local function ln_s_power(e, s)
    -- 判断节点是否为以 s 为自变量的 ln(s) 调用（节点 -> 布尔）
    local function is_ln_s(f)
        return f.k == "call" and f.name == "ln" and #f.args == 1
            and f.args[1].k == "sym" and f.args[1].name == s
    end
    -- 单项式 s^e 的指数：s 本身记为 1，s^e 取 e，其他返回 nil（节点 -> 指数节点或 nil）
    local function monomial_exp(f)
        if f.k == "sym" and f.name == s then return ONE end
        if f.k == "pow" and f.b.k == "sym" and f.b.name == s and not depends(f.e, s) then
            return f.e
        end
        return nil
    end
    if is_ln_s(e) then return ZERO end
    if e.k ~= "mul" then return nil end
    local lncount, p = 0, nil
    for i = 1, #e.args do
        local f = e.args[i]
        if is_ln_s(f) then
            lncount = lncount + 1
        else
            local ex = monomial_exp(f)
            if not ex then return nil end
            p = p and E.add(p, ex) or ex
        end
    end
    if lncount ~= 1 or p == nil then return nil end
    return simp(p)
end

-- 幂/对数律反变换：
-- s^p (Re p<0) -> t^(-p-1)/gamma(-p)；
-- ln(s)*s^p (Re p<0) -> t^(-p-1)*(digamma(-p)-ln(t))/gamma(-p)。
-- @param e 节点
-- @param s 像变量名
-- @param t 原变量名
-- @return 原函数节点；不适用或发散返回 nil
local function inverse_laplace_power(e, s, t)
    local snode, tnode = E.sym(s), E.sym(t)
    local p_ln = ln_s_power(e, s)
    if p_ln ~= nil then
        local order = simp(E.neg(p_ln))
        local invalid = false
        if order.k == "num" then
            invalid = R.cmp(order.r, R.zero) <= 0
        else
            local ov = numval(order)
            if ov and ov <= 0 then invalid = true end
        end
        if invalid then return nil end
        if sign_of(order) ~= 1 then add_cond("positive", order) end
        add_cond("positive", snode)
        add_cond("real", tnode)
        add_cond("positive", tnode)
        local tpart = E.pow(tnode, E.sub(order, ONE))
        local val = E.mul(tpart, E.sub(E.call("digamma", order), E.call("ln", tnode)))
        return E.div(val, E.call("gamma", order))
    end
    if e.k == "pow" and e.b.k == "sym" and e.b.name == s and not depends(e.e, s) then
        local order = simp(E.neg(e.e))
        if is_zero(order) then return nil end
        if order.k == "num" then
            if R.cmp(order.r, R.zero) <= 0 then return nil end
        else
            local ov = numval(order)
            if ov and ov <= 0 then return nil end
        end
        -- 正整数阶负幂 (1/s^k) 交给有理函数路径, 结果更简洁
        if order.k == "num" and int_value(order) and int_value(order) >= 1 then return nil end
        if sign_of(order) ~= 1 then add_cond("positive", order) end
        add_cond("positive", snode)
        add_cond("real", tnode)
        local deg = E.sub(order, ONE)
        local ds = sign_of(deg)
        if ds == 0 or ds == 1 then
            add_cond("nonnegative", tnode)
        else
            add_cond("positive", tnode)
        end
        return E.div(E.pow(tnode, deg), E.call("gamma", order))
    end
    return nil
end

local inverse_laplace_core

-- 延迟定理：exp(-sigma s) F(s) -> f(t-sigma)*heaviside(t-sigma)；sigma 为负数值时按超前 f(t+|sigma|) 处理。
-- @param f F(s) 的逆变换结果节点
-- @param sigma 延迟量节点
-- @param s 像变量名
-- @param t 原变量名
-- @return 原函数节点
local function inverse_laplace_delay(f, sigma, s, t)
    if is_zero(sigma) then return f end
    local c = cmp_const(sigma, ZERO)
    local shifted = simp(E.subs(f, t, E.sub(E.sym(t), sigma)))
    if c and c < 0 then return shifted end
    local stepf = E.call("heaviside", E.sub(E.sym(t), sigma))
    return E.mul(shifted, stepf)
end

-- 检测乘积中的 exp(线性 in s) 因子并应用延迟/超前；余式与 s 无关时给出 delta 冲激。
-- @param e 节点
-- @param s 像变量名
-- @param t 原变量名
-- @return 结果节点, 是否已处理（布尔）
local function inverse_laplace_shift(e, s, t)
    local factors = (e.k == "mul") and e.args or { e }
    local rest = {}
    local shift_rate, offset = ZERO, ZERO
    local found = false
    for i = 1, #factors do
        local f = factors[i]
        local handled = false
        if f.k == "call" and f.name == "exp" and #f.args == 1 then
            local a, b = affine_in(f.args[1], s)
            if a and not is_zero(a) then
                found = true; handled = true
                shift_rate = E.add(shift_rate, a)
                offset = E.add(offset, b)
            end
        end
        if not handled then rest[#rest + 1] = f end
    end
    if not found then return nil, false end
    local F
    if #rest == 0 then F = ONE
    elseif #rest == 1 then F = rest[1]
    else F = E.mul(rest) end
    F = simp(F)
    if is_zero(F) then return ZERO, true end
    local sigma = simp(E.neg(shift_rate))
    local weight = is_zero(offset) and ONE or E.call("exp", offset)
    local res
    if not depends(F, s) then
        -- 纯冲激: c*exp(-sigma*s) -> c*delta(t-sigma)
        local cs = cmp_const(sigma, ZERO)
        if cs and cs < 0 then return ZERO, true end
        res = E.mul(F, E.call("dirac_delta", E.sub(E.sym(t), sigma)))
    else
        local mark = active_conds and (#active_conds + 1) or nil
        local f = inverse_laplace_core(F, s, t)
        if not f then return nil, true end
        res = inverse_laplace_delay(f, sigma, s, t)
        if mark then shift_conds_since(mark, t, sigma) end
    end
    return E.mul(weight, res), true
end

-- 反 Laplace 核心递推：线性、常数系数提取、指数延迟/超前、幂与对数律，最后走有理函数路径。
-- @param e 节点
-- @param s 像变量名
-- @param t 原变量名
-- @return 原函数节点；无法求值返回 nil
inverse_laplace_core = function(e, s, t)
    e = simp(e)
    if is_zero(e) then return ZERO end
    if not depends(e, s) then return nil end -- 常数/多项式部分需要 delta
    if e.k == "add" then
        local out = {}
        for i = 1, #e.args do
            local r = inverse_laplace_core(e.args[i], s, t)
            if not r then return nil end
            out[#out + 1] = r
        end
        return sum_nodes(out)
    end
    local sh, handled = inverse_laplace_shift(e, s, t)
    if handled then return sh end
    if e.k == "mul" then
        local coeff, rest = ONE, {}
        for i = 1, #e.args do
            local f = e.args[i]
            if not depends(f, s) then coeff = E.mul(coeff, f) else rest[#rest + 1] = f end
        end
        if #rest == 0 then return nil end
        if #rest < #e.args then
            local re = (#rest == 1) and rest[1] or E.mul(rest)
            local r = inverse_laplace_core(re, s, t)
            if not r then return nil end
            return E.mul(coeff, r)
        end
    end
    local pw = inverse_laplace_power(e, s, t)
    if pw then return pw end
    return inverse_laplace_rational(e, s, t)
end

-- 反拉普拉斯变换 f(t) = L^{-1}{F(s)}。
-- @param expr 像函数表达式（节点、字符串或数字）
-- @param s 像变量名（字符串或符号节点）
-- @param t 原变量名（字符串或符号节点）
-- @param opts 可选选项表，opts.conditions 为真时返回带条件的 conditional 节点
-- @return 原函数节点；无法求值时返回未求值的 inverse_laplace(...) 调用节点
function M.inverse_laplace(expr, s, t, opts)
    local sn, tn = varname(s), varname(t)
    local e = to_node(expr)
    local ok, res = run_transform(opts, function() return inverse_laplace_core(e, sn, tn) end)
    if ok then return res end
    return uneval("inverse_laplace", e, E.sym(sn), E.sym(tn))
end

------------------------------------------------------------------------------
-- Fourier 变换
------------------------------------------------------------------------------
-- 从 exp(参数) 中识别高斯型 exp(-rate*var^2)，返回衰减率 rate。
-- @param e exp 调用节点
-- @param var 变量名
-- @return rate 节点；参数不是纯二次单项式时返回 nil
local function gaussian_rate(e, var)
    local arg = e.args[1]
    local p = poly_coeffs_nodes(arg, var)
    if p and #p == 3 then
        if is_zero(p[1]) and is_zero(p[2]) then
            return E.neg(p[3])
        end
    end
    return nil
end

-- 从 exp(参数) 中识别双边指数 exp(-rate*|var|)，返回衰减率 rate。
-- @param e exp 调用节点
-- @param var 变量名
-- @return rate 节点；不匹配返回 nil
local function decay_rate(e, var)
    local arg = e.args[1]
    local parts
    if arg.k == "mul" then parts = arg.args else parts = { arg } end
    local coef, absnode = ONE, nil
    for i = 1, #parts do
        local f = parts[i]
        if f.k == "call" and f.name == "abs" and #f.args == 1 and f.args[1].k == "sym" and f.args[1].name == var then
            if absnode then return nil end
            absnode = f
        elseif not depends(f, var) then
            coef = E.mul(coef, f)
        else
            return nil
        end
    end
    if not absnode then return nil end
    return E.neg(coef)
end

local fourier_core

-- Fourier 核心：线性、乘积常数因子、高斯 exp(-a t^2) 与双边指数 exp(-a|t|) 表项。
-- @param e 节点
-- @param t 原变量名
-- @param w 频域变量名
-- @return 频谱节点；不适用返回 nil
fourier_core = function(e, t, w)
    e = simp(e)
    if is_zero(e) then return ZERO end
    if e.k == "add" then
        local out = {}
        for i = 1, #e.args do
            local r = fourier_core(e.args[i], t, w)
            if not r then return nil end
            out[#out + 1] = r
        end
        return sum_nodes(out)
    end
    if not depends(e, t) then
        return nil -- 非零常数积分发散
    end
    if e.k == "mul" then
        local coeff, rest = ONE, {}
        for i = 1, #e.args do
            local f = e.args[i]
            if not depends(f, t) then coeff = E.mul(coeff, f) else rest[#rest + 1] = f end
        end
        if #rest == 0 then return nil end
        if #rest < #e.args then
            local re = (#rest == 1) and rest[1] or E.mul(rest)
            local r = fourier_core(re, t, w)
            if not r then return nil end
            return E.mul(coeff, r)
        end
    end
    if e.k == "call" and e.name == "exp" and #e.args == 1 then
        local rate = gaussian_rate(e, t)
        if rate and assume_positive(rate) then
            local pi = E.sym("pi")
            local scale = E.sqrt(E.div(pi, rate))
            local ex = E.call("exp", E.neg(E.div(E.pow(w, 2), E.mul(4, rate))))
            return E.mul(scale, ex)
        end
        local drate = decay_rate(e, t)
        if drate and assume_positive(drate) then
            return E.div(E.mul(2, drate), E.add(E.pow(drate, 2), E.pow(w, 2)))
        end
    end
    return nil
end

-- 多项式 P(t) 作用于频谱：P(t) -> P(I d/dw)。
-- @param G 基函数的频谱节点
-- @param coeffs 多项式 P 的系数数组
-- @param w 频域变量名
-- @return 求和节点；求导失败返回 nil
local function apply_poly_fourier(G, coeffs, w)
    local D = require("cas.diff")
    local res = {}
    local cur = G
    for k = 0, #coeffs - 1 do
        local c = coeffs[k + 1]
        if not is_zero(c) then
            local term = E.mul(c, cur)
            if k > 0 then term = E.mul(E.pow(I_NODE, k), term) end
            res[#res + 1] = term
        end
        if k < #coeffs - 1 then
            local ok, d = pcall(D.diff, cur, w)
            if not ok or not d then return nil end
            d = unwrap_conditional(d)
            cur = simp(d)
        end
    end
    return sum_nodes(res)
end

-- F{erf(a t)} = 2 exp(-w^2/(4a^2))/(I w)；erfc 由 1-erf 得 2*pi*delta(w) 减去该式。符号 a 按正约定，a<0 用奇性变号。
-- @param e 函数调用节点
-- @param t 原变量名
-- @param w 频域变量名
-- @return 频谱节点；不适用返回 nil
local function fourier_erf(e, t, w)
    if e.k ~= "call" or (e.name ~= "erf" and e.name ~= "erfc") or #e.args ~= 1 then return nil end
    local a, b = affine_in(e.args[1], t)
    if not a or not is_zero(b) or is_zero(a) then return nil end
    local sa = sign_of(a)
    if sa == nil then sa = 1 end
    if sa == 0 then return nil end
    local a2 = E.mul(a, a)
    local g = E.mul(2, E.call("exp", E.neg(E.div(E.mul(w, w), E.mul(4, a2)))))
    local branch = E.div(g, E.mul(I_NODE, w))
    if sa < 0 then branch = E.neg(branch) end
    if e.name == "erf" then return branch end
    return E.sub(E.mul(2, E.mul(PI_NODE, E.call("dirac_delta", E.sym(w)))), branch)
end

-- 单个阶跃/符号函数的 Fourier（分布意义）：H(t-r) -> pi*delta(w)+e^{-I w r}/(I w)，sign 为其两倍，反向阶跃取负。
-- @param e 函数调用节点
-- @param t 原变量名
-- @param w 频域变量名
-- @return 频谱节点；不适用返回 nil
local function fourier_step_sign(e, t, w)
    if e.k ~= "call" or #e.args ~= 1 then return nil end
    local name = e.name
    if not (STEP_NAMES[name] or name == "sign") then return nil end
    local a, b = affine_in(e.args[1], t)
    if not a then return nil end
    if is_zero(a) then return nil end
    local sa = sign_of(a)
    if sa == nil then sa = 1 end
    local r = simp(E.div(E.neg(b), a))
    local phase = is_zero(r) and ONE or E.call("exp", E.mul(E.neg(I_NODE), E.mul(w, r)))
    local invw = E.div(phase, E.mul(I_NODE, w))
    if name == "sign" then
        local r2 = E.mul(2, invw)
        if sa < 0 then r2 = E.neg(r2) end
        return r2
    end
    -- heaviside(t-r) = pi*delta(w) + e^{-I w r}/(I w); H(r-t) = 1 - H(t-r)
    local dpart = E.mul(PI_NODE, E.call("dirac_delta", E.sym(w)))
    if sa > 0 then return E.add(dpart, invw) end
    return E.sub(dpart, invw)
end

-- 阶跃乘衰减指数：F{H(t-r) exp(p t+q)} = exp(q+p r) e^{-I w r}/(-p+I w)，要求 Re(p)<0。
-- @param e 节点
-- @param t 原变量名
-- @param w 频域变量名
-- @return 频谱节点；不适用返回 nil
local function fourier_step_decay(e, t, w)
    if e.k ~= "mul" then return nil end
    local step_r = nil
    local p, q = nil, ZERO
    for i = 1, #e.args do
        local f = e.args[i]
        if f.k == "call" and (STEP_NAMES[f.name] or f.name == "sign") and #f.args == 1 then
            if step_r ~= nil or f.name == "sign" then return nil end
            local a, b = affine_in(f.args[1], t)
            if not a or is_zero(a) then return nil end
            local sa = sign_of(a)
            if sa == nil then sa = 1 end
            if sa < 0 then return nil end
            step_r = simp(E.div(E.neg(b), a))
        elseif f.k == "call" and f.name == "exp" and #f.args == 1 then
            local a, b = affine_in(f.args[1], t)
            if not a or p ~= nil then return nil end
            p = simp(a)
            q = simp(b)
        else
            return nil
        end
    end
    if step_r == nil or p == nil then return nil end
    if not assume_positive(E.neg(p)) then return nil end
    local pref = E.mul(E.call("exp", q), E.mul(E.call("exp", E.mul(p, step_r)),
        E.call("exp", E.mul(E.neg(I_NODE), E.mul(w, step_r)))))
    return E.div(pref, E.add(E.neg(p), E.mul(I_NODE, w)))
end

-- 判断表达式中是否含 delta 分布（节点 -> 布尔）
local function contains_delta(e)
    if e.k == "call" and (e.name == "dirac_delta" or e.name == "delta") then return true end
    local ch = Nd.children(e)
    for i = 1, #ch do
        if contains_delta(ch[i]) then return true end
    end
    return false
end

-- 有限区间 [lo,hi] 上多项式 P(t) 的 Fourier：∫ P(u) e^{-I w u} du，解 (I w)Q - Q' = P，原函数取 -e^{-I w u} Q(u)。
-- @param P 多项式系数数组
-- @param lo 区间下限节点
-- @param hi 区间上限节点
-- @param w 频域变量名
-- @return 频谱节点
local function fourier_interval_moment(P, lo, hi, w)
    local a = E.mul(I_NODE, E.sym(w))
    local inva = E.div(ONE, a)
    local d = #P - 1
    local Q = {}
    Q[d + 1] = E.mul(P[d + 1] or ZERO, inva)
    for k = d - 1, 0, -1 do
        local pk = P[k + 1] or ZERO
        local nxt = E.mul(E.num(k + 1), Q[k + 2] or ZERO)
        Q[k + 1] = E.mul(E.add(pk, nxt), inva)
    end
    -- 用 Horner 法求多项式 Q 在 x 处的值（x 为节点 -> 化简后的节点）
    local function evalQ(x)
        local acc = ZERO
        for k = d, 0, -1 do
            local q = Q[k + 1] or ZERO
            if is_zero(acc) then acc = q else acc = E.add(E.mul(acc, x), q) end
        end
        return simp(acc)
    end
    -- Fourier 原函数在端点 p 处的值 Q(p)*e^{-a p}，p=0 时省略指数因子（p 为节点 -> 节点）
    local function endpoint(p)
        local q = evalQ(p)
        if is_zero(q) then return ZERO end
        if is_zero(p) then return q end
        return E.mul(q, E.call("exp", E.mul(E.neg(a), p)))
    end
    return E.sub(endpoint(lo), endpoint(hi))
end

-- 有限区间上常数 v 的 Fourier：2 v e^{-I w c} sin(h w)/w，其中 c=(lo+hi)/2，h=(hi-lo)/2。
-- @param v 常数值节点
-- @param lo 区间下限节点
-- @param hi 区间上限节点
-- @param w 频域变量名
-- @return 频谱节点
local function fourier_const_interval(v, lo, hi, w)
    local width = E.sub(hi, lo)
    local center = E.div(E.add(hi, lo), E.num(2))
    local half = E.div(width, E.num(2))
    local scale = E.mul(E.num(2), v)
    if not is_zero(simp(center)) then
        scale = E.mul(scale, E.call("exp", E.mul(E.neg(I_NODE), E.mul(w, center))))
    end
    return E.div(E.mul(scale, E.call("sin", E.mul(half, w))), E.sym(w))
end

-- 把分段/阶跃/符号表达式按区间逐段做 Fourier（分布意义）：
-- 有限区间常数走 sin 公式、多项式走区间矩积分；半无限区间用 H(t-r)/H(r-t) 分布；全直线常数给 2*pi*v*delta(w)。
-- @param e 节点
-- @param t 原变量名
-- @param w 频域变量名
-- @return 频谱节点；无分段结构或无法处理返回 nil
local function fourier_piecewise(e, t, w)
    local segs = segments_of(e, t)
    if not segs or segs == false then return nil end
    if #segs == 0 then return ZERO end
    local out = {}
    local delta_w = E.call("dirac_delta", E.sym(w))
    local iw = E.mul(I_NODE, E.sym(w))
    -- 半直线分布像：v 乘以 pi*delta(w) 加（rightward）或减（leftward）e^{-I w r}/(I w)
    local function half_line(v, r, rightward)
        local phase = is_zero(r) and ONE or E.call("exp", E.mul(E.neg(I_NODE), E.mul(w, r)))
        local part
        if rightward then
            part = E.add(E.mul(PI_NODE, delta_w), E.div(phase, iw))
        else
            part = E.sub(E.mul(PI_NODE, delta_w), E.div(phase, iw))
        end
        return E.mul(v, part)
    end
    for i = 1, #segs do
        local iv, val = segs[i].iv, segs[i].val
        if not is_zero(val) then
            local lo_inf = iv.lo.k == "inf"
            local hi_inf = iv.hi.k == "inf"
            if lo_inf and hi_inf then
                if depends(val, t) then return nil end
                out[#out + 1] = E.mul(E.num(2), PI_NODE, val, delta_w)
            elseif lo_inf then
                if depends(val, t) then return nil end
                out[#out + 1] = half_line(val, iv.hi, false)
            elseif hi_inf then
                if depends(val, t) then return nil end
                out[#out + 1] = half_line(val, iv.lo, true)
            else
                if not depends(val, t) then
                    out[#out + 1] = fourier_const_interval(val, iv.lo, iv.hi, w)
                else
                    local P = poly_coeffs_nodes(val, t)
                    if not P then return nil end
                    out[#out + 1] = fourier_interval_moment(P, iv.lo, iv.hi, w)
                end
            end
        end
    end
    return sum_nodes(out)
end

local fourier_ext

-- Fourier 扩展入口：处理 delta、常数、erf、阶跃/符号、阶跃乘指数、分段，再处理多项式乘基函数，最后交给 fourier_core。
-- @param e 节点
-- @param t 原变量名
-- @param w 频域变量名
-- @return 频谱节点；无法变换返回 nil
fourier_ext = function(e, t, w)
    e = simp(e)
    if is_zero(e) then return ZERO end
    if e.k == "add" then
        local out = {}
        for i = 1, #e.args do
            local r = fourier_ext(e.args[i], t, w)
            if not r then return nil end
            out[#out + 1] = r
        end
        return sum_nodes(out)
    end
    -- delta 冲激
    local deltas, rest = extract_deltas(e, t)
    if deltas then
        if #deltas > 1 then return nil end
        local d = deltas[1]
        local val = rest
        if depends(rest, t) then val = simp(E.subs(rest, t, d.r)) end
        val = eval_special_const(val)
        if val == nil then return nil end
        local res = E.mul(d.w, val)
        if not is_zero(d.r) then
            res = E.mul(res, E.call("exp", E.mul(E.neg(I_NODE), E.mul(w, d.r))))
        end
        return simp(res)
    end
    if not depends(e, t) then
        -- 常量 -> 2*pi*c*delta(w)
        return E.mul(2, PI_NODE, e, E.call("dirac_delta", E.sym(w)))
    end
    local er = fourier_erf(e, t, w)
    if er then return er end
    local ss = fourier_step_sign(e, t, w)
    if ss then return ss end
    local sd = fourier_step_decay(e, t, w)
    if sd then return sd end
    local pw = fourier_piecewise(e, t, w)
    if pw then return pw end
    if e.k == "mul" then
        local coeff, restf = ONE, {}
        for i = 1, #e.args do
            local f = e.args[i]
            if not depends(f, t) then coeff = E.mul(coeff, f) else restf[#restf + 1] = f end
        end
        if #restf == 0 then return nil end
        if #restf < #e.args then
            local re = (#restf == 1) and restf[1] or E.mul(restf)
            local r = fourier_ext(re, t, w)
            if not r then return nil end
            return E.mul(coeff, r)
        end
        -- 多项式 × 基函数
        local poly_args, other = {}, {}
        for i = 1, #e.args do
            local f = e.args[i]
            if poly_coeffs_nodes(f, t) then poly_args[#poly_args + 1] = f
            else other[#other + 1] = f end
        end
        if #poly_args > 0 and #other > 0 then
            local base = (#other == 1) and other[1] or E.mul(other)
            local G = fourier_ext(base, t, w)
            if not G then return nil end
            local P = { ONE }
            for i = 1, #poly_args do P = poly_mul(P, poly_coeffs_nodes(poly_args[i], t)) end
            -- 多项式 × 阶跃/符号会产生 delta 导数 (无法用当前节点规范干净表示) -> 保持未求值
            if #P > 1 and contains_delta(G) then return nil end
            return apply_poly_fourier(G, P, w)
        end
    end
    return fourier_core(e, t, w)
end

-- 连续傅里叶变换 F(w) = ∫ f(t) e^{-I w t} dt。
-- @param expr 时域表达式（节点、字符串或数字）
-- @param t 时域变量名（字符串或符号节点）
-- @param w 频域变量名（字符串或符号节点）
-- @param opts 可选选项表，opts.conditions 为真时返回带条件的 conditional 节点
-- @return 频谱节点；无法求值时返回未求值的 fourier(...) 调用节点
function M.fourier(expr, t, w, opts)
    local tn, wn = varname(t), varname(w)
    local e = to_node(expr)
    local ok, res = run_transform(opts, function()
        local r = fourier_ext(e, tn, wn)
        if r then add_cond("real", E.sym(wn)) end
        return r
    end)
    if ok then return res end
    return uneval("fourier", e, E.sym(tn), E.sym(wn))
end

local inverse_fourier_core

-- 逆 Fourier 核心：线性、乘积常数因子、高斯 exp(-a w^2) 与 Lorentzian 1/(a^2+w^2)。
-- @param e 节点
-- @param w 频域变量名
-- @param t 时域变量名
-- @return 时域节点；不适用返回 nil
inverse_fourier_core = function(e, w, t)
    e = simp(e)
    if is_zero(e) then return ZERO end
    if e.k == "add" then
        local out = {}
        for i = 1, #e.args do
            local r = inverse_fourier_core(e.args[i], w, t)
            if not r then return nil end
            out[#out + 1] = r
        end
        return sum_nodes(out)
    end
    if not depends(e, w) then return nil end
    if e.k == "mul" then
        local coeff, rest = ONE, {}
        for i = 1, #e.args do
            local f = e.args[i]
            if not depends(f, w) then coeff = E.mul(coeff, f) else rest[#rest + 1] = f end
        end
        if #rest == 0 then return nil end
        if #rest < #e.args then
            local re = (#rest == 1) and rest[1] or E.mul(rest)
            local r = inverse_fourier_core(re, w, t)
            if not r then return nil end
            return E.mul(coeff, r)
        end
    end
    if e.k == "call" and e.name == "exp" and #e.args == 1 then
        local rate = gaussian_rate(e, w)
        if rate and assume_positive(rate) then
            local pi = E.sym("pi")
            local scale = E.div(ONE, E.sqrt(E.mul(E.mul(4, rate), pi)))
            local ex = E.call("exp", E.neg(E.div(E.pow(t, 2), E.mul(4, rate))))
            return E.mul(scale, ex)
        end
    end
    if e.k == "pow" and int_value(e.e) == -1 then
        local den = e.b
        local p = poly_coeffs_nodes(den, w)
        if p and #p == 3 and is_zero(p[2]) then
            local P, Q = p[1], p[3]
            if not is_zero(P) and not is_zero(Q) then
                if assume_positive(E.div(P, Q)) then
                    local rate = E.sqrt(E.div(P, Q))
                    local coef = E.div(ONE, E.mul(E.mul(2, Q), rate))
                    return E.mul(coef, E.call("exp", E.neg(E.mul(rate, E.call("abs", t)))))
                end
            end
        end
    end
    return nil
end

local inverse_fourier_ext

-- 识别 coef/w 或 coef*exp(-b w^2)/w（coef 与 w 无关，b>0）。
-- @param e 节点
-- @param w 频域变量名
-- @return coef 节点, gauss 节点（无高斯因子时为 nil）；不匹配返回 nil
local function match_inverse_w(e, w)
    local factors
    if e.k == "mul" then factors = e.args elseif e.k == "pow" then factors = { e } else return nil end
    local coef, invw, gauss = ONE, false, nil
    for i = 1, #factors do
        local f = factors[i]
        if not depends(f, w) then
            coef = E.mul(coef, f)
        elseif f.k == "pow" and (f.b.k == "sym" and f.b.name == w) and int_value(f.e) == -1 and not invw then
            invw = true
        elseif f.k == "call" and f.name == "exp" and #f.args == 1 and gauss == nil then
            local b = gaussian_rate(f, w)
            if b and assume_positive(b) then gauss = b else return nil end
        else
            return nil
        end
    end
    if not invw then return nil end
    return simp(coef), gauss
end

-- 有限区间 [lo,hi] 上多项式 P(w) 的逆 Fourier：(1/(2*pi)) ∫ P(u) e^{I t u} du，解 (I t)Q + Q' = P，原函数 e^{I t u} Q(u)。
-- @param P 多项式系数数组
-- @param lo 区间下限节点
-- @param hi 区间上限节点
-- @param t 时域变量名
-- @return 时域节点
local function inverse_fourier_interval_moment(P, lo, hi, t)
    local a = E.mul(I_NODE, E.sym(t))
    local inva = E.div(ONE, a)
    local d = #P - 1
    local Q = {}
    Q[d + 1] = E.mul(P[d + 1] or ZERO, inva)
    for k = d - 1, 0, -1 do
        local pk = P[k + 1] or ZERO
        local nxt = E.mul(E.num(k + 1), Q[k + 2] or ZERO)
        Q[k + 1] = E.mul(E.sub(pk, nxt), inva)
    end
    -- 用 Horner 法求多项式 Q 在 x 处的值（x 为节点 -> 化简后的节点）
    local function evalQ(x)
        local acc = ZERO
        for k = d, 0, -1 do
            local q = Q[k + 1] or ZERO
            if is_zero(acc) then acc = q else acc = E.add(E.mul(acc, x), q) end
        end
        return simp(acc)
    end
    -- 逆 Fourier 原函数在端点 p 处的值 Q(p)*e^{a p}，p=0 时省略指数因子（p 为节点 -> 节点）
    local function endpoint(p)
        local q = evalQ(p)
        if is_zero(q) then return ZERO end
        if is_zero(p) then return q end
        return E.mul(q, E.call("exp", E.mul(a, p)))
    end
    local res = E.sub(endpoint(hi), endpoint(lo))
    return E.div(res, E.mul(2, PI_NODE))
end

-- 有限区间上常数 v 的逆 Fourier：v e^{I t c} sin(h t)/(pi t)，其中 c=(lo+hi)/2，h=(hi-lo)/2。
-- @param v 常数值节点
-- @param lo 区间下限节点
-- @param hi 区间上限节点
-- @param t 时域变量名
-- @return 时域节点
local function inverse_fourier_const_interval(v, lo, hi, t)
    local width = E.sub(hi, lo)
    local center = E.div(E.add(hi, lo), E.num(2))
    local half = E.div(width, E.num(2))
    local scale = E.mul(v, E.mul(E.call("sin", E.mul(half, t)), E.div(ONE, E.mul(PI_NODE, E.sym(t)))))
    if not is_zero(simp(center)) then
        scale = E.mul(scale, E.call("exp", E.mul(I_NODE, E.mul(center, t))))
    end
    return scale
end

-- 把分段/阶跃表达式逐段做逆 Fourier：全直线常数给 v*delta(t)，半无限段保持未求值，有限区间走常数公式或矩积分。
-- @param e 节点
-- @param w 频域变量名
-- @param t 时域变量名
-- @return 时域节点；无分段结构或无法处理返回 nil
local function inverse_fourier_piecewise(e, w, t)
    local segs = segments_of(e, w)
    if not segs or segs == false then return nil end
    if #segs == 0 then return ZERO end
    local out = {}
    for i = 1, #segs do
        local iv, val = segs[i].iv, segs[i].val
        if not is_zero(val) then
            local lo_inf = iv.lo.k == "inf"
            local hi_inf = iv.hi.k == "inf"
            if lo_inf and hi_inf then
                if depends(val, w) then return nil end
                out[#out + 1] = E.mul(val, E.call("dirac_delta", E.sym(t)))
            elseif lo_inf or hi_inf then
                -- 半无限频谱对应 delta + 主值 1/t, 保持未求值
                return nil
            else
                if not depends(val, w) then
                    out[#out + 1] = inverse_fourier_const_interval(val, iv.lo, iv.hi, t)
                else
                    local P = poly_coeffs_nodes(val, w)
                    if not P then return nil end
                    out[#out + 1] = inverse_fourier_interval_moment(P, iv.lo, iv.hi, t)
                end
            end
        end
    end
    return sum_nodes(out)
end

-- 逆 Fourier 扩展入口：处理 delta、常数、指数移位、coef/w 型与分段，最后交给 inverse_fourier_core。
-- @param e 节点
-- @param w 频域变量名
-- @param t 时域变量名
-- @return 时域节点；无法变换返回 nil
inverse_fourier_ext = function(e, w, t)
    e = simp(e)
    if is_zero(e) then return ZERO end
    if e.k == "add" then
        local out = {}
        for i = 1, #e.args do
            local r = inverse_fourier_ext(e.args[i], w, t)
            if not r then return nil end
            out[#out + 1] = r
        end
        return sum_nodes(out)
    end
    -- delta 分布: delta(w-r) -> exp(I r t)/(2 pi) (含乘积中的 delta 与缩放)
    do
        local deltas, rest = extract_deltas(e, w)
        if deltas then
            if #deltas > 1 then return nil end
            local d = deltas[1]
            local val = rest
            if depends(rest, w) then val = simp(E.subs(rest, w, d.r)) end
            val = eval_special_const(val)
            if val == nil then return nil end
            local res = E.mul(E.div(d.w, E.mul(2, PI_NODE)), val)
            if not is_zero(d.r) then
                res = E.mul(res, E.call("exp", E.mul(I_NODE, E.mul(d.r, E.sym(t)))))
            end
            return simp(res)
        end
    end
    if not depends(e, w) then
        -- 常量 -> c*delta(t)
        return E.mul(e, E.call("dirac_delta", E.sym(t)))
    end
    -- 指数移位因子 exp(k w + c): F^{-1}{e^{k w} G(w)} = g(t - I k)
    do
        local factors = (e.k == "mul") and e.args or { e }
        local rest, ksum, csum, found = {}, ZERO, ZERO, false
        for i = 1, #factors do
            local f = factors[i]
            local handled = false
            if f.k == "call" and f.name == "exp" and #f.args == 1 then
                local a, b = affine_in(f.args[1], w)
                if a and not is_zero(a) then
                    found = true; handled = true
                    ksum = E.add(ksum, a)
                    csum = E.add(csum, b)
                end
            end
            if not handled then rest[#rest + 1] = f end
        end
        if found then
            local F
            if #rest == 0 then F = ONE
            elseif #rest == 1 then F = rest[1]
            else F = E.mul(rest) end
            F = simp(F)
            if is_zero(F) then return ZERO end
            local weight = is_zero(csum) and ONE or E.call("exp", csum)
            local shift_t = E.mul(I_NODE, simp(ksum))
            local res
            if not depends(F, w) then
                res = E.mul(F, E.call("dirac_delta", E.sub(E.sym(t), shift_t)))
            else
                local g = inverse_fourier_ext(F, w, t)
                if not g then return nil end
                res = simp(E.subs(g, t, E.sub(E.sym(t), shift_t)))
            end
            return E.mul(weight, res)
        end
    end
    -- coef/w 与 coef*exp(-b w^2)/w
    do
        local coef, gauss = match_inverse_w(e, w)
        if coef then
            if gauss then
                local K = E.mul(coef, I_NODE)
                local arg = E.div(E.sym(t), E.mul(2, E.sqrt(gauss)))
                return E.mul(E.div(K, 2), E.call("erf", arg))
            else
                return E.mul(coef, E.mul(E.div(I_NODE, 2), E.call("sign", E.sym(t))))
            end
        end
    end
    local pw = inverse_fourier_piecewise(e, w, t)
    if pw then return pw end
    return inverse_fourier_core(e, w, t)
end

-- 逆傅里叶变换 f(t) = (1/(2*pi)) ∫ F(w) e^{I w t} dw。
-- @param expr 频谱表达式（节点、字符串或数字）
-- @param w 频域变量名（字符串或符号节点）
-- @param t 时域变量名（字符串或符号节点）
-- @param opts 可选选项表，opts.conditions 为真时返回带条件的 conditional 节点
-- @return 时域节点；无法求值时返回未求值的 inverse_fourier(...) 调用节点
function M.inverse_fourier(expr, w, t, opts)
    local wn, tn = varname(w), varname(t)
    local e = to_node(expr)
    local ok, res = run_transform(opts, function()
        local r = inverse_fourier_ext(e, wn, tn)
        if r then add_cond("real", E.sym(tn)) end
        return r
    end)
    if ok then return res end
    return uneval("inverse_fourier", e, E.sym(wn), E.sym(tn))
end

------------------------------------------------------------------------------
-- Z 变换: Σ f(n) z^{-n}
------------------------------------------------------------------------------
local EULERIAN = { [0] = { [0] = 1 } }
-- Eulerian 数 A(k,j)，带行缓存；递推 A(k,j) = (k-j)A(k-1,j-1) + (j+1)A(k-1,j)。
-- @param k 行号（非负整数）
-- @param j 列号
-- @return Eulerian 数（整数，越界为 0）
local function eulerian(k, j)
    if k == 0 then return j == 0 and 1 or 0 end
    if j < 0 or j >= k then return 0 end
    if EULERIAN[k] then return EULERIAN[k][j] end
    local prev = {}
    for i = 0, k - 1 do prev[i] = eulerian(k - 1, i) end
    local row = {}
    for jj = 0, k - 1 do
        local a = (jj > 0) and (k - jj) * (prev[jj - 1] or 0) or 0
        local b = (jj + 1) * (prev[jj] or 0)
        row[jj] = a + b
    end
    EULERIAN[k] = row
    return row[j] or 0
end

-- 把多项式 P(n) 的 Z 变换合并到公分母 (z-a)^(d+1)：常数项用 z(z-a)^d，高次项用 Eulerian 多项式。
-- @param P 多项式系数数组
-- @param a 指数底 a（节点）
-- @param z 像变量名
-- @return 有理式节点
local function z_poly_times_exp(P, a, z)
    local d = #P - 1
    local num = {}
    local Dpow = E.sub(z, a)
    for k = 0, d do
        local c = P[k + 1]
        if not is_zero(c) then
            local part
            if k == 0 then
                part = E.mul(z, E.pow(Dpow, d))
            else
                local ak = {}
                for j = 0, k - 1 do
                    local eu = eulerian(k, j)
                    if eu ~= 0 then
                        ak[#ak + 1] = E.mul(E.num(eu), E.pow(a, j + 1), E.pow(z, k - j))
                    end
                end
                part = E.mul(sum_nodes(ak), E.pow(Dpow, d - k))
            end
            num[#num + 1] = E.mul(c, part)
        end
    end
    local numerator = sum_nodes(num)
    local denominator = E.pow(Dpow, d + 1)
    return E.div(numerator, denominator)
end

-- 把被变换式分解为 weight * base^n * P(n) * 谐波/生成元 各部分，供 Z 变换闭式使用。
-- @param e 节点
-- @param n 离散变量名
-- @return weight 节点, base 节点, P 系数数组, harm 表（{kind,b,c} 或 nil）, gen 表（{kind,order,factorial} 或 nil）；分解失败返回 nil
local function z_decompose(e, n)
    local weight = ONE
    local base = ONE
    local P = { ONE }
    local harm = nil
    local gen = nil -- { kind=, order=, factorial= }
    local ok = true
    -- 判断节点是否就是离散变量 n（节点 -> 布尔）
    local function is_index(f) return f.k == "sym" and f.name == n end
    -- 把 exp(rate*n+off) 归入 base^n 与常数权重 weight（rate/off 为节点 -> 无）
    local function add_exp_rate(rate, off)
        if not is_zero(off) then weight = E.mul(weight, E.call("exp", off)) end
        base = E.mul(base, E.call("exp", rate))
    end
    -- 把 bb^(slope*n+off) 归入 base^n 与常数权重 weight（bb/slope/off 为节点 -> 无）
    local function add_pow_base(bb, slope, off)
        if not is_zero(off) then weight = E.mul(weight, E.pow(bb, off)) end
        base = E.mul(base, E.pow(bb, slope))
    end
    -- 登记生成元字段；同一字段重复出现则标记分解失败（field 为字符串, value 为任意值 -> 布尔）
    local function add_gen(field, value)
        if not gen then gen = {} end
        if gen[field] ~= nil then ok = false; return false end
        gen[field] = value
        return true
    end
    local factors = {}
    if e.k == "mul" then factors = e.args else factors = { e } end
    for i = 1, #factors do
        local f = factors[i]
        if not depends(f, n) then
            weight = E.mul(weight, f)
        elseif f.k == "pow" and f.b.k == "call" and f.b.name == "factorial" and #f.b.args == 1
            and is_index(f.b.args[1]) and not depends(f.e, n) and int_value(f.e) == -1 then
            -- 1/factorial(n) 生成元
            if not add_gen("factorial", true) then break end
        elseif f.k == "call" and f.name == "factorial" then
            -- factorial(n) 本身发散, 不支持
            ok = false; break
        elseif f.k == "call" and (f.name == "binomial" or f.name == "rising" or f.name == "falling") and #f.args == 2 then
            local arg1, arg2 = f.args[1], f.args[2]
            local kind, order
            if is_index(arg2) and not depends(arg1, n) then
                kind = f.name; order = arg1
            elseif is_index(arg1) and not depends(arg2, n) then
                kind = f.name .. "_n"; order = arg2
            else
                ok = false; break
            end
            if not add_gen("numerator", kind) then break end
            gen.order = order
        elseif f.k == "pow" and not depends(f.b, n) then
            local slope, off = affine_in(f.e, n)
            if not slope then ok = false; break end
            add_pow_base(f.b, slope, off)
        elseif f.k == "pow" and depends(f.e, n) then
            -- 底数含 n 且指数也含 n (如 n^n): 不支持
            ok = false; break
        elseif f.k == "call" and f.name == "exp" and #f.args == 1 then
            local slope, off = affine_in(f.args[1], n)
            if not slope then ok = false; break end
            add_exp_rate(slope, off)
        elseif f.k == "call" and (f.name == "sin" or f.name == "cos") and #f.args == 1 then
            local slope, off = affine_in(f.args[1], n)
            if not slope or is_zero(slope) or harm ~= nil then ok = false; break end
            harm = { kind = f.name, b = simp(slope), c = simp(off) }
        else
            local pc = poly_coeffs_nodes(f, n)
            if not pc then ok = false; break end
            P = poly_mul(P, pc)
        end
    end
    if not ok then return nil end
    if gen then
        local kind = gen.numerator
        if kind == nil then
            if not gen.factorial then return nil end
            gen.kind = "factorial"
        else
            if kind == "binomial" or kind == "binomial_n" then
                if gen.factorial then return nil end
            elseif kind == "rising" or kind == "falling" then
                if not gen.factorial then return nil end
            else -- rising_n / falling_n
                if gen.factorial then return nil end
            end
            gen.kind = kind
        end
    end
    return weight, simp(base), P, harm, gen
end

local z_apply_poly
-- 生成元序列的闭式像：rising/falling/binomial 等以 x=base/z 展开，再作用多项式 P。
-- @param gen 生成元描述表
-- @param base 底数节点
-- @param z 像变量名
-- @param P 多项式系数数组
-- @return 像函数节点；不支持的生成元返回 nil
local function z_generator_image(gen, base, z, P)
    local znode = E.sym(z)
    local x = E.div(base, znode)
    local kind = gen.kind
    local G
    if kind == "factorial" then
        add_cond("nonzero", znode)
        G = E.call("exp", x)
    elseif kind == "binomial" then
        local m = gen.order
        local mi = int_value(m)
        if m.k == "num" then
            if not (mi and mi >= 0) then return nil end
        else
            add_cond("integer", m)
            add_cond("nonnegative", m)
        end
        add_cond("nonzero", znode)
        G = E.pow(E.add(ONE, x), m)
    elseif kind == "rising" or kind == "falling" then
        local a = gen.order
        local ai = int_value(a)
        local truncated = false
        if ai and a.k == "num" then
            if kind == "rising" and ai <= 0 then truncated = true end
            if kind == "falling" and ai >= 0 then truncated = true end
        end
        if kind == "rising" then
            G = E.pow(E.sub(ONE, x), E.neg(a))
        else
            G = E.pow(E.add(ONE, x), a)
        end
        if truncated then
            add_cond("nonzero", znode)
        else
            add_cond("positive", E.sub(E.call("abs", znode), E.call("abs", base)))
        end
    elseif kind == "rising_n" or kind == "falling_n" or kind == "binomial_n" then
        local m = gen.order
        local mi = int_value(m)
        if m.k == "num" then
            if not (mi and mi >= 0) then return nil end
        else
            add_cond("integer", m)
            if kind == "rising_n" then add_cond("positive", m) else add_cond("nonnegative", m) end
        end
        local fac
        if mi then
            local f = 1
            for j = 2, mi do f = f * j end
            fac = E.num(f)
        else
            fac = E.call("gamma", E.add(m, ONE))
        end
        local denom = E.pow(E.sub(ONE, x), E.add(m, ONE))
        local num
        if kind == "falling_n" then
            num = E.mul(fac, E.pow(x, m))
        elseif kind == "rising_n" then
            if mi == 0 then num = ONE else num = E.mul(fac, x) end
        else
            num = E.pow(x, m)
        end
        G = E.div(num, denom)
        add_cond("positive", E.sub(E.call("abs", znode), E.call("abs", base)))
    else
        return nil
    end
    if #P > 1 then
        G = z_apply_poly(G, P, z)
        if not G then return nil end
    end
    return simp(G)
end

-- P(n) 作用于序列：n -> -z d/dz，对像函数逐次求导并累加。
-- @param G 基础像函数节点
-- @param P 多项式系数数组
-- @param z 像变量名
-- @return 节点；求导失败返回 nil
z_apply_poly = function(G, P, z)
    if #P <= 1 then return G end
    local D = require("cas.diff")
    local sum = E.mul(P[1] or ZERO, G)
    local cur = G
    for k = 1, #P - 1 do
        local ok, d = pcall(D.diff, cur, z)
        if not ok or not d then return nil end
        d = unwrap_conditional(d)
        cur = simp(E.mul(E.neg(z), d))
        local c = P[k + 1]
        if c and not is_zero(c) then sum = E.add(sum, E.mul(c, cur)) end
    end
    return sum
end

-- a^n cos(b n+c) 与 a^n sin(b n+c) 的 Z 变换：
-- cos 为 z(z cos c - a cos(b-c))/D，sin 为 z(z sin c + a sin(b-c))/D，D = z^2 - 2 a z cos(b) + a^2。
-- @param base 指数底 a 节点
-- @param harm 谐波描述 { kind="cos"/"sin", b, c }
-- @param P 多项式系数数组
-- @param z 像变量名
-- @return 像函数节点；多项式作用失败返回 nil
local function z_harmonic(base, harm, P, z)
    local a, b = base, harm.b
    local cb = E.call("cos", b)
    local denom = E.add(E.sub(E.pow(z, 2), E.mul(2, E.mul(a, E.mul(z, cb)))), E.pow(a, 2))
    local c = harm.c or ZERO
    local G
    if is_zero(c) then
        if harm.kind == "cos" then
            G = E.div(E.mul(z, E.sub(z, E.mul(a, cb))), denom)
        else
            G = E.div(E.mul(a, E.mul(z, E.call("sin", b))), denom)
        end
    else
        local diff = simp(E.sub(b, c))
        if harm.kind == "cos" then
            local num = E.mul(z, E.sub(E.mul(z, E.call("cos", c)), E.mul(a, E.call("cos", diff))))
            G = E.div(num, denom)
        else
            local num = E.mul(z, E.add(E.mul(z, E.call("sin", c)), E.mul(a, E.call("sin", diff))))
            G = E.div(num, denom)
        end
    end
    G = simp(G)
    if #P > 1 then
        G = z_apply_poly(G, P, z)
        if not G then return nil end
    end
    return G
end

-- Z 变换核心：常数项（z/(z-1)）、生成元、谐波与多项式乘指数 a^n 的闭式。
-- @param e 节点
-- @param n 离散变量名
-- @param z 像变量名
-- @return 像函数节点；不适用返回 nil
local function z_transform_core(e, n, z)
    e = simp(e)
    if is_zero(e) then return ZERO end
    if e.k == "add" then
        local out = {}
        for i = 1, #e.args do
            local r = z_transform_core(e.args[i], n, z)
            if not r then return nil end
            out[#out + 1] = r
        end
        return sum_nodes(out)
    end
    if not depends(e, n) then
        add_cond("positive", E.sub(E.call("abs", E.sym(z)), ONE))
        return E.div(E.mul(e, z), E.sub(z, ONE))
    end
    local weight, base, P, harm, gen = z_decompose(e, n)
    if not weight then return nil end
    if is_zero(base) then return nil end
    if gen then
        if harm then return nil end
        local G = z_generator_image(gen, base, z, P)
        if not G then return nil end
        return E.mul(weight, G)
    end
    local rad = E.call("abs", E.sym(z))
    if harm then
        local G = z_harmonic(base, harm, P, z)
        if not G then return nil end
        add_cond("positive", E.sub(rad, E.call("abs", base)))
        return E.mul(weight, G)
    end
    add_cond("positive", E.sub(rad, E.call("abs", base)))
    local polyZ = z_poly_times_exp(P, base, z)
    return E.mul(weight, polyZ)
end

-- 把区间端点取整为整数范围 [nlo, nhi]，并与 [0,∞) 相交，用于整点求和。
-- @param iv 区间 { lo, hi, lc, hc }
-- @return nlo 节点, nhi 节点（nhi 为 nil 表示 +∞）；区间为空或落在负半轴返回 nil
local function z_int_range(iv)
    local lo, hi = iv.lo, iv.hi
    local nlo, nhi
    if lo.k == "inf" then
        nlo = ZERO
    else
        local sl = simp(lo)
        if sl.k == "num" then
            if R.is_int(sl.r) then
                nlo = iv.lc and sl or E.add(sl, ONE)
            else
                nlo = E.num(math.ceil(R.to_number(sl.r) - 1e-12))
            end
        else
            -- 符号整点阈值: 假定为整数, 开区间时 +1
            nlo = iv.lc and sl or E.add(sl, ONE)
        end
    end
    if hi.k == "inf" then
        nhi = nil
    else
        local sh = simp(hi)
        if sh.k == "num" then
            if R.is_int(sh.r) then
                nhi = iv.hc and sh or E.sub(sh, ONE)
            else
                nhi = E.num(math.floor(R.to_number(sh.r) + 1e-12))
            end
        else
            nhi = iv.hc and sh or E.sub(sh, ONE)
        end
    end
    -- 与 [0,∞) 相交
    local c = cmp_const(nlo, ZERO)
    if c and c < 0 then nlo = ZERO end
    if nhi ~= nil then
        local c2 = cmp_const(nhi, ZERO)
        if c2 and c2 < 0 then return nil end
        local c3 = cmp_const(nlo, nhi)
        if c3 and c3 > 0 then return nil end
    end
    return nlo, nhi
end

local z_ext

-- 处理含 delta 的乘积（Kronecker 序列约定）：δ(n-r)g(n) = g(r) z^{-r}，要求 r 为非负整数。
-- @param e 节点
-- @param n 离散变量名
-- @param z 像变量名
-- @return 结果节点或 nil, 是否已处理（布尔）
local function z_delta_case(e, n, z)
    local deltas, rest = extract_deltas(e, n)
    if not deltas then return nil, false end
    if #deltas > 1 then return nil, true end
    local d = deltas[1]
    if not is_one(simp(d.w)) then return nil, true end -- 仅支持 ±n+b 形式 (Kronecker)
    local r = d.r
    local cr = cmp_const(r, ZERO)
    if cr and cr < 0 then return ZERO, true end
    if r.k == "num" and not R.is_int(r.r) then return ZERO, true end
    if r.k ~= "num" then
        -- 符号位移: δ(n-a) -> a<0 为 0, a>=0 为 z^(-a)
        local sr = sign_of(r)
        if sr and sr < 0 then return ZERO, true end
        add_cond("integer", r)
        if not (sr and sr > 0) then add_cond("nonnegative", r) end
    end
    local val = rest
    if depends(rest, n) then val = simp(E.subs(rest, n, r)) end
    val = eval_special_const(val)
    if val == nil then return nil, true end
    local res = val
    if not is_zero(r) then res = E.mul(res, E.pow(z, E.neg(r))) end
    return simp(res), true
end

-- Z 变换扩展入口：处理 delta 与分段（整点区间求和），其余交给 z_transform_core。
-- @param e 节点
-- @param n 离散变量名
-- @param z 像变量名
-- @return 像函数节点；无法变换返回 nil
z_ext = function(e, n, z)
    e = simp(e)
    if is_zero(e) then return ZERO end
    if e.k == "add" then
        local out = {}
        for i = 1, #e.args do
            local r = z_ext(e.args[i], n, z)
            if not r then return nil end
            out[#out + 1] = r
        end
        return sum_nodes(out)
    end
    local dr, handled = z_delta_case(e, n, z)
    if handled then return dr end
    local segs = segments_of(e, n)
    if segs == false then return nil end
    if segs then
        local out = {}
        for i = 1, #segs do
            local nlo, nhi = z_int_range(segs[i].iv)
            if nlo then
                local val = segs[i].val
                local body = val
                if not is_zero(nlo) then
                    body = simp(E.subs(val, n, E.add(E.sym(n), nlo)))
                end
                local term = z_ext(body, n, z)
                if not term then return nil end
                if not is_zero(nlo) then term = E.mul(E.pow(z, E.neg(nlo)), term) end
                out[#out + 1] = term
                if nhi ~= nil then
                    local upper = E.add(nhi, ONE)
                    local body2 = simp(E.subs(val, n, E.add(E.sym(n), upper)))
                    local t2 = z_ext(body2, n, z)
                    if not t2 then return nil end
                    if not is_zero(upper) then t2 = E.mul(E.pow(z, E.neg(upper)), t2) end
                    out[#out + 1] = E.neg(t2)
                end
            end
        end
        return sum_nodes(out)
    end
    return z_transform_core(e, n, z)
end

-- 单边 Z 变换 F(z) = Σ_{n>=0} f(n) z^{-n}。
-- @param expr 序列通项表达式（节点、字符串或数字）
-- @param n 离散变量名（字符串或符号节点）
-- @param z 像变量名（字符串或符号节点）
-- @param opts 可选选项表，opts.conditions 为真时返回带条件的 conditional 节点
-- @return 像函数节点；无法求值时返回未求值的 z_transform(...) 调用节点
function M.z_transform(expr, n, z, opts)
    local nn, zn = varname(n), varname(z)
    local e = to_node(expr)
    local ok, res = run_transform(opts, function() return z_ext(e, nn, zn) end)
    if ok and res then return res end
    return uneval("z_transform", e, E.sym(nn), E.sym(zn))
end

------------------------------------------------------------------------------
-- 卷积: 单边 (f*g)(x) = ∫_0^x f(u) g(x-u) du = L^{-1}{L{f} L{g}}
------------------------------------------------------------------------------
-- 单边卷积 (f*g)(x) = ∫_0^x f(u) g(x-u) du，借卷积定理 L^{-1}{L{f} L{g}} 计算。
-- @param f 第一个函数表达式
-- @param g 第二个函数表达式
-- @param x 卷积变量名
-- @return 卷积结果节点；无法计算时返回未求值的 convolve(...) 调用节点
function M.convolve(f, g, x)
    local xn = varname(x)
    local fn, gn = to_node(f), to_node(g)
    fn, gn = simp(fn), simp(gn)
    if is_zero(fn) or is_zero(gn) then return ZERO end
    local sname = "__conv_s"
    local F = laplace_ext(fn, xn, sname)
    local G = laplace_ext(gn, xn, sname)
    if F and G then
        local prod = simp(E.mul(F, G))
        local ok, res = pcall(inverse_laplace_core, prod, sname, xn)
        if ok and res then return simp(res) end
    end
    return uneval("convolve", fn, gn, E.sym(xn))
end

------------------------------------------------------------------------------
-- Fourier 级数
------------------------------------------------------------------------------
-- 识别标准波形：sign/abs/heaviside(或 step) 作用于无初相的 sin(w x)/cos(w x)。
-- @param e 节点
-- @param x 变量名
-- @return 波形类别字符串, 频率 w 节点；不匹配返回 nil
local function match_wave(e, x)
    local kind, inner
    if e.k == "call" and e.name == "sign" and #e.args == 1 then
        inner = e.args[1]
        if inner.k == "call" and (inner.name == "sin" or inner.name == "cos") then
            kind = (inner.name == "sin") and "sign_sin" or "sign_cos"
            local w, b = affine_in(inner.args[1], x)
            if w and not is_zero(w) and is_zero(b) then return kind, w end
        end
    elseif e.k == "call" and e.name == "abs" and #e.args == 1 then
        inner = e.args[1]
        if inner.k == "call" and (inner.name == "sin" or inner.name == "cos") then
            kind = (inner.name == "sin") and "abs_sin" or "abs_cos"
            local w, b = affine_in(inner.args[1], x)
            if w and not is_zero(w) and is_zero(b) then return kind, w end
        end
    elseif e.k == "call" and (e.name == "heaviside" or e.name == "step") and #e.args == 1 then
        inner = e.args[1]
        if inner.k == "call" and (inner.name == "sin" or inner.name == "cos") then
            kind = (inner.name == "sin") and "step_sin" or "step_cos"
            local w, b = affine_in(inner.args[1], x)
            if w and not is_zero(w) and is_zero(b) then return kind, w end
        end
    end
    return nil
end

-- 标准波形的 Fourier 级数闭式：方波/半波整流只含奇次或偶次谐波，要求 period 为基周期的整数倍。
-- @param kind 波形类别（sign_sin/cos、step_sin/cos、abs_sin/cos）
-- @param w 角频率节点
-- @param x 变量名
-- @param period 级数周期节点
-- @param order 截断谐波数（整数）
-- @return 级数节点；周期不匹配返回 nil
local function wave_series(kind, w, x, period, order)
    local pi = E.sym("pi")
    local xnode = E.sym(x)
    local out = {}
    -- 追加一个级数项到结果列表（项节点 -> 无）
    local function add(term) out[#out + 1] = term end
    -- 判断 period 是否为 T0 的整数倍，是则返回倍率整数，否则返回 nil（T0 为节点 -> 整数或 nil）
    local function period_multiple(T0)
        local ratio = E.div(period, T0)
        local ok, vr = pcall(function() return require("cas.numeric").evaluate_number(ratio) end)
        if not ok or type(vr) ~= "number" then return nil end
        local nint = math.floor(vr + 0.5)
        if nint < 1 or math.abs(vr - nint) > 1e-9 then return nil end
        return nint
    end
    if kind == "sign_sin" or kind == "sign_cos" or kind == "step_sin" or kind == "step_cos" then
        local T0 = E.div(E.mul(2, pi), E.call("abs", w))
        if not period_multiple(T0) then return nil end
        local half = (kind == "step_sin" or kind == "step_cos")
        if half then add(E.div(ONE, 2)) end
        local coef = half and 2 or 4
        if kind == "sign_sin" or kind == "step_sin" then
            for k = 1, order, 2 do
                add(E.mul(E.div(coef, E.mul(pi, k)), E.call("sin", E.mul(E.num(k), E.mul(w, xnode)))))
            end
        else
            for k = 1, order, 2 do
                local sgn = (((k - 1) // 2) % 2 == 0) and 1 or -1
                add(E.mul(E.div(coef * sgn, E.mul(pi, k)), E.call("cos", E.mul(E.num(k), E.mul(w, xnode)))))
            end
        end
    else
        local T0 = E.div(pi, E.call("abs", w))
        if not period_multiple(T0) then return nil end
        add(E.div(2, pi))
        for k = 1, order // 2 do
            local den = 4 * k * k - 1
            if kind == "abs_sin" then
                add(E.mul(E.div(-4, E.mul(pi, den)),
                    E.call("cos", E.mul(E.num(2 * k), E.mul(w, xnode)))))
            else
                local sgn = (k % 2 == 1) and 1 or -1
                add(E.mul(E.div(4 * sgn, E.mul(pi, den)),
                    E.call("cos", E.mul(E.num(2 * k), E.mul(w, xnode)))))
            end
        end
    end
    return sum_nodes(out)
end

-- 周期函数在 [-T/2, T/2] 上的三角 Fourier 级数，截断到 order 次谐波。
-- @param expr 周期函数表达式
-- @param x 变量名
-- @param period 周期 T，nil 时默认 2*pi
-- @param order 截断谐波数（整数）
-- @return 级数节点；常数函数返回自身；周期非法或定积分失败时返回未求值的 fourier_series(...) 调用节点
function M.fourier_series(expr, x, period, order)
    local xn = varname(x)
    local e = to_node(expr)
    local T = period
    if T == nil then T = E.mul(2, E.sym("pi")) end
    T = to_node(T)
    local N = 0
    if order ~= nil then
        N = int_value(order) or (type(order) == "number" and math.tointeger(order)) or 0
    end
    if depends(T, xn) then return uneval("fourier_series", e, E.sym(xn), T, E.num(N)) end
    local sg = sign_of(T)
    if sg == nil then
        local okv, vv = pcall(function() return require("cas.numeric").evaluate_number(T) end)
        if not okv or vv <= 0 then return uneval("fourier_series", e, E.sym(xn), T, E.num(N)) end
    elseif sg <= 0 then
        return uneval("fourier_series", e, E.sym(xn), T, E.num(N))
    end
    e = simp(e)
    if not depends(e, xn) then
        return simp(e)
    end
    local kind, w = match_wave(e, xn)
    if kind then
        local r = wave_series(kind, w, xn, T, N)
        if r then return simp(r) end
    end
    -- 一般路径: 定积分
    local I = require("cas.integrate")
    local xnode = E.sym(xn)
    local halfT = E.div(T, E.num(2))
    local lower, upper = E.neg(halfT), halfT
    local omega = E.div(E.mul(2, E.sym("pi")), T)
    local out = {}
    local okall = true
    local ok0, c0 = pcall(I.integrate_def, e, xn, lower, upper)
    if not (ok0 and c0) or c0.k == "integral" then okall = false end
    if okall then out[#out + 1] = E.div(c0, T) end
    if okall then
        for k = 1, N do
            local kx = E.mul(E.num(k), E.mul(omega, xnode))
            local basisC = E.call("cos", kx)
            local basisS = E.call("sin", kx)
            local okc, ic = pcall(I.integrate_def, E.mul(e, basisC), xn, lower, upper)
            local oks, is = pcall(I.integrate_def, E.mul(e, basisS), xn, lower, upper)
            if not (okc and oks and ic and is) or ic.k == "integral" or is.k == "integral" then
                okall = false; break
            end
            local ac = E.div(E.mul(2, ic), T)
            local as = E.div(E.mul(2, is), T)
            if not is_zero(simp(ac)) then out[#out + 1] = E.mul(ac, basisC) end
            if not is_zero(simp(as)) then out[#out + 1] = E.mul(as, basisS) end
        end
    end
    if okall then return simp(sum_nodes(out)) end
    return uneval("fourier_series", e, E.sym(xn), T, E.num(N))
end

------------------------------------------------------------------------------
-- 模块接口: 条件提取与内部函数表
------------------------------------------------------------------------------
-- 取回 opts.conditions=true 时变换结果上的条件列表。
-- @param value 变换结果节点
-- @return 条件节点数组；非 conditional 节点返回 {}
function M.conditions_of(value)
    return require("cas.assumptions").conditions_of(value)
end

-- 暴露给测试与其他模块复用的内部函数表
M._internal = {
    affine_in = affine_in,
    poly_coeffs_nodes = poly_coeffs_nodes,
    to_rat = to_rat,
    partial_fractions = partial_fractions,
    is_positive = is_positive,
    sign_of = sign_of,
    segments_of = segments_of,
}

return M
