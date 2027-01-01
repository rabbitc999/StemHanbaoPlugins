-- cas.ode: 常微分方程符号求解 + 数值 IVP
--
-- 输出形式: 与参考实现 tools/cli_ode.cpp 的渲染一致的 AST call 节点, E.tostring 可直接打印.
-- 条件(conditions): 默认输出不带 conditional(...) 包装, 与原输出一致;
-- 传入 opts.conditions = true 时, 全部入口 (linear / kovacic / exact / integrating_factor /
-- constant_coefficients / euler / linear_first_order / variation / separable / homogeneous /
-- bernoulli / reduce / curve / system / ivp / laplace_solve / recognize_* / classify_*) 的结果
-- 包装为 conditional(value, c1, c2, ...), 条件仅用简单 call 谓词 real/positive/nonzero/...
-- 表示; 未求值 (unevaluated) 结果不包装. 存在活跃 assumptions 作用域时, 已由假设证明为真的
-- 条件被剔除, 被否定/未知条件保留; 无假设作用域时仅剔除与变量无关的常量恒真条件 (如 real(0)).
--
-- 最终导出 (所有返回值为 AST 节点; var/x/y/t/s 参数可为字符串或 sym 节点):
--
--   constant_coefficients(coeffs, var, opts)
--       常系数线性齐次/非齐次 ODE. coeffs: 降阶系数数组/vector(a_n,...,a_0) (对 y^(n)...y).
--       opts.forcing(默认 0), opts.initial_time, opts.initial_state(vector, 值及逐阶导数)
--       opts.domain ("real"|"complex", 默认 real)
--       -> linear_family(local,basis(...),particular(...))
--          或带初值: linear_ivp(unique|underdetermined, linear_family(local,basis(...),particular(...)))
--   euler(coeffs, var, opts)
--       Euler-Cauchy: sum a_k x^(n-k) y^(n-k) = forcing; coeffs 同 constant_coefficients.
--       输出同上; 基函数用 x^r / |x|^r 与 ln|x|.
--   linear(coeffs, var, opts)
--       字面降阶系数 (含 x 因子) 的线性 ODE: 自动识别常系数 / Euler / 一阶加权 /
--       二阶 u=exp(∫p/2)y 降阶 / 二阶变系数零 forcing 的 Kovacic; opts 同上.
--       输出同 linear_family/linear_ivp.
--   kovacic(r, x, opts)  也接受 kovacic(vector(a,b,c), x, opts) 或 kovacic(q, x, {p=p})
--       解 y'' = r(x) y (r 为有理函数); vector(a,b,c) 解 a y''+b y'+c y=0;
--       opts.p 给出时首参视为 q (y'' + p y' + q y = 0).
--       Kovacic 算法 case 1 (有理/exponential 解) 与 case 2 (Liouvillian, 二次扩域
--       sqrt(abs(...)) + cosh/sinh 或 cos/sin) 完整; case 3 (有限群 SL2) 支持
--       64 位 Rat 内可完成的 (2,3,4) n=4 与 (2,3,6) n=6, 以及 degree 0/1 核轨道
--       (root_of(...) 局部代数芽); (2,3,12) n=12 情形在 64 位整数下系数溢出, 返回未求值.
--       opts.initial_time/initial_state -> linear_ivp; opts.conditions=true -> conditional(...)
--       -> linear_family(local,basis(...),particular(0)) / linear_ivp(...) /
--          unevaluated(ode_kovacic(...))
--   laplace_solve(coeffs, forcing, t, s, opts)
--       opts.initial_time(必须为 0), opts.initial_state(vector, y(0..n-1))
--       -> laplace_ivp(transform(Y(s),region(...)),linear_ivp(unique,linear_family(local,basis(),particular(y(t)))))
--   system(matrix, var, opts)
--       y' = A y; matrix 为方阵节点; opts.initial_time, opts.initial_state(vector)
--       -> 无初值: linear_family(local,basis(列向量...),particular(vector(0,...)))
--          有初值: linear_ivp(unique,linear_family(local,basis(),particular(vector(...))))
--   reduce(rhs, x, y, velocity, opts)
--       y'' = rhs(y,y') 自治二阶降阶. rhs 仅含 velocity 的 0/2 次项:
--       a(y) v^2 + b(y). b(y)=0 的任意多项式;p=0 时积分一次; b(y) 线性 (a*y+b) 给出
--       cosh/sinh (符号已知时仅一支) 或 cos/sin 显式解 (参数按正负分支); b(y)=0 时
--       谐振轨道; 其余一般多项式 b(y) 给出隐式能量积分
--       implicit(local, integral(y, 1/sqrt(...)) = x + C2, parameters(C1,C2)).
--       opts.initial_time, opts.initial_state(vector(y0,v0))
--       -> branches(explicit(local,expr[,parameters(...)]),...) 或
--          branches(implicit(local,equation[,parameters(...)]),...)
--   curve(rhs_pair, opts)  也接受 curve(m, n, x, y, opts)
--       m dx + n dy = 0 的积分曲线; rhs_pair={m,n} 或 vector(m,n); opts.x/opts.y 变量名,
--       opts.initial_x, opts.initial_y (或 opts.initial_time/initial_state=vector(y0))
--       -> level_curve(local,equation[,parameters(c)]) (单条, 无 branches 包裹)
--          或 branches(level_curve(...),...); 过初值且切向竖直时带 vertical_tangent:
--          level_curve(local,vertical_tangent,equation,...); 无初值时方程含参数 c 并附 parameters(c)
--       无初值 -> 解族; 有初值 -> 过该点的曲线 (水平/竖直奇异支仅在初值匹配时列出)
--       图表顺序: 恰当/积分因子势 -> 根式图表 sqrt(R) -> 可分离/线性或 Bernoulli/齐次
--       -> 自治二次图表 (y'=a y^2+b y+c; tan / 有理 / 双曲指数形式) -> m,n 公因式
--       (公因式=0 的直线支 + 约分后重试恰当/齐次).
--   linear_first_order(p, q, x, opts)        y' + p(x) y = q(x)
--       -> linear_family(local,basis(...),particular(...)) 或带初值 linear_ivp(...)
--   variation(y1, y2, forcing, x, opts)      常数变易法 (二阶单位首项方程)
--       -> linear_family(local,basis(y1,y2),particular(...)) 或 linear_ivp(...)
--   separable(rhs, x, y, opts)   y' = rhs(x,y)
--       -> first_integral(local,value) 或 branches(first_integral(local,value),equilibrium(...)...)
--          带初值: branches(level_curve(local, value = value(x0,y0)))
--   homogeneous(rhs, x, y, opts) 同上, 均衡解以 constant_ratio(...) 表示
--   bernoulli(p, q, x, y, exponent, opts)   y' + p(x)y = q(x)y^n (exponent 整数, 非 0/1)
--       输出同 separable (n>1 时含 equilibrium(0)); 也接受 opts.exponent 覆盖末位参数
--   exact(p, q, x, y, opts)   p dx + q dy = 0 (先直接恰当, 再试 x-only/y-only 积分因子)
--       -> first_integral(local,value) / 带初值 branches(level_curve(...)) / unevaluated(...)
--   integrating_factor(p, q, x, y, opts)
--       -> integrating_factor(local,mu) 或 unevaluated(...)
--   classify_first_order(rhs, x, y, opts)
--       -> classification(separable,x_factor(...),y_factor(...)) |
--          classification(linear,p(...),q(...)) | classification(homogeneous) |
--          classification(bernoulli,p(...),q(...),exponent(...)) | unevaluated(...)
--   recognize_first_order(rhs, x, y, strategy, opts)
--       strategy: "separable"|"linear"|"homogeneous"|"bernoulli" -> classification(...) 或 unevaluated(...)
--       若第 4 参为 opts 表 (未给 strategy) 则退化为 classify_first_order(rhs, x, y, opts)
--   recognize_exact(p, q, x, y, opts) -> classification(exact) 或 unevaluated(...)
--   classify_higher_order(coeffs, x, opts)
--       -> classification(constant_coefficients,coefficients(...)) |
--          classification(euler,coefficients(...)) |
--          classification(kovacic,coefficients(1,p,q)) (二阶变系数零 forcing 且 Kovacic 可解) |
--          unevaluated(...)
--   recognize_higher_order(coeffs, x, strategy, opts)  strategy: "constant"|"euler"|"kovacic" -> 同上
--       (若第 3 参为 opts 表则退化为 classify_higher_order)
--   ivp(rhs_vector, vars, opts)
--       rhs_vector: vector(f1,...,fn), vars={t,y1,...,yn}
--       opts.method = "euler"|"rk4"|"cash_karp"|"implicit_euler"|"trapezoidal"|"sdirk4"|"grk4t" (默认 rk4)
--       opts.initial_time, opts.initial_state(vector), opts.times(vector 或 Lua 数组; 单调, 可重复)
--       opts.step, opts.atol, opts.rtol, opts.max_steps, opts.max_newton, opts.min_step, opts.max_step, opts.safety
--       数值型 opts 可给 Lua number 或表达式节点; opts.times 缺省为 {initial_time+1}; max_steps 缺省 100000;
--       max_newton 缺省 10; atol 缺省 1e-10; rtol 缺省 1e-8; safety 缺省 0.9; min_step 缺省 0; max_step 缺省 +inf
--       -> ivp(stop(complete|step_limit|newton_limit|step_size_limit),samples(sample(t,vector(...)),...),
--              last(sample(t,vector(...))),accepted_steps(N),rejected_steps(N),rhs_evaluations(N),
--              jacobian_evaluations(N),time_derivative_evaluations(N),local_error_norm(none|num),status(0x0000))
--       samples 与 opts.times 一一对应 (含 times 中的 t0; 不额外包含初值, 除非 t0 在 times 中);
--       accepted_steps/rhs_evaluations 只统计真正走过的步 (N01: times={0,1,1}, step=1/16 -> 16 步/64 次).
--       注: 数值部分为 double 精度; euler/rk4/implicit_euler/trapezoidal 固定步长 (末步截断到采样时刻),
--       cash_karp/sdirk4/grk4t 为自适应 (local_error_norm 为最后接受步的误差分量最大绝对值; 固定步长为 none).
--       注: 数值部分为 double 精度; euler/rk4/implicit_euler/trapezoidal 固定步长, cash_karp/sdirk4/grk4t 为自适应
--       (sdirk4 为 SDIRK2 + Richardson 外推, grk4t 用 Dormand-Prince RK45 代理, 见"已知限制").
--
-- 已知限制:
--   * conditional 包装默认关闭; opts.conditions = true 时对全部入口生效 (见文件头), 仅用
--     real/positive/nonzero 等简单 call 谓词, 不做分支排除; 未求值结果不包装.
--     有假设作用域时按 cas.assumptions 的 holds/sign_of 剔除已证真条件, 被否定/未知条件保留.
--   * 积分/线性化等代数分支在"实/复主分支、x>0 的局部图"约定下工作: 积分因子中的 abs 视为正
--     以得到与参考一致的 clean 形式 (如 p=1/(x ln x) 时 mu=ln(x)).
--   * 三阶及以上非有理(符号系数)特征方程不支持; 二阶符号判别式按一般式返回指数基 (不分支).
--   * 线性方程支持常系数、Euler、一阶加权、二阶可降阶(u=exp(∫p/2)y 后常系数),
--     以及二阶变系数零 forcing 的 Kovacic (case 1/2 完整; case 3 见下).
--   * Kovacic 的系数全部在 64 位整数 Rat 中运算: case 3 的 (2,3,4) n=4, (2,3,6) n=6 可解;
--     (2,3,12) n=12 在 64 位整数下系数溢出 (返回未求值; 已移除 bigint 回退).
--     双曲 (2,3,7) 及一般不可解/非 Liouvillian 情形 (如 Airy y''=x y, Bessel 型) 返回未求值.
--     case 2/3 中 sqrt(abs(...))、cosh/sinh 振幅等按参考化简程度输出, 个别嵌套 abs 未再化简.
--   * reduce 支持 rhs = a(y) v^2 + b(y): a 为常值或 1/(y+z0) 或 fitted a=0 的幂/谐振轨道;
--     b(y) 为多项式 (含参数/平移) 时: 零解 -> 原函数, 常数 -> 线性, 一次 -> 显式双曲/三角,
--     二次且判别式为负/零 -> 谐振/有理显式, 其余及一般高次 -> 隐式能量积分 integral(y, 1/sqrt(...)).
--     高次隐式积分保持 integral 节点不求值; 不处理显式初等可积的椭圆特例化简.
--   * curve 顺序: 恰当/积分因子势 -> 根式图表 sqrt(R) (R 关于 y 线性; 含 max(0,..)^2 自由分支)
--     -> 关于 y/x 两方向的 可分离 / 线性或 Bernoulli 幂约化 / 齐次
--     -> 自治二次图表 (n 为常数且 m 仅含 y 的二次, 生成 tan/有理/双曲指数解; 多数自治可分离
--        情形已被可分离图表先捕获) -> m,n 有公因式时添加 公因式=0 直线支并约分后重试.
--     根式图表仅支持 f=0 与 f 线性(两条不变直线)情形; 一般隐式多项式、非上述形式返回 unevaluated.
--     无初值时不另列齐次/可分离的奇异支时以实际求得者为准 (多数场景会列出 y=0 等 axis/equilibrium 支).
--   * ivp 为 double 精度, 与参考的任意精度十进制输出不逐位一致; 样本时刻精确取 opts.times.

------------------------------------------------------------------------------
-- 0. 依赖、常量与通用工具 (节点转换 / 判零 / 新符号名 / 未求值节点)
------------------------------------------------------------------------------
local N = require("cas.numbers")
local R = N.R
local Nd = require("cas.node")
local E = require("cas.expr")
local S = require("cas.simplify")
local Diff = require("cas.diff")
local Intg = require("cas.integrate")
local Sol = require("cas.solve")
local Num = require("cas.numeric")

local M = {}

local ZERO = E.num(0)
local ONE = E.num(1)
local NEG_ONE = E.num(-1)
local TWO = E.num(2)
local HALF = E.rat(1, 2)

-- 取变量名: 字符串原样, sym 取 name, num 转字符串, 其它类型报错 (v -> string)
local function varname(v)
    if type(v) == "string" then return v end
    if type(v) == "table" and v.k == "sym" then return v.name end
    if type(v) == "table" and v.k == "num" then return E.tostring(v) end
    error("ode: expected variable name (string or symbol), got " .. type(v))
end

-- 变量名归一化为 sym 节点 (v -> sym 节点)
local function sym(v) return E.sym(varname(v)) end

-- 把 number / 字符串 / 节点统一转为表达式节点: number -> num, string -> parse, 节点原样 (e -> 节点)
local function coerce(e)
    if type(e) == "number" then return E.num(e) end
    if type(e) == "string" then return E.parse(e) end
    if type(e) == "table" and e.k ~= nil then return e end
    error("ode: expected an expression")
end

-- 剥离 E.simplify/E.expand 在 pcall 边界可能附加的 conditional 包装.
-- ode 自身的条件包装由 opts.conditions=true 显式控制, 内部运算始终使用裸表达式.
-- @param e table 表达式节点
-- @return table 去掉最外层 conditional 后的表达式节点
M._strip_conditional = function(e)
    local guard = 0
    while type(e) == "table" and e.k == "call" and e.name == "conditional" and e.args and e.args[1] do
        e = e.args[1]
        guard = guard + 1
        if guard > 16 then break end
    end
    return e
end

-- 判断节点是否为零: nil 视为零, num 用 R.is_zero, float 看 v == 0 (e -> boolean)
local function is_zero_node(e)
    if e == nil then return true end
    if e.k == "num" then return R.is_zero(e.r) end
    if e.k == "float" then return e.v == 0 end
    return false
end

-- 判断节点是否为数值 1 (e -> boolean)
local function is_one_node(e)
    return e ~= nil and e.k == "num" and R.is_one(e.r)
end

-- 判断节点是否为 num 或 float 数值节点 (e -> boolean)
local function is_num(e) return e ~= nil and (e.k == "num" or e.k == "float") end

-- 化简后判断表达式是否恒为零, 化简抛错时保守返回 false (e -> boolean)
local function is_zero_expr(e)
    local ok, r = pcall(E.simplify, e)
    if not ok then return false end
    return is_zero_node(M._strip_conditional(r))
end

-- 判断表达式是否含指定符号 (e, name -> boolean)
local function depends(e, name)
    if e == nil then return false end
    return Nd.depends(e, name)
end

-- 化简判断两表达式之差是否为零 (a, b -> boolean)
local function eq_expr(a, b)
    return is_zero_expr(E.sub(a, b))
end

-- 零项/单项/多项安全的加法构造 (args 节点数组 -> 节点)
local function nadd(args)
    if #args == 0 then return ZERO end
    if #args == 1 then return args[1] end
    return E.add(args)
end

-- 零因子/单因子/多因子安全的乘法构造 (args 节点数组 -> 节点)
local function nmul(args)
    if #args == 0 then return ONE end
    if #args == 1 then return args[1] end
    return E.mul(args)
end

-- 把和式节点拆成项列表, 非和式包装为单元素列表 (e -> 节点数组)
local function split_add(e)
    if e.k == "add" then return e.args end
    return { e }
end

-- 节点的规范化键 (e -> string)
local function node_key(e) return E.key(e) end

-- 生成不与给定表达式/变量名冲突的新符号名: 依次尝试 base, base1, base2, ...
-- @param base string 名称前缀
-- @param ... table|string 需要避开的表达式节点或变量名
-- @return table 新的 sym 节点
local function fresh(base, ...)
    local name = base
    local n = 0
    while true do
        local clash = false
        for i = 1, select("#", ...) do
            local e = select(i, ...)
            if type(e) == "table" and e.k ~= nil then
                if depends(e, name) then clash = true break end
            elseif type(e) == "string" and e == name then clash = true break end
        end
        if not clash then return E.sym(name) end
        n = n + 1
        name = base .. tostring(n)
    end
end

-- 构造原始 call 节点, 不化简, 用于输出渲染结构 (name string, ... 参数节点 -> call 节点)
local function C(name, ...)
    local args = { ... }
    return Nd.call_raw(name, args)
end

-- 把参数表归一为 Lua 列表: vector 节点取 items, 单个节点包成单元素列表, 数组逐项 coerce.
-- @param v table|nil vector 节点、单节点或 Lua 数组
-- @return table|nil 表达式节点列表; v 为 nil 时返回 nil
local function list_of(v)
    if v == nil then return nil end
    if type(v) == "table" and v.k == "vector" then return v.items end
    if type(v) == "table" and v.k ~= nil then return { v } end
    if type(v) == "table" then
        local out = {}
        for i = 1, #v do out[i] = coerce(v[i]) end
        return out
    end
    error("ode: expected vector or array")
end

-- 仅接受普通 Lua 表作为 opts, 其它情况返回空表 (opts -> table)
local function opts_tbl(opts) if type(opts) == "table" and (opts.k == nil) then return opts end return {} end

-- 前向声明: Kovacic/条件辅助 (定义在 7.3 节, 供前面的 exact/integrating_factor 调用)
local KOV = {}

-- 构造 unevaluated(mode(...)) 未求值节点 (mode string, ... 参数节点 -> call 节点)
local function unevaluated(mode, ...)
    local args = { ... }
    return C("unevaluated", C(mode, table.unpack(args)))
end

------------------------------------------------------------------------------
-- 1. 节点多项式 (系数为 AST 节点, 升幂 p[1]=常数项)
------------------------------------------------------------------------------

-- 去掉升幂系数表末尾的零系数并原地返回 (p -> p)
local function ptrim(p) while #p > 0 and is_zero_node(p[#p]) do p[#p] = nil end return p end
-- 常数项构造为升幂多项式, 零常数返回空表 (c -> 多项式表)
local function pconst(c) if is_zero_node(c) then return {} end return { c } end
-- 升幂多项式次数, 空表为 -1 (p -> number)
local function pdeg(p) return #p - 1 end

-- 节点系数多项式加法 (p, q 升幂表 -> 新表)
local function padd(p, q)
    local n = math.max(#p, #q)
    local r = {}
    for i = 1, n do r[i] = E.add(p[i] or ZERO, q[i] or ZERO) end
    return ptrim(r)
end

-- 节点系数多项式取负 (p -> 新表)
local function pneg(p)
    local r = {}
    for i = 1, #p do r[i] = E.neg(p[i]) end
    return r
end

-- 节点系数多项式减法 (p, q -> 新表)
local function psub(p, q) return padd(p, pneg(q)) end

-- 节点系数多项式乘标量 (p, c 节点 -> 新表)
local function pscale(p, c)
    if is_zero_node(c) then return {} end
    local r = {}
    for i = 1, #p do r[i] = E.mul(c, p[i]) end
    return ptrim(r)
end

-- 节点系数多项式乘法, 系数用 E.mul/E.add 组合 (p, q -> 新表)
local function pmul(p, q)
    if #p == 0 or #q == 0 then return {} end
    local r = {}
    for i = 1, #p do
        for j = 1, #q do
            local idx = i + j - 1
            r[idx] = E.add(r[idx] or ZERO, E.mul(p[i], q[j]))
        end
    end
    return ptrim(r)
end

-- 多项式求值 (Horner) (p 升幂表, x 节点 -> 节点)
local function peval(p, x)
    local r = ZERO
    for i = #p, 1, -1 do r = E.add(E.mul(r, x), p[i]) end
    return r
end

-- 复系数标量 {re, im} 的算术: 实部/虚部均为 AST 节点.
-- 零复数 (-> {re=0, im=0})
local function cz_zero() return { re = ZERO, im = ZERO } end
-- 判断复系数是否为零 (z -> boolean)
local function cz_is_zero(z) return is_zero_node(z.re) and is_zero_node(z.im) end
-- 复数加法 (a, b -> {re, im})
local function cz_add(a, b) return { re = E.add(a.re, b.re), im = E.add(a.im, b.im) } end
-- 复数减法 (a, b -> {re, im})
local function cz_sub(a, b) return { re = E.sub(a.re, b.re), im = E.sub(a.im, b.im) } end
-- 复数乘法 (a, b -> {re, im})
local function cz_mul(a, b)
    return { re = E.sub(E.mul(a.re, b.re), E.mul(a.im, b.im)),
             im = E.add(E.mul(a.re, b.im), E.mul(a.im, b.re)) }
end
-- 复数除法; 分母为纯实或纯虚时走特例, 避免多余的有理化 (a, b -> {re, im})
local function cz_div(a, b)
    if is_zero_node(b.im) then return { re = E.div(a.re, b.re), im = E.div(a.im, b.re) } end
    if is_zero_node(b.re) then return { re = E.div(a.im, b.im), im = E.neg(E.div(a.re, b.im)) } end
    local norm = E.add(E.mul(b.re, b.re), E.mul(b.im, b.im))
    return {
        re = E.div(E.add(E.mul(a.re, b.re), E.mul(a.im, b.im)), norm),
        im = E.div(E.sub(E.mul(a.im, b.re), E.mul(a.re, b.im)), norm),
    }
end
-- 复数乘标量 (z, c -> {re, im})
local function cz_scale(z, c) return { re = E.mul(z.re, c), im = E.mul(z.im, c) } end

-- 复系数多项式 {re={...}, im={...}}: 去掉实/虚部末尾零项 (A -> {re, im})
local function ctrim(A) return { re = ptrim(A.re), im = ptrim(A.im) } end
-- 复系数多项式加法 (A, B -> {re, im})
local function cadd(A, B) return ctrim({ re = padd(A.re, B.re), im = padd(A.im, B.im) }) end
-- 复系数多项式乘标量 (A, c -> {re, im})
local function cscale(A, c) return ctrim({ re = pscale(A.re, c), im = pscale(A.im, c) }) end
-- 复系数多项式乘法 (A, B -> {re, im})
local function cmul(A, B)
    return ctrim({
        re = psub(pmul(A.re, B.re), pmul(A.im, B.im)),
        im = padd(pmul(A.re, B.im), pmul(A.im, B.re)),
    })
end

------------------------------------------------------------------------------
-- 2. 数值辅助 (节点求值 / 符号判定 / abs 与根式改写)
------------------------------------------------------------------------------

-- 尝试把节点求值为 Lua number, 失败返回 nil (e -> number|nil)
local function node_number(e)
    local ok, v = pcall(Num.evaluate_number, e)
    if ok and type(v) == "number" then return v end
    return nil
end

-- 节点数值符号: 先用浮点容差判断, 接近零再精确化简判零 (e -> -1|0|1|nil)
local function sign_node(e)
    local v = node_number(e)
    if v == nil then return nil end
    if v > 1e-14 then return 1 end
    if v < -1e-14 then return -1 end
    -- 精确零判定
    if is_zero_node(E.simplify(e)) then return 0 end
    if v > 0 then return 1 elseif v < 0 then return -1 end
    return 0
end

-- 判断节点是否为整数 num (e -> boolean)
local function is_integer_node(e)
    if e.k == "num" then return R.is_int(e.r) end
    return false
end

-- 节点为整数 num 时返回其 Lua 整数值, 否则 nil (e -> integer|nil)
local function int_value(e)
    if e ~= nil and e.k == "num" and R.is_int(e.r) then
        return N.I.to_int(R.num(e.r))
    end
    return nil
end

-- 二项式系数 C(n, k), 用整数整除迭代避免大数中间值 (n, k -> integer)
local function binom(n, k)
    if k < 0 or k > n then return 0 end
    if k > n - k then k = n - k end
    local c = 1
    for i = 1, k do c = c * (n - k + i) // i end
    return c
end

-- 递归去掉表达式中所有 abs(...) 包装, 局部正分支约定 (e -> 节点)
local function strip_abs(e)
    if type(e) ~= "table" or e.k == nil then return e end
    if e.k == "call" and e.name == "abs" and #e.args == 1 then
        return strip_abs(e.args[1])
    end
    if e.k == "add" or e.k == "mul" then
        local args = {}
        for i, a in ipairs(e.args) do args[i] = strip_abs(a) end
        if e.k == "add" then return E.add(args) else return E.mul(args) end
    elseif e.k == "pow" then
        return E.pow(strip_abs(e.b), strip_abs(e.e))
    elseif e.k == "call" then
        local args = {}
        for i, a in ipairs(e.args) do args[i] = strip_abs(a) end
        return E.call(e.name, args)
    end
    return e
end

-- 仅去掉依赖于 x 的 abs(...), 与常量有关的 abs 保留.
-- @param e table 表达式节点
-- @param xname string 自变量名
-- @return table 改写后的节点
local function strip_abs_x(e, xname)
    -- 递归改写: 依赖 x 的 abs 取内部, 不依赖的保留 (n 节点 -> 节点)
    local function go(n)
        if type(n) ~= "table" or n.k == nil then return n end
        if n.k == "call" and n.name == "abs" and #n.args == 1 then
            local inner = go(n.args[1])
            if depends(inner, xname) then return inner end
            return E.call("abs", inner)
        end
        if n.k == "add" or n.k == "mul" then
            local args = {}
            for i, a in ipairs(n.args) do args[i] = go(a) end
            if n.k == "add" then return E.add(args) else return E.mul(args) end
        elseif n.k == "pow" then
            return E.pow(go(n.b), go(n.e))
        elseif n.k == "call" then
            local args = {}
            for i, a in ipairs(n.args) do args[i] = go(a) end
            return E.call(n.name, args)
        end
        return n
    end
    return go(e)
end

-- 正值分支下的根式改写: abs(s) -> s, (s^a)^b 在 a*b 为非负整数时合并为 s^(a*b) (e, sname -> 节点)
local function positive_sqrt_rewrite(e, sname)
    if type(e) ~= "table" or e.k == nil then return e end
    if e.k == "call" and e.name == "abs" and #e.args == 1 then
        local inner = positive_sqrt_rewrite(e.args[1], sname)
        if inner.k == "sym" and inner.name == sname then return inner end
        return E.call("abs", inner)
    end
    if e.k == "pow" then
        local b = positive_sqrt_rewrite(e.b, sname)
        local ex = positive_sqrt_rewrite(e.e, sname)
        if b.k == "pow" and b.b.k == "sym" and b.b.name == sname then
            local e1 = b.e; local e2 = ex
            if e1.k == "num" and e2.k == "num" then
                local prod = R.mul(e1.r, e2.r)
                if R.is_int(prod) then
                    local iv = N.I.to_int(R.num(prod))
                    if iv ~= nil and iv >= 0 then return E.pow(b.b, E.num(iv)) end
                end
            end
        end
        return E.pow(b, ex)
    end
    if e.k == "add" or e.k == "mul" then
        local args = {}
        for i, a in ipairs(e.args) do args[i] = positive_sqrt_rewrite(a, sname) end
        if e.k == "add" then return E.add(args) else return E.mul(args) end
    elseif e.k == "call" then
        local args = {}
        for i, a in ipairs(e.args) do args[i] = positive_sqrt_rewrite(a, sname) end
        return E.call(e.name, args)
    end
    return e
end

------------------------------------------------------------------------------
-- 2.1 积分辅助 (直接积分 / 根式替换 / 三角平方化简 / 实积分因子)
------------------------------------------------------------------------------
local distribute_powers  -- forward declaration (definition in section 7)

-- 直接调用 Intg.integrate; 失败或返回未求值 integral 节点时返回 nil (e, xname -> 节点|nil)
local function integrate_direct(e, xname)
    local ok, r = pcall(Intg.integrate, e, xname)
    if not ok or r == nil then return nil end
    if r.k == "integral" then return nil end
    return r
end

-- 根式替换积分: 令 x = s^2 消去根式, 积分后回代 s = sqrt(x) (e, xname, depth -> 节点|nil)
local function integrate_radical(e, xname, depth)
    local e_ds = distribute_powers(e)
    local s = fresh("radv", E.sym(xname))
    local sname = s.name
    local sub = E.pow(s, TWO)
    local es = E.simplify(E.subs(e_ds, xname, sub))
    es = positive_sqrt_rewrite(es, sname)
    local integrand = E.simplify(E.mul(es, E.mul(TWO, s)))
    local ok, ant = pcall(Intg.integrate, integrand, sname)
    if not ok or ant == nil or ant.k == "integral" then
        -- 尝试提出 s 无关系数后逐项积分
        local ok2, res = pcall(function()
            local ex = E.expand(integrand)
            local acc = ZERO
            for _, t in ipairs(split_add(ex)) do
                local factors = (t.k == "mul") and t.args or { t }
                local cf, coref = {}, {}
                for _, f in ipairs(factors) do
                    if depends(f, sname) then coref[#coref + 1] = f else cf[#cf + 1] = f end
                end
                local coeff = nmul(cf)
                local core = nmul(coref)
                local a1 = nil
                if not depends(core, sname) then a1 = E.mul(core, s) else a1 = integrate_direct(core, sname) end
                if a1 == nil then error("no") end
                acc = E.add(acc, E.mul(coeff, a1))
            end
            return acc
        end)
        if not ok2 then return nil end
        ant = res
    end
    local back = E.subs(ant, sname, E.sqrt(E.sym(xname)))
    back = positive_sqrt_rewrite(E.simplify(back), sname)
    return E.simplify(back)
end

-- 积分主入口 (失败返回 nil): 直接积分 -> 提出与 x 无关的系数逐项积分 -> 根式替换.
-- @param e table|number|string 被积表达式
-- @param xname string 积分变量名
-- @param depth number|nil 逐项递归深度, 超过 2 即停止以免无限递归
-- @return table|nil 原函数节点; 无法积分返回 nil
local function integrate(e, xname, depth)
    depth = depth or 0
    e = coerce(e)
    if is_zero_node(e) then return ZERO end
    local direct = integrate_direct(e, xname)
    if direct ~= nil then return direct end
    if depth > 2 then return nil end
    local ex = E.expand(e)
    local terms = split_add(ex)
    -- 展开后逐项积分: 与 x 无关的因子提到积分号外, 核心部分递归处理; 全部成功才采用该结果
    if #terms > 1 or ex.k ~= e.k then
        local acc = ZERO
        local allok = true
        for _, t in ipairs(terms) do
            local factors = (t.k == "mul") and t.args or { t }
            local cf, coref = {}, {}
            for _, f in ipairs(factors) do
                if depends(f, xname) then coref[#coref + 1] = f else cf[#cf + 1] = f end
            end
            local coeff = nmul(cf)
            local core = nmul(coref)
            local ant
            if not depends(core, xname) then
                ant = E.mul(core, E.sym(xname))
            else
                ant = integrate(core, xname, depth + 1)
            end
            if ant == nil then allok = false break end
            acc = E.add(acc, E.mul(coeff, ant))
        end
        if allok then return E.simplify(acc) end
    end
    return integrate_radical(e, xname, depth)
end

-- 先化简再展开再化简, 清理 1/exp(...)*exp(...) 之类未约分的乘积形式 (e -> 节点)
local function tidy(e)
    local s = M._strip_conditional(E.simplify(e))
    local ok, x = pcall(E.expand, s)
    if ok and x ~= nil then
        local ok2, y = pcall(E.simplify, x)
        if ok2 and y ~= nil then return M._strip_conditional(y) end
    end
    return s
end

-- 解析单项是否为 c*cos(u)^2 或 c*sin(u)^2 形式.
-- @param t table 和式中的单项节点
-- @return string|nil, table|nil, table 三角函数名、自变量 args[1]、系数节点; 不匹配返回 nil
local function trig_sq_parts(t)
    local coeff, base = ONE, t
    if t.k == "mul" then
        local others = {}
        local found = nil
        for _, f in ipairs(t.args) do
            if f.k == "pow" and int_value(f.e) == 2 and f.b.k == "call"
                and (f.b.name == "cos" or f.b.name == "sin") and #f.b.args == 1 then
                if found then return nil end
                found = f
            else
                others[#others + 1] = f
            end
        end
        if not found then return nil end
        base = found; coeff = nmul(others)
    elseif t.k == "pow" and int_value(t.e) == 2 and t.b.k == "call"
        and (t.b.name == "cos" or t.b.name == "sin") and #t.b.args == 1 then
        base = t
    else
        return nil
    end
    return base.b.name, base.b.args[1], coeff
end

-- 合并系数相同的 cos(u)^2 与 sin(u)^2 项为同一系数 (恒等式 cos^2+sin^2=1).
-- @param e table 表达式节点
-- @return table 化简后的节点
local function reduce_trig_squares(e)
    local ex = E.simplify(e)
    local terms = split_add(ex)
    local parsed = {}
    for i, t in ipairs(terms) do
        local kind, arg, coeff = trig_sq_parts(t)
        parsed[i] = { kind = kind, arg = arg, coeff = coeff, t = t, key = arg and E.key(arg) or nil }
    end
    local used = {}
    local out = {}
    for i = 1, #terms do
        if not used[i] then
            local p = parsed[i]
            local merged = false
            if p.kind then
                for j = i + 1, #terms do
                    local q = parsed[j]
                    if not used[j] and q.kind and q.kind ~= p.kind and q.key == p.key
                        and eq_expr(p.coeff, q.coeff) then
                        used[j] = true
                        out[#out + 1] = p.coeff
                        merged = true
                        break
                    end
                end
            end
            if not merged then out[#out + 1] = p.t end
        end
    end
    return E.simplify(nadd(out))
end

-- 规范构造 exp(P): 把 c*ln(u) 项化为 u^c, 其余项合并为一个 exp(rest) 因子.
-- @param P table 指数表达式节点
-- @return table 乘积形式的节点
local function exp_of_primitive(P)
    local ex = E.expand(P)
    local terms = (ex.k == "add") and ex.args or { ex }
    local factors = {}
    local rest = {}
    for _, t in ipairs(terms) do
        local matched = false
        local coeff, base = nil, nil
        if t.k == "call" and t.name == "ln" and #t.args == 1 then
            coeff, base = ONE, t.args[1]
        elseif t.k == "mul" then
            local c = nil
            local logs = {}
            local ok = true
            for _, f in ipairs(t.args) do
                if f.k == "call" and f.name == "ln" and #f.args == 1 then
                    logs[#logs + 1] = f.args[1]
                elseif not depends(f, "__never__") and is_num(f) then
                    c = (c == nil) and f or E.mul(c, f)
                else
                    ok = false
                    break
                end
            end
            if ok and c ~= nil and #logs == 1 then
                coeff, base = c, logs[1]
            end
        end
        if coeff ~= nil then
            factors[#factors + 1] = E.pow(base, coeff)
            matched = true
        end
        if not matched then rest[#rest + 1] = t end
    end
    if #rest > 0 then
        factors[#factors + 1] = E.call("exp", nadd(rest))
    end
    if #factors == 0 then return ONE end
    return nmul(factors)
end

-- 实积分因子 mu = exp(int value dx): 若 value = k/x 直接得 x^k, 否则积分后规范构造并去掉依赖 x 的 abs.
-- @param value table 积分因子指数中的系数表达式 (通常 p 或 -p)
-- @param xname string 自变量名
-- @return table|nil 积分因子节点; 积分失败返回 nil
local function real_integrating_factor(value, xname)
    local xnode = E.sym(xname)
    local residue = E.expand(E.mul(value, xnode))
    if not depends(residue, xname) then
        local iv = int_value(E.simplify(residue))
        if iv ~= nil and iv ~= 0 then
            return E.pow(xnode, E.num(iv))
        end
    end
    local P = integrate(value, xname)
    if P == nil then return nil end
    local mu = exp_of_primitive(P)
    mu = strip_abs_x(E.simplify(mu), xname)
    return E.simplify(mu)
end

------------------------------------------------------------------------------
-- 3. forcing 识别: sum e^{rate*t} * (Re(t) cos(freq*t+phase) - Im(t) sin(...))
--    term = {rate, freq, phase, re={poly}, im={poly}}  (多项式在 t 中升幂)
------------------------------------------------------------------------------

-- 尝试把 u 写成 a*t+b (a, b 与 t 无关); 成功返回化简后的 a, b, 否则 nil (u, tname -> a, b|nil)
local function affine_in(u, tname)
    local a = E.simplify(Diff.diff(u, tname))
    if depends(a, tname) then return nil end
    local b = E.expand(E.sub(u, E.mul(a, E.sym(tname))))
    if depends(b, tname) then return nil end
    return E.simplify(a), E.simplify(b)
end

-- forcing term 是否为纯实指数项: freq 为零且无虚部多项式 (T -> boolean)
local function term_is_pure_real(T)
    return is_zero_node(T.freq) and #T.im == 0
end

-- 两个 forcing term 相乘: 纯实项只改变 rate 并缩放多项式; 一般情形用积化和差拆成两个不同频率的 term.
-- @param A table, B table forcing term {rate, freq, phase, re, im}
-- @return table term 列表 (1 或 2 项)
local function term_mul(A, B)
    local Az = term_is_pure_real(A)
    local Bz = term_is_pure_real(B)
    if Az then
        return { { rate = E.add(A.rate, B.rate), freq = B.freq, phase = B.phase,
                   re = pmul(A.re, B.re), im = pmul(A.re, B.im) } }
    end
    if Bz then
        return { { rate = E.add(A.rate, B.rate), freq = A.freq, phase = A.phase,
                   re = pmul(A.re, B.re), im = pmul(A.im, B.re) } }
    end
    local C1 = cmul({ re = A.re, im = A.im }, { re = B.re, im = B.im })
    local C2 = cmul({ re = A.re, im = A.im }, { re = B.re, im = pneg(B.im) })
    return {
        { rate = E.add(A.rate, B.rate), freq = E.add(A.freq, B.freq), phase = E.add(A.phase, B.phase),
          re = pscale(C1.re, HALF), im = pscale(C1.im, HALF) },
        { rate = E.add(A.rate, B.rate), freq = E.sub(A.freq, B.freq), phase = E.sub(A.phase, B.phase),
          re = pscale(C2.re, HALF), im = pscale(C2.im, HALF) },
    }
end

-- 判断 term 的实部/虚部多项式是否都为零 (T -> boolean)
local function term_zero_skip(T)
    return #T.re == 0 and #T.im == 0
end

-- 把 term 合并进列表: 零 term 跳过, rate/freq/phase 等价时累加多项式, 否则追加 (out, T -> nil)
local function merge_terms(out, T)
    if term_zero_skip(T) then return end
    for _, old in ipairs(out) do
        if eq_expr(old.rate, T.rate) and eq_expr(old.freq, T.freq) and eq_expr(old.phase, T.phase) then
            old.re = padd(old.re, T.re)
            old.im = padd(old.im, T.im)
            return
        end
    end
    out[#out + 1] = T
end

-- 前向声明: 单个乘积项识别函数, 具体实现见下方 recognize_factor_product
local local_recognize_term
-- 识别单个乘积项为 forcing term 列表.
-- @param term table 展开后的单项节点
-- @param tname string 自变量名
-- @param tvar table 自变量 sym 节点
-- @return table|nil term 列表; 出现无法识别的因子返回 nil
local function recognize_factor_product(term, tname, tvar)
    local factors = (term.k == "mul") and term.args or { term }
    local cur = { { rate = ZERO, freq = ZERO, phase = ZERO, re = { ONE }, im = {} } }
    for _, f in ipairs(factors) do
        if not depends(f, tname) then
            for _, T in ipairs(cur) do
                T.re = pscale(T.re, f)
                T.im = pscale(T.im, f)
            end
        else
            local handled = false
            if f.k == "sym" and f.name == tname then
                for _, T in ipairs(cur) do
                    T.re = pmul(T.re, { ZERO, ONE })
                    T.im = pmul(T.im, { ZERO, ONE })
                end
                handled = true
            elseif f.k == "pow" and f.b.k == "sym" and f.b.name == tname then
                local n = int_value(f.e)
                if n ~= nil and n >= 0 then
                    local p = {}
                    for i = 0, n do p[i + 1] = (i == n) and ONE or ZERO end
                    for _, T in ipairs(cur) do
                        T.re = pmul(T.re, p)
                        T.im = pmul(T.im, p)
                    end
                    handled = true
                end
            elseif f.k == "call" and f.name == "exp" and #f.args == 1 then
                local a, b = affine_in(f.args[1], tname)
                if a ~= nil then
                    local eb = is_zero_node(b) and ONE or E.call("exp", b)
                    for _, T in ipairs(cur) do
                        T.rate = E.add(T.rate, a)
                        if not is_one_node(eb) then
                            T.re = pscale(T.re, eb)
                            T.im = pscale(T.im, eb)
                        end
                    end
                    handled = true
                end
            elseif f.k == "call" and (f.name == "sin" or f.name == "cos") and #f.args == 1 then
                local a, b = affine_in(f.args[1], tname)
                if a ~= nil then
                    if is_zero_node(a) then
                        local sc = is_zero_node(b) and (f.name == "sin" and ZERO or ONE)
                            or E.call(f.name, b)
                        for _, T in ipairs(cur) do
                            T.re = pscale(T.re, sc)
                            T.im = pscale(T.im, sc)
                        end
                    else
                        local F = { rate = ZERO, freq = a, phase = b }
                        if f.name == "cos" then
                            F.re = { ONE }; F.im = {}
                        else
                            F.re = {}; F.im = { NEG_ONE }
                        end
                        local nextlist = {}
                        for _, T in ipairs(cur) do
                            for _, R in ipairs(term_mul(T, F)) do nextlist[#nextlist + 1] = R end
                        end
                        cur = nextlist
                    end
                    handled = true
                end
            end
            if not handled then return nil end
        end
    end
    return cur
end

-- 识别 forcing 表达式 (关于 tname 的函数) 为 forcing term 列表.
-- @param expr table forcing 表达式节点
-- @param tname string 自变量名
-- @param tvar table 自变量 sym 节点
-- @return table|nil term 列表; 含不支持项返回 nil
local function recognize_forcing(expr, tname, tvar)
    local ex = E.expand(expr)
    if is_zero_node(ex) then return {} end
    local out = {}
    for _, term in ipairs(split_add(ex)) do
        if is_zero_node(term) then
            -- skip
        else
            local ts = recognize_factor_product(term, tname, tvar)
            if ts == nil then return nil end
            for _, T in ipairs(ts) do merge_terms(out, T) end
        end
    end
    return out
end

-- 计算特征多项式 p (首一, 升幂) 对单个 forcing term 的特解.
-- @param p table 首一特征多项式系数 (升幂)
-- @param term table forcing term {rate, freq, phase, re, im}
-- @param coord table 多项式自变量节点 (常系数为 t, Euler 为 ln|x|)
-- @param envelope function 包络构造函数 rate -> 节点
-- @param is_euler boolean 保留参数, 当前函数体未使用
-- @return table|nil 特解节点; 共振阶数超出 forcing 次数时返回 nil
local function forcing_particular(p, term, coord, envelope, is_euler)
    local n = #p - 1
    local lam = { re = term.rate, im = term.freq }
    -- shifted[j] = coefficient of D^j in P(D+lam) = sum_{k>=j} p[k] C(k,j) lam^(k-j)
    local lam_pow = { [0] = { re = ONE, im = ZERO } }
    for m = 1, n do lam_pow[m] = cz_mul(lam_pow[m - 1], lam) end
    local shifted = {}
    for j = 0, n do
        local acc = cz_zero()
        for k = j, n do
            local c = cz_scale(lam_pow[k - j], p[k + 1])
            acc = cz_add(acc, cz_scale(c, E.num(binom(k, j))))
        end
        shifted[j] = acc
    end
    -- m 为 lam 在 P 中的重数 (P(D+lam) 的最低非零阶), 决定特解需额外乘 coord^m
    local m = 0
    while m <= n and cz_is_zero(shifted[m]) do m = m + 1 end
    if m > n then return nil end

    local count = math.max(#term.re, #term.im)
    if count == 0 then return ZERO end
    local maxidx = count - 1 + m
    local q = {}
    for i = 0, maxidx do q[i] = cz_zero() end
    for row = count - 1, 0, -1 do
        local rhs = { re = row + 1 <= #term.re and term.re[row + 1] or ZERO,
                      im = row + 1 <= #term.im and term.im[row + 1] or ZERO }
        for d = m + 1, n do
            local idx = row + d
            if idx <= maxidx then
                local fact = 1
                for t = 1, d do fact = fact * (row + t) end
                local contrib = cz_scale(cz_mul(shifted[d], q[idx]), E.num(fact))
                rhs = cz_sub(rhs, contrib)
            end
        end
        local fact = 1
        for t = 1, m do fact = fact * (row + t) end
        local denom = cz_scale(shifted[m], E.num(fact))
        q[row + m] = cz_div(rhs, denom)
    end
    local qre, qim = {}, {}
    for i = 0, maxidx do
        qre[i + 1] = q[i].re
        qim[i + 1] = q[i].im
    end
    qre = ptrim(qre); qim = ptrim(qim)
    local Re = peval(qre, coord)
    local Im = peval(qim, coord)
    local value
    if not is_zero_node(term.freq) or not is_zero_node(term.phase) then
        local theta = E.add(E.mul(term.freq, coord), term.phase)
        value = E.sub(E.mul(Re, E.call("cos", theta)), E.mul(Im, E.call("sin", theta)))
    else
        value = Re
    end
    local env = envelope(term.rate)
    return E.mul(env, value)
end

------------------------------------------------------------------------------
-- 4. 常系数 / Euler 线性方程求解引擎
------------------------------------------------------------------------------

-- 把 complex(re, im) 调用节点拆成 (re, im); 其它节点视为纯实 (r -> re 节点, im 节点)
local function split_complex_node(r)
    if r.k == "call" and r.name == "complex" and #r.args == 2 then
        return E.simplify(r.args[1]), E.simplify(r.args[2])
    end
    return r, ZERO
end

-- 构造 forcing 特解的包络函数 env(rate): 常系数为 exp(rate*t), Euler 为 x^rate (非整数率用 |x|^rate).
-- @param xnode table 自变量节点
-- @param euler boolean 是否为 Euler 方程
-- @return function rate -> AST 节点
local function make_envelope(xnode, euler)
    local absx = nil
    -- 包络: rate 为 0 返回 1; Euler 用 x^rate (非整数用 |x|^rate), 常系数用 exp(rate*x) (rate 节点 -> 节点)
    return function(rate)
        if is_zero_node(rate) then return ONE end
        if euler then
            if is_integer_node(rate) then return E.pow(xnode, rate) end
            absx = absx or E.call("abs", xnode)
            return E.pow(absx, rate)
        end
        return E.call("exp", E.mul(rate, xnode))
    end
end

-- 向 basis 追加齐次基项: 实根追加 env(re)*coord^k (k=0..mult-1); 复根对追加 env(re)*coord^k*cos/sin(im*coord).
-- @param basis table 基列表 (原地追加)
-- @param env function 包络函数
-- @param coord table 多项式自变量节点
-- @param re table 根实部节点
-- @param im table 根虚部节点
-- @param mult number 重数
-- @param sign number 0 表示实根, 非 0 表示复根对
local function push_basis_terms(basis, env, coord, re, im, mult, sign)
    local base = env(re)
    local pow = ONE
    for _ = 1, mult do
        local term = E.mul(base, pow)
        if sign == 0 then
            basis[#basis + 1] = E.simplify(term)
        else
            local ph = E.mul(im, coord)
            basis[#basis + 1] = E.simplify(E.mul(term, E.call("cos", ph)))
            basis[#basis + 1] = E.simplify(E.mul(term, E.call("sin", ph)))
        end
        pow = E.mul(pow, coord)
    end
end

-- 由首一特征多项式求齐次基: n=1/2 用显式公式, 高阶数值有理系数借 solve.roots 求复根并按重数分组.
-- @param p table 首一特征多项式系数 (升幂)
-- @param n number 方程阶数
-- @param coord table 多项式自变量节点 (t 或 ln|x|)
-- @param env function 包络函数
-- @param xnode table 自变量节点
-- @param xname string 自变量名
-- @param euler boolean 是否为 Euler 方程
-- @param all_rational boolean 特征多项式系数是否全为数值有理数
-- @return table|nil basis 基列表; 第二返回值为 true 表示根分组不完整; 不支持时 nil
local function characteristic_basis(p, n, coord, env, xnode, xname, euler, all_rational)
    local basis = {}
    if n == 1 then
        local root = E.neg(p[1])  -- p = z + p0 (monic)
        push_basis_terms(basis, env, coord, root, ZERO, 1, 0)
        return basis
    end
    if n == 2 then
        local c1, c0 = p[2], p[1]
        local center = E.neg(E.div(c1, TWO))
        local disc = E.simplify(E.sub(E.mul(c1, c1), E.mul(E.num(4), c0)))
        if is_zero_node(disc) then
            push_basis_terms(basis, env, coord, center, ZERO, 2, 0)
            return basis
        end
        local s = sign_node(disc)
        if s == nil then
            -- 符号判别式: 按一般两根返回 (局部解析延拓)
            local r = E.mul(E.sqrt(disc), HALF)
            push_basis_terms(basis, env, coord, E.add(center, r), ZERO, 1, 0)
            push_basis_terms(basis, env, coord, E.sub(center, r), ZERO, 1, 0)
            return basis
        elseif s > 0 then
            local r = E.mul(E.sqrt(disc), HALF)
            push_basis_terms(basis, env, coord, E.add(center, r), ZERO, 1, 0)
            push_basis_terms(basis, env, coord, E.sub(center, r), ZERO, 1, 0)
            return basis
        else
            local w = E.mul(E.sqrt(E.neg(disc)), HALF)
            push_basis_terms(basis, env, coord, center, w, 1, 1)
            return basis
        end
    end
    if not all_rational then return nil end
    -- 高次数值有理系数: 借 solve.roots 求复根及重数
    local zs = fresh("z_ode", xnode, coord)
    local zname = zs.name
    local terms = {}
    for k = 0, n do
        if not is_zero_node(p[k + 1]) then
            if k == 0 then terms[#terms + 1] = p[1]
            elseif k == 1 then terms[#terms + 1] = E.mul(p[2], zs)
            else terms[#terms + 1] = E.mul(p[k + 1], E.pow(zs, k)) end
        end
    end
    local poly = E.add(terms)
    local miss = { xnode, coord }
    local ok, rv = pcall(Sol.roots, poly, zname, { domain = "complex" })
    if not ok or rv == nil or rv.k ~= "vector" then return nil end
    -- 分组: 相同根计重数, 保持首次出现顺序
    local groups = {}
    local index = {}
    for _, item in ipairs(rv.items) do
        local k = node_key(item)
        if index[k] == nil then
            index[k] = #groups + 1
            groups[#groups + 1] = { root = item, mult = 0 }
        end
        groups[index[k]].mult = groups[index[k]].mult + 1
    end
    for _, g in ipairs(groups) do
        local re, im = split_complex_node(g.root)
        -- 共轭根对只取虚部符号 >= 0 的一支, 由 push_basis_terms 同时生成 cos/sin 两项
        local sign = sign_node(im)
        if sign == nil then sign = 1 end
        if sign >= 0 then
            push_basis_terms(basis, env, coord, re, im, g.mult, sign)
        end
    end
    if #basis ~= n then
        -- 数值根可能未化简/分岔失败: 交由调用者判定
        return basis, true
    end
    return basis
end

-- 常系数 / Euler 线性方程求解引擎.
-- @param coeffs_desc table 降阶系数列表 (最高阶在前, 元素可为 number/string/节点)
-- @param forcing table 非齐次项 forcing 表达式
-- @param xnode table 自变量节点
-- @param xname string 自变量名
-- @param euler boolean true 解 Euler-Cauchy, false 解常系数
-- @return table|nil {basis = 基列表, particular = 特解节点}; 不支持时 nil
local function linear_family_engine(coeffs_desc, forcing, xnode, xname, euler)
    if #coeffs_desc == 0 then return nil end
    local asc = {}
    for i = 1, #coeffs_desc do
        local c = E.simplify(coerce(coeffs_desc[#coeffs_desc - i + 1]))
        if depends(c, xname) then return nil end
        asc[i] = c
    end
    -- 去尾零 (高阶零系数)
    while #asc > 0 and is_zero_node(asc[#asc]) do asc[#asc] = nil end
    if #asc == 0 then return nil end
    local n = #asc - 1
    -- 特征多项式 (升幂)
    local p
    if not euler then
        p = {}
        for k = 0, n do p[k + 1] = asc[k + 1] end
    else
        p = {}
        -- Euler 方程的特征多项式: x^k D^k 化为下降阶乘 z(z-1)...(z-k+1), 逐项累加
        local falling = { ONE }
        for order = 0, n do
            local c = asc[order + 1]
            if not is_zero_node(c) then
                for i = 1, #falling do
                    p[i] = E.add(p[i] or ZERO, E.mul(c, falling[i]))
                end
            end
            if order < n then
                -- falling *= (z - order)
                local nf = {}
                for i = 1, #falling do
                    nf[i] = E.add(nf[i] or ZERO, E.mul(E.neg(E.num(order)), falling[i]))
                    nf[i + 1] = E.add(nf[i + 1] or ZERO, falling[i])
                end
                falling = nf
            end
        end
        local np = {}
        for k = 0, n do np[k + 1] = p[k + 1] or ZERO end
        p = np
    end
    ptrim(p)
    if #p < n + 1 then
        for k = #p + 1, n + 1 do p[k] = ZERO end
    end
    local leading = p[n + 1]
    if is_zero_node(leading) then return nil end

    if n == 0 then
        local val = E.simplify(E.div(coerce(forcing or ZERO), leading))
        return { basis = {}, particular = val }
    end

    -- 首一化
    local monic = {}
    for k = 0, n do
        if is_one_node(leading) then monic[k + 1] = p[k + 1]
        else monic[k + 1] = E.simplify(E.div(p[k + 1], leading)) end
    end
    local invlead = E.simplify(E.div(ONE, leading))
    local all_rational = true
    for k = 1, n + 1 do
        if monic[k].k ~= "num" then all_rational = false break end
    end

    local coord = euler and E.call("ln", E.call("abs", xnode)) or xnode
    local env = make_envelope(xnode, euler)
    local basis, incomplete = characteristic_basis(monic, n, coord, env, xnode, xname, euler, all_rational)
    if basis == nil then return nil end
    if incomplete and #basis ~= n then return nil end

    -- forcing 识别
    local f = coerce(forcing or ZERO)
    local terms
    if euler then
        -- Euler 方程先令 x = exp(t), 把 forcing 化为 t 的函数再识别
        local fx = E.simplify(strip_abs_x(E.expand(f), xname))
        local ts = fresh("t_ode", fx, xnode, coord)
        local tname = ts.name
        local fs = E.simplify(E.subs(fx, xname, E.call("exp", ts)))
        -- 参数 t 可能出现在子表达式里; 识别在 t 变量下进行
        terms = recognize_forcing(fs, tname, ts)
    else
        terms = recognize_forcing(f, xname, xnode)
    end
    if terms == nil then return nil end

    local particular = ZERO
    for _, T in ipairs(terms) do
        local Tr = {}
        Tr.rate = T.rate; Tr.freq = T.freq; Tr.phase = T.phase
        Tr.re = pscale(T.re, invlead)
        Tr.im = pscale(T.im, invlead)
        if not term_zero_skip(Tr) then
            local part = forcing_particular(monic, Tr, coord, env, euler)
            if part == nil then return nil end
            particular = E.add(particular, part)
        end
    end
    particular = tidy(particular)
    return { basis = basis, particular = particular }
end

------------------------------------------------------------------------------
-- 5. 线性族渲染与初值拟合
------------------------------------------------------------------------------

-- 渲染 linear_family 节点; fitted 时再包一层 linear_ivp(unique|underdetermined, ...).
-- @param fam table {basis, particular}
-- @param fitted boolean 是否带初值拟合
-- @return table AST 节点
local function family_node(fam, fitted)
    local basis_args = {}
    for i = 1, #fam.basis do basis_args[i] = fam.basis[i] end
    local famnode = C("linear_family", E.sym("local"),
        C("basis", table.unpack(basis_args)),
        C("particular", fam.particular))
    if fitted then
        local tag = (#fam.basis == 0) and E.sym("unique") or E.sym("underdetermined")
        return C("linear_ivp", tag, famnode)
    end
    return famnode
end

-- 初值条件与通解不相容时的 linear_ivp(inconsistent) 节点 (-> call 节点)
local function inconsistent_node()
    return C("linear_ivp", E.sym("inconsistent"))
end

-- 对增广矩阵做 RREF 求解 rows x cols 线性方程组 (节点系数).
-- @param rowsv number 方程个数
-- @param colsv number 未知数个数
-- @param Mmat table 系数矩阵 (rows x cols)
-- @param rhs table 右端向量
-- @return table|nil {kind="unique", c} 或 {kind="under", c0, free}; 不相容返回 nil
local function solve_linear_system(rowsv, colsv, Mmat, rhs)
    local Rtot = rowsv
    local aug = {}
    for i = 1, Rtot do
        local row = {}
        for j = 1, colsv do row[j] = E.simplify(Mmat[i][j]) end
        row[colsv + 1] = E.simplify(rhs[i])
        aug[i] = row
    end
    local pivots = {}
    local pivrow = {}
    local r = 1
    for c = 1, colsv do
        local piv = nil
        for i = r, Rtot do
            if not is_zero_node(E.simplify(aug[i][c])) then piv = i break end
        end
        if piv then
            if piv ~= r then aug[r], aug[piv] = aug[piv], aug[r] end
            local pv = aug[r][c]
            for j = c, colsv + 1 do aug[r][j] = E.simplify(E.div(aug[r][j], pv)) end
            for i = 1, Rtot do
                if i ~= r and not is_zero_node(E.simplify(aug[i][c])) then
                    local f = aug[i][c]
                    for j = c, colsv + 1 do
                        aug[i][j] = E.simplify(E.sub(aug[i][j], E.mul(f, aug[r][j])))
                    end
                end
            end
            pivots[#pivots + 1] = c
            pivrow[#pivrow + 1] = r
            r = r + 1
        end
    end
    -- 不一致检查
    for i = 1, Rtot do
        local allz = true
        for j = 1, colsv do if not is_zero_node(E.simplify(aug[i][j])) then allz = false break end end
        if allz and not is_zero_node(E.simplify(aug[i][colsv + 1])) then return nil end
    end
    local is_pivot = {}
    for _, c in ipairs(pivots) do is_pivot[c] = true end
    local c0 = {}
    for i = 1, colsv do c0[i] = ZERO end
    for k, c in ipairs(pivots) do c0[c] = aug[pivrow[k]][colsv + 1] end
    local free = {}
    for c = 1, colsv do
        if not is_pivot[c] then
            local vec = {}
            for i = 1, colsv do vec[i] = ZERO end
            vec[c] = ONE
            for k, pc in ipairs(pivots) do
                vec[pc] = E.neg(aug[pivrow[k]][c])
            end
            free[#free + 1] = { col = c, vec = vec }
        end
    end
    if #free == 0 then return { kind = "unique", c = c0 } end
    return { kind = "under", c0 = c0, free = free }
end

-- 用权重线性组合基函数并化简 (basis 基列表, weights 节点列表 -> 节点)
local function combine_basis(basis, weights)
    local acc = ZERO
    for i = 1, #basis do
        if not is_zero_node(weights[i]) then
            acc = E.add(acc, E.mul(weights[i], basis[i]))
        end
    end
    return E.simplify(acc)
end

-- 清理 1^(...) 之类的平凡幂 (核心 simplify 不约简 1^符号).
-- @param e table 表达式节点
-- @return table 清理后的节点
local function strip_trivial_powers(e)
    if type(e) ~= "table" or e.k == nil then return e end
    if e.k == "pow" then
        local b = strip_trivial_powers(e.b)
        local ex = strip_trivial_powers(e.e)
        local sb = E.simplify(b)
        if is_one_node(sb) then return ONE end
        return E.pow(b, ex)
    elseif e.k == "add" or e.k == "mul" then
        local args = {}
        for i, a in ipairs(e.args) do args[i] = strip_trivial_powers(a) end
        if e.k == "add" then return E.add(table.unpack(args)) else return E.mul(table.unpack(args)) end
    elseif e.k == "call" then
        local args = {}
        for i, a in ipairs(e.args) do args[i] = strip_trivial_powers(a) end
        return E.call(e.name, table.unpack(args))
    end
    return e
end

-- 在 t0 处用初值 data 拟合线性族: 建立 basis 及其逐阶导数组成的线性方程组并求系数.
-- @param fam table {basis, particular}
-- @param xname string 自变量名
-- @param t0 table 初值点节点
-- @param data table 初值列表 (y, y', ..., y^(k))
-- @return table|nil 新 family {basis, particular}; 方程组不相容返回 nil
local function fit_linear(fam, xname, t0, data)
    local rows = #data
    local cols = #fam.basis
    local Mmat, rhs = {}, {}
    local bder = {}
    for j = 1, cols do bder[j] = fam.basis[j] end
    local pder = fam.particular
    for i = 1, rows do
        if i > 1 then
            pder = Diff.diff(pder, xname)
            for j = 1, cols do bder[j] = Diff.diff(bder[j], xname) end
        end
        local pat = E.simplify(E.subs(pder, xname, t0))
        rhs[i] = E.simplify(E.sub(data[i], pat))
        Mmat[i] = {}
        for j = 1, cols do
            Mmat[i][j] = E.simplify(E.subs(bder[j], xname, t0))
        end
    end
    local sol = solve_linear_system(rows, cols, Mmat, rhs)
    if sol == nil then return nil end
    local c0 = sol.c0 or sol.c
    local particular = E.simplify(strip_trivial_powers(E.add(fam.particular, combine_basis(fam.basis, c0))))
    local outbasis = {}
    if sol.kind == "under" then
        for _, fr in ipairs(sol.free) do
            local v = E.simplify(strip_trivial_powers(combine_basis(fam.basis, fr.vec)))
            outbasis[#outbasis + 1] = v
        end
    end
    return { basis = outbasis, particular = particular }
end

-- 读取 opts 中的初值数据.
-- @param opts table 选项表
-- @return table|nil, table|nil initial_time 节点与 initial_state 列表; 两者都缺省时返回 nil, nil
local function initial_data(opts)
    if opts.initial_time ~= nil or opts.initial_state ~= nil then
        if opts.initial_time == nil or opts.initial_state == nil then
            error("ode: initial_time and initial_state must be supplied together")
        end
        return coerce(opts.initial_time), list_of(opts.initial_state)
    end
    return nil, nil
end

-- 对 family 应用初值条件, 渲染为 linear_family 或 linear_ivp 节点.
-- @param fam table {basis, particular}
-- @param xname string 自变量名
-- @param opts table 选项表
-- @return table AST 节点 (linear_family / linear_ivp(unique|underdetermined|inconsistent))
local function apply_initial(fam, xname, opts)
    local t0, data = initial_data(opts)
    if t0 == nil then return family_node(fam, false) end
    if data == nil or #data == 0 then error("ode: initial_state must not be empty") end
    local fitted = fit_linear(fam, xname, t0, data)
    if fitted == nil then return inconsistent_node() end
    return family_node(fitted, true)
end

------------------------------------------------------------------------------
-- 6. 导出: 常系数 / Euler / 线性
------------------------------------------------------------------------------

-- 把系数参数归一为列表, 为空则报错.
-- @param input table vector 节点或 Lua 数组
-- @return table 系数节点列表
local function coeff_list(input)
    local l = list_of(input)
    if l == nil then error("ode: coefficients must be a vector or array") end
    return l
end

-- 常系数线性齐次/非齐次 ODE 求解.
-- @param coeffs table 降阶系数 vector(a_n,...,a_0) 或 Lua 数组 (对应 y^(n)...y)
-- @param var string|table 自变量名或 sym 节点
-- @param opts table|nil 选项: forcing/initial_time/initial_state/domain/conditions
-- @return table linear_family(...) / linear_ivp(...) / unevaluated(ode_constant_coefficients(...))
function M.constant_coefficients(coeffs, var, opts)
    opts = opts_tbl(opts)
    local xname = varname(var)
    local xnode = E.sym(xname)
    local fam = linear_family_engine(coeff_list(coeffs), opts.forcing or ZERO, xnode, xname, false)
    if fam == nil then
        return unevaluated("ode_constant_coefficients", coeffs, xnode, opts.forcing or ZERO)
    end
    local node = apply_initial(fam, xname, opts)
    if opts.conditions == true then
        node = KOV.wrap(node, opts, KOV.collect_all({ node, opts.forcing or ZERO }, xname, nil, opts))
    end
    return node
end

-- Euler-Cauchy 方程 sum a_k x^(n-k) y^(n-k) = forcing 求解.
-- @param coeffs table 降阶系数 vector(a_n,...,a_0) 或 Lua 数组
-- @param var string|table 自变量名或 sym 节点
-- @param opts table|nil 选项: forcing/initial_time/initial_state/conditions
-- @return table linear_family(...) / linear_ivp(...) / unevaluated(ode_euler(...))
function M.euler(coeffs, var, opts)
    opts = opts_tbl(opts)
    local xname = varname(var)
    local xnode = E.sym(xname)
    local fam = linear_family_engine(coeff_list(coeffs), opts.forcing or ZERO, xnode, xname, true)
    if fam == nil then
        return unevaluated("ode_euler", coeffs, xnode, opts.forcing or ZERO)
    end
    local node = apply_initial(fam, xname, opts)
    if opts.conditions == true then
        node = KOV.wrap(node, opts, KOV.collect_all({ node, opts.forcing or ZERO }, xname, nil, opts))
    end
    return node
end

------------------------------------------------------------------------------
-- 7. 一阶方程工具与求解器
------------------------------------------------------------------------------

-- 判定两表达式是否等价: 先符号化简, 失败后数值抽样兜底.
-- @param a table, b table 表达式节点
-- @return boolean|nil true 等价, false 不等价, nil 无法判定
local function expr_equal(a, b)
    if is_zero_expr(E.sub(a, b)) then return true end
    local names = E.symbols(a)
    local seen = {}
    for _, n in ipairs(names) do seen[n] = true end
    for _, n in ipairs(E.symbols(b)) do
        if not seen[n] then seen[n] = true; names[#names + 1] = n end
    end
    if #names == 0 then return nil end
    local samples = {
        { 1.31, 2.17, 0.73, 1.09, 1.71 },
        { 0.57, 1.63, 2.29, 0.41, 1.33 },
    }
    local decided = false
    for _, trial in ipairs(samples) do
        local map = {}
        for i, n in ipairs(names) do
            local val = trial[((i - 1) % #trial) + 1] + 0.11 * math.floor((i - 1) / #trial)
            map[#map + 1] = { n, E.float(val) }
        end
        -- 在给定采样点代入后求值, 非有限实数返回 nil (e 节点 -> number|nil)
        local function ev(e)
            local cur = e
            for _, p in ipairs(map) do cur = E.subs(cur, p[1], p[2]) end
            local ok, v = pcall(Num.evaluate_number, cur)
            if not ok or type(v) ~= "number" or v ~= v or math.abs(v) == math.huge then return nil end
            return v
        end
        local va, vb = ev(a), ev(b)
        if va ~= nil and vb ~= nil then
            decided = true
            if math.abs(va - vb) > 1e-7 * (1 + math.abs(va) + math.abs(vb)) then return false end
        end
    end
    if decided then return true end
    return nil
end

-- 判断表达式是否恒为零 (expr_equal 与 0 比较为 true) (e -> boolean)
local function is_expr_zero(e)
    local r = expr_equal(e, ZERO)
    return r == true
end

-- 把乘积按变量拆为 (仅含 x 的因子, 仅含 y 的因子), 参考 factors(); 非乘积形式返回 nil (e, xname, yname -> 节点, 节点 | nil)
local function split_xy(e, xname, yname)
    if not depends(e, yname) then return e, ONE end
    if not depends(e, xname) then return ONE, e end
    if e.k == "mul" then
        local fx, fy = ONE, ONE
        for _, a in ipairs(e.args) do
            local ax, ay = split_xy(a, xname, yname)
            if ax == nil then return nil end
            fx = E.mul(fx, ax); fy = E.mul(fy, ay)
        end
        return E.simplify(fx), E.simplify(fy)
    end
    return nil
end

-- 把顶层乘积分配到和式上 (核心 expand 不对分式分配): 2*(ln(y)-x)/y -> 2*ln(y)/y - 2*x/y (e -> 节点)
local function distribute_product(e)
    e = coerce(e)
    if e.k == "add" then
        local args = {}
        for i, a in ipairs(e.args) do args[i] = distribute_product(a) end
        return E.add(table.unpack(args))
    end
    if e.k ~= "mul" then return e end
    local factors = {}
    for i, a in ipairs(e.args) do factors[i] = distribute_product(a) end
    local acc = { ONE }
    for _, a in ipairs(factors) do
        if a.k == "add" then
            local nxt = {}
            for _, base in ipairs(acc) do
                for _, term in ipairs(a.args) do
                    nxt[#nxt + 1] = E.mul(base, term)
                end
            end
            acc = nxt
        else
            for i = 1, #acc do acc[i] = E.mul(acc[i], a) end
        end
    end
    return E.add(table.unpack(acc))
end

-- 分解 e = sum coeff(t) * u^p (p 可为有理数或符号), 返回 {{coeff, exp}, ...}; 不是 u 的单项式之和返回 nil (e, uname -> 列表|nil)
local function monomial_terms(e, uname)
    local ex = E.expand(distribute_product(E.simplify(e)))
    local out = {}
    for _, term in ipairs(split_add(ex)) do
        local factors = (term.k == "mul") and term.args or { term }
        local cf = {}
        local expsum = ZERO
        local ok = true
        for _, f in ipairs(factors) do
            if not depends(f, uname) then
                cf[#cf + 1] = f
            elseif f.k == "sym" and f.name == uname then
                expsum = E.add(expsum, ONE)
            elseif f.k == "pow" and f.b.k == "sym" and f.b.name == uname and not depends(f.e, uname) then
                expsum = E.add(expsum, f.e)
            else
                ok = false; break
            end
        end
        if not ok then return nil end
        local coeff = nmul(cf)
        local found = false
        for _, old in ipairs(out) do
            if eq_expr(old.exp, expsum) then
                old.coeff = E.add(old.coeff, coeff); found = true; break
            end
        end
        if not found then out[#out + 1] = { coeff = coeff, exp = expsum } end
    end
    local cleaned = {}
    for _, t in ipairs(out) do
        if not is_zero_node(E.simplify(t.coeff)) then cleaned[#cleaned + 1] = t end
    end
    return cleaned
end

-- 把有理幂分配到乘积因子: sqrt(x*y) -> sqrt(x)*sqrt(y), (b^e1)^e2 -> b^(e1*e2) (e -> 节点)
distribute_powers = function(e)
    if type(e) ~= "table" or e.k == nil then return e end
    if e.k == "pow" then
        local b, ex = distribute_powers(e.b), distribute_powers(e.e)
        if b.k == "mul" and not (ex.k == "num" and R.is_int(ex.r)) then
            local args = {}
            for i, a in ipairs(b.args) do args[i] = E.pow(a, ex) end
            return E.mul(args)
        elseif b.k == "pow" then
            return E.pow(b.b, E.mul(b.e, ex))
        end
        return E.pow(b, ex)
    elseif e.k == "add" or e.k == "mul" then
        local args = {}
        for i, a in ipairs(e.args) do args[i] = distribute_powers(a) end
        if e.k == "add" then return E.add(args) else return E.mul(args) end
    elseif e.k == "call" then
        local args = {}
        for i, a in ipairs(e.args) do args[i] = distribute_powers(a) end
        return E.call(e.name, args)
    end
    return e
end

-- 求恰当势 Phi 使 Phi_x = m, Phi_y = n; 先验证 m_y == n_x, 再分两次积分并回代校验 (m, n, xname, yname -> 节点|nil)
local function general_potential(m, n, xname, yname)
    if not is_expr_zero(E.sub(Diff.diff(m, yname), Diff.diff(n, xname))) then return nil end
    local first = integrate(m, xname)
    if first == nil then return nil end
    local remainder = E.expand(E.sub(n, Diff.diff(first, yname)))
    if depends(remainder, xname) then
        remainder = E.simplify(remainder)
        if depends(remainder, xname) then return nil end
    end
    local second = integrate(remainder, yname)
    if second == nil then return nil end
    local value = E.simplify(E.add(first, second))
    if not is_expr_zero(E.sub(Diff.diff(value, xname), m)) then return nil end
    if not is_expr_zero(E.sub(Diff.diff(value, yname), n)) then return nil end
    return value
end

-- 求 g(var)=0 的全部实根节点列表 (g, vname -> 节点数组)
local function real_roots(g, vname)
    local gg = E.simplify(g)
    if is_zero_node(gg) then return {} end
    if not depends(gg, vname) then return {} end
    local ok, rv = pcall(Sol.solve, gg, vname, { domain = "real" })
    if not ok or rv == nil or rv.k ~= "vector" then return {} end
    return rv.items
end

-- 构造 first_integral(local, value) 节点; 若有平衡解 eqs 则包成 branches(...).
-- @param value table 首积分表达式节点
-- @param eqs table|nil 平衡解节点列表
-- @param homogeneous boolean true 用 constant_ratio 表示平衡解, false 用 equilibrium
-- @return table AST 节点
local function first_integral_branches(value, eqs, homogeneous)
    local main = C("first_integral", E.sym("local"), value)
    if eqs == nil or #eqs == 0 then return main end
    local items = { main }
    for _, eq in ipairs(eqs) do
        items[#items + 1] = C(homogeneous and "constant_ratio" or "equilibrium", eq)
    end
    return C("branches", table.unpack(items))
end

-- 渲染单条 level_curve 并包成 branches 节点, 统一输出形态.
-- @param eq table 曲线方程节点
-- @param params table|nil 自由参数节点列表
-- @return table branches(level_curve(...)) 节点
local function level_curves(eq, params)
    local inner = C("level_curve", E.sym("local"), eq)
    if params ~= nil and #params > 0 then
        inner = C("level_curve", E.sym("local"), eq, C("parameters", table.unpack(params)))
    end
    return C("branches", inner)
end

-- 若 opts 给了初值, 把首积分值在 (x0, y0) 处的取值作为 level_curve 方程.
-- @param value table 首积分表达式节点
-- @param xname string, yname string 自变量与因变量名
-- @param opts table 选项表
-- @return table|nil branches(level_curve(...)) 节点; 无初值返回 nil
local function fit_first_integral(value, xname, yname, opts)
    local t0, data = initial_data(opts)
    if t0 == nil then return nil end
    if data == nil or #data < 1 then error("ode: initial_state must provide the initial value") end
    local y0 = data[1]
    local height = E.simplify(E.subs(E.subs(value, xname, t0), yname, y0))
    local eq = E.rel("=", value, height)
    return level_curves(eq)
end

-- 幂约化线性首积分: 对 rhs = A*u + B*u^n (k=1-n), 令 v=u^k 化为一阶线性方程求首积分.
-- @param A table, B table 关于 t 的系数节点
-- @param k table 指数 1-n 的节点
-- @param tname string 自变量名
-- @param uname string 因变量名
-- @return table|nil value = mu*u^k - int(mu*k*B) 节点
local function power_chart_first_integral(A, B, k, tname, uname)
    -- v = u^k: v' = k A v + k B  =>  v' + (-kA) v = kB
    local p = E.simplify(E.neg(E.mul(k, A)))
    local mu = real_integrating_factor(p, tname)
    if mu == nil then return nil end
    local q = E.simplify(E.mul(k, B))
    local prim = integrate(E.simplify(E.mul(mu, q)), tname)
    if prim == nil then return nil end
    local u = E.sym(uname)
    local uk = E.simplify(E.pow(u, k))
    return E.simplify(E.sub(E.mul(mu, uk), prim))
end

------------------------------------------------------------------------------
-- 7.1 一阶线性 / 常数变易
------------------------------------------------------------------------------

-- 一阶线性方程 y' + p(x) y = q(x) 求解.
-- @param p table|number|string 一阶项系数 p(x)
-- @param q table|number|string 右端项 q(x)
-- @param x string|table 自变量名或 sym 节点
-- @param opts table|nil 选项: initial_time/initial_state/conditions
-- @return table linear_family(...) / linear_ivp(...) / unevaluated(ode_linear_first_order(...))
function M.linear_first_order(p, q, x, opts)
    opts = opts_tbl(opts)
    local xname = varname(x)
    p = coerce(p); q = coerce(q)
    -- 按 opts.conditions 决定是否包 conditional (node -> 节点)
    local function finish(node)
        if opts.conditions == true then
            node = KOV.wrap(node, opts, KOV.collect_all({ node, p, q }, xname, nil, opts))
        end
        return node
    end
    -- 积分因子法: mu = exp(int p dx), 通解 y = (int mu*q dx + C) / mu
    local mu = real_integrating_factor(p, xname)
    if mu == nil then return finish(unevaluated("ode_linear_first_order", p, q, E.sym(xname))) end
    local basis = tidy(E.div(ONE, mu))
    local forcing = E.simplify(E.mul(mu, q))
    local prim = integrate(forcing, xname)
    if prim == nil then return finish(unevaluated("ode_linear_first_order", p, q, E.sym(xname))) end
    local particular = tidy(E.div(prim, mu))
    local fam = { basis = { basis }, particular = particular }
    return finish(apply_initial(fam, xname, opts))
end

-- 常数变易法求二阶单位首项方程 y'' + q(x) y = forcing 的特解.
-- @param y1 table, y2 table 齐次方程的两个线性无关解
-- @param forcing table 非齐次项
-- @param x string|table 自变量名或 sym 节点
-- @param opts table|nil 选项: initial_time/initial_state/conditions
-- @return table linear_family(...) / linear_ivp(...) / unevaluated(ode_variation(...))
function M.variation(y1, y2, forcing, x, opts)
    opts = opts_tbl(opts)
    local xname = varname(x)
    y1 = coerce(y1); y2 = coerce(y2); forcing = coerce(forcing)
    -- Wronskian W = y1*y2' - y1'*y2; 特解 y_p = y2*int(y1*f/W) - y1*int(y2*f/W)
    local d1 = Diff.diff(y1, xname)
    local d2 = Diff.diff(y2, xname)
    local W = reduce_trig_squares(E.sub(E.mul(y1, d2), E.mul(d1, y2)))
    if is_zero_node(E.simplify(W)) then
        return unevaluated("ode_variation", y1, y2, forcing, E.sym(xname))
    end
    local f1 = E.simplify(E.div(E.mul(y2, forcing), W))
    local f2 = E.simplify(E.div(E.mul(y1, forcing), W))
    local A = integrate(f1, xname)
    local B = integrate(f2, xname)
    if A == nil or B == nil then
        return unevaluated("ode_variation", y1, y2, forcing, E.sym(xname))
    end
    local particular = E.simplify(E.sub(E.mul(y2, B), E.mul(y1, A)))
    local fam = { basis = { y1, y2 }, particular = particular }
    local node = apply_initial(fam, xname, opts)
    if opts.conditions == true then
        node = KOV.wrap(node, opts, KOV.collect_all({ node, y1, y2, forcing }, xname, nil, opts))
    end
    return node
end

------------------------------------------------------------------------------
-- 7.2 可分离 / 齐次 / Bernoulli / 恰当 / 积分因子
------------------------------------------------------------------------------

-- 可分离变量方程 y' = rhs(x,y) 求解.
-- @param rhs table|number|string 右端表达式
-- @param x string|table, y string|table 自变量与因变量
-- @param opts table|nil 选项: initial_time/initial_state/conditions
-- @return table first_integral(...) / branches(...) / unevaluated(ode_separable(...))
function M.separable(rhs, x, y, opts)
    opts = opts_tbl(opts)
    local xname, yname = varname(x), varname(y)
    if xname == yname then error("ode: ODE variables must be distinct") end
    -- 按 opts.conditions 决定是否包 conditional (node -> 节点)
    local function finish(node)
        if opts.conditions == true then
            node = KOV.wrap(node, opts, KOV.collect_all({ node }, xname, yname, opts))
        end
        return node
    end
    local r = E.simplify(coerce(rhs))
    local fx, fy = split_xy(r, xname, yname)
    if fx == nil then
        r = E.simplify(E.expand(r))
        fx, fy = split_xy(r, xname, yname)
    end
    if fx == nil then return finish(unevaluated("ode_separable", coerce(rhs), E.sym(xname), E.sym(yname))) end
    if is_zero_node(E.simplify(fy)) then
        return finish(first_integral_branches(E.sym(yname), {}, false))
    end
    -- 分离变量: 两边分别积分 int dy/fy = int fx dx
    local invg = E.simplify(E.div(ONE, fy))
    local left = integrate(invg, yname)
    local right = integrate(fx, xname)
    if left == nil or right == nil then
        return finish(unevaluated("ode_separable", coerce(rhs), E.sym(xname), E.sym(yname)))
    end
    local value = E.simplify(E.sub(left, right))
    local fitted = fit_first_integral(value, xname, yname, opts)
    if fitted ~= nil then return finish(fitted) end
    local eqs = real_roots(fy, yname)
    return finish(first_integral_branches(value, eqs, false))
end

-- 齐次方程 y' = rhs(x,y) 求解 (代换 v = y/x).
-- @param rhs table|number|string 右端表达式
-- @param x string|table, y string|table 自变量与因变量
-- @param opts table|nil 选项: initial_time/initial_state/conditions
-- @return table first_integral(...) / branches(...) / unevaluated(ode_homogeneous(...))
function M.homogeneous(rhs, x, y, opts)
    opts = opts_tbl(opts)
    local xname, yname = varname(x), varname(y)
    if xname == yname then error("ode: ODE variables must be distinct") end
    -- 按 opts.conditions 决定是否包 conditional; 齐次代换 v = y/x 需附带 x != 0 条件 (node -> 节点)
    local function finish(node)
        if opts.conditions == true then
            -- 齐次代换 v = y/x 除以 x, 需要 x != 0
            local extras = { KOV.cond_nonzero(E.sym(xname)) }
            node = KOV.wrap(node, opts, KOV.collect_all({ node }, xname, yname, opts, extras))
        end
        return node
    end
    local r = E.simplify(coerce(rhs))
    local vnode = fresh("v", r, E.sym(xname), E.sym(yname))
    local vname = vnode.name
    local reduced = E.simplify(E.subs(E.subs(r, xname, ONE), yname, vnode))
    -- 验证 r(x,y) == reduced(y/x)
    local back = E.simplify(E.subs(reduced, vname, E.div(E.sym(yname), E.sym(xname))))
    local eqv = expr_equal(r, back)
    if eqv ~= true then
        return finish(unevaluated("ode_homogeneous", coerce(rhs), E.sym(xname), E.sym(yname)))
    end
    local change = E.simplify(E.sub(reduced, vnode))
    local value
    if is_zero_node(change) then
        value = E.div(E.sym(yname), E.sym(xname))
    else
        local prim = integrate(E.simplify(E.div(ONE, change)), vname)
        if prim == nil then
            return finish(unevaluated("ode_homogeneous", coerce(rhs), E.sym(xname), E.sym(yname)))
        end
        local ratio = E.div(E.sym(yname), E.sym(xname))
        local primxy = E.simplify(E.subs(prim, vname, ratio))
        local logx = E.call("ln", E.call("abs", E.sym(xname)))
        value = E.simplify(E.sub(primxy, logx))
    end
    local fitted = fit_first_integral(value, xname, yname, opts)
    if fitted ~= nil then return finish(fitted) end
    local eqs = {}
    if not is_zero_node(change) then
        for _, vr in ipairs(real_roots(change, vname)) do
            eqs[#eqs + 1] = E.simplify(E.mul(vr, E.sym(xname)))
        end
    end
    return finish(first_integral_branches(value, eqs, true))
end

-- 把 Bernoulli 指数归一为 Lua 整数: 接受 number、整数 num 节点、整数字符串或 opts.exponent.
-- @param exponent any 指数参数
-- @param opts table|nil 选项表 (后备 opts.exponent)
-- @return number 整数指数
local function exponent_int(exponent, opts)
    if type(exponent) == "number" then
        if exponent ~= math.floor(exponent) then
            error("ode.bernoulli: exponent must be an integer")
        end
        return exponent
    end
    if type(exponent) == "table" and exponent.k == "num" then
        local iv = int_value(exponent)
        if iv ~= nil then return iv end
    end
    if type(exponent) == "string" then
        local iv = int_value(E.parse(exponent))
        if iv ~= nil then return iv end
    end
    if type(opts) == "table" and opts.exponent ~= nil then
        return exponent_int(opts.exponent, {})
    end
    error("ode.bernoulli: exponent must be an integer")
end

-- Bernoulli 方程 y' + p(x) y = q(x) y^n 求解 (n 为整数且非 0/1).
-- @param p table|number|string, q table|number|string 系数
-- @param x string|table, y string|table 自变量与因变量
-- @param exponent number|table|string|nil 指数 n; 可省略而由 opts.exponent 给出
-- @param opts table|nil 选项: initial_time/initial_state/conditions
-- @return table first_integral(...) / branches(...) / unevaluated(ode_bernoulli(...))
function M.bernoulli(p, q, x, y, exponent, opts)
    if type(exponent) == "table" and exponent.k == nil and opts == nil then
        opts = exponent
        exponent = opts.exponent
    end
    opts = opts_tbl(opts)
    local xname, yname = varname(x), varname(y)
    if xname == yname then error("ode: ODE variables must be distinct") end
    if exponent == nil then exponent = opts.exponent end
    local n = exponent_int(exponent, opts)
    if n == 0 or n == 1 then
        error("ode.bernoulli: exponent must differ from zero and one")
    end
    p = coerce(p); q = coerce(q)
    local nn = E.num(n)
    local k = E.num(1 - n)
    -- 按 opts.conditions 决定是否包 conditional; y^n 相关运算需附带 y != 0 条件 (node -> 节点)
    local function finish(node)
        if opts.conditions == true then
            -- 伯努利指数 n 为整数常量且 n != 0,1 (已在入口校验); y^n / y^(1-n) 要求 y != 0
            local extras = {
                KOV.cond_nonzero(E.sym(yname)),
            }
            node = KOV.wrap(node, opts, KOV.collect_all({ node, p, q }, xname, yname, opts, extras))
        end
        return node
    end
    -- 令 v = y^(1-n): v' + (1-n)p v = (1-n)q, 以下用积分因子法求首积分
    local mu = real_integrating_factor(E.simplify(E.mul(k, p)), xname)
    if mu == nil then
        return finish(unevaluated("ode_bernoulli", p, q, E.sym(xname), E.sym(yname), nn))
    end
    local forcing = E.simplify(E.mul(mu, E.mul(k, q)))
    local prim = integrate(forcing, xname)
    if prim == nil then
        return finish(unevaluated("ode_bernoulli", p, q, E.sym(xname), E.sym(yname), nn))
    end
    local yk = E.pow(E.sym(yname), k)
    local value = E.simplify(E.sub(E.mul(mu, yk), prim))
    local fitted = fit_first_integral(value, xname, yname, opts)
    if fitted ~= nil then return finish(fitted) end
    local eqs = {}
    if n > 1 then eqs[1] = ZERO end
    return finish(first_integral_branches(value, eqs, false))
end

-- 求恰当方程或存在仅依赖 x/y 的积分因子时的势函数: 先直接恰当, 再试 mu(x) 与 mu(y) (p, q, xname, yname -> 节点|nil)
local function exact_first_integral(p, q, xname, yname)
    p = coerce(p); q = coerce(q)
    local diff = E.expand(E.sub(Diff.diff(p, yname), Diff.diff(q, xname)))
    if is_zero_node(E.simplify(diff)) then
        local v = general_potential(p, q, xname, yname)
        if v ~= nil then return v end
    end
    -- 依次尝试 mu(x) 与 mu(y): 前者要求 (p_y - q_x)/q 只含 x, 后者要求 (q_x - p_y)/p 只含 y
    for _, inx in ipairs({ true, false }) do
        local divisor = inx and q or p
        if not is_zero_node(E.simplify(divisor)) then
            local ratio = E.expand(E.div(inx and diff or E.neg(diff), divisor))
            local badvar = inx and yname or xname
            if not depends(ratio, badvar) then
                local mu = real_integrating_factor(ratio, inx and xname or yname)
                if mu ~= nil then
                    local mp = E.simplify(E.mul(mu, p))
                    local mq = E.simplify(E.mul(mu, q))
                    local v = general_potential(mp, mq, xname, yname)
                    if v ~= nil then return v end
                end
            end
        end
    end
    return nil
end

-- 恰当方程 p dx + q dy = 0 求解 (含仅依赖 x 或 y 的积分因子的情形).
-- @param p table|number|string, q table|number|string 方程两项系数
-- @param x string|table, y string|table 自变量与因变量
-- @param opts table|nil 选项: initial_time/initial_state/conditions
-- @return table first_integral(...) / branches(level_curve(...)) / unevaluated(ode_exact(...))
function M.exact(p, q, x, y, opts)
    opts = opts_tbl(opts)
    local xname, yname = varname(x), varname(y)
    if xname == yname then error("ode: ODE variables must be distinct") end
    p = coerce(p); q = coerce(q)
    local value = exact_first_integral(p, q, xname, yname)
    if value == nil then
        return unevaluated("ode_exact", p, q, E.sym(xname), E.sym(yname))
    end
    local fitted = fit_first_integral(value, xname, yname, opts)
    local result = fitted ~= nil and fitted or first_integral_branches(value, {}, false)
    if opts.conditions == true then
        result = KOV.wrap(result, opts, KOV.collect_conditions(result, xname, yname, opts))
    end
    return result
end

-- 求 p dx + q dy = 0 的积分因子 (仅尝试 mu(x) 与 mu(y)).
-- @param p table|number|string, q table|number|string 方程两项系数
-- @param x string|table, y string|table 自变量与因变量
-- @param opts table|nil 选项: conditions
-- @return table integrating_factor(local, mu) / unevaluated(ode_integrating_factor(...))
function M.integrating_factor(p, q, x, y, opts)
    opts = opts_tbl(opts)
    local xname, yname = varname(x), varname(y)
    if xname == yname then error("ode: ODE variables must be distinct") end
    p = coerce(p); q = coerce(q)
    -- 按 opts.conditions 决定是否包 conditional (node -> 节点)
    local function finish(node)
        if opts.conditions == true then
            node = KOV.wrap(node, opts, KOV.collect_conditions(node, xname, yname, opts))
        end
        return node
    end
    local diff = E.expand(E.sub(Diff.diff(p, yname), Diff.diff(q, xname)))
    if is_zero_node(E.simplify(diff)) then
        return finish(C("integrating_factor", E.sym("local"), ONE))
    end
    -- 先 mu(x) 后 mu(y); 并用表达式等价判定验证 mu*p 对 y 的导数等于 mu*q 对 x 的导数
    for _, inx in ipairs({ true, false }) do
        local divisor = inx and q or p
        if not is_zero_node(E.simplify(divisor)) then
            local ratio = E.expand(E.div(inx and diff or E.neg(diff), divisor))
            local badvar = inx and yname or xname
            if not depends(ratio, badvar) then
                local mu = real_integrating_factor(ratio, inx and xname or yname)
                if mu ~= nil then
                    local mp = E.simplify(E.mul(mu, p))
                    local mq = E.simplify(E.mul(mu, q))
                    if expr_equal(Diff.diff(mp, yname), Diff.diff(mq, xname)) then
                        return finish(C("integrating_factor", E.sym("local"), mu))
                    end
                end
            end
        end
    end
    return unevaluated("ode_integrating_factor", p, q, E.sym(xname), E.sym(yname))
end

------------------------------------------------------------------------------
-- 7.3 Kovacic 算法: 二阶线性齐次 y'' = r(x) y (r 为 Q(x) 上有理函数)
------------------------------------------------------------------------------
-- 参考 Kovacic (1986) 与 reference/LMCAS-main/src/ode/kovacic.cpp:
--   case 1: 有理 Riccati 解 (Liouvillian 解, 指数型)
--   case 2: 二次扩域上的 Riccati 解 (Liouvillian 解)
--   case 3: 有限群 (SL2) 情形, 解用 root_of(...) 局部代数芽表示
-- 内部仅做 Q 上有理函数/多项式运算; 含符号参数或超出 Q 的根式返回 unsupported.

do
------------------------------------------------------------------------------
-- 7.3.1 Kovacic: Q 上有理函数与多项式基础运算 (升幂 Rat 多项式)
------------------------------------------------------------------------------
local KOV_UNSUP = {}
local KR0, KR1, KRN1 = R.zero, R.one, R.neg_one
-- 抛出内部哨兵 KOV_UNSUP, 由 pcall 调用方捕获为"不支持" (-> 不返回)
local function kov_unsup() error(KOV_UNSUP, 0) end
-- 整数转有理数 Rat (n -> Rat)
local function krat(n) return R.rat(n, 1) end
-- 常数 1/2 的 Rat (-> Rat)
local function khalf() return R.rat(1, 2) end

-- 多项式: 升幂 Rat 数组; 空表 = 0.
-- 去掉末尾零系数并原地返回 (p -> p)
local function ktrim(p) while #p > 0 and R.is_zero(p[#p]) do p[#p] = nil end return p end
-- 浅拷贝多项式系数表 (p -> 新表)
local function kcopy(p) local q = {} for i = 1, #p do q[i] = p[i] end return q end
-- Rat 多项式加法 (a, b -> 新表)
local function kadd(a, b)
    local n = math.max(#a, #b)
    local r = {}
    for i = 1, n do r[i] = R.add(a[i] or KR0, b[i] or KR0) end
    return ktrim(r)
end
-- Rat 多项式取负 (a -> 新表)
local function kneg(a) local r = {} for i = 1, #a do r[i] = R.neg(a[i]) end return ktrim(r) end
-- Rat 多项式减法 (a, b -> 新表)
local function ksub(a, b) return kadd(a, kneg(b)) end
-- Rat 多项式乘有理常数 (a, c -> 新表)
local function kscale(a, c)
    if R.is_zero(c) then return {} end
    local r = {}
    for i = 1, #a do r[i] = R.mul(a[i], c) end
    return ktrim(r)
end
-- Rat 多项式乘法, 跳过零系数 (a, b -> 新表)
local function kmul(a, b)
    if #a == 0 or #b == 0 then return {} end
    local r = {}
    for idx = 1, #a + #b - 1 do r[idx] = KR0 end
    for i = 1, #a do
        if not R.is_zero(a[i]) then
            for j = 1, #b do
                local idx = i + j - 1
                r[idx] = R.add(r[idx], R.mul(a[i], b[j]))
            end
        end
    end
    return ktrim(r)
end
-- Rat 多项式形式导数 (a -> 新表)
local function kderiv(a)
    local r = {}
    for i = 2, #a do r[i - 1] = R.mul(a[i], krat(i - 1)) end
    return ktrim(r)
end
-- Rat 多项式带余除法 (a, b -> q, r); 除式为零时抛 kov_unsup
local function kdivmod(a, b)
    if #b == 0 then kov_unsup() end
    local r = kcopy(a)
    local q = {}
    for i = 1, math.max(0, #a - #b + 1) do q[i] = KR0 end
    local db = #b - 1
    local inv = R.inv(b[#b])
    while #r > 0 and (#r - 1) >= db do
        local shift = (#r - 1) - db
        local coef = R.mul(r[#r], inv)
        q[shift + 1] = coef
        for j = 0, db do
            local idx = shift + j + 1
            r[idx] = R.sub(r[idx], R.mul(coef, b[j + 1]))
        end
        ktrim(r)
    end
    return ktrim(q), r
end
-- Rat 多项式取余 (a, b -> r)
local function kmod(a, b) local _, r = kdivmod(a, b) return r end
-- Rat 多项式整除, 有余式时返回 nil (a, b -> q|nil)
local function kexactdiv(a, b)
    local q, r = kdivmod(a, b)
    if #r > 0 then return nil end
    return q
end
-- 必须整除的除法, 否则抛 kov_unsup (a, b -> q)
local function kmod_exact_or_unsup(a, b)
    local q = kexactdiv(a, b)
    if q == nil then kov_unsup() end
    return q
end
-- 化为首一多项式, 零多项式原样返回 (a -> 首一多项式)
local function kmonic(a)
    if #a == 0 then return {} end
    return kscale(a, R.inv(a[#a]))
end
-- 将有理系数多项式化为本原整数系数多项式, 缩小后续求值/递推/gcd 的整数规模.
-- @param p table Rat 多项式 (升幂)
-- @return table 本原整数系数多项式; 失败或规模过大时原样返回 p
local function kclear_den(p)
    if #p == 0 then return p end
    -- 整数最大公约数 (a, b -> integer)
    local function igcd(a, b)
        a = a < 0 and -a or a
        b = b < 0 and -b or b
        while b ~= 0 do a, b = b, a % b end
        return a
    end
    local ok, q = pcall(function()
        local l = 1
        for i = 1, #p do
            local d = R.den(p[i])
            if d ~= 1 then
                l = (l // igcd(l, d)) * d
                if l > 1000000000000 then return nil end
            end
        end
        local out, g = {}, 0
        for i = 1, #p do
            local mul = l // R.den(p[i])
            local num = R.num(p[i])
            if mul ~= 0 and math.abs(num) > 900000000000000000 // mul then return nil end
            local v = num * mul
            out[i] = v
            g = igcd(g, v)
        end
        if g > 1 then for i = 1, #out do out[i] = out[i] // g end end
        for i = 1, #out do out[i] = R.rat(out[i], 1) end
        return ktrim(out)
    end)
    if ok and q ~= nil then return q end
    return p
end

-- 有理系数多项式 gcd (欧几里得算法); 返回首一 gcd, 调用方需在系数膨胀前先约分 (a, b -> 多项式)
local function kgcd(a, b)
    local x, y = kcopy(a), kcopy(b)
    while #y > 0 do
        local _, r = kdivmod(x, y)
        x, y = y, r
    end
    if #x == 0 then return {} end
    return kmonic(x)
end
-- 多项式快速幂 (a, n -> a^n 多项式)
local function kpow(a, n)
    local r = { KR1 }
    local b = kcopy(a)
    while n > 0 do
        if n % 2 == 1 then r = kmul(r, b) end
        n = n // 2
        if n > 0 then b = kmul(b, b) end
    end
    return r
end
-- 多项式在有理点求值 (Horner) (a 多项式, x Rat -> Rat)
local function keval(a, x)
    local r = KR0
    for i = #a, 1, -1 do r = R.add(R.mul(r, x), a[i]) end
    return r
end
-- 扩展欧几里得: 返回 (g, s, t) 使 g = s*a + t*b (a, b -> g, s, t)
local function kxgcd(a, b)
    if #b == 0 then return kcopy(a), { KR1 }, {} end
    local q, r = kdivmod(a, b)
    local g, s1, t1 = kxgcd(b, r)
    return g, t1, ksub(s1, kmul(q, t1))
end
-- 求 a 模 f 的乘法逆元; 不存在返回 nil (a, f -> 多项式|nil)
local function kinvmod(a, f)
    if #a == 0 then return nil end
    a = kmod(a, f)
    if #a == 0 then return nil end
    local g, s = kxgcd(a, f)
    if #g ~= 1 then return nil end
    local inv = kmod(kscale(s, R.inv(g[1])), f)
    local chk = kmod(kmul(inv, a), f)
    if #chk ~= 1 or not R.is_one(chk[1]) then return nil end
    return inv
end

------------------------------------------------------------------------------
-- 7.3.2 Kovacic: 节点与 Q(x) 有理函数的互转、规范化与积分/指数构造
------------------------------------------------------------------------------
-- 把节点解析为 Q(x) 上的有理函数 {num, den}; 只支持 num/sym/add/mul/整数次幂, 不支持返回 nil (e, xname -> {num,den}|nil)
local function kparse_rat(e, xname)
    if type(e) ~= "table" or e.k == nil then return nil end
    local k = e.k
    if k == "num" then return { num = { e.r }, den = { KR1 } } end
    if k == "sym" then
        if e.name == xname then return { num = { KR0, KR1 }, den = { KR1 } } end
        return nil
    end
    if k == "add" then
        local acc = { num = {}, den = { KR1 } }
        for _, a in ipairs(e.args) do
            local r = kparse_rat(a, xname)
            if not r then return nil end
            acc = { num = kadd(kmul(acc.num, r.den), kmul(r.num, acc.den)),
                    den = kmul(acc.den, r.den) }
        end
        return acc
    end
    if k == "mul" then
        local acc = { num = { KR1 }, den = { KR1 } }
        for _, a in ipairs(e.args) do
            local r = kparse_rat(a, xname)
            if not r then return nil end
            acc = { num = kmul(acc.num, r.num), den = kmul(acc.den, r.den) }
        end
        return acc
    end
    if k == "pow" then
        if e.e.k ~= "num" or not R.is_int(e.e.r) then return nil end
        local n = R.to_number(e.e.r)
        if n == nil or math.abs(n) > 64 then return nil end
        n = math.floor(n + 0.5)
        local r = kparse_rat(e.b, xname)
        if not r then return nil end
        local pn, pd = kpow(r.num, math.abs(n)), kpow(r.den, math.abs(n))
        if n >= 0 then return { num = pn, den = pd } else return { num = pd, den = pn } end
    end
    if k == "call" then
        -- 允许 abs(有理函数)? 暂不支持分支, 保守返回 nil
        return nil
    end
    return nil
end

local kfactor_poly -- 前向声明 (krf_norm 的因式约分使用)

-- 有理函数规范化: 先按分母不可约因式约分 (避免大系数 gcd 溢出), 失败再退回欧几里得 gcd; 最后分母首一.
-- @param num table 分子多项式, den table 分母多项式 (升幂 Rat)
-- @param xname string|nil 自变量名 (用于因式分解)
-- @param xnode table|nil 自变量节点
-- @return table|nil {num, den}; 分母为零返回 nil
local function krf_norm(num, den, xname, xnode)
    if #den == 0 then return nil end
    if #num == 0 then return { num = {}, den = { KR1 } } end
    -- 先按分母的不可约因式约分 (解析产生的未约分分子/分母系数可能很大,
    -- 直接做有理系数多项式 gcd 容易 64 位整数溢出)
    local did_factor = false
    if xname ~= nil and #den > 1 then
        local okf, factors = pcall(kfactor_poly, den, xname, xnode or E.sym(xname))
        if okf and factors then
            did_factor = true
            for _, fac in ipairs(factors) do
                local f = fac.f
                for _ = 1, fac.mult do
                    if #num < #f then break end
                    local q, r = kdivmod(num, f)
                    if #r ~= 0 then break end
                    local dq = kexactdiv(den, f)
                    if not dq then break end
                    num, den = q, dq
                end
            end
        end
    end
    if not did_factor then
        local g = kgcd(num, den)
        if #g > 0 then
            local qn = kexactdiv(num, g)
            local qd = kexactdiv(den, g)
            if qn and qd then num, den = qn, qd end
        end
    end
    local lead = den[#den]
    if not R.is_one(lead) then
        local inv = R.inv(lead)
        num = kscale(num, inv)
        den = kscale(den, inv)
    end
    return { num = ktrim(num), den = ktrim(den) }
end

-- 解析节点并规范化有理函数, 不支持返回 nil (e, xname -> {num, den}|nil)
local function kparse_rat_norm(e, xname)
    local r = kparse_rat(e, xname)
    if not r then return nil end
    return krf_norm(r.num, r.den, xname)
end

-- 升幂 Rat 多项式转 AST 节点, 尽量化简 (p, xnode -> 节点)
local function kp_node(p, xnode)
    local terms = {}
    for k = 0, #p - 1 do
        local c = p[k + 1]
        if not R.is_zero(c) then
            local term
            if k == 0 then
                term = E.num(c)
            else
                local pw
                if k == 1 then pw = xnode else pw = E.pow(xnode, E.num(k)) end
                if R.is_one(c) then term = pw
                elseif R.is_one(R.neg(c)) then term = E.neg(pw)
                else term = E.mul(E.num(c), pw) end
            end
            terms[#terms + 1] = term
        end
    end
    if #terms == 0 then return ZERO end
    if #terms == 1 then return terms[1] end
    local ok, s = pcall(E.simplify, E.add(terms))
    if ok and s ~= nil then return M._strip_conditional(s) end
    return E.add(terms)
end
-- 有理函数 num/den 转 AST 节点 (num, den 多项式, xnode -> 节点)
local function krf_node(num, den, xnode)
    local n = kp_node(num, xnode)
    if #den == 0 then return n end
    if #den == 1 and R.is_one(den[1]) then return n end
    local d = kp_node(den, xnode)
    return E.simplify(E.div(n, d))
end

-- 允许保留未初等积分的原函数节点 (与参考 primitive 一致): 先试 Intg.integrate, 再试本模块 integrate, 最后保留 integral(...) (e, xname -> 节点)
local function kov_integral(e, xname)
    e = E.simplify(e)
    if is_zero_node(e) then return ZERO end
    local ok, r = pcall(Intg.integrate, e, xname)
    if ok and r ~= nil then return r end
    local ok2, r2 = pcall(integrate, e, xname)
    if ok2 and r2 ~= nil then return r2 end
    return C("integral", e, E.sym(xname))
end

-- 构造 exp(expr): 零返回 1, 优先按 exp_of_primitive 规范化, 失败退回 exp(expr) (expr -> 节点)
local function kexp(expr)
    expr = E.simplify(expr)
    if is_zero_node(expr) then return ONE end
    local ok, r = pcall(exp_of_primitive, expr)
    if ok and r ~= nil then return E.simplify(r) end
    return E.call("exp", expr)
end

-- 在 Q 上解齐次线性方程组: 返回零空间基, 每个基向量是长度为 cols 的 Rat 数组 (rows, cols, mat -> 向量列表)
local function knullspace(rows, cols, mat)
    local a = {}
    for i = 1, rows do
        local row = {}
        local src = mat[i] or {}
        for j = 1, cols do row[j] = src[j] or KR0 end
        a[i] = row
    end
    local pivots = {}
    local r = 1
    for c = 1, cols do
        local piv = nil
        for i = r, rows do
            if not R.is_zero(a[i][c]) then piv = i break end
        end
        if piv then
            if piv ~= r then a[r], a[piv] = a[piv], a[r] end
            local pv = a[r][c]
            if not R.is_one(pv) then
                local inv = R.inv(pv)
                for j = c, cols do a[r][j] = R.mul(a[r][j], inv) end
            end
            for i = 1, rows do
                if i ~= r and not R.is_zero(a[i][c]) then
                    local f = a[i][c]
                    for j = c, cols do a[i][j] = R.sub(a[i][j], R.mul(f, a[r][j])) end
                end
            end
            pivots[#pivots + 1] = { row = r, col = c }
            r = r + 1
            if r > rows then break end
        end
    end
    local ispiv = {}
    for _, p in ipairs(pivots) do ispiv[p.col] = true end
    local basis = {}
    for c = 1, cols do
        if not ispiv[c] then
            local v = {}
            for j = 1, cols do v[j] = KR0 end
            v[c] = KR1
            for k = #pivots, 1, -1 do
                local p = pivots[k]
                local s = KR0
                for j = p.col + 1, cols do
                    if not R.is_zero(v[j]) and not R.is_zero(a[p.row][j]) then
                        s = R.add(s, R.mul(a[p.row][j], v[j]))
                    end
                end
                v[p.col] = R.neg(s)
            end
            basis[#basis + 1] = v
        end
    end
    return basis
end

-- 解 a P'' + 2 b P' + c P = 0 的 n 次多项式解 (要求 P 的首项非零).
-- @param a table, b table, c table 微分算子系数多项式
-- @param n number 解的次数
-- @param image function 把多项式映到像空间列向量的线性映射
-- @param rows number 像空间维数 (方程组行数)
-- @return table|nil 升幂系数多项式; 无解返回 nil
local function kpoly_kernel(a, b, c, n, image, rows)
    local cols = n + 1
    local mat = {}
    for i = 1, rows do mat[i] = {} end
    for k = 0, n do
        local p = {}
        for j = 0, k - 1 do p[j + 1] = KR0 end
        p[k + 1] = KR1
        local col = image(p)
        for i = 1, rows do mat[i][k + 1] = col[i] or KR0 end
    end
    local basis = knullspace(rows, cols, mat)
    for _, v in ipairs(basis) do
        if not R.is_zero(v[cols]) then
            local p = {}
            for i = 1, cols do p[i] = v[i] end
            return ktrim(p)
        end
    end
    return nil
end

-- 因子的不可约分解: 借 cas.poly 的 factor_list 分解, 返回首一不可约多项式及其重数.
-- @param den table 升幂 Rat 多项式
-- @param xname string 自变量名
-- @param xnode table 自变量节点
-- @return table|nil {{f=首一不可约多项式, mult=重数}, ...}; 分解失败返回 nil
kfactor_poly = function(den, xname, xnode)
    if #den <= 1 then return {} end
    local node = kp_node(den, xnode)
    local P = require("cas.poly")
    local p = P.from_node(node)
    if not p then return nil end
    local ok, fl = pcall(P.factor_list, p)
    if not ok or not fl then return nil end
    local out = {}
    for _, fac in ipairs(fl.factors) do
        local fnode = P.to_node(fac.poly)
        local rf = kparse_rat_norm(fnode, xname)
        if rf == nil or #rf.den > 1 then return nil end
        out[#out + 1] = { f = kmonic(rf.num), mult = fac.mult }
    end
    return out
end

local krat_sqrt
-- 判断 p 是否为 Q[x] 中的完全平方多项式, 并返回其平方根.
-- @param p table 升幂 Rat 多项式
-- @param xname string 自变量名
-- @param xnode table 自变量节点
-- @return table|nil 平方根多项式; 不是完全平方返回 nil
local function kpoly_sqrt(p, xname, xnode)
    if #p == 0 then return {} end
    if #p == 1 then
        local s = krat_sqrt(p[1])
        if s then return { s } end
        return nil
    end
    local node = kp_node(p, xnode)
    local P = require("cas.poly")
    local pp = P.from_node(node)
    if not pp then return nil end
    local ok, fl = pcall(P.factor_list, pp)
    if not ok or not fl then return nil end
    local su = krat_sqrt(fl.unit)
    if su == nil then return nil end
    local r = { su }
    for _, fac in ipairs(fl.factors) do
        if fac.mult % 2 ~= 0 then return nil end
        local rf = kparse_rat_norm(P.to_node(fac.poly), xname)
        if not rf or #rf.den > 1 then return nil end
        r = kmul(r, kpow(rf.num, fac.mult // 2))
    end
    local chk = kmul(r, r)
    if #chk ~= #p then return nil end
    for i = 1, #p do
        if R.cmp(chk[i], p[i]) ~= 0 then return nil end
    end
    return r
end

-- 有理数的平方根; 非有理平方时返回 nil (r Rat -> Rat|nil)
krat_sqrt = function(r)
    local ok, s = pcall(R.sqrt, r)
    if ok then return s end
    return nil
end

-- case 2 在二阶极点处计算双倍指标: 返回 2*exponent 的候选列表 (beta 为有理平方且整数时共 3 个) (beta Rat 多项式 -> Rat 列表)
local function kdouble_exponents(beta)
    local res = { krat(2) }
    if #beta ~= 1 then return res end
    local inside = R.add(KR1, R.mul(krat(4), beta[1]))
    local delta = krat_sqrt(inside)
    if delta == nil or R.is_zero(delta) then return res end
    local shift = R.mul(krat(2), delta)
    if R.is_int(shift) then
        res[#res + 1] = R.sub(krat(2), shift)
        res[#res + 1] = R.add(krat(2), shift)
    end
    return res
end

-- 在 Q[x]/(f) 中求 sqrt(d); 仅支持 d 为常数平方, 否则抛 kov_unsup (d, f 多项式 -> 多项式)
local function kfield_root(d, f)
    if #d == 0 then return {} end
    if #d == 1 then
        local s = krat_sqrt(d[1])
        if s then return { s } end
        kov_unsup()
    end
    kov_unsup()
end

-- 旧版无穷远展开 (0-based 下标混乱, 始终返回 nil), 已被 k_at_infinity 取代, 仅保留作对照 (rf -> nil)
local function kat_infinity(rf)
    local num, den = rf.num, rf.den
    local leading = R.div(num[#num], den[#den])
    if #num < #den then
        local diff = #den - #num
        if diff == 1 then kov_unsup() end
        if diff > 2 then
            return { { num = {}, residue = KR0 }, { num = {}, residue = KR1 } }
        end
        local delta = krat_sqrt(R.add(KR1, R.mul(krat(4), leading)))
        if delta == nil then kov_unsup() end
        local out = { { num = {}, residue = R.div(R.sub(KR1, delta), krat(2)) } }
        if not R.is_zero(delta) then
            out[#out + 1] = { num = {}, residue = R.div(R.add(KR1, delta), krat(2)) }
        end
        return out
    end
    local degree = #num - #den
    if degree % 2 == 1 then kov_unsup() end
    local top = krat_sqrt(leading)
    if top == nil then kov_unsup() end
    local m = degree // 2
    local quot, rem = kdivmod(num, den)
    local s = {}
    for i = 0, m do s[i + 1] = KR0 end
    s[m + 1] = top
    local twice = R.mul(krat(2), top)
    for i = m, 1, -1 do
        local coeff = quot[m + i] or KR0  -- C++ quotient[m+i-1] 0-based = 我们的 [m+i]
        for j = i, m - 1 do
            -- s[j]*s[m+i-1-j] (0-based s[j])
            local a = s[j + 1]
            local b = s[m + i - 1 - j + 1]
            if a and b then coeff = R.sub(coeff, R.mul(a, b)) end
        end
        s[i] = R.div(coeff, twice)  -- 0-based index i-1 => our [i]
    end
    -- 注意: s 用 0-based 思维, 上面用了 s[i] 对应 C++ s[i-1]; 统一重写更清晰
    return nil
end

-- case 1 无穷远处的展开: 把 sqrt(r) 在无穷远的主部写成 s(x)^2 的形式.
-- @param rf table 有理函数 {num, den}
-- @return table {{num=多项式, residue=有理数}, ...} 候选列表
local function k_at_infinity(rf)
    local num, den = rf.num, rf.den
    local leading = R.div(num[#num], den[#den])
    if #num < #den then
        local diff = #den - #num
        if diff == 1 then kov_unsup() end
        if diff > 2 then
            return { { num = {}, residue = KR0 }, { num = {}, residue = KR1 } }
        end
        local delta = krat_sqrt(R.add(KR1, R.mul(krat(4), leading)))
        if delta == nil then kov_unsup() end
        local out = { { num = {}, residue = R.div(R.sub(KR1, delta), krat(2)) } }
        if not R.is_zero(delta) then
            out[#out + 1] = { num = {}, residue = R.div(R.add(KR1, delta), krat(2)) }
        end
        return out
    end
    local degree = #num - #den
    if degree % 2 == 1 then kov_unsup() end
    local top = krat_sqrt(leading)
    if top == nil then kov_unsup() end
    local m = degree // 2
    local quot, rem = kdivmod(num, den)
    -- s[1..m+1] 对应 C++ s[0..m]
    local s = {}
    for i = 0, m do s[i + 1] = KR0 end
    s[m + 1] = top
    local twice = R.mul(krat(2), top)
    for i = m, 1, -1 do
        local coeff = quot[m + i] or KR0
        for j = i, m - 1 do
            coeff = R.sub(coeff, R.mul(s[j + 1], s[m + i - 1 - j + 1]))
        end
        s[i] = R.div(coeff, twice)  -- C++ s[i-1], our index i
    end
    local tail = KR0
    if m > 0 then
        tail = quot[m] or KR0
        for j = 0, m - 1 do
            tail = R.sub(tail, R.mul(s[j + 1], s[m - 1 - j + 1]))
        end
    elseif #rem + 1 == #den and #rem > 0 then
        tail = R.div(rem[#rem], den[#den])
    end
    local offset = R.div(krat(m), krat(2))
    local residue = R.div(tail, twice)
    local negs = kneg(s)
    return {
        { num = s, residue = R.sub(residue, offset) },
        { num = negs, residue = R.neg(R.add(residue, offset)) },
    }
end

-- case 1 在极点的局部主部: 构造 g 使 (g' - ...) 满足局部条件, 返回极点候选.
-- @param rf table 有理函数 {num, den}
-- @param f table 不可约因子多项式
-- @param order number 极点在分母中的重数
-- @return table {denominator=多项式, choices={{num, residue}, ...}}
local function kprincipal_parts(rf, f, order)
    if order == 1 then
        return { denominator = f, choices = { { num = kderiv(f), residue = krat(#f - 1) } } }
    end
    local v = order // 2
    local block = kpow(f, v)
    local rest = kmod_exact_or_unsup(rf.den, kmul(block, block))
    local inv = kinvmod(rest, block)
    if not inv then kov_unsup() end
    local localp = kmod(kmul(rf.num, inv), block)
    local derivative = kderiv(block)
    local delta = kmod(kadd(kmul(derivative, derivative), kscale(localp, krat(4))), block)
    local lifted = kfield_root(kmod(delta, f), f)
    if v > 1 then
        if #lifted == 0 then kov_unsup() end
        local inv2 = kinvmod(kscale(lifted, krat(2)), f)
        if not inv2 then kov_unsup() end
        local power = kcopy(f)
        for i = 1, v - 1 do
            local err = kexactdiv(ksub(delta, kmul(lifted, lifted)), power)
            if not err then kov_unsup() end
            local step = kmod(kmul(err, inv2), f)
            lifted = kadd(lifted, kmul(power, step))
            if i + 1 < v then power = kmul(power, f) end
        end
    end
    local pole = { denominator = block, choices = {} }
    for _, minus in ipairs({ false, true }) do
        local g
        if minus then
            g = kscale(ksub(derivative, lifted), khalf())
        else
            g = kscale(kadd(derivative, lifted), khalf())
        end
        local residue = KR0
        if #g + 1 == #block then residue = g[#g] end
        pole.choices[#pole.choices + 1] = { num = g, residue = residue }
        if #lifted == 0 then break end
    end
    return pole
end

-- 枚举各极点候选主部与无穷远候选, 组合出 b 与整数 n 并调用 solve(b, n) 求解.
-- @param a table 公共分母多项式
-- @param poles table 极点候选列表 {{denominator, choices}, ...}
-- @param infinity table 无穷远候选列表 {{num, residue}, ...}
-- @param solve function (b 多项式, n 整数) -> family|nil
-- @return table|nil 第一个成功的 family
local function kov_candidates(a, poles, infinity, solve)
    local scaled = {}
    for idx, pole in ipairs(poles) do
        local mult = kexactdiv(a, pole.denominator)
        if not mult then kov_unsup() end
        local choices = {}
        for _, ch in ipairs(pole.choices) do
            choices[#choices + 1] = { num = kmul(ch.num, mult), residue = ch.residue }
        end
        scaled[idx] = choices
    end
    local np = #poles
    -- lower[i] 为从第 i 个极点起各 residue 最小值之和, 用于对剩余次数下界剪枝
    local lower = {}
    lower[np + 1] = KR0
    for i = np, 1, -1 do
        local choices = scaled[i]
        local minr = choices[1].residue
        for j = 2, #choices do
            if R.cmp(choices[j].residue, minr) < 0 then minr = choices[j].residue end
        end
        lower[i] = R.add(lower[i + 1], minr)
    end
    -- 深度优先搜索候选组合; degree 剩余下界用于剪枝 (idx, b, degree -> family|nil)
    local function search(idx, b, degree)
        if R.cmp(degree, lower[idx]) < 0 then return nil end
        if idx <= np then
            for _, ch in ipairs(scaled[idx]) do
                local res = search(idx + 1, kadd(b, ch.num), R.sub(degree, ch.residue))
                if res ~= nil then return res end
            end
            return nil
        end
        if not R.is_int(degree) then return nil end
        local n = R.to_number(degree)
        if n == nil then return nil end
        n = math.floor(n + 0.5)
        if n < 0 or n > 80 then return nil end
        return solve(b, n)
    end
    for _, inf in ipairs(infinity) do
        local res = search(1, kmul(a, inf.num), inf.residue)
        if res ~= nil then return res end
    end
    return nil
end

-- case 1 的解族构造: 由多项式核 P, 分母 a 与候选 b 得基 y1 = P*exp(int b/a), y2 = y1*int(...) (p, a, b, h, xname, xnode -> family)
local function k_family_one(p, a, b, h, xname, xnode)
    local t = {}
    local numerator = kcopy(a)
    if #p > 1 then
        local dp = kderiv(p)
        t = kinvmod(kneg(dp), p)
        if not t then kov_unsup() end
        local correction = ksub(kmul(t, dp), kmul(p, kderiv(t)))
        numerator = kadd(numerator, kmul(a, correction))
        local product = kmul(t, p)
        numerator = kadd(numerator, kmul(kscale(b, krat(2)), product))
        local denom_p2 = kmul(p, p)
        local q = kexactdiv(numerator, denom_p2)
        if not q then kov_unsup() end
        numerator = q
    end
    local phase = kov_integral(krf_node(b, a, xnode), xname)
    local gauge = ZERO
    if h ~= nil and not is_zero_node(h) then gauge = kov_integral(h, xname) end
    local first = E.simplify(E.mul(kp_node(p, xnode), kexp(E.sub(phase, gauge))))
    local density = E.mul(krf_node(numerator, a, xnode), kexp(E.mul(E.num(-2), phase)))
    local second = E.mul(first, kov_integral(E.simplify(density), xname))
    if #t > 0 then
        second = E.add(second, E.mul(kp_node(t, xnode), kexp(E.neg(E.add(phase, gauge)))))
    end
    return { basis = { tidy(first), tidy(second) }, particular = ZERO }
end

-- Kovacic case 1: 求有理 Riccati 解, 返回 {basis, particular} 或抛 kov_unsup (rf, h, xname, xnode -> family)
local function k_case_one(rf, h, xname, xnode)
    local num, den = rf.num, rf.den
    local infinity = k_at_infinity(rf)
    local factors = kfactor_poly(den, xname, xnode)
    if factors == nil then kov_unsup() end
    local poles = {}
    local a = { KR1 }
    for _, fac in ipairs(factors) do
        local f, order = fac.f, fac.mult
        if order > 1 and order % 2 == 1 then kov_unsup() end
        local pole = kprincipal_parts(rf, f, order)
        a = kmul(a, pole.denominator)
        poles[#poles + 1] = pole
    end
    local a2 = kmul(a, a)
    local q = kexactdiv(a2, den)
    if not q then kov_unsup() end
    local ar = kmul(q, num)
    -- 对给定 b 与整数 n 构造 P 的多项式核并组装解族 (b 多项式, n 整数 -> family|nil)
    local function solve_cb(b, n)
        local b2 = kmul(b, b)
        local adb = kmul(a, kderiv(b))
        local bda = kmul(b, kderiv(a))
        local numer = ksub(kadd(b2, adb), kadd(bda, ar))
        local c = kexactdiv(numer, a)
        if not c then return nil end
        local rows = n + math.max(#a, #b, #c) + 3
        -- case 1 线性映射: P -> a P'' + 2 b P' + c P (p 多项式 -> 系数向量)
        local function image(p)
            local d1 = kderiv(p)
            local d2 = kderiv(d1)
            return kadd(kadd(kmul(a, d2), kscale(kmul(b, d1), krat(2))), kmul(c, p))
        end
        local p = kpoly_kernel(a, b, c, n, image, rows)
        if not p then return nil end
        if #kgcd(p, a) > 1 then return nil end
        return k_family_one(p, a, b, h, xname, xnode)
    end
    local fam = kov_candidates(a, poles, infinity, solve_cb)
    if not fam then kov_unsup() end
    return fam
end

-- case 2 的二次解族: 由 delta/divisor 构造 sqrt(q), 计算相位与包络, 给出 cosh/sinh 或 cos/sin 两支基 (rf, a, p, u, t, delta, divisor, h, xname, xnode -> family)
local function k_quadratic_family(rf, a, p, u, t, delta, divisor, h, xname, xnode)
    local qnode = E.simplify(E.div(kp_node(delta, xnode), kp_node(divisor, xnode)))
    local root
    local sd = kpoly_sqrt(delta, xname, xnode)
    local sv = kpoly_sqrt(divisor, xname, xnode)
    if sd ~= nil and sv ~= nil and #sv > 0 then
        local rnum, rden = sd, sv
        -- 约去公因子
        local g = kgcd(rnum, rden)
        if #g > 0 then
            rnum = kexactdiv(rnum, g) or rnum
            rden = kexactdiv(rden, g) or rden
        end
        root = krf_node(rnum, rden, xnode)
    else
        root = E.sqrt(E.call("abs", qnode))
    end
    local pnode = kp_node(p, xnode)
    local phase
    local ap = kmul(a, p)
    local coefficient = ksub(kderiv(ap), u)
    if #coefficient <= 1 then
        local product = E.mul(kp_node(a, xnode), root)
        if #coefficient == 1 then
            phase = E.simplify(E.div(product, E.num(coefficient[1])))
        else
            local invap = krf_node({ KR1 }, ap, xnode)
            phase = E.simplify(E.mul(product, kov_integral(invap, xname)))
        end
    else
        phase = kov_integral(E.simplify(E.div(root, pnode)), xname)
    end
    local gauge = ZERO
    if h ~= nil and not is_zero_node(h) then gauge = kov_integral(h, xname) end
    local amp = E.div(kexp(E.neg(gauge)), E.sqrt(root))
    local magnitude = E.sqrt(E.call("abs", pnode))
    local envelope = E.mul(amp, magnitude)
    -- q 的符号: 先看常数, 再在若干实点抽样判断定号; 变号时取正分支
    -- (与参考 piecewise(q>0) 的正支一致; 完整分段见已知限制)
    local qsign = nil
    local qsimp = E.simplify(qnode)
    if not depends(qsimp, xname) then
        if node_number(qsimp) ~= nil then qsign = sign_node(qsimp) end
    end
    if qsign == nil then
        local sampled = nil
        for _, xv in ipairs({ 1.37, -1.73, 3.11 }) do
            local val = qsimp
            for k, v in pairs({}) do val = E.subs(val, k, v) end
            local ok, sub = pcall(E.subs, qsimp, xname, E.float(xv))
            if ok and sub ~= nil then
                local n = node_number(sub)
                if n ~= nil and n == n then
                    local s = (n > 1e-12 and 1) or (n < -1e-12 and -1) or 0
                    if s ~= 0 then
                        if sampled == nil then sampled = s
                        elseif sampled ~= s then sampled = false end
                    end
                end
            end
        end
        if sampled == 1 or sampled == -1 then qsign = sampled end
    end
    local positive = true
    if qsign ~= nil and qsign < 0 then positive = false end
    local even, odd
    if positive then
        even = E.call("cosh", phase)
        odd = E.call("sinh", phase)
    else
        even = E.call("cos", phase)
        odd = E.call("sin", phase)
    end
    local b1 = tidy(E.mul(envelope, even))
    local b2 = tidy(E.mul(envelope, odd))
    return { basis = { b1, b2 }, particular = ZERO }
end

-- case 2 的对称平方核: 求多项式 P 使对称平方算子作用于 P 后满足 Riccati 方程, 再交给 k_quadratic_family (rf, a, b, n, h, xname, xnode -> family|nil)
local function k_symmetric_square(rf, a, b, n, h, xname, xnode)
    local num, den = rf.num, rf.den
    local da = kderiv(a)
    local a2 = kmul(a, a)
    local c = ksub(b, da)
    local d = ksub(c, da)
    -- 多项式算子 u -> a*u' + shift*u (u 多项式, shift 多项式 -> 多项式)
    local function nextp(u, shift)
        return kadd(kmul(a, kderiv(u)), kmul(shift, u))
    end
    local ar = kscale(kmul(a2, num), krat(4))
    local q = kexactdiv(kmul(a, kderiv(den)), den)
    if not q then kov_unsup() end
    local inner = ksub(kmul(a, kderiv(num)), kmul(num, q))
    local derivative = kscale(kmul(a2, inner), krat(2))
    -- 对称平方算子对单项式的像 (monomial 多项式 -> 系数向量)
    local function image(monomial)
        local u = nextp(monomial, b)
        local t = nextp(u, c)
        local col = ksub(kmul(den, nextp(t, d)), kmul(ar, u))
        return ksub(col, kmul(derivative, monomial))
    end
    local p
    if n > 0 then
        local rows = n + 3 * (#a - 1) + math.max(#den, #num) + 4
        p = kpoly_kernel(a, b, {}, n, image, rows)
        if not p then return nil end
    else
        p = { KR1 }
        if #image(p) > 0 then return nil end
    end
    local u = nextp(p, b)
    local t = nextp(u, c)
    local delta = ksub(kmul(u, u), kscale(kmul(t, p), krat(2)))
    delta = kadd(kmul(den, delta), kmul(ar, kmul(p, p)))
    if #delta == 0 then return nil end
    local divisor = kscale(kmul(den, a2), krat(4))
    local g = kgcd(delta, divisor)
    if #g > 0 then
        delta = kexactdiv(delta, g) or delta
        divisor = kexactdiv(divisor, g) or divisor
    end
    return k_quadratic_family(rf, a, p, u, t, delta, divisor, h, xname, xnode)
end

-- Kovacic case 2: 在二次扩域上求 Riccati 解; 失败抛 kov_unsup (rf, h, xname, xnode -> family)
local function k_case_two(rf, h, xname, xnode)
    local num, den = rf.num, rf.den
    local infinity
    if #den > #num and (#den - #num) >= 2 then
        if #den - #num == 2 then
            infinity = kdouble_exponents({ R.div(num[#num], den[#den]) })
        else
            infinity = { krat(0), krat(2), krat(4) }
        end
    else
        infinity = { krat(#den - #num) }
    end
    local factors = kfactor_poly(den, xname, xnode)
    if factors == nil then kov_unsup() end
    local poles = {}
    local a = { KR1 }
    for _, fac in ipairs(factors) do
        local f, order = fac.f, fac.mult
        local df = kderiv(f)
        local exponents
        if order == 2 then
            local rest = kexactdiv(den, kmul(f, f))
            if not rest then kov_unsup() end
            local inv = kinvmod(kmul(rest, kmul(df, df)), f)
            if not inv then kov_unsup() end
            local beta = kmod(kmul(num, inv), f)
            exponents = kdouble_exponents(beta)
        else
            exponents = { krat(order == 1 and 4 or order) }
        end
        local degf = #f - 1
        a = kmul(a, f)
        local pole = { denominator = f, choices = {} }
        for _, e in ipairs(exponents) do
            local res = R.div(e, krat(2))
            pole.choices[#pole.choices + 1] = {
                num = kscale(df, res),
                residue = R.mul(res, krat(degf)),
            }
        end
        poles[#poles + 1] = pole
    end
    local limits = {}
    for _, e in ipairs(infinity) do
        limits[#limits + 1] = { num = {}, residue = R.div(e, krat(2)) }
    end
    -- 候选 b 与次数 n 直接转交 k_symmetric_square (b 多项式, n 整数 -> family|nil)
    local function solve_cb(b, n)
        return k_symmetric_square(rf, a, b, n, h, xname, xnode)
    end
    local fam = kov_candidates(a, poles, limits, solve_cb)
    if not fam then kov_unsup() end
    return fam
end

-- case 3 辅助: 有限群 SL2 情形的轨道指数与模素数无重根检验.
-- 计算 case 3 在 n=4/6/12 下的轨道指数列表 (delta 有理数, n 整数, at_infinity boolean -> Rat 列表)
local function korbit_exponents(delta, n, at_infinity)
    local out = {}
    local half = krat(n // 2)
    local scale = krat(12 // n)
    for _, j in ipairs({ 0, 1 }) do
        local shift = R.mul(krat(n // 2 - j), delta)
        local exponent = at_infinity and R.add(half, shift) or R.sub(half, shift)
        if R.is_int(R.mul(scale, exponent)) then out[#out + 1] = exponent end
    end
    return out
end

-- 有限域 F_p 上的多项式工具, 用于模素数检验以避免 64 位有理数 gcd 的系数膨胀.
-- 求 a 模 p 的逆元, 不存在返回 nil (a, p -> integer|nil)
local function kinv_mod_p(a, p)
    a = a % p
    if a == 0 then return nil end
    local b, u, v = p, 1, 0
    while b ~= 0 do
        local q = a // b
        a, b = b, a - q * b
        u, v = v, u - q * v
    end
    if a ~= 1 then return nil end
    return ((u % p) + p) % p
end

-- 有限域 F_p 上的多项式取余 (a, b 整系数表, p -> 余式表|nil)
local function kmodp_rem(a, b, p)
    local r = {}
    for i = 1, #a do r[i] = a[i] % p end
    local db = #b - 1
    local inv = kinv_mod_p(b[db + 1], p)
    if not inv then return nil end
    for i = #r, db + 1, -1 do
        local c = r[i] % p
        if c ~= 0 then
            local factor = c * inv % p
            local shift = i - 1 - db
            for j = 0, db do
                r[shift + j + 1] = (r[shift + j + 1] - factor * b[j + 1]) % p
            end
        end
    end
    for i = 1, #r do r[i] = r[i] % p end
    while #r > 0 and r[#r] == 0 do r[#r] = nil end
    return r
end

-- 用模素数检验判断有理系数多项式 fiber 是否无重根.
-- @param fiber table 升幂 Rat 多项式
-- @return boolean|nil true 确认无重根, false 有重根, nil 无法判定
local function ksqfree_fiber(fiber)
    fiber = kclear_den(fiber)
    local primes = { 1000003, 1000033, 1000037, 1000039 }
    local decided = false
    for _, p in ipairs(primes) do
        local ok, res = pcall(function()
            local red = {}
            for i = 1, #fiber do
                local num = R.num(fiber[i]) % p
                local den = R.den(fiber[i]) % p
                local inv = kinv_mod_p(den, p)
                if inv == nil then return nil end
                red[i] = (num * inv) % p
            end
            while #red > 0 and red[#red] == 0 do red[#red] = nil end
            if #red ~= #fiber or #red <= 1 then return nil end
            local der = {}
            for i = 2, #red do der[i - 1] = (red[i] * (i - 1)) % p end
            while #der > 0 and der[#der] == 0 do der[#der] = nil end
            if #der == 0 then return nil end
            local x, y = red, der
            while #y > 0 do
                local r = kmodp_rem(x, y, p)
                if r == nil then return nil end
                x, y = y, r
            end
            if #x <= 1 then return true end
            return false
        end)
        if ok and res == true then return true end
        if ok and res == false then decided = true end
    end
    if decided then return false end
    return nil
end

-- case 3 有限轨道核: 求次数 degree 的多项式 P 使对称平方算子的 n 次复合落在对称平方像中, 并以 root_of 局部代数芽给出两支基 (a, ar, b, n, degree, h, xname, xnode, point -> family|nil)
local function k_finite_orbit(a, ar, b, n, degree, h, xname, xnode, point)
    local da = kderiv(a)
    -- 计算算子迭代链的末端残差及中间系数 c (p 多项式 -> 残差多项式, c 列表)
    local function residual(p)
        local c = {}
        c[1] = p
        for j = 0, n + 1 do
            local shift = ksub(kscale(da, krat(j)), b)
            local nextp = ksub(kmul(shift, c[j + 1]), kmul(a, kderiv(c[j + 1])))
            if j > 0 then
                local term = kscale(c[j], krat(n - j + 1))
                nextp = ksub(nextp, kmul(ar, term))
            end
            if j == n then return nextp, c end
            c[j + 2] = kscale(nextp, R.inv(krat(j + 1)))
        end
        kov_unsup()
    end
    local p
    if degree > 0 then
        local rows = degree + (n + 2) * (#a + #b + #ar + 4) + 6
        local okk, kp = pcall(kpoly_kernel, a, b, {}, degree, function(mon) local rem = residual(mon); return rem end, rows)
        if not okk or kp == nil then return nil end
        p = kclear_den(kp)
    else
        p = { KR1 }
    end
    local okr, rem, c = pcall(residual, p)
    if not okr then return nil end
    if #rem > 0 then return nil end
    -- fiber square-free check (小整数点; 系数过大导致整数溢出时跳过该点)
    local fiber
    for i = 0, 60 do
        local at = krat(i)
        local oka, va = pcall(keval, a, at)
        local okp, vp = pcall(keval, p, at)
        if oka and okp and not (R.is_zero(va) or R.is_zero(vp)) then
            local okc, f = pcall(function()
                local out = {}
                for j = 0, n do out[j + 1] = keval(c[j + 1], at) end
                return ktrim(out)
            end)
            if okc and #f > 0 then
                fiber = f
                break
            end
        end
    end
    if not fiber or #fiber == 0 then return nil end
    if ksqfree_fiber(fiber) == false then return nil end
    local lead = c[1]
    local args = { E.num(0) }
    for i = n, 1, -1 do
        args[#args + 1] = krf_node(c[i + 1], lead, xnode)
    end
    local z = C("root_of", table.unpack(args))
    local s_node = kp_node(a, xnode)
    local rate = E.div(z, s_node)
    local re_rate = E.call("re", rate)
    local im_rate = E.call("im", rate)
    local amp_arg = kov_integral(E.simplify(re_rate), xname)
    local phase = kov_integral(E.simplify(im_rate), xname)
    local amplitude = kexp(amp_arg)
    local gauge = ONE
    if h ~= nil and not is_zero_node(h) then gauge = kexp(E.neg(kov_integral(h, xname))) end
    local cosine = E.call("cos", phase)
    local sine = E.call("sin", phase)
    local b1 = tidy(E.mul(gauge, E.mul(amplitude, cosine)))
    local b2 = tidy(E.mul(gauge, E.mul(amplitude, sine)))
    return { basis = { b1, b2 }, particular = ZERO }
end

-- Kovacic case 3: 有限群 SL2 情形, 依次尝试 n=4,6,12 的轨道 (rf, h, xname, xnode, point -> family; 失败抛 kov_unsup)
local function k_case_three(rf, h, xname, xnode, point)
    local num, den = rf.num, rf.den
    if #den < #num + 2 then kov_unsup() end
    -- 检查 1+4*beta 是否在 Q 中有非零平方根, 否则抛 kov_unsup (beta Rat -> delta Rat)
    local function difference(beta)
        local delta = krat_sqrt(R.add(KR1, R.mul(krat(4), beta)))
        if delta == nil or R.is_zero(delta) then kov_unsup() end
        return delta
    end
    local inf_diff
    if #den == #num + 2 then
        inf_diff = difference(R.div(num[#num], den[#den]))
    else
        inf_diff = KR1
    end
    local factors = kfactor_poly(den, xname, xnode)
    if factors == nil then kov_unsup() end
    local a = { KR1 }
    local poles, diffs = {}, {}
    for _, fac in ipairs(factors) do
        local f, order = fac.f, fac.mult
        if order ~= 2 then kov_unsup() end
        a = kmul(a, f)
        local rest = kexactdiv(den, kmul(f, f))
        if not rest then kov_unsup() end
        local df = kderiv(f)
        local inv = kinvmod(kmul(rest, kmul(df, df)), f)
        if not inv then kov_unsup() end
        local beta = kmod(kmul(num, inv), f)
        if #beta ~= 1 then kov_unsup() end
        diffs[#diffs + 1] = difference(beta[1])
        poles[#poles + 1] = { denominator = f, choices = {} }
    end
    local a2 = kmul(a, a)
    local q = kexactdiv(a2, den)
    if not q then kov_unsup() end
    local ar = kmul(q, num)
    for _, n in ipairs({ 4, 6, 12 }) do
        local limits = {}
        for _, e in ipairs(korbit_exponents(inf_diff, n, true)) do
            limits[#limits + 1] = { num = {}, residue = e }
        end
        if #limits > 0 then
            local possible = true
            for i, pole in ipairs(poles) do
                pole.choices = {}
                local df = kderiv(pole.denominator)
                local degree_f = #df
                for _, e in ipairs(korbit_exponents(diffs[i], n, false)) do
                    pole.choices[#pole.choices + 1] = {
                        num = kscale(df, e),
                        residue = R.mul(e, krat(degree_f)),
                    }
                end
                if #pole.choices == 0 then possible = false break end
            end
            if possible then
                local ok, fam = pcall(kov_candidates, a, poles, limits, function(b, deg)
                    local ok64, fam64 = pcall(k_finite_orbit, a, ar, b, n, deg, h, xname, xnode, point)
                    if ok64 and fam64 then return fam64 end
                    return nil
                end)
                if ok and fam then return fam end
            end
        end
    end
    kov_unsup()
end

-- 求解 y'' = r(x) y 的 Kovacic 包装: 解析 r 为有理函数后依次尝试 case 1/2/3 (rnode, h 规范变换项, xname, xnode, point -> {basis, particular}|nil)
local function kovacic_solve_potential(rnode, h, xname, xnode, point)
    local ok0, rf = pcall(kparse_rat_norm, rnode, xname)
    if not ok0 or not rf or #rf.num == 0 then return nil end
    -- 用 pcall 尝试单个 case 函数, 不支持或异常时返回 nil (fn -> family|nil)
    local function try(fn)
        local ok, fam = pcall(fn, rf, h, xname, xnode, point)
        if ok and fam then return fam end
        return nil
    end
    return try(k_case_one) or try(k_case_two) or try(k_case_three)
end

------------------------------------------------------------------------------
-- 7.3.3 条件包装辅助 (conditional 包装 / 假设剔除 / 条件收集)
------------------------------------------------------------------------------
local Assum = require("cas.assumptions")
-- 判断节点是否为 unevaluated(...) 调用 (node -> boolean)
local function is_unevaluated_node(node)
    return type(node) == "table" and node.k == "call" and node.name == "unevaluated"
end
-- 判断节点是否为 conditional(...) 调用 (node -> boolean)
local function is_conditional_node(node)
    return type(node) == "table" and node.k == "call" and node.name == "conditional"
end
-- 判断条件在当前 assumptions 作用域下是否已被证明为真.
-- @param c table 条件调用节点 (real/positive/nonzero/...)
-- @return boolean 已证真返回 true
local function cond_proven_true(c)
    if type(c) ~= "table" or c.k ~= "call" then return false end
    local pred = Assum.canon_pred(c.name)
    if not pred or #c.args ~= 1 then return false end
    if Assum.holds(c) == true then return true end
    local arg = c.args[1]
    if pred == "integer" and arg.k == "num" then return R.is_int(arg.r) end
    local s = Assum.sign_of(arg)
    if s == nil then return false end
    if pred == "real" or pred == "complex" then return true end
    if pred == "positive" then return s == 1 end
    if pred == "negative" then return s == -1 end
    if pred == "nonnegative" then return s >= 0 end
    if pred == "nonpositive" then return s <= 0 end
    if pred == "nonzero" then return s ~= 0 end
    if pred == "zero" then return s == 0 end
    return false
end

-- 判断仅由常量参数构成的条件 (如 real(0), positive(3)) 是否恒真, 与假设无关.
-- @param c table 条件调用节点
-- @return boolean 恒真返回 true
local function cond_const_true(c)
    if type(c) ~= "table" or c.k ~= "call" or #c.args ~= 1 then return false end
    local pred = Assum.canon_pred(c.name)
    local arg = c.args[1]
    if not pred or not (arg.k == "num" or arg.k == "float") then return false end
    local s = Assum.sign_of(arg)
    if s == nil then return false end
    if pred == "real" or pred == "complex" then return true end
    if pred == "positive" then return s == 1 end
    if pred == "negative" then return s == -1 end
    if pred == "nonnegative" then return s >= 0 end
    if pred == "nonpositive" then return s <= 0 end
    if pred == "nonzero" then return s ~= 0 end
    if pred == "zero" then return s == 0 end
    if pred == "integer" then return arg.k == "num" and R.is_int(arg.r) end
    return false
end

-- 把结果节点包装为 conditional(node, c1, c2, ...), 按需剔除已证真条件并去重.
-- @param node table 结果节点
-- @param opts table 选项表 (仅 opts.conditions == true 时包装)
-- @param conds table 候选条件节点列表
-- @return table 原节点或 conditional(...) 节点
local function wrap_conditional(node, opts, conds)
    if not (type(opts) == "table" and opts.conditions == true) then return node end
    if is_unevaluated_node(node) or is_conditional_node(node) then return node end
    local list, seen = {}, {}
    -- 存在活跃假设作用域时, 用 assumptions 剔除已被证明为真的条件 (被否定/未知的保留);
    -- 无假设时只剔除常量恒真条件, 保持旧输出不变.
    local filtering = Assum.active()
    for _, c in ipairs(conds or {}) do
        local drop
        if filtering then drop = cond_proven_true(c) else drop = cond_const_true(c) end
        if not drop then
            local key = E.tostring(c)
            if not seen[key] then seen[key] = true; list[#list + 1] = c end
        end
    end
    if #list == 0 then return node end
    local items = { node }
    for _, c in ipairs(list) do items[#items + 1] = c end
    return C("conditional", table.unpack(items))
end

-- 构造 real(name) 条件节点 (name string -> 节点)
local function cond_real(name)
    return C("real", E.sym(name))
end
-- 构造 real(e) 条件节点, e 可为变量名或节点 (e -> 节点)
local function cond_real_of(e)
    if type(e) == "string" then return C("real", E.sym(e)) end
    return C("real", e)
end
-- 构造 nonzero(e) 条件节点 (e 节点 -> 节点)
local function cond_nonzero(e)
    return C("nonzero", e)
end
-- 构造 positive(e) 条件节点 (e 节点 -> 节点)
local function cond_positive(e)
    return C("positive", e)
end

-- 收集表达式中的隐含条件: ln 的真数 positive、分母或负幂底 nonzero, 以及 x/y 的 real 与附加条件.
-- @param exprs table 单个节点或节点列表
-- @param xname string|nil 自变量名
-- @param yname string|table|nil 因变量名或名字列表
-- @param opts table 选项表 (仅 conditions == true 时收集)
-- @param extras table|nil 附加条件节点列表
-- @return table 去重后的条件节点列表
local function collect_all(exprs, xname, yname, opts, extras)
    if not (type(opts) == "table" and opts.conditions == true) then return {} end
    local conds, seen = {}, {}
    -- 去重追加一个条件节点 (c -> nil)
    local function add(c)
        if c == nil then return end
        local key = E.tostring(c)
        if not seen[key] then seen[key] = true; conds[#conds + 1] = c end
    end
    local ynames = {}
    if type(yname) == "table" and yname.k == nil then
        for _, n in ipairs(yname) do ynames[#ynames + 1] = n end
    elseif yname ~= nil then
        ynames[1] = yname
    end
    if xname ~= nil then add(cond_real(xname)) end
    for _, n in ipairs(ynames) do add(cond_real(n)) end
    -- 递归扫描表达式收集 ln 与负幂引入的条件 (e -> nil)
    local function walk(e)
        if type(e) ~= "table" or e.k == nil then return end
        if e.k == "call" then
            if e.name == "ln" and #e.args == 1 then
                local a = e.args[1]
                if a.k == "call" and a.name == "abs" and #a.args == 1 then
                    add(cond_positive(a.args[1]))
                else
                    add(cond_positive(a))
                end
            end
            if e.args then for _, a in ipairs(e.args) do walk(a) end end
        elseif e.k == "pow" then
            if e.e.k == "num" and R.cmp(e.e.r, KR0) < 0 then
                add(cond_nonzero(e.b))
            end
            walk(e.b); walk(e.e)
        elseif e.k == "add" or e.k == "mul" then
            for _, a in ipairs(e.args) do walk(a) end
        end
    end
    local list
    if type(exprs) == "table" and exprs.k ~= nil then list = { exprs }
    elseif type(exprs) == "table" then list = exprs else list = {} end
    for _, e in ipairs(list) do walk(e) end
    for _, c in ipairs(extras or {}) do add(c) end
    return conds
end

-- collect_all 的单表达式便捷包装 (expr, xname, yname, opts -> 条件列表)
local function collect_conditions(expr, xname, yname, opts)
    return collect_all({ expr }, xname, yname, opts)
end

------------------------------------------------------------------------------
-- 7.3.4 导出: M.kovacic 与 KOV 内部辅助表
------------------------------------------------------------------------------
-- Kovacic 算法求解二阶线性齐次方程.
-- 支持 M.kovacic(r, x, opts) 解 y'' = r(x) y (可含 opts.p: y''+p y'+q y=0),
-- 也接受 M.kovacic(vector(a,b,c), x, opts) 解 a y''+b y'+c y=0.
-- @param coeffs_or_r table|number|string r(x) 或降阶系数 vector(a,b,c)
-- @param var string|table 自变量名或 sym 节点
-- @param opts table|nil 选项: p/initial_time/initial_state/conditions
-- @return table linear_family(...) / linear_ivp(...) / unevaluated(ode_kovacic(...))
function M.kovacic(coeffs_or_r, var, opts)
    opts = opts_tbl(opts)
    local xname = varname(var)
    local xnode = E.sym(xname)
    local rnode, h = nil, ZERO
    local is_coeffs = false
    if type(coeffs_or_r) == "table" and coeffs_or_r.k == "vector" then is_coeffs = true
    elseif type(coeffs_or_r) == "table" and coeffs_or_r.k == nil and type(coeffs_or_r[1]) == "table" then is_coeffs = true end
    if is_coeffs then
        local list = coeff_list(coeffs_or_r)
        if #list ~= 3 then
            return unevaluated("ode_kovacic", table.unpack(list))
        end
        local a = E.simplify(coerce(list[1]))
        local b = E.simplify(coerce(list[2]))
        local c = E.simplify(coerce(list[3]))
        if is_zero_node(a) then return unevaluated("ode_kovacic", table.unpack(list)) end
        local p = E.simplify(E.div(b, a))
        local q = E.simplify(E.div(c, a))
        local half = E.div(p, TWO)
        local hp = Diff.diff(half, xname)
        local potential = E.simplify(E.sub(q, E.add(hp, E.mul(half, half))))
        rnode = E.neg(potential)
        h = half
    else
        rnode = coerce(coeffs_or_r)
        if opts.p ~= nil then
            local pnode = coerce(opts.p)
            local half = E.div(pnode, TWO)
            local hp = Diff.diff(half, xname)
            local q = rnode  -- 这里 rnode 视为 q 系数 y'' + p y' + q y = 0
            rnode = E.neg(E.sub(q, E.add(hp, E.mul(half, half))))
            h = half
        end
    end
    local fam = kovacic_solve_potential(rnode, h, xname, xnode, nil)
    if fam == nil then
        if is_coeffs then
            return unevaluated("ode_kovacic", coeffs_or_r, xnode)
        end
        return unevaluated("ode_kovacic", coerce(coeffs_or_r), xnode)
    end
    local node = apply_initial(fam, xname, opts)
    if opts.conditions == true then
        local conds = collect_conditions(node, xname, nil, opts)
        node = wrap_conditional(node, opts, conds)
    end
    return node
end
KOV.solve = kovacic_solve_potential
KOV.wrap = wrap_conditional
KOV.collect_conditions = collect_conditions
KOV.collect_all = collect_all
KOV.cond_real = cond_real
KOV.cond_real_of = cond_real_of
KOV.cond_nonzero = cond_nonzero
KOV.cond_positive = cond_positive
KOV.is_unevaluated = is_unevaluated_node
end

------------------------------------------------------------------------------
-- 8. 线性 ODE (自动识别常系数 / Euler / 加权一阶 / 二阶降阶)
------------------------------------------------------------------------------

local higher_form  -- forward declaration

-- 线性 ODE 求解调度: 先识别常系数/Euler, 再处理一阶加权、二阶降阶与二阶变系数 Kovacic.
-- @param coeffs_desc table 降阶系数列表 (最高阶在前)
-- @param forcing table 非齐次项
-- @param xname string 自变量名
-- @param opts table 选项表
-- @return table|nil {basis, particular}; 不支持返回 nil
local function linear_equation_solve(coeffs_desc, forcing, xname, opts)
    local xnode = E.sym(xname)
    local list = coeffs_desc
    local n = #list
    if n == 0 then return nil end
    local f = coerce(forcing or ZERO)

    local kind, extracted = higher_form(list, xname)
    local fam = nil
    if kind ~= nil then
        fam = linear_family_engine(extracted, f, xnode, xname, kind == "euler")
    elseif n == 2 then
        -- a(x) y' + b(x) y = f  ->  y' + (b/a) y = f/a
        local a = E.simplify(coerce(list[1]))
        local b = E.simplify(coerce(list[2]))
        if is_zero_node(a) then return nil end
        local mu = real_integrating_factor(E.simplify(E.div(b, a)), xname)
        if mu == nil then return nil end
        local basis = tidy(E.div(ONE, mu))
        local prim = integrate(tidy(E.div(E.mul(mu, f), a)), xname)
        if prim == nil then return nil end
        local particular = tidy(E.div(prim, mu))
        fam = { basis = { basis }, particular = particular }
    elseif n == 3 then
        local a = E.simplify(coerce(list[1]))
        local b = E.simplify(coerce(list[2]))
        local c = E.simplify(coerce(list[3]))
        if is_zero_node(a) then return nil end
        local p = E.simplify(E.div(b, a))
        local q = E.simplify(E.div(c, a))
        if not depends(p, xname) and not depends(q, xname) then
            fam = linear_family_engine({ ONE, p, q }, E.simplify(E.div(f, a)), xnode, xname, false)
        else
            local h = E.simplify(E.div(p, TWO))
            local hp = Diff.diff(h, xname)
            local potential = E.simplify(E.sub(q, E.add(hp, E.mul(h, h))))
            if depends(potential, xname) then
                -- 一般变系数二阶: 零 forcing 时用 Kovacic (y'' = -potential y, 规范变换 exp(-∫h))
                if not is_zero_node(E.simplify(f)) then return nil end
                local kfam = KOV.solve(E.neg(potential), h, xname, xnode, nil)
                if kfam == nil then return nil end
                return kfam
            end
            local weight = real_integrating_factor(h, xname)
            if weight == nil then return nil end
            local scaled = E.simplify(E.div(E.mul(weight, f), a))
            local sub = linear_family_engine({ ONE, ZERO, potential }, scaled, xnode, xname, false)
            if sub == nil then return nil end
            local basis = {}
            for i, bb in ipairs(sub.basis) do basis[i] = tidy(E.div(bb, weight)) end
            local particular = tidy(E.div(sub.particular, weight))
            fam = { basis = basis, particular = particular }
        end
    else
        return nil
    end
    if fam == nil then return nil end
    return fam
end

-- 线性 ODE 统一入口: 自动识别常系数 / Euler / 一阶加权 / 二阶降阶 / Kovacic.
-- @param coeffs table vector(a_n,...,a_0) 或 Lua 数组的降阶系数 (含 x 因子)
-- @param var string|table 自变量名或 sym 节点
-- @param opts table|nil 选项: forcing/initial_time/initial_state/conditions
-- @return table linear_family(...) / linear_ivp(...) / unevaluated(ode_linear(...))
function M.linear(coeffs, var, opts)
    opts = opts_tbl(opts)
    local xname = varname(var)
    local xnode = E.sym(xname)
    local list = coeff_list(coeffs)
    local fam = linear_equation_solve(list, opts.forcing or ZERO, xname, opts)
    if fam == nil then
        return unevaluated("ode_linear", coeffs, E.sym(xname), opts.forcing or ZERO)
    end
    local node = apply_initial(fam, xname, opts)
    if opts.conditions == true then
        node = KOV.wrap(node, opts, KOV.collect_conditions(node, xname, nil, opts))
    end
    return node
end

------------------------------------------------------------------------------
-- 9. 分类 / 识别
------------------------------------------------------------------------------

-- 按指定策略识别一阶方程 y' = rhs(x,y) 的形式, 返回 classification(...) 节点或 nil.
-- @param rhs table|number|string 右端表达式
-- @param xname string, yname string 自变量与因变量名
-- @param strategy string "separable"|"linear"|"homogeneous"|"bernoulli"
-- @return table|nil classification(...) 节点
local function recognize_form(rhs, xname, yname, strategy)
    local xnode, ynode = E.sym(xname), E.sym(yname)
    local r = E.simplify(coerce(rhs))
    if strategy == "separable" then
        local fx, fy = split_xy(r, xname, yname)
        if fx == nil then
            r = E.simplify(E.expand(r))
            fx, fy = split_xy(r, xname, yname)
        end
        if fx == nil then return nil end
        return C("classification", E.sym("separable"), C("x_factor", fx), C("y_factor", fy))
    elseif strategy == "linear" then
        local slope = E.simplify(Diff.diff(r, yname))
        if depends(slope, yname) then return nil end
        local q = E.simplify(E.expand(E.sub(r, E.mul(slope, ynode))))
        if depends(q, yname) then
            local q0 = E.simplify(E.subs(q, yname, ZERO))
            if depends(q0, yname) then return nil end
            if expr_equal(q, q0) ~= true then return nil end
            q = q0
        end
        local p = E.simplify(E.neg(slope))
        return C("classification", E.sym("linear"), C("p", p), C("q", q))
    elseif strategy == "homogeneous" then
        local dx = Diff.diff(r, xname)
        local dy = Diff.diff(r, yname)
        local euler = E.expand(E.add(E.mul(xnode, dx), E.mul(ynode, dy)))
        if expr_equal(euler, ZERO) ~= true then return nil end
        return C("classification", E.sym("homogeneous"))
    elseif strategy == "bernoulli" then
        local terms = monomial_terms(r, yname)
        if terms == nil then return nil end
        local linear = ZERO
        local nonlinear = nil
        for _, t in ipairs(terms) do
            if not is_zero_node(E.simplify(t.coeff)) then
                if eq_expr(t.exp, ONE) then
                    linear = E.simplify(t.coeff)
                else
                    if eq_expr(t.exp, ZERO) or nonlinear ~= nil then return nil end
                    nonlinear = t
                end
            end
        end
        if nonlinear == nil then return nil end
        local p = E.simplify(E.neg(linear))
        local q = E.simplify(nonlinear.coeff)
        return C("classification", E.sym("bernoulli"), C("p", p), C("q", q),
            C("exponent", E.simplify(nonlinear.exp)))
    end
    return nil
end

-- 各识别策略额外需要的条件: 齐次需 x != 0, Bernoulli 需 y != 0 (strategy, xname, yname -> 条件列表)
KOV.strategy_condition_extras = function(strategy, xname, yname)
    if strategy == "homogeneous" then
        return { KOV.cond_nonzero(E.sym(xname)) }
    elseif strategy == "bernoulli" then
        return { KOV.cond_nonzero(E.sym(yname)) }
    end
    return {}
end

-- 按 opts.conditions 给 classification 节点附加策略相关条件 (node, strategy, xname, yname, opts -> 节点)
KOV.wrap_classification = function(node, strategy, xname, yname, opts)
    if opts ~= nil and opts.conditions == true then
        local extras = KOV.strategy_condition_extras(strategy, xname, yname)
        node = KOV.wrap(node, opts, KOV.collect_all({ node }, xname, yname, opts, extras))
    end
    return node
end

-- 识别一阶方程的形式 (可指定策略).
-- @param rhs table|number|string 右端表达式
-- @param x string|table, y string|table 自变量与因变量
-- @param strategy string|table 策略名; 若直接传 opts 表则退化为自动分类
-- @param opts table|nil 选项: conditions
-- @return table classification(...) / unevaluated(ode_recognize_first_order(...))
function M.recognize_first_order(rhs, x, y, strategy, opts)
    local xname, yname = varname(x), varname(y)
    if xname == yname then error("ode: ODE variables must be distinct") end
    if type(strategy) == "table" and strategy.k == nil and strategy.name == nil and opts == nil then
        opts = strategy
        strategy = nil
    end
    local strategy_name = nil
    if type(strategy) == "table" then strategy_name = strategy.name else strategy_name = strategy end
    if strategy_name == nil then
        -- 未给出策略 (第四参为 opts 表) 时退化为自动分类
        return M.classify_first_order(rhs, x, y, opts)
    end
    opts = opts_tbl(opts)
    local node = recognize_form(rhs, xname, yname, strategy_name)
    if node == nil then
        return unevaluated("ode_recognize_first_order", coerce(rhs), E.sym(xname), E.sym(yname), E.sym(strategy_name))
    end
    return KOV.wrap_classification(node, strategy_name, xname, yname, opts)
end

-- 自动分类一阶方程, 依次尝试 separable -> linear -> homogeneous -> bernoulli.
-- @param rhs table|number|string 右端表达式
-- @param x string|table, y string|table 自变量与因变量
-- @param opts table|nil 选项: conditions
-- @return table classification(...) / unevaluated(ode_classify_first_order(...))
function M.classify_first_order(rhs, x, y, opts)
    local xname, yname = varname(x), varname(y)
    if xname == yname then error("ode: ODE variables must be distinct") end
    opts = opts_tbl(opts)
    for _, strategy in ipairs({ "separable", "linear", "homogeneous", "bernoulli" }) do
        local node = recognize_form(rhs, xname, yname, strategy)
        if node ~= nil then return KOV.wrap_classification(node, strategy, xname, yname, opts) end
    end
    return unevaluated("ode_classify_first_order", coerce(rhs), E.sym(xname), E.sym(yname))
end

-- 识别 p dx + q dy = 0 是否为恰当方程 (m_y == n_x).
-- @param p table|number|string, q table|number|string 方程两项系数
-- @param x string|table, y string|table 自变量与因变量
-- @param opts table|nil 选项: conditions
-- @return table classification(exact) / unevaluated(ode_recognize_exact(...))
function M.recognize_exact(p, q, x, y, opts)
    local xname, yname = varname(x), varname(y)
    if xname == yname then error("ode: ODE variables must be distinct") end
    opts = opts_tbl(opts)
    local pp, qq = coerce(p), coerce(q)
    local diff = E.expand(E.sub(Diff.diff(pp, yname), Diff.diff(qq, xname)))
    if expr_equal(diff, ZERO) == true then
        local node = C("classification", E.sym("exact"))
        if opts.conditions == true then
            node = KOV.wrap(node, opts, KOV.collect_all({ node, pp, qq }, xname, yname, opts))
        end
        return node
    end
    return unevaluated("ode_recognize_exact", pp, qq, E.sym(xname), E.sym(yname))
end

-- 高阶线性方程的系数形态识别: 常系数或 Euler.
-- @param coeffs table 降阶系数列表
-- @param xname string 自变量名
-- @return string|nil, table|nil "constant" 或 "euler" 及提取出的系数列表; 均不是返回 nil
higher_form = function(coeffs, xname)
    local list = coeffs
    local n = #list
    if n == 0 then return nil end
    -- 常系数
    local okc = true
    local cvals = {}
    for i = 1, n do
        local c = E.simplify(coerce(list[i]))
        if depends(c, xname) then okc = false break end
        cvals[i] = c
    end
    if okc then return "constant", cvals end
    -- Euler: [a_n x^n, ..., a_1 x, a_0]
    local xnode = E.sym(xname)
    local first = E.simplify(coerce(list[1]))
    if is_zero_node(first) then return nil end
    local evals = {}
    for i = 1, n do
        local order = n - i
        local c = E.simplify(coerce(list[i]))
        local val
        if order > 0 then
            if is_zero_node(c) then val = ZERO
            else val = E.simplify(E.div(c, E.pow(xnode, order))) end
        else
            val = c
        end
        if depends(val, xname) then return nil end
        evals[i] = val
    end
    if is_zero_node(evals[1]) then return nil end
    return "euler", evals
end

-- 二阶变系数线性方程是否可由 Kovacic 求解; 是则返回规范化降阶系数.
-- @param list table 降阶系数列表 (长度为 3)
-- @param xname string 自变量名
-- @return table|nil {1, p, q} 规范化系数; 不可解或常系数/可降阶情形返回 nil
local function kovacic_form(list, xname)
    if #list ~= 3 then return nil end
    local a = E.simplify(coerce(list[1]))
    local b = E.simplify(coerce(list[2]))
    local c = E.simplify(coerce(list[3]))
    if is_zero_node(a) then return nil end
    local p = E.simplify(E.div(b, a))
    local q = E.simplify(E.div(c, a))
    if not depends(p, xname) and not depends(q, xname) then return nil end -- 常系数另行分类
    local h = E.simplify(E.div(p, TWO))
    local hp = Diff.diff(h, xname)
    local potential = E.simplify(E.sub(q, E.add(hp, E.mul(h, h))))
    if not depends(potential, xname) then return nil end -- 可降阶为常系数 (由 linear 处理)
    local xnode = E.sym(xname)
    local fam = KOV.solve(E.neg(potential), h, xname, xnode, nil)
    if fam == nil then return nil end
    return { ONE, p, q }
end

-- 用 Kovacic 判定并构造 classification(kovacic, coefficients(...)) 节点 (list, xname -> 节点|nil)
local function kovacic_classification(list, xname)
    local norm = kovacic_form(list, xname)
    if norm == nil then return nil end
    return C("classification", E.sym("kovacic"), C("coefficients", table.unpack(norm)))
end

-- 按指定策略识别高阶线性方程的形态.
-- @param coeffs table vector(a_n,...,a_0) 或 Lua 数组的降阶系数
-- @param x string|table 自变量名或 sym 节点
-- @param strategy string|table "constant"|"euler"|"kovacic"; 若直接传 opts 表则退化为自动分类
-- @param opts table|nil 选项: conditions
-- @return table classification(...) / unevaluated(ode_recognize_higher_order(...))
function M.recognize_higher_order(coeffs, x, strategy, opts)
    local xname = varname(x)
    local list = coeff_list(coeffs)
    if type(strategy) == "table" and strategy.k == nil and strategy.name == nil and opts == nil then
        opts = strategy
        strategy = nil
    end
    opts = opts_tbl(opts)
    local sname = nil
    if type(strategy) == "table" then sname = strategy.name else sname = strategy end
    if sname == nil then
        -- 第三参为 opts 表时退化为自动分类
        return M.classify_higher_order(coeffs, x, opts)
    end
    -- 按 opts.conditions 决定是否包 conditional (node -> 节点)
    local function finish(node)
        if opts.conditions == true then
            node = KOV.wrap(node, opts, KOV.collect_all({ node }, xname, nil, opts))
        end
        return node
    end
    local kind, extracted = higher_form(list, xname)
    if kind == sname then
        local name = (kind == "constant") and "constant_coefficients" or "euler"
        local items = { E.sym(name), C("coefficients", table.unpack(extracted)) }
        return finish(C("classification", table.unpack(items)))
    end
    if sname == "kovacic" then
        local node = kovacic_classification(list, xname)
        if node ~= nil then return finish(node) end
    end
    return unevaluated("ode_recognize_higher_order", coeffs, E.sym(xname), E.sym(sname))
end

-- 自动分类高阶线性方程: constant_coefficients -> euler -> kovacic.
-- @param coeffs table vector(a_n,...,a_0) 或 Lua 数组的降阶系数
-- @param x string|table 自变量名或 sym 节点
-- @param opts table|nil 选项: conditions
-- @return table classification(...) / unevaluated(ode_classify_higher_order(...))
function M.classify_higher_order(coeffs, x, opts)
    opts = opts_tbl(opts)
    local xname = varname(x)
    local list = coeff_list(coeffs)
    -- 按 opts.conditions 决定是否包 conditional (node -> 节点)
    local function finish(node)
        if opts.conditions == true then
            node = KOV.wrap(node, opts, KOV.collect_all({ node }, xname, nil, opts))
        end
        return node
    end
    local kind, extracted = higher_form(list, xname)
    if kind ~= nil then
        local name = (kind == "constant") and "constant_coefficients" or "euler"
        return finish(C("classification", E.sym(name), C("coefficients", table.unpack(extracted))))
    end
    local node = kovacic_classification(list, xname)
    if node ~= nil then return finish(node) end
    return unevaluated("ode_classify_higher_order", coeffs, E.sym(xname))
end


------------------------------------------------------------------------------
-- 10. Laplace 初值问题
------------------------------------------------------------------------------

-- 逐项计算 f(t) 的 Laplace 变换 F(s), 支持 t^k * exp(r t) * (A cos(w t) + B sin(w t)) 的线性组合.
-- @param f table forcing 表达式节点
-- @param tname string 原变量 t 名
-- @param sname string 像变量 s 名
-- @return table|nil, boolean F(s) 节点与是否成功标志
local function laplace_transform(f, tname, sname)
    local sn = E.sym(sname)
    if is_zero_node(E.simplify(f)) then return ZERO, true end
    local ex = E.expand(f)
    local total = ZERO
    for _, term in ipairs(split_add(ex)) do
        local scalar, k, r, trig = ONE, 0, ZERO, nil
        local ok = true
        if not depends(term, tname) then
            scalar = term
        else
            local factors = (term.k == "mul") and term.args or { term }
            for _, fa in ipairs(factors) do
                if not depends(fa, tname) then
                    scalar = E.mul(scalar, fa)
                elseif fa.k == "sym" and fa.name == tname then
                    k = k + 1
                elseif fa.k == "pow" and fa.b.k == "sym" and fa.b.name == tname
                    and int_value(fa.e) ~= nil and int_value(fa.e) >= 0 then
                    k = k + int_value(fa.e)
                elseif fa.k == "call" and fa.name == "exp" and #fa.args == 1 then
                    local a, b = affine_in(fa.args[1], tname)
                    if a == nil then ok = false break end
                    r = E.add(r, a)
                    if not is_zero_node(b) then scalar = E.mul(scalar, E.call("exp", b)) end
                elseif fa.k == "call" and (fa.name == "sin" or fa.name == "cos") and #fa.args == 1 then
                    local a, b = affine_in(fa.args[1], tname)
                    if a == nil then ok = false break end
                    if is_zero_node(a) then
                        scalar = E.mul(scalar, E.call(fa.name, b))
                    else
                        if trig ~= nil then ok = false break end
                        trig = { name = fa.name, a = a, b = b }
                    end
                else
                    ok = false break
                end
            end
        end
        if not ok then return nil, false end
        local G
        if trig then
            local sh = E.sub(sn, r)
            local den = E.add(E.mul(sh, sh), E.mul(trig.a, trig.a))
            local num
            if trig.name == "cos" then
                num = E.sub(E.mul(sh, E.call("cos", trig.b)), E.mul(trig.a, E.call("sin", trig.b)))
            else
                num = E.add(E.mul(sh, E.call("sin", trig.b)), E.mul(trig.a, E.call("cos", trig.b)))
            end
            G = E.div(num, den)
        else
            G = is_zero_node(r) and E.div(ONE, sn) or E.div(ONE, E.sub(sn, r))
        end
        for _ = 1, k do G = E.neg(Diff.diff(G, sname)) end
        G = E.simplify(E.mul(scalar, G))
        total = E.add(total, G)
    end
    return E.simplify(total), true
end

-- 用 Laplace 变换求解常系数线性初值问题 (初值时刻必须为 0).
-- @param coeffs table vector(a_n,...,a_0) 或 Lua 数组的降阶系数
-- @param forcing table 非齐次项 f(t)
-- @param t string|table 原变量名或 sym 节点
-- @param s string|table 像变量名或 sym 节点
-- @param opts table 选项: 必须含 initial_time=0 与长度 n 的 initial_state; conditions
-- @return table laplace_ivp(transform(...), linear_ivp(...)) / unevaluated(ode_laplace(...))
function M.laplace_solve(coeffs, forcing, t, s, opts)
    opts = opts_tbl(opts)
    local tname, sname = varname(t), varname(s)
    if tname == sname then error("ode.laplace_solve: variables must be distinct") end
    local list = coeff_list(coeffs)
    if #list < 2 then
        return unevaluated("ode_laplace", coeffs, coerce(forcing), E.sym(tname), E.sym(sname))
    end
    local order = #list - 1
    local xnode, snode = E.sym(tname), E.sym(sname)
    local t0, data = initial_data(opts)
    if t0 == nil then
        error("ode.laplace_solve: initial_time and initial_state are required")
    end
    if not is_zero_node(E.simplify(t0)) then
        error("ode.laplace_solve: initial_time must be zero")
    end
    if #data ~= order then
        error("ode.laplace_solve: initial_state must list value and successive derivatives")
    end
    local f = coerce(forcing or ZERO)

    -- p(s): 系数升幂 (ascending[k+1] = y^(k) 的系数)
    local asc = {}
    for k = 0, order do asc[k + 1] = E.simplify(coerce(list[order - k + 1])) end
    local pnode = ZERO
    for k = 0, order do
        if not is_zero_node(asc[k + 1]) then
            pnode = E.add(pnode, E.mul(asc[k + 1], E.pow(snode, k)))
        end
    end

    local F, okF = laplace_transform(f, tname, sname)
    if not okF or F == nil then
        return unevaluated("ode_laplace", coeffs, f, xnode, snode)
    end
    -- 初值修正 C(s) = sum_{k=1}^{n} a_k sum_{j<k} s^{k-1-j} y^{(j)}(0)
    local corr = ZERO
    for k = 1, order do
        local ak = asc[k + 1]
        if not is_zero_node(ak) then
            for j = 0, k - 1 do
                local term = E.mul(ak, data[j + 1])
                if k - 1 - j > 0 then term = E.mul(term, E.pow(snode, k - 1 - j)) end
                corr = E.add(corr, term)
            end
        end
    end
    local Y = E.simplify(E.div(E.add(F, corr), pnode))

    -- 收敛域: 极点实部的最大值 (来自特征根与 forcing 指数率)
    local bound_val, bound_node = nil, nil
    -- 记录实部最大的候选极点/指数率, 用于确定收敛域 (re 节点 -> nil)
    local function consider(re)
        local v = node_number(re)
        if v ~= nil and (bound_val == nil or v > bound_val) then
            bound_val = v; bound_node = re
        end
    end
    local okr, rv = pcall(Sol.roots, pnode, sname, { domain = "complex" })
    if okr and rv ~= nil and rv.k == "vector" then
        for _, item in ipairs(rv.items) do
            local re = split_complex_node(item)
            consider(re)
        end
    end
    local fterms = recognize_forcing(f, tname, xnode)
    if fterms ~= nil then
        for _, T in ipairs(fterms) do
            if not is_zero_node(T.rate) then consider(T.rate) end
        end
    end
    local region
    if bound_node ~= nil then
        local cond = C("positive", E.sub(E.call("re", snode), bound_node))
        region = C("region", cond)
    else
        region = C("region")
    end
    local transform = C("transform", Y, region)

    -- 解 y(t): 同一常系数引擎 + 初值
    local fam = linear_family_engine(list, f, xnode, tname, false)
    if fam == nil then
        return unevaluated("ode_laplace", coeffs, f, xnode, snode)
    end
    local fitted = fit_linear(fam, tname, ZERO, data)
    if fitted == nil then
        return unevaluated("ode_laplace", coeffs, f, xnode, snode)
    end
    local particular = fitted.particular
    local sol = C("linear_ivp", E.sym("unique"), family_node({ basis = {}, particular = particular }, false))
    local result = C("laplace_ivp", transform, sol)
    if opts.conditions == true then
        -- 实 t/s + 初始值条件 + 变换/解中分母/ln 条件
        local extras = {}
        for j = 1, #data do extras[#extras + 1] = KOV.cond_real_of(data[j]) end
        result = KOV.wrap(result, opts, KOV.collect_all({ result }, tname, sname, opts, extras))
    end
    return result
end

------------------------------------------------------------------------------
-- 11. 线性常系数系统 y' = A y
------------------------------------------------------------------------------

-- 从 matrix 节点取行列数与元素 (mat -> rows, cols, items); 非矩阵节点报错
local function matrix_parts(mat)
    if type(mat) == "table" and mat.k == "matrix" then return mat.rows, mat.cols, mat.items end
    error("ode.system: matrix argument must be a matrix node")
end

-- 扁平存储的 n x n 矩阵乘法 (A, B 数组, n -> 数组)
local function mat_mul_flat(A, B, n)
    local C = {}
    for i = 1, n do
        for j = 1, n do
            local acc = ZERO
            for k = 1, n do
                acc = E.add(acc, E.mul(A[(i - 1) * n + k], B[(k - 1) * n + j]))
            end
            C[(i - 1) * n + j] = acc
        end
    end
    return C
end

-- 扁平存储的 n 阶单位矩阵 (n -> 数组)
local function identity_flat(n)
    local I = {}
    for i = 1, n do
        for j = 1, n do I[(i - 1) * n + j] = (i == j) and ONE or ZERO end
    end
    return I
end

-- 用 Faddeev-LeVerrier 递推求特征多项式 det(sI - A) 的升幂系数 [c0..cn] (A 扁平矩阵, n -> 系数数组)
local function characteristic_asc(A, n)
    local B = identity_flat(n)
    local asc = {}
    for k = 1, n do
        local AB = mat_mul_flat(A, B, n)
        local tr = ZERO
        for i = 1, n do tr = E.add(tr, AB[(i - 1) * n + i]) end
        local ck = E.simplify(E.div(E.neg(tr), E.num(k)))
        asc[n - k + 1] = ck
        local Bnew = {}
        for idx = 1, n * n do Bnew[idx] = AB[idx] end
        for i = 1, n do Bnew[(i - 1) * n + i] = E.add(Bnew[(i - 1) * n + i], ck) end
        B = Bnew
    end
    asc[n + 1] = ONE
    return asc
end

-- 常系数线性系统 y' = A y 求解.
-- @param matrix table 方阵节点 (元素不得含自变量)
-- @param var string|table 自变量名或 sym 节点
-- @param opts table|nil 选项: initial_time/initial_state(vector)/conditions
-- @return table linear_family(...) / linear_ivp(...) / unevaluated(ode_system(...))
function M.system(matrix, var, opts)
    opts = opts_tbl(opts)
    local xname = varname(var)
    local xnode = E.sym(xname)
    local rows, cols, items = matrix_parts(matrix)
    if rows ~= cols or rows == 0 then error("ode.system: matrix must be nonempty and square") end
    local n = rows
    for i = 1, #items do
        if depends(items[i], xname) then
            return unevaluated("ode_system", matrix, xnode)
        end
    end
    local t0, data = initial_data(opts)
    if t0 == nil and data ~= nil then
        error("ode.system: initial_time and initial_state must be supplied together")
    end
    local asc = characteristic_asc(items, n)
    local desc = {}
    for k = n, 0, -1 do desc[#desc + 1] = asc[k + 1] end
    local fam = linear_family_engine(desc, ZERO, xnode, xname, false)
    if fam == nil then return unevaluated("ode_system", matrix, xnode) end
    -- 标量基本解 factors[1..n] (Cayley-Hamilton: exp(xA) = sum factors[k] A^{k-1})
    local jet = {}
    for i = 1, n - 1 do jet[i] = ZERO end
    jet[n] = ONE
    local fitn = fit_linear(fam, xname, ZERO, jet)
    if fitn == nil then return unevaluated("ode_system", matrix, xnode) end
    local factors = {}
    factors[n] = fitn.particular
    for k = 1, n - 1 do
        factors[n - k] = E.simplify(E.add(Diff.diff(factors[n - k + 1], xname),
            E.mul(asc[n - k + 1], factors[n])))
    end
    if t0 ~= nil then
        local elapsed = E.sub(xnode, t0)
        for i = 1, n do
            factors[i] = E.simplify(E.subs(factors[i], xname, elapsed))
        end
    end
    -- 矩阵幂 A^0..A^{n-1}
    local powers = {}
    powers[1] = identity_flat(n)
    for k = 2, n do powers[k] = mat_mul_flat(items, powers[k - 1], n) end
    local Emat = {}
    for idx = 1, n * n do
        local acc = ZERO
        for k = 1, n do acc = E.add(acc, E.mul(factors[k], powers[k][idx])) end
        Emat[idx] = tidy(acc)
    end
    -- 按 opts.conditions 决定是否包 conditional; 带初值时附带初值实数条件 (node -> 节点)
    local function finish(node)
        if opts.conditions == true then
            local extras = {}
            if data then
                for j = 1, #data do extras[#extras + 1] = KOV.cond_real_of(data[j]) end
            end
            node = KOV.wrap(node, opts, KOV.collect_all({ node }, xname, nil, opts, extras))
        end
        return node
    end
    if t0 ~= nil then
        if data == nil or #data ~= n then
            error("ode.system: initial_state dimension must match matrix size")
        end
        local vals = {}
        for i = 1, n do
            local acc = ZERO
            for j = 1, n do acc = E.add(acc, E.mul(Emat[(i - 1) * n + j], data[j])) end
            vals[i] = tidy(acc)
        end
        return finish(family_node({ basis = {}, particular = E.vector(vals) }, true))
    end
    local basis = {}
    for col = 1, n do
        local vals = {}
        for i = 1, n do vals[i] = Emat[(i - 1) * n + col] end
        basis[col] = E.vector(vals)
    end
    local zeros = {}
    for i = 1, n do zeros[i] = ZERO end
    return finish(family_node({ basis = basis, particular = E.vector(zeros) }, false))
end

------------------------------------------------------------------------------
-- 12. 自治二阶降阶 y'' = a(y) v^2 + b(y)  (reduce)
------------------------------------------------------------------------------

-- 把 e 展开整理为关于 vname 的多项式, 返回升幂系数列表; 不是多项式返回 nil (e, vname -> 节点表|nil)
local function poly_coeffs(e, vname)
    local ok0, e0 = pcall(E.simplify, coerce(e))
    if not ok0 then return nil end
    e0 = M._strip_conditional(e0)
    local okd, e1 = pcall(distribute_product, e0)
    if not okd then return nil end
    local ok1, ex = pcall(E.expand, e1)
    if not ok1 then return nil end
    ex = M._strip_conditional(ex)
    local out = {}
    for _, term in ipairs(split_add(ex)) do
        if not depends(term, vname) then
            out[0] = E.add(out[0] or ZERO, term)
        else
            local coeff, k = ONE, 0
            local factors = (term.k == "mul") and term.args or { term }
            local bad = false
            for _, f in ipairs(factors) do
                if not depends(f, vname) then
                    coeff = E.mul(coeff, f)
                elseif f.k == "sym" and f.name == vname then
                    k = k + 1
                elseif f.k == "pow" and f.b.k == "sym" and f.b.name == vname then
                    local iv = int_value(f.e)
                    if iv == nil or iv < 0 then bad = true break end
                    k = k + iv
                else
                    bad = true break
                end
            end
            if bad then return nil end
            out[k] = E.add(out[k] or ZERO, coeff)
        end
    end
    local maxk = -1
    for k in pairs(out) do if k > maxk then maxk = k end end
    if maxk < 0 then return { ZERO } end
    local res = {}
    for k = 0, maxk do res[k + 1] = E.simplify(out[k] or ZERO) end
    return res
end

-- 构造 explicit(local, expr[, parameters(...)]) 分支节点 (expr 节点, params 列表|nil -> 节点)
local function explicit_branch(expr, params)
    if params ~= nil and #params > 0 then
        return C("explicit", E.sym("local"), expr, C("parameters", table.unpack(params)))
    end
    return C("explicit", E.sym("local"), expr)
end

-- 构造 implicit(local, eq[, parameters(...)]) 分支节点 (eq 节点, params 列表|nil -> 节点)
local function implicit_branch(eq, params)
    if params ~= nil and #params > 0 then
        return C("implicit", E.sym("local"), eq, C("parameters", table.unpack(params)))
    end
    return C("implicit", E.sym("local"), eq)
end

-- y'' = b(y) 的谐振轨道拟合: 把 b(y) 识别为 A*sin(beta*y+c) 形式并求满足初值 (p, q) 的显式解 (force, p, q, time, yname -> 节点|nil)
local function harmonic_orbit_value(force, p, q, time, yname)
    local wave = force
    local guard = 0
    while wave.k == "mul" do
        guard = guard + 1
        if guard > 50 then return nil end
        local dep, count = nil, 0
        for _, f in ipairs(wave.args) do
            if depends(f, yname) then dep = f; count = count + 1 end
        end
        if count ~= 1 then return nil end
        wave = dep
    end
    if wave.k ~= "call" or (wave.name ~= "sin" and wave.name ~= "cos") or #wave.args ~= 1 then
        return nil
    end
    local ampl = E.simplify(E.div(force, wave))
    if depends(ampl, yname) then return nil end
    if expr_equal(force, E.simplify(E.mul(ampl, wave))) == false then return nil end
    local phase = poly_coeffs(wave.args[1], yname)
    if phase == nil or #phase ~= 2 then return nil end
    local two = E.num(2)
    local pi = E.call("acos", E.neg(ONE))
    local offset = phase[1]
    if wave.name == "cos" then offset = E.add(offset, E.div(pi, two)) end
    local omega = phase[2]
    local square = E.mul(ampl, omega)
    if sign_node(E.simplify(square)) == -1 then
        square = E.neg(square)
        offset = E.add(offset, pi)
    end
    local frequency = E.div(omega, two)
    local origin = E.div(offset, two)
    local initial = E.simplify(E.add(E.mul(frequency, p), origin))
    local sine = E.simplify(E.call("sin", initial))
    if is_zero_node(sine) then return nil end
    local m = E.div(E.mul(frequency, q), sine)
    if expr_equal(E.simplify(E.mul(m, m)), E.simplify(square)) == false then return nil end
    local tangent = E.div(sine, E.add(ONE, E.call("cos", initial)))
    local scale = E.call("exp", E.mul(m, time))
    local angle = E.mul(two, E.call("atan", E.mul(tangent, scale)))
    local pplus = sign_node(E.simplify(E.add(pi, initial)))
    local pminus = sign_node(E.simplify(E.sub(pi, initial)))
    if pplus ~= 1 or pminus ~= 1 then
        local principal = E.mul(two, E.call("atan", tangent))
        angle = E.add(angle, E.sub(initial, principal))
    end
    return E.simplify(E.div(E.sub(angle, origin), frequency))
end

-- y'' = b(y) 的幂轨道拟合: b(y) 为 an*(y+shift)^n 时求满足初值 (p, q) 的显式解 (force, p, q, time, yname -> 节点|nil)
local function power_orbit_value(force, p, q, time, yname)
    local terms = poly_coeffs(force, yname)
    if terms == nil or #terms < 2 then return nil end
    local n = #terms - 1
    local an = terms[n + 1]
    if is_zero_node(an) then return nil end
    local nxt = terms[n] or ZERO
    local nn = E.num(n)
    local shift = E.div(nxt, E.mul(nn, an))
    local z = E.add(E.sym(yname), shift)
    if expr_equal(E.simplify(force), E.simplify(E.mul(an, E.pow(z, nn)))) == false then return nil end
    local initial = E.simplify(E.add(p, shift))
    if is_zero_node(initial) then return nil end
    local two = E.num(2)
    local degree = E.add(nn, ONE)
    local potential = E.mul(E.div(E.mul(two, an), degree), E.pow(initial, degree))
    if expr_equal(E.simplify(E.mul(q, q)), E.simplify(potential)) == false then return nil end
    local rate = E.div(q, initial)
    local t = E.mul(rate, time)
    local scale
    if #terms == 2 then
        scale = E.call("exp", t)
    else
        local exponent = E.div(E.sub(nn, ONE), two)
        local base = E.sub(ONE, E.mul(exponent, t))
        scale = E.pow(base, E.div(E.neg(ONE), exponent))
    end
    return E.simplify(E.sub(E.mul(initial, scale), shift))
end

-- 自治二阶方程 y'' = a(y) v^2 + b(y) 的降阶求解 (v = y', rhs 仅含 v 的 0/2 次项).
-- @param rhs table|number|string 右端表达式 (不得含自变量 x)
-- @param x string|table 自变量名, y string|table 因变量名, velocity string|table 一阶导数变量名
-- @param opts table|nil 选项: initial_time/initial_state(vector(y0,v0))/conditions
-- @return table branches(explicit|implicit...) / unevaluated(ode_reduce(...))
function M.reduce(rhs, x, y, velocity, opts)
    opts = opts_tbl(opts)
    local xname, yname, vname = varname(x), varname(y), varname(velocity)
    if xname == yname or xname == vname or yname == vname then
        error("ode.reduce: ODE variables must be distinct symbols")
    end
    local xnode, ynode, vnode = E.sym(xname), E.sym(yname), E.sym(vname)
    local raw = coerce(rhs)
    -- 构造 unevaluated(ode_reduce(...)) 节点 (-> 节点)
    local function unsupported()
        return unevaluated("ode_reduce", raw, xnode, ynode, vnode)
    end
    local r = tidy(raw)
    if depends(r, xname) then return unsupported() end
    local t0, data = initial_data(opts)
    if t0 == nil and data ~= nil then
        error("ode.reduce: initial_time and initial_state must be supplied together")
    end
    local fitted = t0 ~= nil
    local p, q, time
    if fitted then
        if data == nil or #data ~= 2 then
            error("ode.reduce: second-order initial data require point, value and slope")
        end
        p, q = data[1], data[2]
        time = E.sub(xnode, t0)
        for _, val in ipairs({ p, q }) do
            if depends(val, xname) or depends(val, yname) or depends(val, vname) then
                error("ode.reduce: initial data must be independent of the variables")
            end
        end
    else
        p, q = E.sym("C1"), E.sym("C2")
        time = xnode
    end
    local vc = poly_coeffs(r, vname)
    if vc == nil or #vc > 3 then return unsupported() end
    if #vc >= 2 and not is_zero_node(vc[2]) then return unsupported() end
    local a = (#vc >= 3) and vc[3] or ZERO
    local b = vc[1] or ZERO
    local branches = {}
    -- 记录一个显式分支 (expr 节点, params 列表|nil -> nil)
    local function emit(expr, params)
        branches[#branches + 1] = { expr = E.simplify(expr), params = params }
    end
    -- 记录一个隐式分支 (eq 节点, params 列表|nil -> nil)
    local function implicit_emit(eq, params)
        branches[#branches + 1] = { expr = E.simplify(eq), params = params, kind = "implicit" }
    end
    local params = (not fitted) and { p, q } or nil
    local two = E.num(2)

    if not depends(a, yname) and not depends(b, yname) then
        -- v' = a v^2 + b
        if is_zero_node(a) then
            local speed = E.add(q, E.mul(E.div(b, two), time))
            emit(E.add(p, E.mul(speed, time)), params)
        else
            local asign = sign_node(a)
            if asign == nil or asign == 0 then
                local speed = E.add(q, E.mul(E.div(b, two), time))
                emit(E.add(p, E.mul(speed, time)), params)
            end
            local product = E.simplify(E.mul(a, b))
            local psign = sign_node(product)
            local bsign = sign_node(b)
            -- a*b = 0 时的平凡分支: v 恒定, y 为 p 减去 ln(z)/a (-> nil)
            local function zero_branch()
                local z
                if fitted then
                    z = E.sub(ONE, E.mul(E.mul(a, q), time))
                else
                    z = E.add(p, E.mul(q, time))
                end
                emit(E.sub(p, E.div(E.call("ln", z), a)), params)
            end
            -- a*b > 0 时的三角分支, 由 cos/sin 组合得到 (-> nil)
            local function circular_branch()
                local rate = E.call("sqrt", product)
                local phase = E.mul(rate, time)
                if not fitted then
                    phase = E.add(phase, q)
                    emit(E.sub(p, E.div(E.call("ln", E.call("cos", phase)), a)), params)
                else
                    local even = E.call("cos", phase)
                    local odd = E.div(E.call("sin", phase), rate)
                    local z = E.sub(even, E.mul(E.mul(a, q), odd))
                    emit(E.sub(p, E.div(E.call("ln", z), a)), nil)
                end
            end
            -- a*b < 0 时的双曲分支, 由 cosh/sinh 组合得到 (-> nil)
            local function hyperbolic_branch()
                local rate = E.call("sqrt", E.neg(product))
                local phase = E.mul(rate, time)
                local even = E.call("cosh", phase)
                local odd = E.div(E.call("sinh", phase), rate)
                if not fitted then
                    local z = E.add(E.mul(p, even), E.mul(q, odd))
                    emit(E.neg(E.div(E.call("ln", z), a)), params)
                else
                    local z = E.sub(even, E.mul(E.mul(a, q), odd))
                    emit(E.sub(p, E.div(E.call("ln", z), a)), nil)
                end
            end
            -- 按 a*b 的符号选择分支: 0 为平凡解, 正为三角, 负为双曲; 符号未知时多分支并列
            if psign == 0 then
                zero_branch()
            elseif psign == 1 then
                circular_branch()
            elseif psign == -1 then
                hyperbolic_branch()
            else
                if bsign == nil or bsign == 0 then zero_branch() end
                circular_branch()
                hyperbolic_branch()
            end
        end
    elseif depends(a, yname) then
        -- 1/a = y + z0, d = b/a = const; z = y + z0, z'' = k^2 z
        local inva = tidy(E.div(ONE, a))
        local zc = poly_coeffs(inva, yname)
        if zc == nil or #zc ~= 2 or not is_expr_zero(E.sub(zc[2], ONE)) then
            return unsupported()
        end
        local z0 = zc[1]
        local d = E.simplify(E.div(b, a))
        if depends(d, yname) then return unsupported() end
        if fitted then
            local initial = E.add(p, z0)
            local energy = E.add(E.mul(q, q), d)
            local k = E.div(E.call("sqrt", energy), E.call("abs", initial))
            local phase = E.mul(k, time)
            local even = E.mul(initial, E.call("cosh", phase))
            local odd = E.mul(E.div(q, k), E.call("sinh", phase))
            emit(E.sub(E.add(even, odd), z0), nil)
        else
            local phase = E.mul(p, E.sub(xnode, q))
            local amplitude = E.div(E.call("sqrt", d), p)
            local value = E.mul(amplitude, E.call("cosh", phase))
            emit(E.sub(value, z0), params)
            emit(E.sub(E.neg(value), z0), params)
        end
    elseif is_zero_node(a) then
        -- 一般自治方程 y'' = b(y): 支持仿射线性 (显式) 与多项式 (能量积分隐式)
        local handled = false
        local terms = poly_coeffs(b, yname)
        local linear_c1, linear_c0 = nil, nil
        if terms ~= nil and #terms == 2 then
            linear_c0 = E.simplify(terms[1] or ZERO)
            linear_c1 = E.simplify(terms[2] or ZERO)
            if is_zero_node(linear_c1) then linear_c1 = nil end
        end
        -- y'' = c1*y + c0 的仿射线性显式解: 按 c1 符号给出 cosh/sinh 或 cos/sin 分支 (-> nil)
        local function emit_affine()
            local shift = E.div(linear_c0 or ZERO, linear_c1)
            local k = E.call("sqrt", E.call("abs", linear_c1))
            local phase = E.mul(k, fitted and time or xnode)
            local scale = E.div(q, k) -- q = y'(0) / C2
            local base = fitted and E.add(p, shift) or E.add(p, shift)
            -- 组装仿射线性解 base*even + scale*odd - shift (trig boolean -> 节点)
            local function solution(trig)
                local even, odd
                if trig then
                    even = E.call("cos", phase)
                    odd = E.call("sin", phase)
                else
                    even = E.call("cosh", phase)
                    odd = E.call("sinh", phase)
                end
                return E.sub(E.add(E.mul(base, even), E.mul(scale, odd)), shift)
            end
            local sg = sign_node(E.simplify(linear_c1))
            if sg == nil or sg == 0 then
                emit(solution(false), fitted and nil or params)
                emit(solution(true), fitted and nil or params)
            elseif sg > 0 then
                emit(solution(false), fitted and nil or params)
            else
                emit(solution(true), fitted and nil or params)
            end
        end
        -- 一般多项式 b(y) 的能量积分隐式解: y 的积分 = 时间项 (-> boolean 是否成功)
        local function emit_energy_implicit()
            local B = integrate(b, yname)
            if B == nil then return false end
            local energy
            if fitted then
                local Bp = E.simplify(E.subs(B, yname, p))
                energy = E.add(E.sub(E.mul(q, q), E.mul(TWO, Bp)), E.mul(TWO, B))
            else
                energy = E.add(p, E.mul(TWO, B))
            end
            local integrand = E.div(ONE, E.sqrt(energy))
            local eq
            if fitted then
                local F = Nd.integral(integrand, yname, p, ynode)
                eq = E.rel("=", F, time)
            else
                local F = Nd.integral(integrand, yname)
                eq = E.rel("=", F, E.add(xnode, q))
            end
            implicit_emit(eq, fitted and nil or params)
            return true
        end
        if fitted then
            local b_at_p = E.simplify(E.subs(b, yname, p))
            if is_zero_node(E.simplify(q)) and is_expr_zero(b_at_p) then
                emit(p, nil)
                handled = true
            else
                if b.k == "call" or b.k == "mul" or b.k == "pow" then
                    local value = harmonic_orbit_value(b, p, q, time, yname)
                    if value ~= nil then
                        emit(value, nil)
                        handled = true
                    end
                end
                if not handled and linear_c1 ~= nil then
                    emit_affine()
                    handled = true
                end
                if not handled then
                    local value = power_orbit_value(b, p, q, time, yname)
                    if value ~= nil then
                        emit(value, nil)
                        handled = true
                    end
                end
                if not handled and terms ~= nil then
                    emit_energy_implicit()
                end
            end
        else
            if linear_c1 ~= nil then
                emit_affine()
                handled = true
            end
            if not handled and terms ~= nil then
                emit_energy_implicit()
            end
        end
    end

    if #branches == 0 then return unsupported() end
    local items = {}
    for _, br in ipairs(branches) do
        if br.kind == "implicit" then
            items[#items + 1] = implicit_branch(br.expr, br.params)
        else
            items[#items + 1] = explicit_branch(br.expr, br.params)
        end
    end
    local result = C("branches", table.unpack(items))
    if opts.conditions == true then
        local extras = {}
        if fitted and data then
            for j = 1, #data do extras[#extras + 1] = KOV.cond_real_of(data[j]) end
        end
        result = KOV.wrap(result, opts, KOV.collect_all({ result }, xname, { yname, vname }, opts, extras))
    end
    return result
end

------------------------------------------------------------------------------
-- 13. 积分曲线 m dx + n dy = 0 (curve)
------------------------------------------------------------------------------

-- 可分离曲线的首积分: rhs(t,u) 可拆为 ft(t)*fu(u) 时返回 (value, 平衡解列表); 不可分离返回 nil (rhs, tname, uname -> 节点, 列表 | nil)
local function separable_curve_value(rhs, tname, uname)
    local r = E.simplify(rhs)
    local ft, fu = split_xy(r, tname, uname)
    if ft == nil then
        r = E.simplify(E.expand(r))
        ft, fu = split_xy(r, tname, uname)
    end
    if ft == nil then return nil end
    if is_zero_node(E.simplify(fu)) then return E.sym(uname), {} end
    local left = integrate(E.simplify(E.div(ONE, fu)), uname)
    local right = integrate(ft, tname)
    if left == nil or right == nil then return nil end
    local value = E.simplify(E.sub(left, right))
    local equs = {}
    for _, root in ipairs(real_roots(fu, uname)) do equs[#equs + 1] = root end
    return value, equs
end

-- 幂约化曲线首积分: rhs 为 A*u + B*u^n 形式时转 power_chart_first_integral; 否则 nil (rhs, tname, uname -> 节点|nil)
local function power_curve_value(rhs, tname, uname)
    local r = E.simplify(rhs)
    local terms = monomial_terms(r, uname)
    if terms == nil or #terms == 0 then return nil end
    local c0, c1, ce, e = nil, nil, nil, nil
    for _, tm in ipairs(terms) do
        local coeff = E.simplify(tm.coeff)
        if not is_zero_node(coeff) then
            if is_zero_node(E.simplify(tm.exp)) then
                c0 = c0 and E.add(c0, coeff) or coeff
            elseif is_expr_zero(E.sub(tm.exp, ONE)) then
                c1 = c1 and E.add(c1, coeff) or coeff
            else
                if e ~= nil and not is_expr_zero(E.sub(e, tm.exp)) then return nil end
                if e ~= nil then ce = E.add(ce, coeff) else e = tm.exp; ce = coeff end
            end
        end
    end
    if e ~= nil and c0 ~= nil and not is_zero_node(E.simplify(c0)) then return nil end
    local k, A, B
    if e ~= nil then
        k = E.sub(ONE, e)
        A = c1 or ZERO
        B = ce
    else
        k = ONE
        A = c1 or ZERO
        B = c0 or ZERO
    end
    if is_zero_node(E.simplify(A)) and is_zero_node(E.simplify(B)) then return nil end
    return power_chart_first_integral(A, B, k, tname, uname)
end

-- 齐次曲线首积分: 代换 v=u/t 积分得 value, 并列出 change(v)=0 对应的直线解 (rhs, tname, uname -> 节点, 列表 | nil)
local function homogeneous_curve_value(rhs, tname, uname)
    local r = E.simplify(rhs)
    local vnode = fresh("v", r, E.sym(tname), E.sym(uname))
    local vname = vnode.name
    local reduced = E.simplify(E.subs(E.subs(r, tname, ONE), uname, vnode))
    local back = E.simplify(E.subs(reduced, vname, E.div(E.sym(uname), E.sym(tname))))
    if expr_equal(r, back) ~= true then return nil end
    local change = E.simplify(E.sub(reduced, vnode))
    if is_zero_node(change) then
        return E.div(E.sym(uname), E.sym(tname)), {}
    end
    local prim = integrate(E.simplify(E.div(ONE, change)), vname)
    if prim == nil then return nil end
    local ratio = E.div(E.sym(uname), E.sym(tname))
    local primxy = E.simplify(E.subs(prim, vname, ratio))
    local logt = E.call("ln", E.call("abs", E.sym(tname)))
    local value = E.simplify(E.sub(primxy, logt))
    local equs = {}
    for _, vr in ipairs(real_roots(change, vname)) do
        equs[#equs + 1] = E.mul(vr, E.sym(tname))
    end
    return value, equs
end

-- 在表达式中查找依赖 vname 的 sqrt (指数 1/2 的 pow) 节点, 找不到返回 nil (e, vname -> 节点|nil)
local function find_dep_sqrt(e, vname)
    if e == nil or type(e) ~= "table" then return nil end
    if e.k == "pow" and E.equals(e.e, HALF) and depends(e.b, vname) then
        return e
    end
    local kids
    if e.k == "call" then kids = e.args
    elseif e.k == "add" or e.k == "mul" then kids = e.args
    elseif e.k == "pow" then kids = { e.b, e.e }
    end
    if kids then
        for _, ch in ipairs(kids) do
            local r = find_dep_sqrt(ch, vname)
            if r ~= nil then return r end
        end
    end
    return nil
end

-- 取 sqrt 节点的被开方式: sqrt(...) 取 args[1], 幂形式取底 (root -> 节点)
local function sqrt_radicand(root)
    if root.k == "call" then return root.args[1] end
    return root.b
end

-- 解析 curve 的两种调用形态: curve(pair, opts) 或 curve(m, n, x, y, opts).
-- @param a any pair {m,n}/vector(m,n) 或 m
-- @param b any opts 表或 n
-- @param c any 自变量名 (仅旧形态)
-- @param d any 因变量名 (仅旧形态)
-- @param e table|nil opts (仅旧形态)
-- @return table, table, string, string, table m, n 节点, x 名, y 名, opts
local function curve_options(a, b, c, d, e)
    local m, n, xarg, yarg, opts
    -- 判断参数是否为 {m,n} 对 (vector 或带 [1]/m 字段的 Lua 表) (v -> boolean)
    local function is_pair(v)
        if type(v) ~= "table" then return false end
        if v.k == "vector" then return true end
        if v.k == nil and (v[1] ~= nil or v.m ~= nil) then return true end
        return false
    end
    if is_pair(a) and (b == nil or (type(b) == "table" and b.k == nil)) then
        if a.k == "vector" then
            m, n = a.items[1], a.items[2]
        else
            m, n = a[1] or a.m, a[2] or a.n
        end
        opts = opts_tbl(b)
        xarg = opts.x or opts.independent or "x"
        yarg = opts.y or opts.dependent or "y"
        if opts.variables ~= nil then
            local vs = opts.variables
            if type(vs) == "table" and vs.k == "vector" then vs = vs.items end
            xarg = opts.x or vs[1] or xarg
            yarg = opts.y or vs[2] or yarg
        end
    else
        m, n, xarg, yarg = a, b, c, d
        opts = opts_tbl(e)
        if xarg == nil then xarg = "x" end
        if yarg == nil then yarg = "y" end
    end
    return coerce(m), coerce(n), xarg, yarg, opts
end

-- 一阶方程积分曲线 m dx + n dy = 0.
-- @param a table|number|string {m,n}/vector(m,n) 或 m
-- @param b table|number|string|nil opts 表 (pair 形态) 或 n
-- @param c string|table|nil 自变量名 (m, n, x, y 形态)
-- @param d string|table|nil 因变量名
-- @param e table|nil opts (m, n, x, y 形态): x/y/initial_x/initial_y/initial_time/initial_state/conditions
-- @return table level_curve(...) / branches(...) / unevaluated(ode_curve(...))
function M.curve(a, b, c, d, e)
    local m, n, xarg, yarg, opts = curve_options(a, b, c, d, e)
    local xname, yname = varname(xarg), varname(yarg)
    if xname == yname then error("ode.curve: ODE variables must be distinct") end
    local xnode, ynode = E.sym(xname), E.sym(yname)
    if is_expr_zero(E.simplify(m)) and is_expr_zero(E.simplify(n)) then
        return unevaluated("ode_curve", m, xnode, ynode, n)
    end
    -- 初值点
    local x0, y0
    if opts.initial_x ~= nil or opts.initial_y ~= nil then
        if opts.initial_x == nil or opts.initial_y == nil then
            error("ode.curve: initial_x and initial_y must be supplied together")
        end
        x0, y0 = coerce(opts.initial_x), coerce(opts.initial_y)
    else
        local t0, data = initial_data(opts)
        if t0 ~= nil then
            if data == nil or #data ~= 1 then
                error("ode.curve: initial_state must provide one value")
            end
            x0, y0 = t0, data[1]
        elseif data ~= nil then
            error("ode.curve: initial_x and initial_y must be supplied together")
        end
    end
    if x0 ~= nil then
        if depends(x0, xname) or depends(x0, yname) or depends(y0, xname) or depends(y0, yname) then
            error("ode.curve: initial data must be independent of the variables")
        end
    end
    local vertical = false
    -- 初值处 n(x0,y0)=0 且 m(x0,y0)!=0 时积分曲线切线竖直, 标记 vertical_tangent
    if x0 ~= nil then
        local n0 = E.simplify(E.subs(E.subs(n, xname, x0), yname, y0))
        if is_zero_node(n0) then
            local m0 = E.simplify(E.subs(E.subs(m, xname, x0), yname, y0))
            vertical = not is_zero_node(m0)
        end
    end

    local cvar = fresh("c", m, n, xnode, ynode)
    local cnode = cvar
    local curves = {}
    local seen = {}

    -- 去重追加一条曲线方程 (lhs 节点, rhs 节点, free boolean 是否含自由参数 -> boolean 是否新增)
    local function add_eq(lhs, rhs, free)
        local eq = E.rel("=", lhs, rhs)
        local key = E.tostring(eq)
        if seen[key] then return false end
        seen[key] = true
        curves[#curves + 1] = { eq = eq, free = free }
        return true
    end
    -- 把首积分的值转为曲线方程: 有初值时取过初值的等值线并过滤数值异常, 否则以自由参数 c 为常数 (value 节点|nil -> nil)
    local function add_value(value)
        if value == nil then return end
        value = E.simplify(value)
        if x0 ~= nil then
            local level = E.simplify(E.subs(E.subs(value, xname, x0), yname, y0))
            local vnum = node_number(level)
            local bad = false
            if vnum ~= nil and (vnum ~= vnum or vnum == math.huge or vnum == -math.huge) then
                bad = true
            end
            if not bad and E.tostring(level) == "nan" then bad = true end
            if not bad then
                add_eq(value, level, false)
                return
            end
        end
        add_eq(value, cnode, true)
    end
    -- 追加平衡/奇异直线解; 有初值时仅在初值落在该直线上时加入 (uname string 变量名, expr 节点 -> nil)
    local function add_equilibrium(uname, expr)
        if x0 == nil then
            add_eq(E.sym(uname), E.simplify(expr), false)
        else
            if uname == xname then
                if expr_equal(x0, expr) == true then add_eq(E.sym(uname), E.simplify(expr), false) end
            else
                if expr_equal(y0, expr) == true then add_eq(E.sym(uname), E.simplify(expr), false) end
            end
        end
    end

    -- (1) 根式图表: m 含 sqrt(R) 且 R 关于 y 线性时求积分曲线, 命中返回 true (-> boolean)
    local function try_root_chart()
        local root = find_dep_sqrt(E.simplify(m), yname)
        if root == nil then return false end
        local r = sqrt_radicand(root)
        local aa = E.simplify(Diff.diff(r, yname))
        if depends(aa, yname) or is_zero_node(aa) or depends(n, yname) or is_zero_node(E.simplify(n)) then
            return false
        end
        local bb = E.simplify(E.subs(r, yname, ZERO))
        local ayb = E.add(E.mul(aa, E.sym(yname)), bb)
        if not is_expr_zero(E.simplify(E.sub(r, ayb))) then return false end
        local w = fresh("rt", m, n, xnode, ynode)
        local msub = E.simplify(E.replace(m, root, w))
        local cw = poly_coeffs(msub, w.name)
        if cw == nil or #cw ~= 2 or is_zero_node(cw[2]) then return false end
        local scale = E.simplify(E.div(aa, n))
        if depends(scale, yname) then return false end
        local dx = E.simplify(Diff.diff(r, xname))
        local f = E.simplify(E.sub(dx, E.mul(scale, cw[1])))
        local g = E.simplify(E.neg(E.mul(scale, cw[2])))
        if depends(f, yname) or depends(g, yname) then return false end
        local two = E.num(2)
        if is_expr_zero(f) then
            local prim = integrate(E.simplify(E.div(g, two)), xname)
            if prim == nil then return false end
            local m_axis = E.simplify(E.subs(m, yname, ZERO))
            if is_expr_zero(bb) and is_expr_zero(m_axis) then
                add_eq(E.sym(yname), ZERO, false)
            end
            if x0 ~= nil then
                local root0 = E.simplify(E.subs(E.subs(root, xname, x0), yname, y0))
                local prim0 = E.simplify(E.subs(prim, xname, x0))
                local rnum = node_number(root0)
                if rnum ~= nil and rnum > 0 then
                    local cval = E.simplify(E.sub(prim0, root0))
                    local shift = E.simplify(E.sub(prim, cval))
                    local val = E.pow(E.call("max", ZERO, shift), two)
                    add_eq(r, val, false)
                    return true
                end
            end
            local shift = E.sub(prim, cnode)
            local val = E.pow(E.call("max", ZERO, shift), two)
            add_eq(r, val, true)
            return true
        end
        -- R' = f(x) + g sqrt(R), f 线性: 两条不变直线
        local L = E.simplify(Diff.diff(f, xname))
        if depends(g, xname) or depends(L, xname) or sign_node(L) ~= 1 then return false end
        local offset = E.simplify(E.div(f, L))
        local disc = E.simplify(E.add(E.pow(g, two), E.mul(E.num(8), L)))
        local delta = E.simplify(E.call("sqrt", disc))
        local four = E.num(4)
        local h = E.simplify(E.div(E.add(g, delta), four))
        local k = E.simplify(E.div(E.sub(g, delta), four))
        if is_zero_node(E.simplify(k)) then return false end
        local ratio = E.simplify(E.neg(E.div(h, k)))
        if ratio.k ~= "num" then return false end
        local pn = N.I.to_int(R.num(ratio.r))
        local pd = N.I.to_int(R.den(ratio.r))
        if pn == nil or pd == nil or pn <= 0 or pd <= 0 then return false end
        local plus = E.simplify(E.mul(h, offset))
        local minus = E.simplify(E.mul(k, offset))
        local inv = E.simplify(E.mul(E.pow(E.sub(root, plus), pn), E.pow(E.sub(root, minus), pd)))
        add_value(inv)
        return true
    end

    -- 按 (t,u) 方向依次尝试可分离 / 幂约化(线性或 Bernoulli) / 齐次 三种积分曲线图表 (tname, uname, mcoef, ncoef -> nil)
    local function try_orientation(tname, uname, mcoef, ncoef)
        if is_expr_zero(E.simplify(ncoef)) then return end
        local rhs = E.simplify(E.div(E.neg(mcoef), ncoef))
        -- 可分离
        local sep_value, sep_equs = separable_curve_value(rhs, tname, uname)
        if sep_value ~= nil then
            add_value(sep_value)
            for _, rootv in ipairs(sep_equs) do add_equilibrium(uname, rootv) end
            return
        end
        -- 幂约化 (线性 / Bernoulli)
        local pow_value = power_curve_value(rhs, tname, uname)
        if pow_value ~= nil then
            add_value(pow_value)
            return
        end
        -- 齐次
        local hom_value, hom_equs = homogeneous_curve_value(rhs, tname, uname)
        if hom_value ~= nil then
            add_value(hom_value)
            for _, rootv in ipairs(hom_equs) do add_equilibrium(uname, rootv) end
        end
    end

    -- (0b) 自治二次图表 y' = a y^2 + b y + c: 按判别式符号给出 tan / 有理 / 双曲指数解, 命中返回 true (-> boolean)
    local function try_quadratic_chart()
        if depends(n, xname) or depends(n, yname) then return false end
        if is_expr_zero(E.simplify(n)) then return false end
        if depends(m, xname) then return false end
        if not depends(m, yname) then return false end
        local rhs = E.simplify(E.div(E.neg(m), n))
        local coeffs = poly_coeffs(rhs, yname)
        if coeffs == nil or #coeffs ~= 3 then return false end
        local cc = E.simplify(coeffs[1] or ZERO)
        local bb = E.simplify(coeffs[2] or ZERO)
        local aa = E.simplify(coeffs[3] or ZERO)
        if is_zero_node(aa) then return false end
        for _, val in ipairs({ aa, bb, cc }) do
            if depends(val, xname) or depends(val, yname) then return false end
        end
        local D = E.simplify(E.sub(E.mul(bb, bb), E.mul(E.num(4), E.mul(aa, cc))))
        local sD = sign_node(D)
        if sD == nil then return false end
        local twoA = E.mul(TWO, aa)
        local center = E.div(E.neg(bb), twoA)
        local fitted = x0 ~= nil
        local time = fitted and E.sub(xnode, x0) or xnode
        -- 判别式 < 0: 两共轭复根, 解为 tan 形式
        if sD < 0 then
            local rate = E.div(E.call("sqrt", E.neg(D)), TWO)
            local scale = E.div(rate, aa)
            local phase
            if fitted then
                phase = E.add(E.mul(rate, time), E.call("atan", E.div(E.sub(y0, center), scale)))
            else
                phase = E.add(E.mul(rate, time), cnode)
            end
            local value = E.add(center, E.mul(scale, E.call("tan", phase)))
            add_eq(ynode, E.simplify(value), not fitted)
            return true
        -- 判别式 = 0: 重根, 解为有理函数 (含常数解)
        elseif sD == 0 then
            local root = center
            if fitted then
                if expr_equal(y0, root) == true then
                    add_eq(ynode, E.simplify(root), false)
                    return true
                end
            else
                add_eq(ynode, E.simplify(root), false)
            end
            local z0 = E.sub(y0, root)
            local denom
            if fitted then
                denom = E.sub(E.div(ONE, z0), E.mul(aa, time))
            else
                denom = E.sub(cnode, E.mul(aa, xnode))
            end
            add_eq(ynode, E.simplify(E.add(root, E.div(ONE, denom))), not fitted)
            return true
        -- 判别式 > 0: 两实根, 解为指数分式/双曲形式
        else
            local rate = E.call("sqrt", D)
            local offset = E.div(rate, twoA)
            local root = E.add(center, offset)
            local other = E.sub(center, offset)
            local expo = E.call("exp", E.mul(E.neg(rate), time))
            local gap = E.sub(other, root)
            if fitted then
                if expr_equal(y0, root) == true then
                    add_eq(ynode, E.simplify(root), false)
                    return true
                end
                local numerator = E.sub(y0, root)
                local fraction = E.div(numerator, gap)
                local denom = E.add(fraction, E.mul(E.sub(ONE, fraction), expo))
                add_eq(ynode, E.simplify(E.add(root, E.div(numerator, denom))), false)
            else
                add_eq(ynode, E.simplify(root), false)
                add_eq(ynode, E.simplify(other), false)
                local denom = E.add(ONE, E.mul(cnode, expo))
                add_eq(ynode, E.simplify(E.add(root, E.div(gap, denom))), true)
            end
            return true
        end
    end

    -- (0c) 公共因子图表: m,n 的公共因子 f(x,y)=0 给出直线解, 约分后再试恰当/可分离/齐次 (-> boolean 是否得到曲线)
    local function try_common_factor()
        local F = require("cas.factor")
        -- 把表达式因式分解并展平成不可约因子原子列表 {{node=因子, mult=重数}, ...} (e -> 列表)
        local function factor_atoms(e)
            local out = {}
            local okf, fe = pcall(F.factor, E.simplify(e))
            if not okf or fe == nil then return out end
            -- 递归拆解 mul/pow 结构, 收集非数值的不可约因子及其重数 (node, mult -> nil)
            local function go(node, mult)
                if type(node) ~= "table" or node.k == nil then return end
                if node.k == "num" then return end
                if node.k == "sym" then
                    if not is_one_node(node) then out[#out + 1] = { node = node, mult = mult } end
                    return
                end
                if node.k == "mul" then
                    for _, a in ipairs(node.args) do go(a, mult) end
                    return
                end
                if node.k == "pow" and node.e.k == "num" and R.is_int(node.e.r) then
                    local n = R.to_number(node.e.r)
                    if n ~= nil and n > 0 then go(node.b, mult * n) return end
                end
                out[#out + 1] = { node = node, mult = mult }
            end
            go(fe, 1)
            return out
        end
        local fm, fn = factor_atoms(m), factor_atoms(n)
        local commons, seen = {}, {}
        for _, a in ipairs(fm) do
            for _, b in ipairs(fn) do
                local same = (E.tostring(a.node) == E.tostring(b.node)) or expr_equal(a.node, b.node) == true
                if same then
                    local key = E.tostring(a.node)
                    if not seen[key] then
                        seen[key] = true
                        commons[#commons + 1] = { node = a.node, mult = math.min(a.mult, b.mult) }
                    end
                    break
                end
            end
        end
        if #commons == 0 then return false end
        local mred, nred = m, n
        for _, c in ipairs(commons) do
            add_eq(E.simplify(c.node), ZERO, false)
            for _ = 1, c.mult do
                local mm = E.simplify(E.div(mred, c.node))
                local nn = E.simplify(E.div(nred, c.node))
                if expr_equal(E.simplify(E.mul(c.node, mm)), mred) == true
                    and expr_equal(E.simplify(E.mul(c.node, nn)), nred) == true then
                    mred, nred = mm, nn
                else
                    break
                end
            end
        end
        local pot2 = exact_first_integral(mred, nred, xname, yname)
        if pot2 ~= nil then add_value(pot2) end
        if #curves == 0 then
            try_orientation(xname, yname, mred, nred)
            try_orientation(yname, xname, nred, mred)
        end
        return #curves > 0
    end

    -- (0) 恰当方程 / 仅依赖 x 或 y 的积分因子下的势函数: 最干净
    local pot = exact_first_integral(m, n, xname, yname)
    if pot ~= nil then add_value(pot) end
    if #curves == 0 then
        local root_done = false
        local okroot, root_ret = pcall(try_root_chart)
        if okroot and root_ret then root_done = true end
        if not root_done then
            try_orientation(xname, yname, m, n)
            try_orientation(yname, xname, n, m)
        end
    end
    if #curves == 0 then
        local okq, qret = pcall(try_quadratic_chart)
        if not (okq and qret) then
            local okf, fret = pcall(try_common_factor)
            -- 失败或未命中则保持 unevaluated
            if not okf then fret = false end
        end
    end
    if #curves == 0 then
        return unevaluated("ode_curve", m, xnode, ynode, n)
    end
    local items = {}
    for _, item in ipairs(curves) do
        local parts = { E.sym("local") }
        if vertical then parts[#parts + 1] = E.sym("vertical_tangent") end
        parts[#parts + 1] = item.eq
        if item.free then parts[#parts + 1] = C("parameters", cnode) end
        items[#items + 1] = C("level_curve", table.unpack(parts))
    end
    -- 按 opts.conditions 决定是否包 conditional (node -> 节点)
    local function finish_curve(node)
        if opts.conditions == true then
            node = KOV.wrap(node, opts, KOV.collect_all({ node }, xname, yname, opts))
        end
        return node
    end
    if #items == 1 then return finish_curve(items[1]) end
    return finish_curve(C("branches", table.unpack(items)))
end

------------------------------------------------------------------------------
-- 14. 数值初值问题 ivp
------------------------------------------------------------------------------

if M._iv == nil then M._iv = {} end

-- 把 number 或可数值求值的表达式节点转为 Lua number, 否则报错 (v, what 用于报错信息 -> number)
M._iv.num_of = function(v, what)
    if type(v) == "number" then return v end
    local node = coerce(v)
    local val = node_number(node)
    if val == nil then error("ode.ivp: " .. what .. " must be a real number") end
    return val
end

-- 把 vector/matrix 节点、Lua 数组或单个数值统一转为 Lua 列表 (v, what -> table)
M._iv.list_from = function(v, what)
    if type(v) == "table" and v.k == "vector" then return v.items end
    if type(v) == "table" and v.k == "matrix" then return v.items end
    if type(v) == "table" and v.k == nil then
        local out = {}
        for i = 1, #v do out[i] = v[i] end
        return out
    end
    if type(v) == "number" or (type(v) == "table" and v.k ~= nil) then return { v } end
    error("ode.ivp: " .. what .. " must be a vector or list")
end

-- 向量加法 (a, b -> 新数组)
M._iv.vec_add = function(a, b)
    local out = {}
    for i = 1, #a do out[i] = a[i] + b[i] end
    return out
end
-- 向量减法 (a, b -> 新数组)
M._iv.vec_sub = function(a, b)
    local out = {}
    for i = 1, #a do out[i] = a[i] - b[i] end
    return out
end
-- 向量数乘 (a, s -> 新数组)
M._iv.vec_scale = function(a, s)
    local out = {}
    for i = 1, #a do out[i] = a[i] * s end
    return out
end
-- 向量 axpy: 返回 y + s*k (y, s number, k -> 新数组)
M._iv.vec_axpy = function(y, s, k)
    local out = {}
    for i = 1, #y do out[i] = y[i] + s * k[i] end
    return out
end

-- 用部分主元高斯消元解 n 阶线性方程组 J x = rhs; 奇异时返回 nil (J, rhs, n -> 数组|nil)
M._iv.lin_solve = function(J, rhs, n)
    local A = {}
    for i = 1, n do
        local row = {}
        for j = 1, n do row[j] = J[i][j] end
        row[n + 1] = rhs[i]
        A[i] = row
    end
    for col = 1, n do
        local piv, best = col, math.abs(A[col][col])
        for i = col + 1, n do
            local v = math.abs(A[i][col])
            if v > best then best = v; piv = i end
        end
        if best < 1e-300 or best ~= best then return nil end
        if piv ~= col then A[col], A[piv] = A[piv], A[col] end
        local d = A[col][col]
        for i = col + 1, n do
            local f = A[i][col] / d
            if f ~= 0 then
                for j = col, n + 1 do A[i][j] = A[i][j] - f * A[col][j] end
            end
        end
    end
    local x = {}
    for i = n, 1, -1 do
        local s = A[i][n + 1]
        for j = i + 1, n do s = s - A[i][j] * x[j] end
        x[i] = s / A[i][i]
    end
    return x
end

-- 由 RHS 表达式构造数值函数 f(t,y) -> 向量, 每次调用累加 stats.rhs (rhs_exprs, tname, ynames, stats -> function)
M._iv.make_rhs_counter = function(rhs_exprs, tname, ynames, stats)
    local dim = #rhs_exprs
    -- 代入 t 与 y 的浮点值并求各分量, 非有限实数时报错 (t number, y 数组 -> 数组)
    local function evalf(t, y)
        stats.rhs = stats.rhs + 1
        local map = { [tname] = E.float(t) }
        for i = 1, dim do map[ynames[i]] = E.float(y[i]) end
        local out = {}
        for i = 1, dim do
            local val = node_number(E.subs(rhs_exprs[i], map))
            if val == nil or val ~= val or math.abs(val) == math.huge then
                error("ode.ivp: RHS is not a finite real number")
            end
            out[i] = val
        end
        return out
    end
    return evalf
end

-- 用有限差分 Jacobian 的 Newton 法解 F(y)=0 (F(y) 返回残差向量) (F, y0, n, tol, maxit, stats -> y, 是否收敛)
M._iv.newton_solve = function(F, y0, n, tol, maxit, stats)
    local y = {}
    for i = 1, n do y[i] = y0[i] end
    local G = F(y)
    for it = 1, maxit do
        local gnorm = 0
        for i = 1, n do gnorm = math.max(gnorm, math.abs(G[i])) end
        if gnorm <= tol then return y, true end
        local J = {}
        for i = 1, n do J[i] = {} end
        local Gj = {}
        for j = 1, n do
            local h = 1e-7 * (1 + math.abs(y[j]))
            local yp = {}
            for i = 1, n do yp[i] = y[i] end
            yp[j] = yp[j] + h
            local Gp = F(yp)
            for i = 1, n do J[i][j] = (Gp[i] - G[i]) / h end
        end
        stats.jac = stats.jac + 1
        local neg = {}
        for i = 1, n do neg[i] = -G[i] end
        local d = M._iv.lin_solve(J, neg, n)
        if d == nil then return y, false end
        local dnorm = 0
        for i = 1, n do
            y[i] = y[i] + d[i]
            dnorm = math.max(dnorm, math.abs(d[i]))
        end
        G = F(y)
        if dnorm <= tol then return y, true end
    end
    return y, false
end

-- Cash-Karp 5(4) 嵌入对系数
M._iv.CK = {
    a2 = { 1 / 5 }, a3 = { 3 / 40, 9 / 40 },
    a4 = { 3 / 10, -9 / 10, 6 / 5 },
    a5 = { -11 / 54, 5 / 2, -70 / 27, 35 / 27 },
    a6 = { 1631 / 55296, 175 / 512, 575 / 13824, 44275 / 110592, 253 / 4096 },
    c = { 0, 1 / 5, 3 / 10, 3 / 5, 1, 7 / 8 },
    b = { 37 / 378, 0, 250 / 621, 125 / 594, 0, 512 / 1771 },
    bh = { 2825 / 27648, 0, 18575 / 48384, 13525 / 55296, 277 / 14336, 1 / 4 },
}
-- Dormand-Prince 5(4) 系数 (grk4t 代理)
M._iv.DP = {
    c = { 0, 1 / 5, 3 / 10, 4 / 5, 8 / 9, 1, 1 },
    a21 = 1 / 5,
    a31 = 3 / 40, a32 = 9 / 40,
    a41 = 44 / 45, a42 = -56 / 15, a43 = 32 / 9,
    a51 = 19372 / 6561, a52 = -25360 / 2187, a53 = 64448 / 6561, a54 = -212 / 729,
    a61 = 9017 / 3168, a62 = -355 / 33, a63 = 46732 / 5247, a64 = 49 / 176, a65 = -5103 / 18656,
    a71 = 35 / 384, a73 = 500 / 1113, a74 = 125 / 192, a75 = -2187 / 6784, a76 = 11 / 84,
    e = {
        35 / 384 - 5179 / 57600, 0, 500 / 1113 - 7571 / 16695, 125 / 192 - 393 / 640,
        -2187 / 6784 + 92097 / 339200, 11 / 84 - 187 / 2100, -1 / 40,
    },
}

-- Runge-Kutta 阶段状态组合: y + h * sum(coeffs[j]*ks[j]) (y, h, coeffs, ks -> 数组)
M._iv.stage_comb = function(y, h, coeffs, ks)
    local out = {}
    local n = #y
    for i = 1, n do
        local s = 0
        for j = 1, #coeffs do
            if coeffs[j] ~= 0 then s = s + coeffs[j] * ks[j][i] end
        end
        out[i] = y[i] + h * s
    end
    return out
end

-- Cash-Karp 5(4) 嵌入对单步: 返回 5 阶解 ynew 与误差估计 err (evalf, t, y, h -> ynew, err)
M._iv.cash_karp_step = function(evalf, t, y, h)
    local n, ks = #y, {}
    ks[1] = evalf(t, y)
    ks[2] = evalf(t + M._iv.CK.c[2] * h, M._iv.stage_comb(y, h, M._iv.CK.a2, ks))
    ks[3] = evalf(t + M._iv.CK.c[3] * h, M._iv.stage_comb(y, h, M._iv.CK.a3, ks))
    ks[4] = evalf(t + M._iv.CK.c[4] * h, M._iv.stage_comb(y, h, M._iv.CK.a4, ks))
    ks[5] = evalf(t + M._iv.CK.c[5] * h, M._iv.stage_comb(y, h, M._iv.CK.a5, ks))
    ks[6] = evalf(t + M._iv.CK.c[6] * h, M._iv.stage_comb(y, h, M._iv.CK.a6, ks))
    local ynew, err = {}, {}
    for i = 1, n do
        local s, e = 0, 0
        for j = 1, 6 do
            s = s + M._iv.CK.b[j] * ks[j][i]
            e = e + (M._iv.CK.b[j] - M._iv.CK.bh[j]) * ks[j][i]
        end
        ynew[i] = y[i] + h * s
        err[i] = h * e
    end
    return ynew, err
end

-- Dormand-Prince 5(4) 单步 (grk4t 代理): 6 阶段推进 + 第 7 级误差估计 (evalf, t, y, h -> ynew, err)
M._iv.dormand_prince_step = function(evalf, t, y, h)
    local n, ks = #y, {}
    ks[1] = evalf(t, y)
    ks[2] = evalf(t + M._iv.DP.c[2] * h, M._iv.stage_comb(y, h, { M._iv.DP.a21 }, ks))
    ks[3] = evalf(t + M._iv.DP.c[3] * h, M._iv.stage_comb(y, h, { M._iv.DP.a31, M._iv.DP.a32 }, ks))
    ks[4] = evalf(t + M._iv.DP.c[4] * h, M._iv.stage_comb(y, h, { M._iv.DP.a41, M._iv.DP.a42, M._iv.DP.a43 }, ks))
    ks[5] = evalf(t + M._iv.DP.c[5] * h, M._iv.stage_comb(y, h, { M._iv.DP.a51, M._iv.DP.a52, M._iv.DP.a53, M._iv.DP.a54 }, ks))
    ks[6] = evalf(t + M._iv.DP.c[6] * h, M._iv.stage_comb(y, h, { M._iv.DP.a61, M._iv.DP.a62, M._iv.DP.a63, M._iv.DP.a64, M._iv.DP.a65 }, ks))
    local ynew = {}
    for i = 1, n do
        local s = 0
        for j = 1, 6 do
            local aj = ({ M._iv.DP.a71, 0, M._iv.DP.a73, M._iv.DP.a74, M._iv.DP.a75, M._iv.DP.a76 })[j]
            s = s + aj * ks[j][i]
        end
        ynew[i] = y[i] + h * s
    end
    local k7 = evalf(t + h, ynew)
    ks[7] = k7
    local err = {}
    for i = 1, n do
        local e = 0
        for j = 1, 7 do e = e + M._iv.DP.e[j] * ks[j][i] end
        err[i] = h * e
    end
    return ynew, err
end

-- 隐式 Euler(theta=1) / 梯形(theta=1/2) 单步: Newton 解 y_{n+1} = y_n + h(theta f(t+h,y_{n+1}) + (1-theta) f(t,y_n)) (evalf, t, y, h, theta, tol, maxit, stats, f0 -> ynew, ok, fbase)
M._iv.implicit_step = function(evalf, t, y, h, theta, tol, maxit, stats, f0)
    local n = #y
    local fbase = f0 or evalf(t, y)
    local base = {}
    for i = 1, n do base[i] = y[i] + h * (1 - theta) * fbase[i] end
    -- 隐式方程的残差 z - base - h*theta*f(t+h,z) (z 数组 -> 数组)
    local function resid(z)
        local fz = evalf(t + h, z)
        local out = {}
        for i = 1, n do out[i] = z[i] - base[i] - h * theta * fz[i] end
        return out
    end
    local ynew, ok = M._iv.newton_solve(resid, y, n, tol, maxit, stats)
    return ynew, ok, fbase
end

-- SDIRK2 单步 (Alexander, L-稳定, 2 阶), 两个阶段各用 Newton 求解 (evalf, t, y, h, tol, maxit, stats -> ynew, ok)
M._iv.sdirk2_step = function(evalf, t, y, h, tol, maxit, stats)
    local n = #y
    local g = 1 - 1 / math.sqrt(2)
    local a21 = 1 - g
    -- 求解 SDIRK 一个阶段的非线性方程 k = f(t+c*h, base + h*g*k) (c number, base 数组, k0 初值 -> k, ok)
    local function solve_stage(c, base, k0)
        -- 阶段方程残差 k - f(t+c*h, base+h*g*k) (k 数组 -> 数组)
        local function resid(k)
            local state = {}
            for i = 1, n do state[i] = base[i] + h * g * k[i] end
            local fv = evalf(t + c * h, state)
            local out = {}
            for i = 1, n do out[i] = k[i] - fv[i] end
            return out
        end
        local k, ok = M._iv.newton_solve(resid, k0, n, tol, maxit, stats)
        return k, ok
    end
    local k1s, ok1 = solve_stage(g, y, evalf(t, y))
    if not ok1 then return nil, false end
    local base2 = {}
    for i = 1, n do base2[i] = y[i] + h * a21 * k1s[i] end
    local k2s, ok2 = solve_stage(1, base2, k1s)
    if not ok2 then return nil, false end
    local ynew = {}
    for i = 1, n do ynew[i] = y[i] + h * ((1 - g) * k1s[i] + g * k2s[i]) end
    return ynew, true
end

-- SDIRK4 代理: SDIRK2 走一步与两步加倍步长做 Richardson 外推 (阶 3), 同时给出误差估计 (evalf, t, y, h, tol, maxit, stats -> yext, err, ok)
M._iv.sdirk4_step = function(evalf, t, y, h, tol, maxit, stats)
    local yfull, ok1 = M._iv.sdirk2_step(evalf, t, y, h, tol, maxit, stats)
    if not ok1 then return nil, nil, false end
    local yhalf, ok2 = M._iv.sdirk2_step(evalf, t, y, h / 2, tol, maxit, stats)
    if not ok2 then return nil, nil, false end
    local yhalf2, ok3 = M._iv.sdirk2_step(evalf, t + h / 2, yhalf, h / 2, tol, maxit, stats)
    if not ok3 then return nil, nil, false end
    local n = #y
    local yext, err = {}, {}
    for i = 1, n do
        yext[i] = (4 * yhalf2[i] - yfull[i]) / 3
        err[i] = (yhalf2[i] - yfull[i]) / 3
    end
    return yext, err, true
end

-- 数值方法求解一阶常微分方程组初值问题 y' = f(t, y).
-- @param rhs_vector table 右端向量节点 vector(f1,...,fn)
-- @param vars table 变量名列表 {t, y1, ..., yn}
-- @param opts table 选项: method (euler/rk4/cash_karp/implicit_euler/trapezoidal/sdirk4/grk4t, 默认 rk4),
--        initial_time, initial_state(vector), times, step, atol, rtol, max_steps, max_newton, min_step, max_step, safety, conditions
-- @return table ivp(stop(...), samples(...), last(...), accepted_steps, rejected_steps, rhs_evaluations, ..., status)
function M.ivp(rhs_vector, vars, opts)
    opts = opts_tbl(opts)
    if not (type(rhs_vector) == "table" and rhs_vector.k == "vector") then
        error("ode.ivp: RHS must be a vector")
    end
    local rhs_items = rhs_vector.items
    local n = #rhs_items
    local varlist = M._iv.list_from(vars, "vars")
    if #varlist ~= n + 1 then
        error("ode.ivp: ODE state, RHS and variable dimensions must match")
    end
    local tname = varname(varlist[1])
    local ynames = {}
    for i = 1, n do ynames[i] = varname(varlist[i + 1]) end
    local method = opts.method or "rk4"
    local valid = { euler = true, rk4 = true, cash_karp = true, implicit_euler = true,
        trapezoidal = true, sdirk4 = true, grk4t = true }
    if not valid[method] then error("ode.ivp: unknown ODE method '" .. tostring(method) .. "'") end
    local t0 = M._iv.num_of(opts.initial_time, "initial_time")
    local state_items = M._iv.list_from(opts.initial_state, "initial_state")
    if #state_items ~= n then
        error("ode.ivp: ODE state, RHS and variable dimensions must match")
    end
    local y = {}
    for i = 1, n do y[i] = M._iv.num_of(state_items[i], "initial_state") end
    local time_items
    if opts.times == nil then
        time_items = { t0 + 1 }
    else
        time_items = M._iv.list_from(opts.times, "times")
    end
    local times = {}
    for i = 1, #time_items do times[i] = M._iv.num_of(time_items[i], "times") end
    -- 单调性检查 (允许相等)
    local direction = 0
    local prev = t0
    for i = 1, #times do
        local tv = times[i]
        if tv ~= prev then
            local dir = tv > prev and 1 or -1
            if direction ~= 0 and direction ~= dir then
                error("ode.ivp: sample times must be monotone")
            end
            direction = dir
        end
        prev = tv
    end
    local step = opts.step ~= nil and M._iv.num_of(opts.step, "step") or nil
    local atol = opts.atol ~= nil and M._iv.num_of(opts.atol, "atol") or 1e-10
    local rtol = opts.rtol ~= nil and M._iv.num_of(opts.rtol, "rtol") or 1e-8
    local max_steps = opts.max_steps ~= nil and math.floor(M._iv.num_of(opts.max_steps, "max_steps")) or 100000
    local max_newton = opts.max_newton ~= nil and math.floor(M._iv.num_of(opts.max_newton, "max_newton")) or 10
    local min_step = opts.min_step ~= nil and M._iv.num_of(opts.min_step, "min_step") or 0
    local max_step = opts.max_step ~= nil and M._iv.num_of(opts.max_step, "max_step") or math.huge
    local safety = opts.safety ~= nil and M._iv.num_of(opts.safety, "safety") or 0.9
    if atol < 0 or rtol < 0 then error("ode.ivp: tolerances must be nonnegative") end
    if max_steps < 0 then error("ode.ivp: max_steps must be nonnegative") end

    local rhs_exprs = {}
    for i = 1, n do rhs_exprs[i] = coerce(rhs_items[i]) end
    local stats = { rhs = 0, jac = 0 }
    local evalf = M._iv.make_rhs_counter(rhs_exprs, tname, ynames, stats)

    local accepted, rejected = 0, 0
    local sample_t, sample_y = {}, {}
    local t = t0
    local stop = "complete"
    local last_norm = nil
    local fixed = (method == "euler" or method == "rk4" or method == "implicit_euler" or method == "trapezoidal")
    local adaptive = not fixed

    -- 初始步长
    local h_cur
    if step ~= nil then
        if step <= 0 then error("ode.ivp: step must be positive") end
        h_cur = step
    else
        -- 未给 step 时取采样跨度绝对值的 1/100 作为初始步长 (跨度为 0 时取 1)
        local span = 0
        for i = 1, #times do span = math.max(span, math.abs(times[i] - t0)) end
        if span == 0 then span = 1 end
        h_cur = (adaptive and (span / 100) or (span / 100))
    end
    if h_cur > max_step then h_cur = max_step end

    -- 固定步长单步: euler/rk4/implicit_euler/trapezoidal (tt 时刻, yy 数组, hh -> ynew, ok)
    local function fixed_step(tt, yy, hh)
        if method == "euler" then
            local k1 = evalf(tt, yy)
            return M._iv.vec_axpy(yy, hh, k1), true
        elseif method == "rk4" then
            local k1 = evalf(tt, yy)
            local k2 = evalf(tt + hh / 2, M._iv.vec_axpy(yy, hh / 2, k1))
            local k3 = evalf(tt + hh / 2, M._iv.vec_axpy(yy, hh / 2, k2))
            local k4 = evalf(tt + hh, M._iv.vec_axpy(yy, hh, k3))
            local out = {}
            for i = 1, n do
                out[i] = yy[i] + hh / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i])
            end
            return out, true
        elseif method == "implicit_euler" or method == "trapezoidal" then
            local theta = (method == "implicit_euler") and 1 or 0.5
            local tol = 1e-12 * (1 + (function() local m = 0; for i = 1, n do m = math.max(m, math.abs(yy[i])) end; return m end)())
            local yn, ok, fbase = M._iv.implicit_step(evalf, tt, yy, hh, theta, tol, max_newton, stats, nil)
            return yn, ok
        end
        error("ode.ivp: internal method error")
    end

    -- 自适应步进单步尝试: cash_karp/grk4t/sdirk4 (tt, yy, hh -> ynew, err, ok)
    local function adaptive_attempt(tt, yy, hh)
        if method == "cash_karp" then
            local yn, err = M._iv.cash_karp_step(evalf, tt, yy, hh)
            return yn, err, true
        elseif method == "grk4t" then
            local yn, err = M._iv.dormand_prince_step(evalf, tt, yy, hh)
            return yn, err, true
        else -- sdirk4
            local tol = 1e-12 * (1 + (function() local m = 0; for i = 1, n do m = math.max(m, math.abs(yy[i])) end; return m end)())
            return M._iv.sdirk4_step(evalf, tt, yy, hh, tol, max_newton, stats)
        end
    end

    -- 相对误差比: max_i |err_i| / (atol + rtol*max(|y_i|, |ynew_i|)) (yy, yn, err 数组 -> number)
    local function error_ratio(yy, yn, err)
        local worst = 0
        for i = 1, n do
            local sc = atol + rtol * math.max(math.abs(yy[i]), math.abs(yn[i]))
            local r
            if sc == 0 then
                r = (err[i] == 0) and 0 or math.huge
            else
                r = math.abs(err[i]) / sc
            end
            if r > worst then worst = r end
        end
        return worst
    end

    -- 误差分量的最大绝对值 (err 数组 -> number)
    local function raw_err_norm(err)
        local m = 0
        for i = 1, n do m = math.max(m, math.abs(err[i])) end
        return m
    end

    for idx = 1, #times do
        local target = times[idx]
        if stop ~= "complete" then break end
        if fixed then
            local dir = 1
            if target < t then dir = -1 end
            while (dir > 0 and t < target) or (dir < 0 and t > target) do
                if accepted >= max_steps then stop = "step_limit" break end
                local hh = dir * h_cur
                local remaining = target - t
                -- 末步截断到采样时刻, 避免越过 target
                if math.abs(remaining) <= math.abs(hh) * 1e-12 then
                    hh = 0
                elseif math.abs(hh) > math.abs(remaining) then
                    hh = remaining
                end
                if hh == 0 then
                    t = target
                    break
                end
                local yn, ok = fixed_step(t, y, hh)
                if not ok then
                    stop = (method == "implicit_euler" or method == "trapezoidal") and "newton_limit" or "complete"
                    break
                end
                y = yn
                t = t + hh
                accepted = accepted + 1
                if math.abs(target - t) <= math.abs(h_cur) * 1e-12 then t = target end
            end
        else
            local dir = 1
            if target < t then dir = -1 end
            while (dir > 0 and t < target) or (dir < 0 and t > target) do
                if accepted >= max_steps then stop = "step_limit" break end
                if h_cur <= 1e-15 * (1 + math.abs(t)) then stop = "step_size_limit" break end
                local remaining = target - t
                local hnom = dir * h_cur
                local hh = hnom
                local clipped = false
                -- 步长超过剩余区间时截断到 target, 但用未截断的 hnom 计算下一步长
                if math.abs(hh) >= math.abs(remaining) then
                    hh = remaining
                    clipped = true
                end
                local yn, err, ok = adaptive_attempt(t, y, hh)
                if not ok then
                    stop = "newton_limit"
                    break
                end
                local ratio = error_ratio(y, yn, err)
                -- 误差比 <= 1 接受该步并按方法阶数增减步长 (sdirk4 阶 3 用 1/3, 其余阶 5 用 1/5); 否则拒绝并缩小步长
                if ratio <= 1 then
                    y = yn
                    t = t + hh
                    accepted = accepted + 1
                    last_norm = raw_err_norm(err)
                    if math.abs(target - t) <= math.abs(h_cur) * 1e-12 then t = target end
                    local expo = (method == "sdirk4") and (1 / 3) or (1 / 5)
                    local fac
                    if ratio == 0 then fac = 5 else fac = math.max(0.2, math.min(5, ratio ^ (-expo))) end
                    local base = clipped and hnom or hh
                    h_cur = math.abs(base) * safety * fac
                    if h_cur > max_step then h_cur = max_step end
                    if h_cur < min_step then h_cur = min_step end
                else
                    rejected = rejected + 1
                    local expo = (method == "sdirk4") and (1 / 3) or (1 / 5)
                    local fac = safety * math.max(0.1, math.min(0.5, ratio ^ (-expo)))
                    h_cur = math.abs(hh) * fac
                    if h_cur < min_step then
                        stop = "step_size_limit"
                        break
                    end
                end
            end
        end
        if stop == "complete" then
            -- 记录该输出时刻的样本
            local sy = {}
            for i = 1, n do sy[i] = y[i] end
            sample_t[#sample_t + 1] = target
            sample_y[#sample_y + 1] = sy
        end
    end

    -- 构造 sample(t, vector(...)) 节点 (tv number 时刻, vals 数组 -> 节点)
    local function sample_node(tv, vals)
        local items = {}
        for i = 1, n do items[i] = E.float(vals[i]) end
        return C("sample", E.float(tv), E.vector(table.unpack(items)))
    end
    local sample_nodes = {}
    for i = 1, #sample_t do
        sample_nodes[i] = sample_node(sample_t[i], sample_y[i])
    end
    local last_t, last_y = t, y
    if #sample_t > 0 then
        last_t = sample_t[#sample_t]
        last_y = sample_y[#sample_y]
    end
    local samples_node = C("samples", table.unpack(sample_nodes))
    local norm_node
    if adaptive and last_norm ~= nil then norm_node = E.float(last_norm) else norm_node = E.sym("none") end
    local result = C("ivp",
        C("stop", E.sym(stop)),
        samples_node,
        C("last", sample_node(last_t, last_y)),
        C("accepted_steps", E.num(accepted)),
        C("rejected_steps", E.num(rejected)),
        C("rhs_evaluations", E.num(stats.rhs)),
        C("jacobian_evaluations", E.num(stats.jac)),
        C("time_derivative_evaluations", E.num(0)),
        C("local_error_norm", norm_node),
        C("status", E.sym("0x0000")))
    if opts.conditions == true then
        -- 实变量 t, y_i 以及 RHS 中分母/ln 等条件
        local exprs = { result }
        for i = 1, n do exprs[#exprs + 1] = rhs_exprs[i] end
        result = KOV.wrap(result, opts, KOV.collect_all(exprs, tname, ynames, opts))
    end
    return result
end


return M
