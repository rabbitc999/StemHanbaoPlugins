-- cas.quadrature: 数值积分 / 数值求根 / FFT (double 精度实现)
--
-- 参考语义: reference/LMCAS-main/src/calculus/numeric.cpp, src/numeric/{roots,root_search,fft}.cpp,
--           include/cas/{numeric_quadrature,numeric_root,fft}.hpp, tools/cli_numeric.cpp, tools/cli_sampling.cpp
--
-- ============================ 导出函数 ============================
-- 所有数值结果函数返回 "record"(Lua table, 字段见下, 带 __tostring 元方法)。
--   tostring(rec) / rec.text 得到与参考 CLI 相同格式的文本; M.render(rec) 同义。
--   cli.lua 对非节点返回值直接 tostring, 因此 CLI 包装里 `return Q.quadrature(...)` 即可。
--   record.kind 取值: "quadrature" | "root" | "roots" | "all_real_roots" | "isolation" | "bounded"。
--
-- 1) quadrature(expr, var, opts) -> record(kind="quadrature")
--    expr: 表达式节点/字符串; var: 变量名或 {k="sym"}。
--    opts.method: "trapezoid"|"simpson"|"legendre"|"hermite"|"laguerre"|
--                 "adaptive_simpson"|"gauss_kronrod"|"romberg"|"tanh_sinh"  (默认 "gauss_kronrod")
--      * trapezoid / simpson: opts.panels (默认 16; simpson 需偶数且 >=2)
--      * legendre / hermite / laguerre: opts.order (1..20, 默认 8)
--          legendre: ∫_a^b f(x) dx; hermite: ∫_{-∞}^{∞} e^{-x^2} f(x) dx (忽略 lower/upper);
--          laguerre: ∫_0^{∞} e^{-x} f(x) dx (忽略 lower/upper)
--      * adaptive_simpson / gauss_kronrod: opts.atol, opts.rtol (默认 1e-12/1e-12),
--          opts.max_depth (默认 30); gauss_kronrod 另支持 opts.breakpoints (节点数组, 必须落在 [lower,upper])
--      * romberg / tanh_sinh: opts.atol, opts.rtol, opts.max_levels (默认 12; 必须 >=1)
--      * 公共: opts.lower, opts.upper (节点/字符串/数字; 非 hermite/laguerre 必填, lower>upper 时自动交换并取负),
--          opts.max_evaluations (默认不限), opts.precision (输出有效位数 1..15, 默认 15)
--    record 字段: stop ("complete"|"evaluation_limit"|"depth_limit"|"level_limit"|"roundoff_limit"),
--                 value (double|nil), error (double|nil; 绝对误差估计), evaluations, refinements,
--                 error_kind ("none"|"estimated"|"exact"), method。
--    tostring: quadrature(STOP,value=V,error=E,evaluations=N,refinements=R,error_kind=K)
--    空区间 (lower==upper): value=0, error=0, evaluations=0, error_kind="exact"。
--    参数非法(未知方法/panels 不合法/order 越界/非有限边界/非正 max_levels/breakpoints 越界) -> error()。
--
-- 2) numeric_root(expr, var, opts) -> record(kind="root")
--    opts.method: "bisection" | "newton" | "secant"
--    opts.lower, opts.upper: 括号 (bisection 必填, lower<=upper; newton 可选, 仅用于校验 initial 在括号内)
--    opts.initial (newton 必需, 缺省 0/括号中点), opts.second_initial (secant 必需, 与 initial 不同)
--    opts.derivative: 导数表达式节点/字符串 (newton 可选; 缺省用中心差分)
--    opts.derivative_step: 中心差分步长 h = step*max(1,|x|) (默认 6.055e-6)
--    opts.atol / opts.ftol / opts.residual_tolerance: 残差容差 |f(x)|<=tol (默认 1e-12)
--    opts.step_atol / opts.absolute_step_tolerance: 绝对步长容差 (默认 0)
--    opts.step_rtol / opts.rtol / opts.relative_step_tolerance: 相对步长容差 (默认 0)
--    opts.step_tolerance: "maximum"(默认, max(atol, rtol*|x|)) | "sum_with_unit_scale"(atol+rtol*max(1,|x|))
--    opts.relative_residual: true 时 newton/secant 的残差容差乘以 |f(initial)| (默认 false)
--    opts.minimum_derivative (默认 0): |f'|<该值 -> stop="derivative_limit"
--    opts.minimum_step: 若给定, newton/secant 步长小于它 -> stop="step_size_limit"
--    opts.max_iterations / opts.maximum_iterations (默认 100; 0 表示不迭代)
--    opts.precision (默认 15)
--    record 字段: stop ("residual_tolerance"|"bracket_tolerance"|"step_tolerance"|"iteration_limit"|
--                        "derivative_limit"|"secant_limit"|"roundoff_limit"|"step_size_limit"|"stagnation"),
--                 value, function_value, residual (double|nil), iterations, evaluations,
--                 derivative_evaluations, converged (bool: stop 为 residual_tolerance/bracket_tolerance)。
--    tostring: numeric_root(STOP,value=V,function_value=F,residual=R,iterations=I,evaluations=E,
--                           derivative_evaluations=D,converged=BOOL)   或   numeric_root(STOP,point=none,iterations=0,evaluations=0,derivative_evaluations=0,converged=false)
--
-- 3) numeric_roots(expr, var, opts) -> record
--    多项式 (cas.poly.from_node 可解析, 如 x^3-x, (x^2-2)^2*(x-1); 1/x 等非多项式不走此路径):
--        用 cas.solve.roots 求全部实根 -> kind="roots", complete, roots={{value=double,multiplicity=int},...}
--        tostring: numeric_roots(complete|incomplete,root(V,M),...)
--    恒零多项式(0 / x-x / sin(x)-sin(x)): -> kind="all_real_roots", tostring "all_real_roots"
--    非多项式: 一次 Newton 局部搜索 (opts.initial 默认 0; opts.derivative 可选, 缺省先尝试符号求导,
--        失败再用中心差分 derivative_step=1e-6), 返回与 numeric_root 相同的 kind="root" record。
--    opts.maximum_roots / opts.max_roots: 截断根个数 (0 -> 空且 incomplete; 截断时 complete=false)
--    其余控制量同 numeric_root。
--
-- 4) isolate_roots(expr, var, opts) -> record(kind="isolation")
--    opts.lower, opts.upper (必填, lower<=upper); opts.min_width (默认 1e-9, 必须 >0);
--    opts.max_depth (默认 32); opts.max_intervals (可选, 限制被检查的单元数)
--    record 字段: complete (bool), intervals={{lower=double, upper=double, unique=bool},...}, conditions=nil
--    tostring: root_isolation(complete|incomplete,interval(LO,HI,unique|unresolved),...)
--    多项式走精确根路径(唯一单点区间); 其余用区间算术包络 + 导数符号单调性判定 + 二分细分。
--    未判定单元保留为 unresolved; complete 要求所有区间均 unique。
--
-- 5) search_roots(expr, var, opts) -> record(kind="bounded")
--    先 isolate_roots, 再对 unique 区间做二分/采样求根 (控制量同 numeric_root: atol/ftol, step_atol, step_rtol,
--    minimum_derivative, derivative_step, max_iterations, maximum_roots/max_roots; max_roots=0 -> 整区间 unresolved)。
--    符号/单调性针对零集化约后的 target (如 (exp(x)-2)^2 -> exp(x)-2), roots 的 function_value/residual 用原表达式求值。
--    record 字段: complete, roots={{value, function_value, residual},...}, unresolved={interval,...}
--    tostring: bounded_roots(complete|incomplete,root(V,function_value=F,residual=R),...,interval(LO,HI,unique|unresolved),...)
--
-- 6) fft(vector, opts) / inverse_fft(vector, opts) -> 节点 vector(complex(re,im),...)
--    vector: vector 节点或 Lua 数组; 每项可为实数/复数(complex(a,b) / 含 I 的表达式)。
--    正向: X[k]=sum_j x[j] exp(-2*pi*i*j*k/N); 逆向: exp(+...) 并乘 1/N。
--    opts.algorithm: "auto"(默认, 任意长度: 2 的幂用 radix-2, 否则 Bluestein) | "radix4"(要求 N 为 4 的幂)
--    opts.precision: 1..15 (默认 15) 有效位数; 输出分量平方和尺度下 |v| <= 5*10^(-prec)*max|分量| 的舍入噪声置 0。
--    输出恒为 vector(complex(re,im),...), 每个分量是 E.float 节点。
--
-- 7) fft_pad(vector) -> 节点 vector(complex(re,im),...)
--    零填充到不小于 N 的最小 4 的幂 (1,4,16,64,...); 实分量按 15 位有效数字输出。
--
-- 8) render(rec) -> string (即 rec.text)
--
-- 错误约定: 输入非法(未知方法/维度不符/非有限值/域错误如 1/0、ln(-1)) 抛 Lua error。
-- 已知限制: double 精度 (~15-16 位); 没有任意精度 Decimal; gauss_kronrod 误差估计为 |K15-G7| (未含 QUADPACK 的
--   resasc 修正); isolate/search 的 "unique" 由区间算术包络+浮点单调性给出, 是实用判据而非机器可验证证明;
--   极靠近的重根/簇根依赖 cas.solve.roots (如 x*(x-1e-30) 的数值路径只返回 0); 端点恰为根的超越式在 double
--   舍入下可能落在括号外 (如十进制字面量 3.14159... 上的 sin); 核心 E.parse 会把 (x-1)/(x-1) 先化简为 1,
--   因而无法保留其 x=1 的可去间断点。

local E = require("cas.expr")
local R = require("cas.numbers").R
local BI = require("cas.numbers").I
local numeric = require("cas.numeric")

local M = {}

local PI = math.pi
local HUGE = math.huge

------------------------------------------------------------------------------
-- 通用小工具
------------------------------------------------------------------------------

-- 判断值是否为表达式节点（x -> bool）
local function is_node(x)
    return type(x) == "table" and type(x.k) == "string"
end

-- 把字符串解析成表达式节点, 节点原样返回
-- @param e 表达式节点或字符串
-- @param who 调用方名称, 用于错误信息前缀
-- @return 表达式节点 (table)
local function coerce_expr(e, who)
    if type(e) == "string" then return E.parse(e) end
    if is_node(e) then return e end
    error(who .. ": expected an expression node or string, got " .. type(e), 3)
end

-- 提取变量名
-- @param v 变量名字符串或 {k="sym"} 符号节点
-- @param who 调用方名称, 用于错误信息前缀
-- @return 变量名字符串
local function varname(v, who)
    if type(v) == "string" then return v end
    if type(v) == "table" and v.k == "sym" then return v.name end
    error((who or "quadrature") .. ": variable must be a symbol node or a string", 3)
end

-- 把数字/字符串/节点统一转成 double (字符串先解析, 节点按 num/float/数值求值)
-- @param v 数字、字符串或表达式节点
-- @param who 调用方名称, 用于错误信息前缀
-- @return double 数值
local function to_num(v, who)
    if type(v) == "number" then return v end
    if type(v) == "string" then v = E.parse(v) end
    if is_node(v) then
        if v.k == "num" then return R.to_number(v.r) end
        if v.k == "float" then return v.v end
        return numeric.evaluate_number(v)
    end
    error((who or "quadrature") .. ": expected a numeric value", 3)
end

-- 读取整数型选项, 缺省用 default; 非整数 (含小数/NaN) 直接报错
-- @param v 原始选项值 (nil/number/string/node)
-- @param default 缺省值
-- @param who 调用方名称, 用于错误信息前缀
-- @return 整数值 (number)
local function intopt(v, default, who)
    if v == nil then return default end
    if type(v) == "string" then v = tonumber(v) end
    if is_node(v) then v = to_num(v, who) end
    if type(v) ~= "number" or v ~= math.floor(v) then
        error((who or "quadrature") .. ": expected an integer, got " .. tostring(v), 3)
    end
    return math.tointeger(v) or v
end

-- 按键名列表依次查找数值选项, 返回首个出现的值; 值为 NaN 视为非法
-- @param opts 选项表
-- @param keys 候选键名数组 (按优先级从高到低)
-- @param default 全部缺省时的返回值
-- @param who 调用方名称, 用于错误信息前缀
-- @return double 选项值或 default
local function numopt(opts, keys, default, who)
    for i = 1, #keys do
        local v = opts[keys[i]]
        if v ~= nil then
            local n = to_num(v, keys[i])
            if n ~= n then error((who or "quadrature") .. ": " .. keys[i] .. " is NaN", 3) end
            return n
        end
    end
    return default
end

-- 按有效位数把数值格式化成 CLI 文本; 0、整数、inf、nan 有专门写法
-- @param v 待格式化的数值 (double)
-- @param prec 有效位数 (1..15, 缺省 15)
-- @return string 文本
local function fmt_num(v, prec)
    prec = prec or 15
    if v ~= v then return "nan" end
    if v == HUGE then return "infinity(1)" end
    if v == -HUGE then return "infinity(-1)" end
    if v == 0 then return "0" end
    if v == math.floor(v) and math.abs(v) < 1e15 then
        return string.format("%d", math.floor(v))
    end
    return string.format("%." .. prec .. "g", v)
end

-- 按有效位数对数值做舍入; 非有限值与 0 原样返回, 舍入成 0 时返回 0.0
-- @param v 数值 (double)
-- @param prec 有效位数
-- @return double 舍入后的值
local function round_sig(v, prec)
    if v ~= v or v == HUGE or v == -HUGE or v == 0 then return v end
    local r = tonumber(string.format("%." .. prec .. "g", v))
    if r == nil then return v end
    if r == 0 then return 0.0 end
    return r
end

-- 构造数值结果 record: 写入 kind 与 text 字段, 并挂上 __tostring 元方法
-- @param kind 结果类别字符串
-- @param text CLI 风格的文本表示
-- @param fields 结果字段表 (可为 nil)
-- @return table record (可直接 tostring)
local function record(kind, text, fields)
    fields = fields or {}
    fields.kind = kind
    fields.text = text
    setmetatable(fields, { __tostring = function(self) return self.text end })
    return fields
end

-- 取 record 的文本表示; 不是带 text 字段的表时退回 tostring
-- @param rec record 或任意值
-- @return string 文本
function M.render(rec)
    if type(rec) == "table" and rec.text then return rec.text end
    return tostring(rec)
end

------------------------------------------------------------------------------
-- double 初等函数 (lupa 的 Lua 5.4 可能缺少 math.sinh/cosh/tanh/expm1/log1p)
------------------------------------------------------------------------------

-- 双曲正弦; 宿主缺 math.sinh 时用 (e^x - e^-x)/2 兜底, |x|>709 直接饱和到 ±inf（x -> double）
local function l_sinh(x)
    if math.sinh then return math.sinh(x) end
    if x > 709 then return HUGE end
    if x < -709 then return -HUGE end
    local e = math.exp(x)
    return (e - 1 / e) * 0.5
end

-- 双曲余弦; 缺失时用偶函数形式 (e^|x| + e^-|x|)/2 兜底（x -> double）
local function l_cosh(x)
    if math.cosh then return math.cosh(x) end
    local ax = math.abs(x)
    if ax > 709.7 then return HUGE end
    local e = math.exp(ax)
    return (e + 1 / e) * 0.5
end

-- 双曲正切; 缺失时用 (e^{2x}-1)/(e^{2x}+1) 兜底, |x|>20 已饱和直接取 ±1（x -> double）
local function l_tanh(x)
    if math.tanh then return math.tanh(x) end
    if x > 20 then return 1.0 end
    if x < -20 then return -1.0 end
    local e = math.exp(2 * x)
    return (e - 1) / (e + 1)
end

-- 反双曲正弦; 缺失时用 ln(x + sqrt(x^2+1)) 兜底, 大参数改走 ln(x)+ln2 避免 x^2 溢出（x -> double）
local function l_asinh(x)
    if math.asinh then return math.asinh(x) end
    local ax = math.abs(x)
    local r
    if ax > 1e150 then r = math.log(ax) + math.log(2) else r = math.log(ax + math.sqrt(ax * ax + 1)) end
    return x < 0 and -r or r
end

-- 反双曲余弦; 缺失时用 ln(x + sqrt(x^2-1)) 兜底（x -> double）
local function l_acosh(x)
    if math.acosh then return math.acosh(x) end
    return math.log(x + math.sqrt(x * x - 1))
end

-- 反双曲正切; 缺失时用 0.5*ln((1+x)/(1-x)) 兜底（x -> double）
local function l_atanh(x)
    if math.atanh then return math.atanh(x) end
    return 0.5 * math.log((1 + x) / (1 - x))
end

-- exp(x)-1; 缺失时小 |x| 改用泰勒展开, 避免 exp(x) 与 1 相减的有效位损失（x -> double）
local function l_expm1(x)
    if math.expm1 then return math.expm1(x) end
    if math.abs(x) < 1e-5 then return x + x * x / 2 + x * x * x / 6 end
    return math.exp(x) - 1
end

-- ln(1+x); 宿主缺 math.log1p 时直接用 math.log(1+x) 兜底（x -> double）
local function l_log1p(x)
    if math.log1p then return math.log1p(x) end
    return math.log(1 + x)
end

------------------------------------------------------------------------------
-- 标量表达式编译器: compile_scalar(expr, var) -> function(x) -> double
------------------------------------------------------------------------------

-- 实数域幂运算 b^ex (与 cas.numeric 的实数语义一致); 负数底数只在指数为整数或最简分数 p/q (q 为奇数) 时有实值
-- @param b 底数 (double)
-- @param ex 指数 (double)
-- @param enode 指数对应的表达式节点 (可为 nil, 用于识别有理指数 p/q 的奇偶)
-- @return double b^ex; 底数为 NaN、0 的负数次幂、负数底数配非有理指数时抛错
local function pow_value(b, ex, enode)
    if b ~= b or ex ~= ex then error("quadrature: NaN in power", 0) end
    if b == 0 then
        if ex < 0 then error("quadrature: division by zero in 0^negative", 0) end
        if ex == 0 then return 1.0 end
        return 0.0
    end
    if b > 0 then
        local v = b ^ ex
        if v ~= v then error("quadrature: power produced NaN", 0) end
        return v
    end
    -- b < 0
    if ex == math.floor(ex) then return b ^ ex end
    if enode and enode.k == "num" then
        local rat = enode.r
        if R.is_int(rat) then return b ^ ex end
        local qint = BI.to_int(R.den(rat))
        local pint = BI.to_int(R.num(rat))
        if qint and qint % 2 == 1 and pint then
            local mag = (-b) ^ (tonumber(string.format("%.17g", ex)))
            -- p/q 的奇偶由 p 决定 (q 为奇数时 b^(p/q) 的符号与 b^p 一致)
            if pint % 2 ~= 0 then return -mag end
            return mag
        end
    end
    error("quadrature: negative base to non-integer power is not real", 0)
end

-- 一元/二元初等函数分派表, 由 build_fn_tables 填充后供 compile_scalar 使用
local FN1, FN2

-- 填充 FN1 (一元) 与 FN2 (二元) 函数表; 各包装函数在定义域外直接抛错
-- @return nil (结果写入模块级 upvalue FN1/FN2)
local function build_fn_tables()
    -- 断言辅助: 条件不成立即抛错（cond, msg -> nil）
    local function need(cond, msg) if not cond then error(msg, 0) end end
    -- FN1: 一元函数表, 键为函数名; 简单函数直接映射, 有定义域限制的包一层 need 检查
    FN1 = {
        exp = math.exp,
        expm1 = l_expm1,
        ln = function(x) need(x > 0, "quadrature: ln argument must be positive"); return math.log(x) end,
        log = function(x) need(x > 0, "quadrature: log argument must be positive"); return math.log(x) end,
        log10 = function(x) need(x > 0, "quadrature: log10 argument must be positive"); return math.log(x) / math.log(10) end,
        log1p = function(x) need(x > -1, "quadrature: log1p argument must be > -1"); return l_log1p(x) end,
        sin = math.sin,
        cos = math.cos,
        tan = math.tan,
        cot = function(x)
            local t = math.tan(x)
            need(t ~= 0, "quadrature: cot is undefined at " .. tostring(x))
            return 1 / t
        end,
        sec = function(x)
            local c = math.cos(x)
            need(c ~= 0, "quadrature: sec is undefined at " .. tostring(x))
            return 1 / c
        end,
        csc = function(x)
            local s = math.sin(x)
            need(s ~= 0, "quadrature: csc is undefined at " .. tostring(x))
            return 1 / s
        end,
        asin = function(x) need(x >= -1 and x <= 1, "quadrature: asin argument out of [-1,1]"); return math.asin(x) end,
        acos = function(x) need(x >= -1 and x <= 1, "quadrature: acos argument out of [-1,1]"); return math.acos(x) end,
        atan = math.atan,
        sinh = l_sinh,
        cosh = l_cosh,
        tanh = l_tanh,
        asinh = l_asinh,
        acosh = function(x) need(x >= 1, "quadrature: acosh argument must be >= 1"); return l_acosh(x) end,
        atanh = function(x) need(x > -1 and x < 1, "quadrature: atanh argument must be in (-1,1)"); return l_atanh(x) end,
        abs = math.abs,
        sign = function(x) return (x > 0 and 1) or (x < 0 and -1) or 0 end,
        floor = math.floor,
        ceil = math.ceil,
        round = function(x) return math.floor(x + 0.5) end,
        sqrt = function(x) need(x >= 0, "quadrature: sqrt of negative number"); return math.sqrt(x) end,
        gamma = numeric.gamma,
        log_gamma = numeric.log_gamma,
        digamma = numeric.digamma,
        erf = numeric.erf,
        erfc = numeric.erfc,
        zeta = numeric.zeta,
        lambert_w = numeric.lambert_w,
        factorial = function(a)
            -- 非负整数直接连乘; 负整数是极点, 其余 (如半整数) 用 Gamma(a+1) 延拓
            if a < 0 or a ~= math.floor(a) then
                if a < 0 and a == math.floor(a) then error("quadrature: factorial pole at " .. tostring(a), 0) end
                return numeric.gamma(a + 1)
            end
            -- 171! 已超出 double 可表示范围
            if a > 170 then return HUGE end
            local r = 1
            for i = 2, a do r = r * i end
            return r
        end,
    }
    -- FN2: 二元函数表 (atan2/beta/binomial/remainder)
    FN2 = {
        atan2 = math.atan,
        beta = function(a, b) return numeric.gamma(a) * numeric.gamma(b) / numeric.gamma(a + b) end,
        binomial = function(a, k)
            if k < 0 or k > a then return 0 end
            -- 整数参数用乘除递推, 避免 Gamma 在大参数下的精度损失; 其余走 Gamma 公式
            if a == math.floor(a) and k == math.floor(k) and a <= 1000 then
                local r = 1
                for i = 1, k do r = r * (a - k + i) / i end
                return r
            end
            return numeric.gamma(a + 1) / (numeric.gamma(k + 1) * numeric.gamma(a - k + 1))
        end,
        remainder = function(a, b)
            if b == 0 then error("quadrature: remainder by zero", 0) end
            return a - math.floor(a / b) * b
        end,
    }
end
-- 模块加载时立即构建, 之后两张表只读
build_fn_tables()

-- 把表达式编译成标量函数 x -> double: 逐节点生成闭包, 未登记的函数回退到代换 + 数值求值
-- @param expr 表达式节点
-- @param v 自变量名
-- @param who 调用方名称, 用于错误信息前缀
-- @return function(x) -> double
local function compile_scalar(expr, v, who)
    who = who or "quadrature"
    -- 递归编译节点 e, 返回其求值闭包 (e -> function(x) -> double)
    local function rec(e)
        local k = e.k
        if k == "num" then
            local val = R.to_number(e.r)
            return function() return val end
        elseif k == "float" then
            local val = e.v
            return function() return val end
        elseif k == "sym" then
            local name = e.name
            if name == v then return function(x) return x end end
            -- 自由符号只认 pi/phi/e 三个数学常量, 其余视为无法求值
            local c
            if name == "pi" then c = PI
            elseif name == "phi" then c = (1 + math.sqrt(5)) / 2
            elseif name == "e" then c = math.exp(1) end
            if c then return function() return c end end
            error(who .. ": cannot evaluate expression with free symbol '" .. tostring(name) .. "'", 0)
        elseif k == "add" then
            local fs = {}
            for i = 1, #e.args do fs[i] = rec(e.args[i]) end
            return function(x)
                local s = 0
                for i = 1, #fs do s = s + fs[i](x) end
                return s
            end
        elseif k == "mul" then
            local fs = {}
            for i = 1, #e.args do fs[i] = rec(e.args[i]) end
            return function(x)
                local p = 1
                for i = 1, #fs do p = p * fs[i](x) end
                return p
            end
        elseif k == "pow" then
            local fb, fe = rec(e.b), rec(e.e)
            local enode = e.e
            return function(x) return pow_value(fb(x), fe(x), enode) end
        elseif k == "call" then
            local name = e.name
            if name == "complex" then
                error(who .. ": complex values are not supported in real numeric routines", 0)
            end
            local args = {}
            for i = 1, #e.args do args[i] = rec(e.args[i]) end
            local n = #args
            if name == "max" or name == "min" then
                local better = (name == "max") and function(a, b) return a > b end or function(a, b) return a < b end
                return function(x)
                    local r = args[1](x)
                    for i = 2, n do
                        local t = args[i](x)
                        if better(t, r) then r = t end
                    end
                    return r
                end
            end
            if n == 1 and FN1[name] then
                local fn, a = FN1[name], args[1]
                return function(x) return fn(a(x)) end
            end
            if n == 2 and name == "log" then
                local a, b = args[1], args[2]
                return function(x)
                    local av, bv = a(x), b(x)
                    if not (av > 0) or not (bv > 0) or bv == 1 then error("quadrature: invalid log base/argument", 0) end
                    return math.log(av) / math.log(bv)
                end
            end
            if n == 2 and FN2[name] then
                local fn, a, b = FN2[name], args[1], args[2]
                return function(x) return fn(a(x), b(x)) end
            end
            -- 未知函数: 回退到代换 + cas.numeric.evaluate_number (代价高, 仅保证正确性)
            local node = e
            return function(x)
                return numeric.evaluate_number(E.subs(node, v, E.float(x)))
            end
        else
            error(who .. ": unsupported expression node kind '" .. tostring(k) .. "'", 0)
        end
    end
    return rec(expr)
end

------------------------------------------------------------------------------
-- Gauss 求积节点/权重 (Golub-Welsch: 三对角 Jacobi 矩阵 + 对称 Jacobi 特征分解)
------------------------------------------------------------------------------

-- 求积规则缓存, 键为 "kind:n" (同一规则在多次调用间复用特征分解结果)
local RULE_CACHE = {}

-- 对称矩阵的 Jacobi 特征分解: 反复用 Givens 旋转消去最大的非对角元
-- @param A n x n 对称矩阵 (1 起始的二维数组, 会被原地改写为对角阵)
-- @param n 矩阵阶数
-- @return d 特征值数组 (长度 n), V 特征向量矩阵 (第 i 列为 d[i] 对应的特征向量)
local function sym_eigen(A, n)
    local V = {}
    for i = 1, n do
        V[i] = {}
        for j = 1, n do V[i][j] = (i == j) and 1 or 0 end
    end
    -- 至多 100 轮完整扫描; 非对角元平方和足够小时提前收敛
    for _ = 1, 100 do
        local off = 0
        for p = 1, n - 1 do
            for q = p + 1, n do off = off + A[p][q] * A[p][q] end
        end
        if off <= 1e-290 then break end
        for p = 1, n - 1 do
            for q = p + 1, n do
                local apq = A[p][q]
                if math.abs(apq) > 1e-300 then
                    local theta = (A[q][q] - A[p][p]) / (2 * apq)
                    -- 取 1/(theta+sign(theta)*sqrt(theta^2+1)) 这一侧的小旋转角, 避免大 theta 时的相消误差
                    local t
                    if theta >= 0 then
                        t = 1 / (theta + math.sqrt(theta * theta + 1))
                    else
                        t = -1 / (-theta + math.sqrt(theta * theta + 1))
                    end
                    local c = 1 / math.sqrt(t * t + 1)
                    local s = t * c
                    -- 依次做列旋转、行旋转, 再对特征向量矩阵 V 做同样的列旋转 (即 A 右乘 Q, V 右乘 Q)
                    for kk = 1, n do
                        local akp, akq = A[kk][p], A[kk][q]
                        A[kk][p] = c * akp - s * akq
                        A[kk][q] = s * akp + c * akq
                    end
                    for kk = 1, n do
                        local apk, aqk = A[p][kk], A[q][kk]
                        A[p][kk] = c * apk - s * aqk
                        A[q][kk] = s * apk + c * aqk
                    end
                    for kk = 1, n do
                        local vkp, vkq = V[kk][p], V[kk][q]
                        V[kk][p] = c * vkp - s * vkq
                        V[kk][q] = s * vkp + c * vkq
                    end
                    A[p][q] = 0
                    A[q][p] = 0
                end
            end
        end
    end
    local d = {}
    for i = 1, n do d[i] = A[i][i] end
    return d, V
end

-- 生成 Gauss 求积规则 (节点与权重), 首次计算后写入 RULE_CACHE
-- @param kind "legendre" | "hermite" | "laguerre"
-- @param n 阶数 (1..20)
-- @return table { nodes = {double...}, weights = {double...} }, 按节点升序
local function gauss_rule(kind, n)
    local key = kind .. ":" .. n
    local cached = RULE_CACHE[key]
    if cached then return cached end
    -- Golub-Welsch: 用正交多项式的三项递推系数构造对称三对角 Jacobi 矩阵 A
    local A = {}
    for i = 1, n do
        A[i] = {}
        for j = 1, n do A[i][j] = 0 end
    end
    local mu0
    if kind == "legendre" then
        -- Legendre 递推系数 b_k = k/sqrt(4k^2-1), 权重总和 mu0 = 2
        for k = 1, n - 1 do
            local b = math.sqrt(k * k / (4 * k * k - 1))
            A[k][k + 1] = b
            A[k + 1][k] = b
        end
        mu0 = 2
    elseif kind == "hermite" then
        -- Hermite (权 e^{-x^2}) 递推系数 b_k = sqrt(k/2), mu0 = sqrt(pi)
        for k = 1, n - 1 do
            local b = math.sqrt(k / 2)
            A[k][k + 1] = b
            A[k + 1][k] = b
        end
        mu0 = math.sqrt(PI)
    else -- laguerre
        -- Laguerre (权 e^{-x}) 是对称化后的矩阵: 对角 2k+1, 次对角 1..n-1, mu0 = 1
        for k = 0, n - 1 do A[k + 1][k + 1] = 2 * k + 1 end
        for k = 1, n - 1 do
            A[k][k + 1] = k
            A[k + 1][k] = k
        end
        mu0 = 1
    end
    local d, V = sym_eigen(A, n)
    local nodes, weights = {}, {}
    -- 节点取特征值; 权重 = mu0 * (特征向量首分量)^2
    for i = 1, n do
        nodes[i] = d[i]
        weights[i] = mu0 * V[1][i] * V[1][i]
    end
    -- 特征值顺序不定, 按节点升序重排 (权重同步交换)
    for i = 1, n - 1 do
        for j = i + 1, n do
            if nodes[j] < nodes[i] then
                nodes[i], nodes[j] = nodes[j], nodes[i]
                weights[i], weights[j] = weights[j], weights[i]
            end
        end
    end
    local rule = { nodes = nodes, weights = weights }
    RULE_CACHE[key] = rule
    return rule
end

------------------------------------------------------------------------------
-- quadrature 各方法实现
------------------------------------------------------------------------------

-- 组装 quadrature 结果 record 与 CLI 文本
-- @param stop 停止原因字符串 (complete/evaluation_limit/depth_limit/level_limit/roundoff_limit)
-- @param value 积分值 (double|nil)
-- @param err 绝对误差估计 (double|nil, nil 表示该方法无误差估计)
-- @param evaluations 函数求值次数
-- @param refinements 细分次数
-- @param prec 输出有效位数
-- @param method 方法名
-- @return table record(kind="quadrature")
local function quad_record(stop, value, err, evaluations, refinements, prec, method)
    local error_kind
    -- 无误差估计为 none; 有估计且确实求值过为 estimated; 零开销的空区间情形为 exact
    if err == nil then error_kind = "none"
    elseif evaluations and evaluations > 0 then error_kind = "estimated"
    else error_kind = "exact" end
    local text = "quadrature(" .. stop
        .. ",value=" .. (value ~= nil and fmt_num(value, prec) or "none")
        .. ",error=" .. (err ~= nil and fmt_num(err, prec) or "none")
        .. ",evaluations=" .. tostring(evaluations)
        .. ",refinements=" .. tostring(refinements)
        .. ",error_kind=" .. error_kind .. ")"
    return record("quadrature", text, {
        stop = stop, value = value, error = err, evaluations = evaluations,
        refinements = refinements, error_kind = error_kind, method = method,
    })
end

-- 单个 Simpson 面板的积分近似 (宽度/6)*(f0+4*f1+f2)
-- @param x0, x1 面板左右端点
-- @param f0, f1, f2 左端点、中点、右端点的函数值
-- @return double 面板积分值
local function simpson_panel(x0, x1, f0, f1, f2)
    return (x1 - x0) / 6 * (f0 + 4 * f1 + f2)
end

-- 自适应 Simpson 积分: 每层把区间对半细分, 用 Richardson 校正 (S2-S1)/15 提升精度并估计误差
-- @param f 被积函数 function(x) -> double
-- @param a, b 积分下限与上限 (要求 a < b)
-- @param atol, rtol 绝对容差与相对容差
-- @param max_depth 最大递归深度
-- @param max_evals 函数求值次数上限
-- @return stop 停止原因 (string), value 积分值 (double|nil), err 误差估计 (double|nil), evals 求值次数 (number), refinements 细分次数 (number)
local function run_adaptive_simpson(f, a, b, atol, rtol, max_depth, max_evals)
    local evals, refinements = 0, 0
    local hit_eval, hit_depth, hit_round = false, false, false
    -- 至少要取左中右三个点才能算一个 Simpson 面板
    if max_evals < 3 then return "evaluation_limit", nil, nil, 0, 0 end
    -- 计数包装: 统计真实的函数求值次数
    local function ev(x) evals = evals + 1; return f(x) end
    local fa = ev(a)
    local fm = ev((a + b) / 2)
    local fb = ev(b)
    local S = simpson_panel(a, b, fa, fm, fb)
    -- 递归细分 [x0,x1]: S2 是两半子面板之和, cur 是当前层的估计, 返回 (积分值, 误差) 二元组
    local function rec(x0, x1, f0, f1, f2, cur, depth, tol)
        local m = (x0 + x1) / 2
        local lm = (x0 + m) / 2
        local rm = (m + x1) / 2
        -- 新分割点与端点重合说明已到浮点分辨率, 用当前估计返回并标记舍入极限
        if lm == x0 or lm == m or rm == m or rm == x1 then
            hit_round = true
            return cur, 0.0
        end
        -- 预算不够再取两个新中点: 保留当前估计并标记求值上限
        if evals + 2 > max_evals then
            hit_eval = true
            return cur, 0.0
        end
        local flm = ev(lm)
        local frm = ev(rm)
        local Sl = simpson_panel(x0, m, f0, flm, f1)
        local Sr = simpson_panel(m, x1, f1, frm, f2)
        local S2 = Sl + Sr
        local d = S2 - cur
        -- Richardson 外推: S2 的误差主项与步长 4 次方成正比, 故校正量为 (S2-cur)/15, 同时以 |d|/15 作为误差估计
        local corrected = S2 + d / 15
        local err = math.abs(d) / 15
        -- 深度用尽: 返回校正后的值, 不再细分
        if depth >= max_depth then
            hit_depth = true
            return corrected, err
        end
        -- 误差达标即接受该面板
        if err <= tol then return corrected, err end
        refinements = refinements + 1
        -- 容差对半分给左右两个子区间, 各自继续细分
        local v1, e1 = rec(x0, m, f0, flm, f1, Sl, depth + 1, tol / 2)
        local v2, e2 = rec(m, x1, f1, frm, f2, Sr, depth + 1, tol / 2)
        return v1 + v2, e1 + e2
    end
    -- 初始容差由整段区间的 Simpson 估计定标
    local tol0 = atol + rtol * math.abs(S)
    local val, err = rec(a, b, fa, fm, fb, S, 0, tol0)
    -- 停止原因按严重程度取: 求值上限 > 深度上限 > 舍入极限
    local stop = "complete"
    if hit_eval then stop = "evaluation_limit"
    elseif hit_depth then stop = "depth_limit"
    elseif hit_round then stop = "roundoff_limit" end
    return stop, val, err, evals, refinements
end

-- Gauss-Kronrod 15 点常量 (QUADPACK qk15): GK_X 为 7 个正节点加中点 0, 与 GK_W 一一对应
local GK_X = {
    0.9914553711208126, 0.9491079123427585, 0.8648644233597691, 0.7415311855993945,
    0.5860872354676911, 0.4058451513773972, 0.2077849550078985, 0.0,
}
local GK_W = {
    0.02293532201052922, 0.06309209262997855, 0.1047900103222502, 0.1406532597155259,
    0.1690047266392679, 0.1903505780647854, 0.2044329400752989, 0.2094821410847278,
}
-- 嵌入的 7 点 Gauss 权重 (4 个非负节点, 最后一项对应中点)
local GK_GW = { 0.1294849661688697, 0.2797053914892766, 0.3818300505051189, 0.4179591836734694 }

-- 单个面板上的 15 点 Gauss-Kronrod 积分
-- @param ev 计数包装后的被积函数 function(x) -> double
-- @param a, b 面板左右端点
-- @return resk K15 积分值 (double), err 误差估计 |K15 - G7| (double)
local function gk15(ev, a, b)
    local m = (a + b) / 2
    local half = (b - a) / 2
    local fc = ev(m)
    local resk = GK_W[8] * fc
    local resg = GK_GW[4] * fc
    -- 对称取点: 正负节点成对求值; 偶数下标 j 对应 Gauss 节点 (G7 的节点集合是 K15 节点的子集)
    for j = 1, 7 do
        local absc = half * GK_X[j]
        local fsum = ev(m - absc) + ev(m + absc)
        resk = resk + GK_W[j] * fsum
        if j % 2 == 0 then resg = resg + GK_GW[j / 2] * fsum end
    end
    resk = resk * half
    resg = resg * half
    return resk, math.abs(resk - resg)
end

-- 自适应 Gauss-Kronrod 积分: 面板误差超限就对半细分, 绝对容差按各面板长度比例分摊
-- @param f 被积函数 function(x) -> double
-- @param panels 初始面板列表, 每项为 {lo, hi}
-- @param atol, rtol 绝对容差与相对容差
-- @param max_depth 最大细分深度
-- @param max_evals 函数求值次数上限
-- @return stop 停止原因 (string), value 积分值 (double|nil), err 误差估计 (double|nil), evals 求值次数 (number), refinements 细分次数 (number)
local function run_gauss_kronrod(f, panels, atol, rtol, max_depth, max_evals)
    local evals, refinements = 0, 0
    local hit_eval, hit_depth, hit_round = false, false, false
    -- 计数包装: 统计真实的函数求值次数
    local function ev(x) evals = evals + 1; return f(x) end
    -- 各面板长度之和, 用于按长度比例分摊绝对容差
    local total_width = 0
    for i = 1, #panels do total_width = total_width + (panels[i][2] - panels[i][1]) end
    -- 递归计算单个面板 [a,b]: 误差 = |K15-G7|, 返回 (积分值, 误差); 预算不足时返回 nil 表示放弃
    local function refine(a, b, depth, atol_share)
        -- 一次 gk15 固定需要 15 次求值, 预算不足就放弃本面板
        if evals + 15 > max_evals then hit_eval = true; return nil, nil end
        local I, E = gk15(ev, a, b)
        if E <= atol_share + rtol * math.abs(I) then return I, E end
        if depth >= max_depth then hit_depth = true; return I, E end
        local m = (a + b) / 2
        if m == a or m == b then hit_round = true; return I, E end
        -- 左右两半各分一半绝对容差
        local I1, E1 = refine(a, m, depth + 1, atol_share / 2)
        if I1 == nil then return I, E end
        local I2, E2 = refine(m, b, depth + 1, atol_share / 2)
        if I2 == nil then return I, E end
        refinements = refinements + 1
        return I1 + I2, E1 + E2
    end
    local value, err = 0.0, 0.0
    local any = false
    for i = 1, #panels do
        local a, b = panels[i][1], panels[i][2]
        -- 本面板的绝对容差份额 (按长度占比); 总宽度为 0 时退化为整体 atol, 避免除以 0
        local share = atol * ((b - a) / (total_width ~= 0 and total_width or 1))
        local I, E = refine(a, b, 0, share)
        if I ~= nil then
            any = true
            value = value + I
            err = err + E
        end
    end
    -- 所有面板都没能算出来: 没有可用的积分值
    if not any then return "evaluation_limit", nil, nil, evals, refinements end
    -- 停止原因按严重程度取: 求值上限 > 深度上限 > 舍入极限
    local stop = "complete"
    if hit_eval then stop = "evaluation_limit"
    elseif hit_depth then stop = "depth_limit"
    elseif hit_round then stop = "roundoff_limit" end
    return stop, value, err, evals, refinements
end

-- Romberg 积分: 逐层把步长减半, 每层用上一层的节点做 Richardson 外推, 以相邻层最优值之差估计误差
-- @param f 被积函数 function(x) -> double
-- @param a, b 积分下限与上限 (要求 a < b)
-- @param atol, rtol 绝对容差与相对容差
-- @param max_levels 最大外推层数 (>=1)
-- @param max_evals 函数求值次数上限
-- @return stop 停止原因 (string), value 积分值 (double|nil), err 误差估计 (double|nil), evals 求值次数 (number), refinements 层数 (number)
local function run_romberg(f, a, b, atol, rtol, max_levels, max_evals)
    local evals = 0
    -- 计数包装: 统计真实的函数求值次数 (x -> double)
    local function ev(x) evals = evals + 1; return f(x) end
    if max_evals < 2 then return "evaluation_limit", nil, nil, 0, 0 end
    local fa, fb = ev(a), ev(b)
    -- 第 0 层: 整段区间上的梯形公式, row_prev 是上一层的外推表 (逐列精度递增)
    local row_prev = { (b - a) * 0.5 * (fa + fb) }
    if max_levels == 1 then
        return "level_limit", row_prev[1], nil, evals, 0
    end
    local value, err = row_prev[1], nil
    for level = 1, max_levels - 1 do
        -- 第 level 层步长 h, 只需补算新增的 n_new 个奇数分点
        local n_new = 2 ^ (level - 1)
        local h = (b - a) / (2 ^ level)
        if evals + n_new > max_evals then
            return "evaluation_limit", value, err, evals, level - 1
        end
        local s = 0
        for i = 1, n_new do s = s + ev(a + (2 * i - 1) * h) end
        -- 复用上一层全部节点: 新梯形值 = 旧值的一半 + 新增奇数分点之和 * h
        local T = 0.5 * row_prev[1] + h * s
        local row = { T }
        -- 逐列 Richardson 外推: 步长比 2 对应消去项因子 4^(j-1), 列号越大精度越高
        for j = 2, level + 1 do
            row[j] = row[j - 1] + (row[j - 1] - row_prev[j - 1]) / (4 ^ (j - 1) - 1)
        end
        -- 本层最优值取最高阶列, 误差用它与上一层最高阶列之差估计
        local best = row[level + 1]
        err = math.abs(best - row_prev[level])
        value = best
        if err <= atol + rtol * math.abs(best) then
            return "complete", best, err, evals, level
        end
        if level == max_levels - 1 then
            return "level_limit", best, err, evals, level
        end
        row_prev = row
    end
    return "level_limit", value, err, evals, max_levels - 1
end

-- tanh-sinh 变换的积分区间截断: |t| 限制在 TS_TMAX 内, 再大时权重在 double 下已可忽略
local TS_TMAX = 4.5
-- tanh-sinh (双指数) 积分: 变量替换 x = mid + half*tanh(pi/2*sinh(t)), 逐层把步长 h 减半并复用旧节点
-- @param f 被积函数 function(x) -> double
-- @param a, b 积分下限与上限 (要求 a < b)
-- @param atol, rtol 绝对容差与相对容差
-- @param max_levels 最大层数 (>=1)
-- @param max_evals 函数求值次数上限
-- @return stop 停止原因 (string), value 积分值 (double|nil), err 误差估计 (double|nil), evals 求值次数 (number), refinements 层数 (number)
local function run_tanh_sinh(f, a, b, atol, rtol, max_levels, max_evals)
    local evals = 0
    -- 计数包装: 统计真实的函数求值次数 (x -> double)
    local function ev(x) evals = evals + 1; return f(x) end
    local mid, half = (a + b) / 2, (b - a) / 2
    local halfpi = PI / 2
    local total = 0.0
    local prev_total, prev_err = nil, nil
    for level = 0, max_levels - 1 do
        local h = 2 ^ (-level)
        -- 节点数随 h 减半而翻倍, 使 t 始终覆盖 [-TS_TMAX, TS_TMAX]
        local K = math.ceil(TS_TMAX / h)
        local newpart = 0.0
        local budget_hit = false
        -- 第 0 层算全部节点; 之后各层只补算新出现的奇数 k 节点 (偶数节点已由上一层算过)
        for k = -K, K do
            if level == 0 or (k % 2 ~= 0) then
                local t = k * h
                local s = halfpi * l_sinh(t)
                local ch = l_cosh(s)
                if ch < 1e150 and ch > 0 then
                    local x = mid + half * l_tanh(s)
                    -- 权重 = half * (pi/2) * cosh(t) / cosh(s)^2, 即变量替换的雅可比
                    local w = half * halfpi * l_cosh(t) / (ch * ch)
                    -- 端点 x==a 或 x==b 舍入后权重可忽略, 跳过以避免 1/sqrt(1-x) 之类在端点求值出错
                    if w > 0 and x > a and x < b then
                        if evals + 1 > max_evals then budget_hit = true; break end
                        newpart = newpart + h * w * ev(x)
                    end
                end
            end
        end
        -- 预算耗尽: 有上一层的完整结果就回退到它, 一个节点都没算过则视为失败
        if budget_hit then
            if evals == 0 then return "evaluation_limit", nil, nil, 0, 0 end
            return "evaluation_limit", (prev_total or total), prev_err, evals, level
        end
        if level == 0 then
            total = newpart
        else
            -- T(h/2) = 0.5*T(h) + (h/2) * sum_{odd k} g(k*h/2)
            total = 0.5 * total + newpart
        end
        -- 误差 = 与上一层结果之差 (第 0 层没有上一层, 不判收敛)
        if level >= 1 then
            local err = math.abs(total - prev_total)
            if err <= atol + rtol * math.abs(total) then
                return "complete", total, err, evals, level
            end
            prev_err = err
        end
        prev_total = total
    end
    return "level_limit", total, prev_err, evals, max_levels - 1
end

-- 支持的积分方法白名单
local QUAD_METHODS = {
    trapezoid = true, simpson = true, legendre = true, hermite = true, laguerre = true,
    adaptive_simpson = true, gauss_kronrod = true, romberg = true, tanh_sinh = true,
}

-- 数值积分入口: 按 opts.method 分派到固定 Newton-Cotes、Gauss 型或自适应方法
-- @param expr 被积表达式 (节点或字符串)
-- @param var 积分变量名或符号节点
-- @param opts 选项表 (method/lower/upper/panels/order/atol/rtol/max_depth/max_levels/max_evaluations/precision/breakpoints)
-- @return table record(kind="quadrature"), 字段约定见文件头
function M.quadrature(expr, var, opts)
    opts = opts or {}
    local e = coerce_expr(expr, "quadrature")
    local v = varname(var, "quadrature")
    local method = opts.method or "gauss_kronrod"
    if not QUAD_METHODS[method] then
        error("quadrature: unknown method '" .. tostring(method) .. "'", 2)
    end
    -- 输出有效位数钳制到 [1,15]
    local prec = intopt(opts.precision, 15, "quadrature")
    if prec < 1 then prec = 1 elseif prec > 15 then prec = 15 end
    local max_evals = numopt(opts, { "max_evaluations", "maximum_evaluations" }, HUGE, "quadrature")
    if max_evals < 0 then error("quadrature: max_evaluations must be nonnegative", 2) end
    local f = compile_scalar(e, v, "quadrature")

    -- hermite/laguerre 自带指数权函数, 定义域已是整条实轴或半轴, 不读取 lower/upper
    local weighted = (method == "hermite" or method == "laguerre")
    local a, b = nil, nil
    if not weighted then
        if opts.lower == nil or opts.upper == nil then
            error("quadrature: method '" .. method .. "' requires opts.lower and opts.upper", 2)
        end
        a = to_num(opts.lower, "quadrature lower")
        b = to_num(opts.upper, "quadrature upper")
        if a ~= a or b ~= b or a == HUGE or a == -HUGE or b == HUGE or b == -HUGE then
            error("quadrature: bounds must be finite real numbers", 2)
        end
    end

    -- 固定 Newton-Cotes 规则
    if method == "trapezoid" or method == "simpson" then
        local panels = intopt(opts.panels, 16, "quadrature")
        if method == "trapezoid" then
            if panels < 1 then error("quadrature: trapezoid requires panels >= 1", 2) end
        else
            if panels < 2 or panels % 2 ~= 0 then
                error("quadrature: simpson requires an even panels >= 2", 2)
            end
        end
        -- 空区间直接给出精确的 0, 不消耗任何求值
        if a == b then return quad_record("complete", 0.0, 0.0, 0, 0, prec, method) end
        -- 面板法固定需要 panels+1 个求值点
        if panels + 1 > max_evals then return quad_record("evaluation_limit", nil, nil, 0, 0, prec, method) end
        -- 统一按 a<b 计算, 反向区间在最后对结果取负
        local reverse = false
        if a > b then a, b = b, a; reverse = true end
        local neg = reverse and -1 or 1
        local h = (b - a) / panels
        local fa = f(a)
        local fb = f(b)
        if method == "trapezoid" then
            -- 梯形公式: 端点权重 1/2, 内部等距点权重 1
            local s = 0.5 * (fa + fb)
            for i = 1, panels - 1 do s = s + f(a + i * h) end
            return quad_record("complete", neg * h * s, nil, panels + 1, 0, prec, method)
        end
        -- Simpson 公式: 端点权重 1, 奇数分点权重 4, 偶数分点权重 2
        local s = fa + fb
        for i = 1, panels - 1 do
            local fx = f(a + i * h)
            if i % 2 == 1 then s = s + 4 * fx else s = s + 2 * fx end
        end
        return quad_record("complete", neg * (h / 3) * s, nil, panels + 1, 0, prec, method)
    end

    -- Gauss 型 (Legendre / Hermite / Laguerre)
    if method == "legendre" or method == "hermite" or method == "laguerre" then
        local order = intopt(opts.order, 8, "quadrature")
        if order < 1 or order > 20 then error("quadrature: gaussian order must be in [1,20]", 2) end
        if method == "legendre" and a == b then
            return quad_record("complete", 0.0, 0.0, 0, 0, prec, method)
        end
        -- n 点规则固定需要 n 次求值
        if order > max_evals then return quad_record("evaluation_limit", nil, nil, 0, 0, prec, method) end
        local rule = gauss_rule(method, order)
        local nodes, weights = rule.nodes, rule.weights
        local sum = 0.0
        -- legendre 的节点定义在 [-1,1], 需仿射变换到 [a,b]; hermite/laguerre 自带权函数, 直接在节点上求和
        if method == "legendre" then
            local reverse = false
            if a > b then a, b = b, a; reverse = true end
            local mid, half = (a + b) / 2, (b - a) / 2
            for i = 1, order do sum = sum + weights[i] * f(mid + half * nodes[i]) end
            sum = sum * half
            if reverse then sum = -sum end
        else
            for i = 1, order do sum = sum + weights[i] * f(nodes[i]) end
        end
        return quad_record("complete", sum, nil, order, 0, prec, method)
    end

    -- 自适应类
    local atol = numopt(opts, { "atol", "absolute_tolerance" }, 1e-12, "quadrature")
    local rtol = numopt(opts, { "rtol", "relative_tolerance" }, 1e-12, "quadrature")
    if atol < 0 or rtol < 0 then error("quadrature: tolerances must be nonnegative", 2) end
    if atol == 0 and rtol == 0 then error("quadrature: at least one tolerance must be positive", 2) end

    if method == "gauss_kronrod" then
        local max_depth = intopt(opts.max_depth, 30, "quadrature")
        -- 空区间直接返回精确 0
        if a == b then return quad_record("complete", 0.0, 0.0, 0, 0, prec, method) end
        -- 统一按 a<b 计算; 反向区间在最后对积分值取负
        local reverse = false
        if a > b then a, b = b, a; reverse = true end
        -- 拼装初始面板 (breakpoints)
        local cuts = {}
        if opts.breakpoints ~= nil then
            local bps = opts.breakpoints
            if not (type(bps) == "table") then error("quadrature: breakpoints must be an array", 2) end
            for i = 1, #bps do
                local bp = to_num(bps[i], "quadrature breakpoint")
                if bp ~= bp or bp < a or bp > b then
                    error("quadrature: breakpoint outside [lower,upper]", 2)
                end
                -- 只收集严格落在区间内部的断点: 端点本身就是面板边界
                if bp > a and bp < b then cuts[#cuts + 1] = bp end
            end
            table.sort(cuts)
            -- 排序后去重, 重复断点不会产生零宽面板
            local uniq = {}
            for i = 1, #cuts do
                if #uniq == 0 or cuts[i] ~= uniq[#uniq] then uniq[#uniq + 1] = cuts[i] end
            end
            cuts = uniq
        end
        -- 断点把 [a,b] 切成首尾相接的面板
        local panels = {}
        local prev = a
        for i = 1, #cuts do
            panels[#panels + 1] = { prev, cuts[i] }
            prev = cuts[i]
        end
        panels[#panels + 1] = { prev, b }
        local stop, val, err, evals, refinements = run_gauss_kronrod(f, panels, atol, rtol, max_depth, max_evals)
        -- 反向区间只对积分值取负, 误差估计保持非负
        if val ~= nil and reverse then val = -val end
        return quad_record(stop, val, err, evals, refinements, prec, method)
    end

    -- breakpoints 只为 gauss_kronrod 设计, 其他方法给了直接报错
    if opts.breakpoints ~= nil then
        error("quadrature: breakpoints require gauss_kronrod", 2)
    end

    if method == "adaptive_simpson" then
        local max_depth = intopt(opts.max_depth, 30, "quadrature")
        -- 空区间直接返回精确 0
        if a == b then return quad_record("complete", 0.0, 0.0, 0, 0, prec, method) end
        -- 统一按 a<b 计算; 反向区间在最后对积分值取负
        local reverse = false
        if a > b then a, b = b, a; reverse = true end
        local stop, val, err, evals, refinements = run_adaptive_simpson(f, a, b, atol, rtol, max_depth, max_evals)
        if val ~= nil and reverse then val = -val end
        return quad_record(stop, val, err, evals, refinements, prec, method)
    end

    -- romberg / tanh_sinh
    local max_levels = intopt(opts.max_levels, 12, "quadrature")
    if max_levels < 1 then error("quadrature: max_levels must be >= 1", 2) end
    -- 空区间直接返回精确 0
    if a == b then return quad_record("complete", 0.0, 0.0, 0, 0, prec, method) end
    -- 统一按 a<b 计算; 反向区间在最后对积分值取负
    local reverse = false
    if a > b then a, b = b, a; reverse = true end
    local stop, val, err, evals, refinements
    if method == "romberg" then
        stop, val, err, evals, refinements = run_romberg(f, a, b, atol, rtol, max_levels, max_evals)
    else
        stop, val, err, evals, refinements = run_tanh_sinh(f, a, b, atol, rtol, max_levels, max_evals)
    end
    if val ~= nil and reverse then val = -val end
    return quad_record(stop, val, err, evals, refinements, prec, method)
end

------------------------------------------------------------------------------
-- 求根控制量
------------------------------------------------------------------------------

-- 把求根容差/迭代控制选项解析成统一的控制表, 并校验非负性与取值
-- @param opts 选项表 (各控制量支持多个别名键)
-- @param who 调用方名称, 用于错误信息前缀
-- @return table ctl { ftol, step_atol, step_rtol, min_deriv, deriv_step, max_iter, min_step, policy, rel_resid }
local function parse_root_controls(opts, who)
    who = who or "numeric_root"
    local ctl = {}
    -- 残差容差: residual_tolerance / ftol / atol 三个别名, 取首个给出的
    ctl.ftol = numopt(opts, { "residual_tolerance", "ftol", "atol" }, 1e-12, who)
    ctl.step_atol = numopt(opts, { "absolute_step_tolerance", "step_atol" }, 0, who)
    ctl.step_rtol = numopt(opts, { "relative_step_tolerance", "step_rtol", "rtol" }, 0, who)
    ctl.min_deriv = numopt(opts, { "minimum_derivative", "min_derivative" }, 0, who)
    ctl.deriv_step = numopt(opts, { "derivative_step" }, nil, who)
    ctl.max_iter = intopt(opts.maximum_iterations or opts.max_iterations, 100, who)
    ctl.min_step = numopt(opts, { "minimum_step", "min_step" }, nil, who)
    ctl.policy = opts.step_tolerance or "maximum"
    ctl.rel_resid = opts.relative_residual == true
    if ctl.ftol < 0 then error(who .. ": residual tolerance must be nonnegative", 3) end
    if ctl.step_atol < 0 or ctl.step_rtol < 0 then error(who .. ": step tolerances must be nonnegative", 3) end
    if ctl.min_deriv < 0 then error(who .. ": minimum_derivative must be nonnegative", 3) end
    if ctl.deriv_step ~= nil and not (ctl.deriv_step > 0) then
        error(who .. ": derivative_step must be positive", 3)
    end
    if ctl.min_step ~= nil and ctl.min_step < 0 then
        error(who .. ": minimum_step must be nonnegative", 3)
    end
    if ctl.policy ~= "maximum" and ctl.policy ~= "sum_with_unit_scale" then
        error(who .. ": unknown step_tolerance policy '" .. tostring(ctl.policy) .. "'", 3)
    end
    return ctl
end

-- 位置 x 处的步长容差阈值, 取决于 ctl.policy ("maximum" 取两者较大, "sum_with_unit_scale" 取两者之和)
-- @param ctl 控制表 (parse_root_controls 的返回值)
-- @param x 当前迭代点 (double)
-- @return double 步长容差
local function step_tol_at(ctl, x)
    if ctl.policy == "sum_with_unit_scale" then
        return ctl.step_atol + ctl.step_rtol * math.max(1, math.abs(x))
    end
    return math.max(ctl.step_atol, ctl.step_rtol * math.abs(x))
end

-- 构造求根候选点 { value=x, fv=f(x), res=|f(x)| }（x, fx -> table）
local function point_of(x, fx)
    return { value = x, fv = fx, res = math.abs(fx) }
end

-- 组装 numeric_root 结果 record 与 CLI 文本
-- @param stop 停止原因字符串
-- @param pt 候选点 {value, fv, res}, 可为 nil (没有可用点)
-- @param iterations 迭代次数
-- @param evals 函数求值次数
-- @param devals 导数求值次数
-- @param prec 输出有效位数
-- @return table record(kind="root")
local function root_record(stop, pt, iterations, evals, devals, prec)
    -- 只有残差达标或括号缩够这两类停止才算收敛
    local converged = (stop == "residual_tolerance" or stop == "bracket_tolerance")
    local text = "numeric_root(" .. stop
    local value, fv, res
    if pt then
        value, fv, res = pt.value, pt.fv, pt.res
        text = text .. ",value=" .. fmt_num(value, prec)
            .. ",function_value=" .. fmt_num(fv, prec)
            .. ",residual=" .. fmt_num(res, prec)
    else
        text = text .. ",point=none"
    end
    text = text .. ",iterations=" .. tostring(iterations)
        .. ",evaluations=" .. tostring(evals)
        .. ",derivative_evaluations=" .. tostring(devals)
        .. ",converged=" .. (converged and "true" or "false") .. ")"
    return record("root", text, {
        stop = stop, value = value, function_value = fv, residual = res,
        iterations = iterations, evaluations = evals, derivative_evaluations = devals,
        converged = converged,
    })
end

-- 二分法求根: 要求括号端点异号; 残差达标或区间缩到步长容差的两倍内即停
-- @param feval 目标函数 function(x) -> double
-- @param a, b 初始括号 (a <= b, 且 f(a) 与 f(b) 异号或某端点恰为根)
-- @param ctl 求根控制表
-- @return stop 停止原因 (string), pt 候选点 (table|nil), iterations 迭代次数 (number), evals 求值次数 (number), devals 固定 0
local function run_bisection(feval, a, b, ctl)
    local evals = 0
    -- 计数包装: 统计真实的函数求值次数 (x -> double)
    local function ev(x) evals = evals + 1; return feval(x) end
    local fa = ev(a)
    -- 退化区间 [a,a]: 仅当该点残差达标才算成功, 否则判为停滞
    if a == b then
        if math.abs(fa) <= ctl.ftol then
            return "residual_tolerance", point_of(a, fa), 0, evals, 0
        end
        return "stagnation", nil, 0, evals, 0
    end
    local fb = ev(b)
    -- 端点恰为根时零次迭代直接返回
    if fa == 0 then return "residual_tolerance", point_of(a, fa), 0, evals, 0 end
    if fb == 0 then return "residual_tolerance", point_of(b, fb), 0, evals, 0 end
    -- 端点同号无法保证区间内有根, 视为调用错误
    if (fa > 0) == (fb > 0) then
        error("numeric_root: bisection requires a sign change on [lower,upper]", 3)
    end
    -- 端点残差已在容差内: 零次迭代直接成功
    if math.abs(fa) <= ctl.ftol then return "residual_tolerance", point_of(a, fa), 0, evals, 0 end
    if math.abs(fb) <= ctl.ftol then return "residual_tolerance", point_of(b, fb), 0, evals, 0 end
    -- 记住最近的中点, 迭代耗尽或到舍入极限时用它作为代表点
    local last_m, last_fm = a, fa
    for iter = 1, ctl.max_iter do
        -- 写成 a + (b-a)/2 而不是 (a+b)/2, 避免两端同号大数相加溢出
        local m = a + (b - a) / 2
        -- 中点与端点重合: 区间已到浮点分辨率, 返回上一次的中点
        if m == a or m == b then
            return "roundoff_limit", point_of(last_m, last_fm), iter - 1, evals, 0
        end
        local fm = ev(m)
        last_m, last_fm = m, fm
        if math.abs(fm) <= ctl.ftol then
            return "residual_tolerance", point_of(m, fm), iter, evals, 0
        end
        -- 区间宽度已缩到 2 倍步长容差以内: 认为括号收敛
        if (b - a) <= 2 * step_tol_at(ctl, m) then
            return "bracket_tolerance", point_of(m, fm), iter, evals, 0
        end
        -- 只保留函数值异号的那一半: 与左端异号则根在 [a,m], 否则在 [m,b]
        if (fa > 0) ~= (fm > 0) then
            b, fb = m, fm
        else
            a, fa = m, fm
        end
    end
    return "iteration_limit", point_of(last_m, last_fm), ctl.max_iter, evals, 0
end

-- Newton 法求根: x_{n+1} = x_n - f(x_n)/f'(x_n); 未提供导函数时用中心差分近似
-- @param feval 目标函数 function(x) -> double
-- @param dfun 导函数 function(x) -> double, 为 nil 时改用差分
-- @param x0 初值 (double)
-- @param ctl 求根控制表
-- @param lo, hi 可选括号端点 (仅作接口保留, 本函数内部不参与迭代)
-- @return stop 停止原因 (string), pt 候选点 (table), iterations 迭代次数 (number), evals 求值次数 (number), devals 导数求值次数 (number)
local function run_newton(feval, dfun, x0, ctl, lo, hi)
    local evals, devals = 0, 0
    -- 计数包装: 统计真实的函数求值次数 (x -> double)
    local function ev(x) evals = evals + 1; return feval(x) end
    local hstep = ctl.deriv_step or 6.055e-6
    -- 导数求值: 有解析导数就直接用, 否则做步长随 |x| 缩放的中心差分
    local function deriv(x)
        if dfun then
            devals = devals + 1
            return dfun(x)
        end
        local h = hstep * math.max(1, math.abs(x))
        evals = evals + 2
        return (feval(x + h) - feval(x - h)) / (2 * h)
    end
    local x = x0
    local fx = ev(x)
    -- relative_residual 为真时, 残差容差按初始 |f(x0)| 缩放
    local tol_res = ctl.ftol
    if ctl.rel_resid then tol_res = ctl.ftol * math.abs(fx) end
    local iterations = 0
    -- 每轮开头先检查当前点的残差与迭代次数, 之后才计算新步
    while true do
        if math.abs(fx) <= tol_res then
            return "residual_tolerance", point_of(x, fx), iterations, evals, devals
        end
        if iterations >= ctl.max_iter then
            return "iteration_limit", point_of(x, fx), iterations, evals, devals
        end
        local dfx = deriv(x)
        -- 导数为 NaN, 或绝对值低于 minimum_derivative (含 0): 牛顿步不可用
        if dfx ~= dfx then return "derivative_limit", point_of(x, fx), iterations, evals, devals end
        if math.abs(dfx) < ctl.min_deriv or dfx == 0 then
            return "derivative_limit", point_of(x, fx), iterations, evals, devals
        end
        local step = fx / dfx
        local xnew = x - step
        -- 新点溢出或为 NaN: 以当前点收场并标记舍入极限
        if xnew ~= xnew or xnew == HUGE or xnew == -HUGE then
            return "roundoff_limit", point_of(x, fx), iterations, evals, devals
        end
        iterations = iterations + 1
        local fnew = ev(xnew)
        if math.abs(fnew) <= tol_res then
            return "residual_tolerance", point_of(xnew, fnew), iterations, evals, devals
        end
        -- minimum_step 是用户显式要求的停步阈值, 先于通用步长容差判定
        if ctl.min_step ~= nil and math.abs(step) < ctl.min_step then
            return "step_size_limit", point_of(xnew, fnew), iterations, evals, devals
        end
        -- 步长已不大于步长容差: 认为迭代收敛
        if math.abs(step) <= step_tol_at(ctl, xnew) then
            return "step_tolerance", point_of(xnew, fnew), iterations, evals, devals
        end
        -- 新点与旧点重合: 浮点已无法前进
        if xnew == x then
            return "roundoff_limit", point_of(xnew, fnew), iterations, evals, devals
        end
        x, fx = xnew, fnew
    end
end

-- 割线法求根: 用两点连线的斜率代替导数, 不需要导函数
-- @param feval 目标函数 function(x) -> double
-- @param x0, x1 两个不同初值 (double)
-- @param ctl 求根控制表
-- @return stop 停止原因 (string), pt 候选点 (table), iterations 迭代次数 (number), evals 求值次数 (number), devals 固定 0
local function run_secant(feval, x0, x1, ctl)
    local evals = 0
    -- 计数包装: 统计真实的函数求值次数 (x -> double)
    local function ev(x) evals = evals + 1; return feval(x) end
    local f0 = ev(x0)
    local f1 = ev(x1)
    local tol_res = ctl.ftol
    if ctl.rel_resid then tol_res = ctl.ftol * math.abs(f0) end
    -- 任一初始点已满足残差容差就直接返回
    if math.abs(f0) <= tol_res then return "residual_tolerance", point_of(x0, f0), 0, evals, 0 end
    if math.abs(f1) <= tol_res then return "residual_tolerance", point_of(x1, f1), 0, evals, 0 end
    local xp, fp, xc, fc = x0, f0, x1, f1
    local iterations = 0
    while true do
        if iterations >= ctl.max_iter then
            return "iteration_limit", point_of(xc, fc), iterations, evals, 0
        end
        local denom = fc - fp
        -- 割线斜率的分子为 0 或 NaN: 两点函数值重合, 割线失效
        if denom == 0 or denom ~= denom then
            return "secant_limit", point_of(xc, fc), iterations, evals, 0
        end
        -- 割线步长: 用 (xp,fp) 与 (xc,fc) 的差商代替 1/f'(xc)
        local step = fc * (xc - xp) / denom
        local xnew = xc - step
        -- 新点溢出或为 NaN: 以当前点收场并标记舍入极限
        if xnew ~= xnew or xnew == HUGE or xnew == -HUGE then
            return "roundoff_limit", point_of(xc, fc), iterations, evals, 0
        end
        iterations = iterations + 1
        local fnew = ev(xnew)
        if math.abs(fnew) <= tol_res then
            return "residual_tolerance", point_of(xnew, fnew), iterations, evals, 0
        end
        -- minimum_step 是用户显式要求的停步阈值, 先于通用步长容差判定
        if ctl.min_step ~= nil and math.abs(step) < ctl.min_step then
            return "step_size_limit", point_of(xnew, fnew), iterations, evals, 0
        end
        -- 步长已不大于步长容差: 认为迭代收敛
        if math.abs(step) <= step_tol_at(ctl, xnew) then
            return "step_tolerance", point_of(xnew, fnew), iterations, evals, 0
        end
        -- 新点与旧点之一重合: 浮点已无法前进
        if xnew == xc or xnew == xp then
            return "roundoff_limit", point_of(xnew, fnew), iterations, evals, 0
        end
        -- 滚动窗口: 丢掉更旧的点, 只保留最近两个迭代点
        xp, fp, xc, fc = xc, fc, xnew, fnew
    end
end

-- 解析可选的导数选项: nil 表示未提供, 函数原样返回, 其余按表达式编译成标量函数
-- @param d 导数 (function | 表达式节点 | 字符串 | nil)
-- @param v 自变量名
-- @param who 调用方名称, 用于错误信息前缀
-- @return function(x) -> double | nil
local function compile_derivative_option(d, v, who)
    if d == nil then return nil end
    if type(d) == "function" then return d end
    local node = coerce_expr(d, who)
    return compile_scalar(node, v, who)
end

-- 单根数值求解入口: 按 opts.method 分派到二分法、Newton 法或割线法
-- @param expr 表达式节点或字符串
-- @param var 变量名或符号节点
-- @param opts 选项表 (method/lower/upper/initial/second_initial/derivative 及各类容差控制量)
-- @return table record(kind="root"), 字段约定见文件头
function M.numeric_root(expr, var, opts)
    opts = opts or {}
    local e = coerce_expr(expr, "numeric_root")
    local v = varname(var, "numeric_root")
    local method = opts.method or "bisection"
    -- 输出有效位数钳制到 [1,15]
    local prec = intopt(opts.precision, 15, "numeric_root")
    if prec < 1 then prec = 1 elseif prec > 15 then prec = 15 end
    local ctl = parse_root_controls(opts, "numeric_root")
    local f = compile_scalar(e, v, "numeric_root")

    if method == "bisection" then
        if opts.lower == nil or opts.upper == nil then
            error("numeric_root: bisection requires opts.lower and opts.upper", 2)
        end
        local a = to_num(opts.lower, "lower")
        local b = to_num(opts.upper, "upper")
        -- 括号端点必须是有限实数, 且 bisection 要求 lower <= upper
        if a ~= a or b ~= b or a == HUGE or a == -HUGE or b == HUGE or b == -HUGE then
            error("numeric_root: bounds must be finite real numbers", 2)
        end
        if a > b then error("numeric_root: bisection requires lower <= upper", 2) end
        local stop, pt, iters, evals, devals = run_bisection(f, a, b, ctl)
        return root_record(stop, pt, iters, evals, devals, prec)
    elseif method == "newton" then
        local lo, hi
        if opts.lower ~= nil then lo = to_num(opts.lower, "lower") end
        if opts.upper ~= nil then hi = to_num(opts.upper, "upper") end
        -- 括号是成对的可选参数: 只给一端视为错误
        if (lo ~= nil) ~= (hi ~= nil) then
            error("numeric_root: newton requires both lower and upper or neither", 2)
        end
        if lo and lo > hi then error("numeric_root: requires lower <= upper", 2) end
        -- 初值优先级: 显式 initial > 括号中点 > 0
        local x0
        if opts.initial ~= nil then
            x0 = to_num(opts.initial, "initial")
        elseif lo then
            x0 = (lo + hi) / 2
        else
            x0 = 0
        end
        -- 给了括号就要求初值落在括号内
        if lo and (x0 < lo or x0 > hi) then
            error("numeric_root: Newton initial value outside bracket", 2)
        end
        local dfun = compile_derivative_option(opts.derivative, v, "numeric_root")
        local stop, pt, iters, evals, devals = run_newton(f, dfun, x0, ctl, lo, hi)
        return root_record(stop, pt, iters, evals, devals, prec)
    elseif method == "secant" then
        if opts.initial == nil or opts.second_initial == nil then
            error("numeric_root: secant requires opts.initial and opts.second_initial", 2)
        end
        local x0 = to_num(opts.initial, "initial")
        local x1 = to_num(opts.second_initial, "second_initial")
        -- 两个初始点重合时割线斜率无定义
        if x0 == x1 then error("numeric_root: secant requires two distinct initial values", 2) end
        local stop, pt, iters, evals, devals = run_secant(f, x0, x1, ctl)
        return root_record(stop, pt, iters, evals, devals, prec)
    else
        error("numeric_root: unknown method '" .. tostring(method) .. "'", 2)
    end
end

------------------------------------------------------------------------------
-- 区间算术 (自然区间扩展, 用于 isolate_roots / search_roots 的区间判定)
------------------------------------------------------------------------------

-- 区间扩张的相对/绝对安全余量: 每次基本运算后把区间向外放宽一点, 抵消浮点舍入误差
local IV_REL = 1e-14
local IV_ABS = 1e-290

-- 把区间 [l,h] 向外扩张一个相对+绝对余量, 并钳制到 double 的有限范围内
-- @param l, h 区间下界与上界 (double)
-- @return table {l, h} 或 nil (输入含 NaN)
local function iv_inflate(l, h)
    if l ~= l or h ~= h then return nil end
    local el = math.abs(l) * IV_REL + IV_ABS
    local eh = math.abs(h) * IV_REL + IV_ABS
    l = l - el
    h = h + eh
    if l < -1e308 then l = -1e308 end
    if h > 1e308 then h = 1e308 end
    return { l, h }
end

-- 区间加法 (a, b 为 {l,h} -> {l,h}|nil)
local function iv_add(a, b) return iv_inflate(a[1] + b[1], a[2] + b[2]) end
-- 区间减法 a - b: 下界减 b 的上界, 上界减 b 的下界 (a, b -> {l,h}|nil)
local function iv_sub(a, b) return iv_inflate(a[1] - b[2], a[2] - b[1]) end

-- 区间乘法: 取四个端点乘积的 min 与 max 作为包络 (a, b -> {l,h}|nil)
local function iv_mul(a, b)
    local p1, p2, p3, p4 = a[1] * b[1], a[1] * b[2], a[2] * b[1], a[2] * b[2]
    local l = math.min(p1, p2, p3, p4)
    local h = math.max(p1, p2, p3, p4)
    return iv_inflate(l, h)
end

-- 区间倒数; 区间含 0 (a[1] <= 0 <= a[2]) 时无定义, 返回 nil (a -> {l,h}|nil)
local function iv_recip(a)
    if a[1] <= 0 and a[2] >= 0 then return nil end
    return iv_inflate(1 / a[2], 1 / a[1])
end

-- 非负整数次幂的区间包络; n 为 0 时恒为 [1,1]
-- @param a 底数区间 {l,h}
-- @param n 非负整数指数
-- @return table {l,h} 或 nil
local function iv_pow_nonneg(a, n) -- n 非负整数; 返回 table|nil
    if n == 0 then return { 1.0, 1.0 } end
    if a[1] >= 0 then return iv_inflate(a[1] ^ n, a[2] ^ n) end
    if a[2] <= 0 then
        -- 全负区间: 偶次幂单调递减, 奇次幂单调递增
        if n % 2 == 0 then return iv_inflate(a[2] ^ n, a[1] ^ n) end
        return iv_inflate(a[1] ^ n, a[2] ^ n)
    end
    -- 跨 0: 偶次幂下界为 0, 奇次幂区间关于 0 对称
    local m = math.max(math.abs(a[1]), math.abs(a[2]))
    if n % 2 == 0 then return iv_inflate(0, m ^ n) end
    return iv_inflate(-(m ^ n), m ^ n)
end

-- 一般幂 a^enode 的区间包络: 仅支持整数、有理指数与 float 指数; 无法保证实值或单调时返回 nil
-- @param a 底数区间 {l,h}
-- @param enode 指数表达式节点
-- @return table {l,h} 或 nil
local function iv_pow(a, enode)
    if not is_node(enode) then return nil end
    if enode.k == "num" then
        local rat = enode.r
        if R.is_int(rat) then
            -- 整数指数: 限幅到 |n|<=64 防止计算爆炸; 负指数先取正整数次幂再取倒数
            local n = BI.to_int(R.num(rat))
            if not n or math.abs(n) > 64 then return nil end
            if n >= 0 then return iv_pow_nonneg(a, n) end
            local p = iv_pow_nonneg(a, -n)
            if not p then return nil end
            return iv_recip(p)
        end
        -- 有理指数 p/q
        local pn = BI.to_int(R.num(rat))
        local qn = BI.to_int(R.den(rat))
        if not pn or not qn then return nil end
        local ex = pn / qn
        if qn % 2 == 0 then
            -- 偶分母: 底数须非负 (负的部分截为 0), 且 0 的负指数次幂无定义
            if a[2] < 0 then return nil end
            local lo = a[1] < 0 and 0 or a[1]
            if lo == 0 and ex < 0 then return nil end
            if a[2] == 0 and ex < 0 then return nil end
            local l = (lo == 0) and 0 or lo ^ ex
            local h = (a[2] == 0) and 0 or a[2] ^ ex
            -- 负指数会反转单调方向
            if ex < 0 then return iv_inflate(h, l) end
            return iv_inflate(l, h)
        end
        -- 奇数分母: 在 R 上实值定义; rp 给出 v^(p/q) 的实值, 负数的符号由 p 的奇偶决定
        local function rp(v)
            if v >= 0 then return v ^ ex end
            local mag = (-v) ^ ex
            if pn % 2 ~= 0 then return -mag end
            return mag
        end
        if pn % 2 == 0 then
            -- p 为偶数: 值域非负, 区间跨 0 时下界为 0
            if a[1] >= 0 then return iv_inflate(rp(a[1]), rp(a[2])) end
            if a[2] <= 0 then return iv_inflate(rp(a[2]), rp(a[1])) end
            local m = math.max(rp(a[1]), rp(a[2]))
            return iv_inflate(0, m)
        end
        return iv_inflate(rp(a[1]), rp(a[2]))
    elseif enode.k == "float" then
        -- 非有理的浮点指数: 只在底数区间非负 (或截到 0 以上) 时有实值
        local ex = enode.v
        if a[2] < 0 then return nil end
        local lo = a[1] < 0 and 0 or a[1]
        if lo == 0 and ex < 0 then return nil end
        if a[2] == 0 and ex < 0 then return nil end
        local l = (lo == 0) and 0 or lo ^ ex
        local h = (a[2] == 0) and 0 or a[2] ^ ex
        if ex < 0 then return iv_inflate(h, l) end
        return iv_inflate(l, h)
    end
    return nil
end

-- 判断区间 [lo,hi] 内是否存在整数 k 使 offset + period*k 落于其中, 用于检查周期函数的极值/极点是否在区间内
-- @param period 周期
-- @param offset 一个特解偏移
-- @param lo, hi 区间端点
-- @return boolean
local function contains_k(period, offset, lo, hi)
    -- 是否存在整数 k: lo <= offset + period*k <= hi
    local k0 = math.ceil((lo - offset) / period)
    local k1 = math.floor((hi - offset) / period)
    return k0 <= k1
end

-- 正弦的区间包络: 先取两端点值的 min/max, 再检查 ±pi/2 处的极值点是否落在区间内
-- @param a 角度区间 {l,h}
-- @return table {l,h}
local function iv_sin(a)
    local lo, hi = a[1], a[2]
    if hi - lo >= 2 * PI then return { -1.0, 1.0 } end
    local sl, sh = math.sin(lo), math.sin(hi)
    local l, h = math.min(sl, sh), math.max(sl, sh)
    if contains_k(2 * PI, PI / 2, lo, hi) then h = 1 end
    if contains_k(2 * PI, -PI / 2, lo, hi) then l = -1 end
    return iv_inflate(l, h)
end

-- 余弦的区间包络: 先取两端点值的 min/max, 再检查 0 与 pi 处的极值点是否落在区间内
-- @param a 角度区间 {l,h}
-- @return table {l,h}
local function iv_cos(a)
    local lo, hi = a[1], a[2]
    if hi - lo >= 2 * PI then return { -1.0, 1.0 } end
    local cl, ch = math.cos(lo), math.cos(hi)
    local l, h = math.min(cl, ch), math.max(cl, ch)
    if contains_k(2 * PI, 0, lo, hi) then h = 1 end
    if contains_k(2 * PI, PI, lo, hi) then l = -1 end
    return iv_inflate(l, h)
end

-- 正切的区间包络; 区间长度 >= pi 或跨过 pi/2 + k*pi 的极点时返回 nil
-- @param a 角度区间 {l,h}
-- @return table {l,h} 或 nil
local function iv_tan(a)
    local lo, hi = a[1], a[2]
    if hi - lo >= PI then return nil end
    if contains_k(PI, PI / 2, lo, hi) then return nil end
    -- 不含极点的区间上 tan 单调递增, 端点值即包络
    return iv_inflate(math.tan(lo), math.tan(hi))
end

-- 计算表达式在 [lo,hi] 上的区间包络 (自然区间扩展)
-- @param expr 表达式节点
-- @param v 自变量名
-- @param lo, hi 自变量区间端点
-- @return table {lo,hi} 或 nil (表达式超出支持范围或无法给出有限包络)
local function enclose(expr, v, lo, hi)
    -- 递归求子表达式 e 的区间包络 (e -> {l,h}|nil)
    local function rec(e)
        local k = e.k
        if k == "num" then
            local val = R.to_number(e.r)
            return { val, val }
        elseif k == "float" then
            return { e.v, e.v }
        elseif k == "sym" then
            local name = e.name
            if name == v then return { lo, hi } end
            if name == "pi" then return { PI, PI } end
            if name == "phi" then local c = (1 + math.sqrt(5)) / 2; return { c, c } end
            if name == "e" then local c = math.exp(1); return { c, c } end
            return nil
        elseif k == "add" then
            local acc = { 0.0, 0.0 }
            for i = 1, #e.args do
                local r = rec(e.args[i])
                if not r then return nil end
                acc = iv_add(acc, r)
                if not acc then return nil end
            end
            return acc
        elseif k == "mul" then
            local acc = { 1.0, 1.0 }
            for i = 1, #e.args do
                local r = rec(e.args[i])
                if not r then return nil end
                acc = iv_mul(acc, r)
                if not acc then return nil end
            end
            return acc
        elseif k == "pow" then
            local b = rec(e.b)
            if not b then return nil end
            local r = iv_pow(b, e.e)
            if not r then return nil end
            return r
        elseif k == "call" then
            local name = e.name
            local args = {}
            for i = 1, #e.args do
                local r = rec(e.args[i])
                if not r then return nil end
                args[i] = r
            end
            local a = args[1]
            if name == "exp" then
                -- 指数函数在端点溢出时饱和到 double 上限 1e308
                return iv_inflate(math.exp(math.min(a[1], 709)), a[2] > 709 and 1e308 or math.exp(a[2]))
            elseif name == "ln" or name == "log" or name == "log10" then
                local n = #args
                local scale = 1
                if name == "log10" then scale = 1 / math.log(10) end
                if name == "log" and n == 2 then
                    -- log_a(b): 仅在 a>1 时单调; 保守处理
                    local base = args[2]
                    if base[1] > 1 then
                        local r = rec(e.args[1])
                        if not r then return nil end
                        if r[2] <= 0 then return nil end
                        local l = math.log(math.max(r[1], 1e-300)) / math.log(base[1])
                        local h = math.log(r[2]) / math.log(base[1])
                        return iv_inflate(l, h)
                    end
                    return nil
                end
                if a[2] <= 0 then return nil end
                -- 下界跨到 0 及以下: 对数无下界, 用 -1e308 近似负无穷
                if a[1] <= 0 then
                    return { -1e308, math.log(a[2]) * scale }
                end
                return iv_inflate(math.log(a[1]) * scale, math.log(a[2]) * scale)
            elseif name == "sqrt" then
                if a[2] < 0 then return nil end
                return iv_inflate(math.sqrt(math.max(a[1], 0)), math.sqrt(a[2]))
            elseif name == "sin" then
                return iv_sin(a)
            elseif name == "cos" then
                return iv_cos(a)
            elseif name == "tan" then
                return iv_tan(a)
            elseif name == "cot" then
                -- 余切只在 (0, pi) 这一支上连续且单调递减, 其余区间保守放弃
                if a[1] > 0 and a[2] < PI then
                    local l, h = 1 / math.tan(a[2]), 1 / math.tan(a[1])
                    if l <= h then return iv_inflate(l, h) end
                end
                return nil
            elseif name == "asin" then
                if a[2] < -1 or a[1] > 1 then return nil end
                return iv_inflate(math.asin(math.max(a[1], -1)), math.asin(math.min(a[2], 1)))
            elseif name == "acos" then
                if a[2] < -1 or a[1] > 1 then return nil end
                return iv_inflate(math.acos(math.min(a[2], 1)), math.acos(math.max(a[1], -1)))
            elseif name == "atan" then
                return iv_inflate(math.atan(a[1]), math.atan(a[2]))
            elseif name == "sinh" then
                return iv_inflate(l_sinh(a[1]), l_sinh(a[2]))
            elseif name == "cosh" then
                if a[1] >= 0 then return iv_inflate(l_cosh(a[1]), l_cosh(a[2])) end
                if a[2] <= 0 then return iv_inflate(l_cosh(a[2]), l_cosh(a[1])) end
                return iv_inflate(1.0, math.max(l_cosh(a[1]), l_cosh(a[2])))
            elseif name == "tanh" then
                return iv_inflate(l_tanh(a[1]), l_tanh(a[2]))
            elseif name == "abs" then
                if a[1] >= 0 then return { a[1], a[2] } end
                if a[2] <= 0 then return { -a[2], -a[1] } end
                return { 0.0, math.max(-a[1], a[2]) }
            elseif name == "max" or name == "min" then
                -- max/min 对每个参数单调, 各参数的对应界取 max/min 即得包络
                local l, h
                if name == "max" then
                    l = args[1][1]; h = args[1][2]
                    for i = 2, #args do
                        l = math.max(l, args[i][1])
                        h = math.max(h, args[i][2])
                    end
                else
                    l = args[1][1]; h = args[1][2]
                    for i = 2, #args do
                        l = math.min(l, args[i][1])
                        h = math.min(h, args[i][2])
                    end
                end
                return iv_inflate(l, h)
            end
            return nil
        end
        return nil
    end
    -- 任何节点抛错或结果含 NaN 都视为无法包络
    local ok, r = pcall(rec, expr)
    if not ok or not r then return nil end
    if r[1] ~= r[1] or r[2] ~= r[2] then return nil end
    return r
end

-- 判断表达式在 [lo,hi] 上的符号: 1 恒正, -1 恒负, 0 恒零, nil 无法判定
-- @param expr 表达式节点
-- @param v 自变量名
-- @param lo, hi 区间端点
-- @return number|nil
local function range_sign_on(expr, v, lo, hi)
    local r = enclose(expr, v, lo, hi)
    if not r then return nil end
    if r[1] > 0 then return 1 end
    if r[2] < 0 then return -1 end
    if r[1] == 0 and r[2] == 0 then return 0 end
    return nil
end

------------------------------------------------------------------------------
-- 多项式判定 / 精确根 (通过 cas.solve.roots)
------------------------------------------------------------------------------

-- 安全调用 cas.solve.roots: 模块缺失或抛错时返回 nil 而不是中断
-- @param e 表达式节点 (多项式)
-- @param v 变量名
-- @return 根节点 (vector 或 call all_values) 或 nil
local function solve_roots_safe(e, v)
    local ok, solve = pcall(require, "cas.solve")
    if not ok or not solve then return nil end
    local ok2, r = pcall(solve.roots, e, v)
    if not ok2 or type(r) ~= "table" then return nil end
    return r
end

-- 尝试走多项式精确根路径
-- @param e 表达式节点
-- @param v 变量名
-- @return nil (非多项式/无法数值化) | {kind="all"} | {kind="finite", roots={{value=, multiplicity=},...}}
local function polynomial_roots(e, v)
    -- 必须是真正的多项式 (P.from_node 能处理); 如 1/x 等 solve.roots 会给出空 vector 的假象
    local okp, polym = pcall(require, "cas.poly")
    if not okp or not polym then return nil end
    local okf, pp = pcall(polym.from_node, e)
    if not okf or not pp then return nil end
    local r = solve_roots_safe(e, v)
    if r == nil then return nil end
    -- all_values 表示恒零多项式, 所有实数都是根
    if r.k == "call" and r.name == "all_values" then return { kind = "all" } end
    if r.k ~= "vector" then return nil end
    local vals = {}
    for i = 1, #r.items do
        local item = r.items[i]
        -- 根的数值化失败 (如含无法约去的自由符号) 视为无法走精确路径
        local ok, z = pcall(numeric.evaluate_complex, item)
        if not ok or type(z) ~= "table" then return nil end
        local re, im = z[1], z[2]
        if re ~= re or im ~= im then return nil end
        -- 虚部相对实部足够小才认作实根; 复根 (实域理论上不该出现) 直接忽略
        if math.abs(im) > 1e-9 * (1 + math.abs(re)) then
            -- 复根 (实域理论上不该出现); 忽略该项
        else
            vals[#vals + 1] = re
        end
    end
    -- 排序后把数值上重合的根 (相对容差 1e-9) 合并为一个, 累加重数
    table.sort(vals)
    local roots = {}
    for i = 1, #vals do
        local x = vals[i]
        local last = roots[#roots]
        if last and math.abs(x - last.value) <= 1e-9 * math.max(1, math.abs(x), math.abs(last.value)) then
            last.multiplicity = last.multiplicity + 1
        else
            roots[#roots + 1] = { value = x, multiplicity = 1 }
        end
    end
    return { kind = "finite", roots = roots }
end

-- 判断节点是否为指数在 1..64 范围内的正整数次幂（node -> bool）
local function positive_int_power(n)
    if n.k == "pow" and n.e and n.e.k == "num" and R.is_int(n.e.r) and R.cmp(n.e.r, R.zero) > 0 then
        local k = BI.to_int(R.num(n.e.r))
        return k ~= nil and k <= 64
    end
    return false
end

-- 零集化约: 去掉正整数次幂、去掉在 [lo,hi] 上符号定号的乘积因子, 保持零点集合不变 (按 root_search.cpp 的 reduce 重写)
-- @param e 表达式节点
-- @param v 自变量名
-- @param a, b 搜索区间端点
-- @return 化约后的表达式节点 (可能是与原式零点集相同的更简形式)
local function reduce_target(e, v, a, b)
    -- 恒零表达式 (x-x, sin(x)-sin(x), 0)
    local okz, simp = pcall(require, "cas.simplify")
    if okz and simp and simp.simplify then
        local okc, se = pcall(simp.simplify, e)
        -- 化简器能把它化成常量 0 时直接归一, 后面统一按 0 处理
        if okc and is_node(se) and se.k == "num" and R.is_int(se.r) and R.cmp(se.r, R.zero) == 0 then
            return E.num(0)
        end
    end
    -- 单轮化约: 处理当前节点, 返回 (新节点, 是否有改动)（cur -> node, bool）
    local function reduce_once(cur)
        if cur.k == "pow" and positive_int_power(cur) then
            -- 正整数次幂的零点就是底数的零点, 直接剥掉幂次
            return cur.b, true
        elseif cur.k == "mul" then
            local keep = {}
            local changed = false
            for i = 1, #cur.args do
                local fac = cur.args[i]
                -- 乘性因子先反复剥掉正整数次幂
                while positive_int_power(fac) do fac = fac.b; changed = true end
                -- 在 [a,b] 上恒正或恒负的因子不产生零点, 丢弃; 符号不确定的因子保留
                local s = range_sign_on(fac, v, a, b)
                if s == 1 or s == -1 then
                    changed = true
                else
                    keep[#keep + 1] = fac
                end
            end
            if changed then
                -- 因子全部被剥掉时化约为常量 1; 只剩一个因子时不再套 mul
                if #keep == 0 then
                    return E.num(1), true
                elseif #keep == 1 then
                    return keep[1], true
                else
                    return E.mul(keep), true
                end
            end
        end
        return cur, false
    end
    local cur = e
    -- 反复改写直到不动点, 最多 32 轮防止改写不收敛
    for _ = 1, 32 do
        local nxt, ch = reduce_once(cur)
        cur = nxt
        if not ch then break end
    end
    return cur
end

-- 尝试符号求导: diff 模块不可用、求导失败或结果仍残留未求值的 diff(...) 调用时返回 nil
-- @param e 表达式节点
-- @param v 自变量名
-- @return 导数表达式节点或 nil
local function find_derivative(e, v)
    local ok, diff = pcall(require, "cas.diff")
    if not ok or not diff then return nil end
    local ok2, d = pcall(diff.diff, e, v)
    if not ok2 or not is_node(d) then return nil end
    -- 未求值形式 call("diff", ...) 视为不可用
    local bad = false
    -- 深度优先扫描节点树, 发现未求值的 diff 调用就把 bad 置真（n -> nil）
    local function scan(n)
        if bad then return end
        if n.k == "call" and n.name == "diff" then bad = true; return end
        if n.args then for i = 1, #n.args do scan(n.args[i]) end end
        if n.items then for i = 1, #n.items do scan(n.items[i]) end end
        if n.k == "pow" then scan(n.b); scan(n.e) end
        if n.k == "add" or n.k == "mul" then for i = 1, #n.args do scan(n.args[i]) end end
    end
    -- 从根节点扫描整棵树, 发现任何残留的 diff 调用即判定符号求导不可用
    scan(d)
    if bad then return nil end
    return d
end

------------------------------------------------------------------------------
-- isolate_roots
------------------------------------------------------------------------------

-- 被检查单元数的硬上限, 防止极端输入下区间细分无界膨胀
local ISOLATE_CELL_CAP = 200000

-- 判断表达式节点 e 是否引用了变量 v（e, v -> bool）
local function depends_on(e, v)
    if type(e) ~= "table" then return false end
    if e.k == "sym" then return e.name == v end
    if e.k == "num" or e.k == "float" or e.k == "inf" or e.k == "bool" then return false end
    if e.args then
        for i = 1, #e.args do if depends_on(e.args[i], v) then return true end end
    end
    if e.items then
        for i = 1, #e.items do if depends_on(e.items[i], v) then return true end end
    end
    if e.k == "pow" then return depends_on(e.b, v) or depends_on(e.e, v) end
    if e.k == "rel" then return depends_on(e.lhs, v) or depends_on(e.rhs, v) end
    return false
end

-- 通用区间隔离: 递归细分 [a,b], 用区间包络 + 导数单调性把含根单元判为 unique 或 unresolved
-- @param target 化约后的目标表达式
-- @param dfexpr 目标导数的表达式 (可为 nil, 此时不做单调性判定)
-- @param v 自变量名
-- @param a, b 搜索区间 (a <= b)
-- @param min_width 单元最小宽度, 小于它不再细分
-- @param max_depth 最大二分深度
-- @param max_intervals 被检查单元数上限 (nil 表示不限)
-- @param try_f 目标函数的安全求值 function(x) -> double|nil
-- @param try_df 导数的安全求值 function(x) -> double|nil (可为 nil)
-- @return table { intervals = {{lower, upper, unique}, ...}, complete = bool }
local function isolate_general(target, dfexpr, v, a, b, min_width, max_depth, max_intervals, try_f, try_df)
    local intervals = {}
    local complete = true
    local examined = 0
    local hard_cap = false
    -- 记录一个隔离区间; 只要出现一个非 unique 的区间, 整体 complete 就置假
    local function emit(lo, hi, unique)
        intervals[#intervals + 1] = { lower = lo, upper = hi, unique = unique }
        if not unique then complete = false end
    end
    -- 符号函数 (-1/0/1) (x -> number)
    local sgn = function(x) return (x > 0 and 1) or (x < 0 and -1) or 0 end
    local dependent = depends_on(target, v)

    -- 取点 x 处的函数值符号: 优先用缓存的 fx, 缺省再求值; 求值失败返回 nil (x, fx -> number|nil)
    local function point_sign(x, fx)
        if fx ~= nil then return sgn(fx) end
        local ok, y = pcall(try_f, x)
        if ok and y ~= nil then return sgn(y) end
        return nil
    end

    -- 判断 [lo,hi] 上目标是否严格单调: 导数包络定号; 或包络只在端点触及 0 且该端点导数非零
    -- @param lo, hi 区间端点
    -- @return boolean
    local function monotone(lo, hi)
        if not dfexpr then return false end
        local r = enclose(dfexpr, v, lo, hi)
        if not r then return false end
        if r[1] > 0 or r[2] < 0 then return true end
        if r[1] < 0 and r[2] > 0 then return false end
        -- 点 x 处的导数符号: 先试区间算术, 再试数值导数 (x -> number|nil)
        local function ds(x)
            local d = range_sign_on(dfexpr, v, x, x)
            if d ~= nil and d ~= 0 then return d end
            if try_df then
                local ok, val = pcall(try_df, x)
                if ok and val ~= nil then local s = sgn(val); if s ~= 0 then return s end end
            end
            return nil
        end
        if ds(lo) ~= nil or ds(hi) ~= nil then return true end
        return false
    end

    local process
    -- 递归处理单元 [lo,hi]: 依次判定无根/唯一根/未定, 需要时二分后递归两半
    -- @param lo, hi 单元端点
    -- @param depth 当前二分深度 (根单元为 0)
    -- @param fa, fb 端点函数值缓存 (可为 nil, 需要时再求值)
    -- @return nil (结果通过 emit 写入 intervals)
    process = function(lo, hi, depth, fa, fb)
        -- 预算已用尽 (用户上限或内部硬上限): 当前单元直接记为 unresolved, 不再细分
        if max_intervals and examined >= max_intervals then emit(lo, hi, false); return end
        if examined >= ISOLATE_CELL_CAP then hard_cap = true; emit(lo, hi, false); return end
        examined = examined + 1
        -- 1. 区间包络: 不含 0 则可直接排除; 恒等于 [0,0] 则整段都是根
        local rng = enclose(target, v, lo, hi)
        if rng then
            if rng[1] > 0 or rng[2] < 0 then return end
            if rng[1] == 0 and rng[2] == 0 then emit(lo, hi, lo == hi); return end
        end
        if fa == nil then fa = try_f(lo) end
        if fb == nil then fb = try_f(hi) end
        local left = point_sign(lo, fa)
        local right
        if lo == hi then right = left else right = point_sign(hi, fb) end
        -- 2. 严格单调: 区间内至多一个根, 配合端点符号即可判定
        if rng and monotone(lo, hi) then
            -- 左端或右端恰为根: 输出单点唯一区间
            if left == 0 then emit(lo, lo, true); return end
            if right == 0 then emit(hi, hi, true); return end
            -- 两端异号: 由单调性加介值定理, 区间内恰有一个根
            if left and right and left ~= right then emit(lo, hi, true) end
            return
        end
        -- 3. 端点恰为零: 单点区间直接定为唯一根
        if left == 0 then emit(lo, lo, true) end
        if right == 0 then emit(hi, hi, true) end
        -- 4. 无法再细分 (不依赖变量/深度到限/宽度到限): 保留为 unresolved
        if not dependent or depth >= max_depth or (hi - lo) <= min_width then
            emit(lo, hi, false); return
        end
        local m = (lo + hi) / 2
        -- 中点与端点重合: 已到浮点分辨率
        if m == lo or m == hi then emit(lo, hi, false); return end
        local fm = try_f(m)
        -- 带端值缓存递归两半, 子区间不必重复求端点
        process(lo, m, depth + 1, fa, fm)
        process(m, hi, depth + 1, fm, fb)
    end

    -- 从整个搜索区间开始递归, 端值延迟到需要时再求
    process(a, b, 0, nil, nil)

    -- 按 (lower, upper) 升序排列, 为去重和输出做准备
    table.sort(intervals, function(x, y)
        if x.lower ~= y.lower then return x.lower < y.lower end
        return x.upper < y.upper
    end)
    -- 去重: 相邻切分的两半可能各自报出同一个端点根, 只保留第一个
    local out = {}
    for i = 1, #intervals do
        local it = intervals[i]
        local prev = out[#out]
        if prev and it.unique and prev.unique and it.lower == it.upper and prev.lower == prev.upper and it.lower == prev.lower then
            -- 重复的单点根, 跳过
        else
            out[#out + 1] = it
        end
    end
    -- 触发过硬上限说明有单元没处理完, 整体不可能 complete
    if hard_cap then complete = false end
    return { intervals = out, complete = complete }
end

-- 组装 isolate_roots 结果 record 与 CLI 文本 root_isolation(...)
-- @param intervals 区间数组, 每项 {lower, upper, unique}
-- @param complete 是否所有区间都 unique
-- @param prec 输出有效位数
-- @param extra 额外并入 record 的字段表 (可为 nil)
-- @return table record(kind="isolation")
local function isolation_record(intervals, complete, prec, extra)
    local parts = { "root_isolation(", complete and "complete" or "incomplete" }
    for i = 1, #intervals do
        local it = intervals[i]
        parts[#parts + 1] = ",interval(" .. fmt_num(it.lower, prec) .. "," .. fmt_num(it.upper, prec)
            .. (it.unique and ",unique)" or ",unresolved)")
    end
    parts[#parts + 1] = ")"
    local fields = extra or {}
    fields.complete = complete
    fields.intervals = intervals
    return record("isolation", table.concat(parts), fields)
end

-- 校验并解析 isolate_roots / search_roots 的公共参数
-- @param expr 表达式节点或字符串
-- @param var 变量名或符号节点
-- @param opts 选项表 (lower/upper/min_width/max_depth/max_intervals)
-- @param who 调用方名称, 用于错误信息前缀
-- @return e 表达式节点, v 变量名, a 下限, b 上限, min_width 最小宽度, max_depth 最大深度, max_intervals 单元数上限, f 标量函数
local function prepare_isolation(expr, var, opts, who)
    opts = opts or {}
    -- 根搜索保留有理式分母 (不预先约分), 以识别可去间断点/极点
    local e = (type(expr) == "string") and E.parse_domain(expr) or coerce_expr(expr, who)
    local v = varname(var, who)
    if opts.lower == nil or opts.upper == nil then
        error(who .. ": requires opts.lower and opts.upper", 3)
    end
    local a = to_num(opts.lower, "lower")
    local b = to_num(opts.upper, "upper")
    if a ~= a or b ~= b or a == HUGE or a == -HUGE or b == HUGE or b == -HUGE then
        error(who .. ": bounds must be finite real numbers", 3)
    end
    if a > b then error(who .. ": requires lower <= upper", 3) end
    local min_width = numopt(opts, { "min_width", "minimum_width" }, 1e-9, who)
    -- 写成 not (x > 0) 以便同时拒绝 NaN
    if not (min_width > 0) then error(who .. ": min_width must be positive", 3) end
    local max_depth = intopt(opts.max_depth or opts.maximum_depth, 32, who)
    if max_depth < 0 then error(who .. ": max_depth must be nonnegative", 3) end
    local max_intervals = nil
    if opts.max_intervals ~= nil then
        max_intervals = intopt(opts.max_intervals, nil, who)
        if max_intervals < 0 then error(who .. ": max_intervals must be nonnegative", 3) end
    elseif opts.maximum_intervals ~= nil then
        max_intervals = intopt(opts.maximum_intervals, nil, who)
    end
    -- 试编译一次表达式, 非数值表达式在这里尽早报错
    local f = compile_scalar(e, v, who)
    return e, v, a, b, min_width, max_depth, max_intervals, f
end

-- 把标量函数包装成安全版本: 抛错或结果为非数/NaN 时返回 nil（f -> function(x) -> double|nil）
local function pcall_scalar(f)
    return function(x)
        local ok, y = pcall(f, x)
        if not ok then return nil end
        if type(y) ~= "number" or y ~= y then return nil end
        return y
    end
end

-- 隔离核心: 先尝试多项式精确路径, 否则化约目标后走通用区间隔离
-- @param e 表达式节点
-- @param v 自变量名
-- @param a, b 搜索区间端点
-- @param min_width 单元最小宽度
-- @param max_depth 最大二分深度
-- @param max_intervals 被检查单元数上限
-- @param f 原表达式的标量函数
-- @param opts 选项表 (opts.force_general 为真时跳过多项式路径)
-- @return table { intervals, complete } (通用路径另带 target 与 target_fn, 供 search_roots 求值使用)
local function isolate_core(e, v, a, b, min_width, max_depth, max_intervals, f, opts)
    -- max_intervals==0: 整个区间不做任何检查, 直接记为 unresolved
    if max_intervals == 0 then
        return { intervals = { { lower = a, upper = b, unique = false } }, complete = false }
    end
    -- 多项式精确路径
    if not (opts and opts.force_general) then
        local poly = polynomial_roots(e, v)
        if poly then
            -- 恒零多项式: 区间内处处是根, 无法给出有限个隔离区间
            if poly.kind == "all" then
                return { intervals = { { lower = a, upper = b, unique = false } }, complete = false }
            end
            local intervals = {}
            -- 只保留落在搜索区间内的实根, 每个根记为单点唯一区间
            for i = 1, #poly.roots do
                local r = poly.roots[i].value
                if r >= a and r <= b then intervals[#intervals + 1] = { lower = r, upper = r, unique = true } end
            end
            return { intervals = intervals, complete = true }
        end
    end
    local target = reduce_target(e, v, a, b)
    -- 符号/单调性判定必须针对化约后的 target (例如 (exp(x)-2)^2 -> exp(x)-2)
    local tfun = nil
    local okc, tc = pcall(compile_scalar, target, v, "isolate_roots")
    -- target 编译失败时退回用原表达式的标量函数, 至少保证有函数可用
    if okc then tfun = pcall_scalar(tc) else tfun = pcall_scalar(f) end
    -- 导数可拿不到 (符号求导不可用或编译失败), 此时 dfexpr 为 nil, 后面不做单调性判定
    local d = find_derivative(target, v)
    local dfexpr = nil
    local try_df = nil
    if d then
        dfexpr = d
        local okd, dfc = pcall(compile_scalar, d, v, "isolate_roots")
        if okd then try_df = pcall_scalar(dfc) else dfexpr = nil end
    end
    local res = isolate_general(target, dfexpr, v, a, b, min_width, max_depth, max_intervals, tfun, try_df)
    -- 把化约结果和它的求值器挂到结果上, search_roots 细化时复用
    res.target = target
    res.target_fn = tfun
    return res
end

-- 实根隔离入口: 返回一组区间, 每个区间要么标记为唯一含一个根 (unique), 要么未判定 (unresolved)
-- @param expr 表达式节点或字符串
-- @param var 变量名或符号节点
-- @param opts 选项表 (lower/upper 必填; min_width/max_depth/max_intervals/precision)
-- @return table record(kind="isolation"), 字段约定见文件头
function M.isolate_roots(expr, var, opts)
    opts = opts or {}
    local prec = intopt(opts.precision, 15, "isolate_roots")
    if prec < 1 then prec = 1 elseif prec > 15 then prec = 15 end
    local e, v, a, b, min_width, max_depth, max_intervals, f = prepare_isolation(expr, var, opts, "isolate_roots")
    local res = isolate_core(e, v, a, b, min_width, max_depth, max_intervals, f, opts)
    return isolation_record(res.intervals, res.complete, prec, {
        lower = a, upper = b, min_width = min_width, max_depth = max_depth,
    })
end

------------------------------------------------------------------------------
-- search_roots
------------------------------------------------------------------------------

-- 组装 search_roots 结果 record 与 CLI 文本 bounded_roots(...)
-- @param roots 已求得的根数组, 每项 {value, function_value, residual}
-- @param unresolved 未解决的区间数组, 每项 {lower, upper, unique}
-- @param complete 是否完整 (没有 unresolved 且未被截断)
-- @param prec 输出有效位数
-- @param extra 额外并入 record 的字段表 (可为 nil)
-- @return table record(kind="bounded")
local function bounded_record(roots, unresolved, complete, prec, extra)
    local parts = { "bounded_roots(", complete and "complete" or "incomplete" }
    for i = 1, #roots do
        local r = roots[i]
        parts[#parts + 1] = ",root(" .. fmt_num(r.value, prec)
            .. ",function_value=" .. fmt_num(r.function_value, prec)
            .. ",residual=" .. fmt_num(r.residual, prec) .. ")"
    end
    for i = 1, #unresolved do
        local it = unresolved[i]
        parts[#parts + 1] = ",interval(" .. fmt_num(it.lower, prec) .. "," .. fmt_num(it.upper, prec)
            .. (it.unique and ",unique)" or ",unresolved)")
    end
    parts[#parts + 1] = ")"
    local fields = extra or {}
    fields.complete = complete
    fields.roots = roots
    fields.unresolved = unresolved
    return record("bounded", table.concat(parts), fields)
end

-- 在括号 [lo,hi] 上做带容差的二分细化
-- @param try_f 安全求值函数 function(x) -> double|nil
-- @param lo, hi 括号左右端点
-- @param flo, fhi 端点函数值 (可为 nil, 缺失则直接放弃)
-- @param ctl 求根控制表
-- @return table { value, fv, residual, iterations, stop } 或 nil (无法细化)
local function refine_bracket(try_f, lo, hi, flo, fhi, ctl)
    local iterations = 0
    -- 端点值不可求或缺失: 放弃
    if flo == nil or fhi == nil then return nil end
    -- 端点恰为零: 直接返回, 无需迭代
    if flo == 0 then return { value = lo, fv = flo, residual = 0, iterations = 0, stop = "residual_tolerance" } end
    if fhi == 0 then return { value = hi, fv = fhi, residual = 0, iterations = 0, stop = "residual_tolerance" } end
    -- 端点同号: 括号内不保证有根, 放弃细化
    if (flo > 0) == (fhi > 0) then return nil end
    local last_m, last_fm = nil, nil
    local best_x, best_f = nil, nil
    -- 记录候选点 (x, fx): 仅当 |fx| 更小时才替换最佳点（x, fx -> nil）
    local function consider(x, fx)
        if fx == nil then return end
        if best_f == nil or math.abs(fx) < math.abs(best_f) then best_x, best_f = x, fx end
    end
    consider(lo, flo); consider(hi, fhi)
    for _ = 1, ctl.max_iter do
        -- 同样写成 lo + (hi-lo)/2 以防两端同号大数相加溢出
        local m = lo + (hi - lo) / 2
        -- 中点与端点重合: 已到浮点分辨率, 用迄今最佳点按括号容差返回
        if m == lo or m == hi then
            if best_f then
                return { value = best_x, fv = best_f, residual = math.abs(best_f), iterations = iterations, stop = "bracket_tolerance" }
            end
            break
        end
        local fm = try_f(m)
        -- 中点求值失败 (域错误等): 本次细化失败
        if fm == nil then return nil end
        iterations = iterations + 1
        last_m, last_fm = m, fm
        if math.abs(fm) <= ctl.ftol then
            return { value = m, fv = fm, residual = math.abs(fm), iterations = iterations, stop = "residual_tolerance" }
        end
        consider(m, fm)
        -- 区间宽度已缩到 2 倍步长容差以内: 用迄今最佳点按括号容差返回
        if (hi - lo) <= 2 * step_tol_at(ctl, m) then
            if best_f then
                return { value = best_x, fv = best_f, residual = math.abs(best_f), iterations = iterations, stop = "bracket_tolerance" }
            end
            break
        end
        -- 保号原理: 只保留函数值异号的那一半
        if (flo > 0) ~= (fm > 0) then
            hi, fhi = m, fm
        else
            lo, flo = m, fm
        end
    end
    -- 迭代耗尽: 用最后一个中点按 iteration_limit 返回
    if last_m then
        return { value = last_m, fv = last_fm, residual = math.abs(last_fm), iterations = iterations, stop = "iteration_limit" }
    end
    return nil
end

-- 有界区间求根入口: 先隔离出含根区间, 再对唯一区间细化出数值根
-- @param expr 表达式节点或字符串
-- @param var 变量名或符号节点
-- @param opts 选项表 (isolate_roots 的区间参数 + numeric_root 的容差控制量 + maximum_roots/max_roots)
-- @return table record(kind="bounded"), 字段约定见文件头
function M.search_roots(expr, var, opts)
    opts = opts or {}
    local prec = intopt(opts.precision, 15, "search_roots")
    if prec < 1 then prec = 1 elseif prec > 15 then prec = 15 end
    local e, v, a, b, min_width, max_depth, max_intervals, f = prepare_isolation(expr, var, opts, "search_roots")
    local ctl = parse_root_controls(opts, "search_roots")
    local max_roots = nil
    if opts.maximum_roots ~= nil then max_roots = intopt(opts.maximum_roots, nil, "search_roots")
    elseif opts.max_roots ~= nil then max_roots = intopt(opts.max_roots, nil, "search_roots") end
    if max_roots ~= nil and max_roots < 0 then error("search_roots: max_roots must be nonnegative", 2) end

    -- max_roots==0: 不找任何根, 整个区间原样记为 unresolved
    if max_roots == 0 then
        return bounded_record({}, { { lower = a, upper = b, unique = false } }, false, prec, {})
    end

    local iso = isolate_core(e, v, a, b, min_width, max_depth, max_intervals, f, opts)
    -- try_f 用于原表达式 (残差判定), try_t 用于化约后的 target (符号/单调性); 拿不到 target_fn 时退回原函数
    local try_f = pcall_scalar(f)
    local try_t = iso.target_fn or try_f
    local roots, unresolved = {}, {}
    local complete = iso.complete
    -- 处理非单点的 unique 区间: 先二分细化, 且原表达式残差也达标才记为根, 否则降级为 unresolved
    -- @param it 隔离区间 {lower, upper, unique}
    -- @return nil (结果写入外层的 roots / unresolved / complete)
    local function accept_nonunique(it)
        local flo, fhi = try_t(it.lower), try_t(it.upper)
        local pt = nil
        -- 若原表达式在端点异号, 直接对原表达式二分 (残差/收敛以原函数为准)
        local oflo, ofhi = try_f(it.lower), try_f(it.upper)
        if oflo ~= nil and ofhi ~= nil and oflo ~= 0 and ofhi ~= 0 and ((oflo > 0) ~= (ofhi > 0)) then
            pt = refine_bracket(try_f, it.lower, it.upper, oflo, ofhi, ctl)
        else
            pt = refine_bracket(try_t, it.lower, it.upper, flo, fhi, ctl)
        end
        if pt and pt.residual <= ctl.ftol then
            -- 用原表达式在候选点取值作为 function_value / residual
            local fx = try_f(pt.value)
            if fx ~= nil and math.abs(fx) <= ctl.ftol then
                roots[#roots + 1] = { value = pt.value, function_value = fx, residual = math.abs(fx) }
                return
            end
        end
        unresolved[#unresolved + 1] = it
        complete = false
    end
    for i = 1, #iso.intervals do
        local it = iso.intervals[i]
        -- 已达根数上限: 剩余区间全部归入 unresolved 并标记不完整
        if max_roots and #roots >= max_roots then
            unresolved[#unresolved + 1] = it
            complete = false
        elseif it.unique and it.lower == it.upper then
            -- 单点唯一区间: 直接验证原表达式在该点的残差
            local x = it.lower
            local fx = try_f(x)
            if fx ~= nil and math.abs(fx) <= ctl.ftol then
                roots[#roots + 1] = { value = x, function_value = fx, residual = math.abs(fx) }
            else
                unresolved[#unresolved + 1] = it
                complete = false
            end
        elseif it.unique then
            -- 非单点但唯一的区间: 需要二分细化
            accept_nonunique(it)
        else
            -- unresolved 区间原样保留
            unresolved[#unresolved + 1] = it
            complete = false
        end
    end
    -- 按根值升序输出 (区间本身在隔离阶段已排好序)
    table.sort(roots, function(x, y) return x.value < y.value end)
    return bounded_record(roots, unresolved, complete and #unresolved == 0, prec, {})
end

------------------------------------------------------------------------------
-- numeric_roots
------------------------------------------------------------------------------

-- 组装 numeric_roots 结果 record 与 CLI 文本 numeric_roots(...)
-- @param roots 根数组, 每项 {value, multiplicity}
-- @param complete 是否完整 (未被 max_roots 截断)
-- @param prec 输出有效位数
-- @param extra 额外并入 record 的字段表 (可为 nil)
-- @return table record(kind="roots")
local function roots_record(roots, complete, prec, extra)
    local parts = { "numeric_roots(", complete and "complete" or "incomplete" }
    for i = 1, #roots do
        local r = roots[i]
        parts[#parts + 1] = ",root(" .. fmt_num(r.value, prec) .. "," .. tostring(r.multiplicity) .. ")"
    end
    parts[#parts + 1] = ")"
    local fields = extra or {}
    fields.complete = complete
    fields.roots = roots
    return record("roots", table.concat(parts), fields)
end

-- 求全部实根: 多项式走精确路径, 非多项式退化为一次 Newton 局部搜索
-- @param expr 表达式节点或字符串
-- @param var 变量名或符号节点
-- @param opts 选项表 (maximum_roots/max_roots/precision 及 numeric_root 的控制量)
-- @return table record, kind 为 "roots" / "all_real_roots" / "root" (非多项式时与 numeric_root 相同)
function M.numeric_roots(expr, var, opts)
    opts = opts or {}
    local e = coerce_expr(expr, "numeric_roots")
    local v = varname(var, "numeric_roots")
    local prec = intopt(opts.precision, 15, "numeric_roots")
    if prec < 1 then prec = 1 elseif prec > 15 then prec = 15 end
    local max_roots = nil
    if opts.maximum_roots ~= nil then max_roots = intopt(opts.maximum_roots, nil, "numeric_roots")
    elseif opts.max_roots ~= nil then max_roots = intopt(opts.max_roots, nil, "numeric_roots") end
    if max_roots ~= nil and max_roots < 0 then error("numeric_roots: max_roots must be nonnegative", 2) end
    -- max_roots==0: 返回空根集并标记 incomplete
    if max_roots == 0 then
        return roots_record({}, false, prec, {})
    end
    local poly = polynomial_roots(e, v)
    if poly then
        -- 恒零多项式: 所有实数都是根, 用单独的 all_real_roots 表示
        if poly.kind == "all" then
            return record("all_real_roots", "all_real_roots", { complete = true })
        end
        local roots = poly.roots
        local complete = true
        -- 根数超过上限: 只保留前 max_roots 个并标记不完整
        if max_roots and #roots > max_roots then
            local truncated = {}
            for i = 1, max_roots do truncated[i] = roots[i] end
            roots = truncated
            complete = false
        end
        return roots_record(roots, complete, prec, {})
    end
    -- 非多项式: 一次 Newton 局部搜索
    -- 浅拷贝选项表再改写, 不改动调用方传入的 opts
    local local_opts = {}
    for k, val in pairs(opts) do local_opts[k] = val end
    local_opts.method = "newton"
    if local_opts.initial == nil then local_opts.initial = 0 end
    -- 未给导数时先尝试符号求导; 不可用再用中心差分 (步长 1e-6)
    if local_opts.derivative == nil and local_opts.derivative_step == nil then
        local d = find_derivative(e, v)
        if d then
            local okd, dfc = pcall(compile_scalar, d, v, "numeric_roots")
            if okd then local_opts.derivative = dfc end
        else
            local_opts.derivative_step = 1e-6
        end
    end
    return M.numeric_root(e, v, local_opts)
end

------------------------------------------------------------------------------
-- FFT
------------------------------------------------------------------------------

-- 把单个向量分量解析成实部/虚部两个 double
-- @param entry 表达式节点, 或可解析为数值/复数的值 (数字、字符串等)
-- @param who 调用方名称, 用于错误信息前缀
-- @return re 实部 (double), im 虚部 (double)
local function parse_complex_entry(entry, who)
    -- 非节点 (数字/字符串) 先转成表达式节点, 统一后续处理
    if not is_node(entry) then entry = E.parse(tostring(entry)) end
    if entry.k == "num" then return R.to_number(entry.r), 0.0 end
    if entry.k == "float" then return entry.v, 0.0 end
    if entry.k == "call" and entry.name == "complex" then
        return to_num(entry.args[1], who), to_num(entry.args[2], who)
    end
    -- 其余含虚数的表达式 (如含 I 的式子) 交给复数求值器
    local ok, z = pcall(numeric.evaluate_complex, entry)
    if ok and type(z) == "table" then
        if z[1] ~= z[1] or z[2] ~= z[2] then
            error(who .. ": FFT entries must be finite numeric scalars", 2)
        end
        return z[1], z[2]
    end
    error(who .. ": FFT entries must be finite numeric scalars", 2)
end

-- 取出输入向量的条目列表, 同时接受 vector 节点与 Lua 数组
-- @param vec vector 节点或 Lua 数组 (非空)
-- @param who 调用方名称, 用于错误信息前缀
-- @return table 条目数组 (1 起始)
local function vector_items(vec, who)
    if type(vec) == "table" and vec.k == "vector" then return vec.items end
    -- 明确的 matrix 给出更具体的报错
    if type(vec) == "table" and vec.k == "matrix" then
        error(who .. ": expected a vector, got matrix", 2)
    end
    -- 没有 k 字段且非空时视为普通 Lua 数组
    if type(vec) == "table" and vec.k == nil and #vec > 0 then return vec end
    error(who .. ": expected a nonempty vector node or Lua array", 2)
end

-- 判断是否 2 的幂（n -> bool）
local function is_pow2(n)
    return n >= 1 and (n & (n - 1)) == 0
end

-- 判断是否 4 的幂: 反复除以 4, 归约到 1 即成立（n -> bool）
local function is_pow4(n)
    if n < 1 then return false end
    while n % 4 == 0 do n = n // 4 end
    return n == 1
end

-- 求不小于 n 的最小 4 的幂, 即 1,4,16,64,...（n -> number）
local function next_pow4(n)
    local m = 1
    while m < n do m = m * 4 end
    return m
end

-- 原地 radix-2 FFT (n 必须为 2 的幂)
-- @param re, im 实部/虚部数组 (1 起始, 会被原地改写)
-- @param n 变换长度
-- @param sign -1 为正向变换, +1 为逆向变换 (均不含 1/n 缩放)
-- @return nil (结果写回 re 与 im)
local function fft_radix2(re, im, n, sign)
    local j = 0
    -- 位反转置换: 把下标按二进制镜像重排, 使后续蝶形可以原地迭代
    for i = 0, n - 1 do
        if i < j then
            re[i + 1], re[j + 1] = re[j + 1], re[i + 1]
            im[i + 1], im[j + 1] = im[j + 1], im[i + 1]
        end
        -- 把 j 当作最高位在最低位的计数器加一, 得到下一个位反转下标
        local bit = n >> 1
        while j & bit ~= 0 do
            j = j ~ bit
            bit = bit >> 1
        end
        j = j | bit
    end
    -- 从长度 2 的蝶形开始, 层宽逐次翻倍
    local len = 2
    while len <= n do
        -- 本层旋转因子的步进角: sign*2*pi/len
        local ang = sign * 2 * PI / len
        local wl_re, wl_im = math.cos(ang), math.sin(ang)
        local half = len >> 1
        for i = 0, n - 1, len do
            -- 每个块内旋转因子从 1 开始, 按 w *= wlen 递推
            local wr, wi = 1.0, 0.0
            for k = 0, half - 1 do
                local a = i + k + 1
                local bidx = i + k + half + 1
                -- 复数乘法 v = w * x[bidx]
                local vr = re[bidx] * wr - im[bidx] * wi
                local vi = re[bidx] * wi + im[bidx] * wr
                local ur, ui = re[a], im[a]
                -- 蝶形: 上支路 u+v, 下支路 u-v
                re[a] = ur + vr
                im[a] = ui + vi
                re[bidx] = ur - vr
                im[bidx] = ui - vi
                -- 递推旋转因子, 省去逐节点的三角函数调用
                local nwr = wr * wl_re - wi * wl_im
                wi = wr * wl_im + wi * wl_re
                wr = nwr
            end
        end
        len = len << 1
    end
end

-- 正向 DFT, 结果原地写入 re/im (无 1/n 缩放)
-- @param re, im 实部/虚部数组 (长度 n, 原地改写)
-- @param n 变换长度 (任意正整数)
-- @return nil
local function dft_forward(re, im, n)
    if is_pow2(n) then
        fft_radix2(re, im, n, -1)
        return
    end
    -- Bluestein: 把任意长度 DFT 化成 2 的幂长度的卷积
    local m = 1
    -- 卷积长度取不小于 2n-1 的最小 2 的幂, 保证线性卷积不被循环卷绕
    while m < 2 * n - 1 do m = m * 2 end
    local chirp_re, chirp_im = {}, {}
    for k = 0, n - 1 do
        -- chirp 因子 exp(-i*pi*k^2/n): k^2 先对 2n 取模, 避免大 k 时的精度损失
        local ang = -PI * (k * k % (2 * n)) / n
        chirp_re[k + 1] = math.cos(ang)
        chirp_im[k + 1] = math.sin(ang)
    end
    local A_re, A_im, B_re, B_im = {}, {}, {}, {}
    for i = 1, m do A_re[i], A_im[i], B_re[i], B_im[i] = 0.0, 0.0, 0.0, 0.0 end
    for k = 0, n - 1 do
        -- A = x 与 chirp 逐点相乘
        A_re[k + 1] = re[k + 1] * chirp_re[k + 1] - im[k + 1] * chirp_im[k + 1]
        A_im[k + 1] = re[k + 1] * chirp_im[k + 1] + im[k + 1] * chirp_re[k + 1]
    end
    -- B 为 chirp 的共轭, 并利用循环对称性镜像放置: B[-k] = conj(chirp[k])
    B_re[1] = chirp_re[1]
    B_im[1] = -chirp_im[1]
    for k = 1, n - 1 do
        B_re[k + 1] = chirp_re[k + 1]
        B_im[k + 1] = -chirp_im[k + 1]
        B_re[m - k + 1] = chirp_re[k + 1]
        B_im[m - k + 1] = -chirp_im[k + 1]
    end
    fft_radix2(A_re, A_im, m, -1)
    fft_radix2(B_re, B_im, m, -1)
    -- 频域逐点相乘即循环卷积
    for i = 1, m do
        local ar, ai, br, bi = A_re[i], A_im[i], B_re[i], B_im[i]
        A_re[i] = ar * br - ai * bi
        A_im[i] = ar * bi + ai * br
    end
    -- 逆向 FFT (sign=+1) 并除以 m 完成卷积
    fft_radix2(A_re, A_im, m, 1)
    for i = 1, m do
        A_re[i] = A_re[i] / m
        A_im[i] = A_im[i] / m
    end
    -- 再乘一次 chirp 还原出 DFT 结果
    for k = 0, n - 1 do
        local cr, ci = chirp_re[k + 1], chirp_im[k + 1]
        re[k + 1] = A_re[k + 1] * cr - A_im[k + 1] * ci
        im[k + 1] = A_re[k + 1] * ci + A_im[k + 1] * cr
    end
end

-- 舍入实虚部并构造 complex(re,im) 表达式节点 (分量为 E.float 节点)
-- @param re, im 实部/虚部 (double)
-- @param prec 有效位数
-- @return 表达式节点 (call complex)
local function complex_node(re, im, prec)
    re = round_sig(re, prec)
    im = round_sig(im, prec)
    -- 把 -0.0 规范成 0.0, 避免输出里出现负零
    if re == 0 then re = 0.0 end
    if im == 0 then im = 0.0 end
    return E.call("complex", E.float(re), E.float(im))
end

-- FFT 公共核心 (正向/逆向共用)
-- @param vec vector 节点或 Lua 数组
-- @param opts 选项表 (precision 1..15; algorithm 为 "auto" 或 "radix4")
-- @param inverse 为真时做逆向变换 (共轭后正向再共轭并除以 n)
-- @param who 调用方名称, 用于错误信息前缀
-- @return 表达式节点 vector(complex(re,im), ...)
local function fft_core(vec, opts, inverse, who)
    opts = opts or {}
    local items = vector_items(vec, who)
    local n = #items
    if n < 1 then error(who .. ": requires a nonempty vector", 2) end
    -- 输出有效位数钳制到 [1,15]
    local prec = intopt(opts.precision, 15, who)
    if prec < 1 then prec = 1 elseif prec > 15 then prec = 15 end
    local alg = opts.algorithm or "auto"
    if alg ~= "auto" and alg ~= "radix4" then
        error(who .. ": unknown FFT algorithm '" .. tostring(alg) .. "'", 2)
    end
    -- radix4 这里只校验长度为 4 的幂; 4 的幂必为 2 的幂, 实际计算走 radix-2 路径
    if alg == "radix4" and not is_pow4(n) then
        error(who .. ": radix4 algorithm requires a power-of-four length (got " .. tostring(n) .. ")", 2)
    end
    local re, im = {}, {}
    for i = 1, n do
        local r, i2 = parse_complex_entry(items[i], who)
        -- 分量必须是有限实数 (含实部或虚部)
        if r ~= r or i2 ~= i2 or r == HUGE or r == -HUGE or i2 == HUGE or i2 == -HUGE then
            error(who .. ": FFT entries must be finite numeric scalars", 2)
        end
        re[i], im[i] = r, i2
    end
    if inverse then
        -- 逆向 = 共轭 -> 正向 DFT -> 共轭 -> 除以 n, 复用同一套正向实现
        for i = 1, n do im[i] = -im[i] end
        dft_forward(re, im, n)
        for i = 1, n do
            im[i] = -im[i] / n
            re[i] = re[i] / n
        end
    else
        dft_forward(re, im, n)
    end
    -- 尺度清理: 相对最大分量的舍入噪声置 0
    local scale = 0
    for i = 1, n do
        local a = math.abs(re[i])
        local b = math.abs(im[i])
        if a > scale then scale = a end
        if b > scale then scale = b end
    end
    -- 阈值 = 最大分量模的 5*10^(-prec) 倍, 低于它视为数值噪声
    local snap = scale * 5 * 10 ^ (-prec)
    local out = {}
    for i = 1, n do
        local r, i2 = re[i], im[i]
        if math.abs(r) <= snap then r = 0.0 end
        if math.abs(i2) <= snap then i2 = 0.0 end
        out[i] = complex_node(r, i2, prec)
    end
    local ok, vnode = pcall(E.vector, out)
    if not ok then error(who .. ": failed to build output vector", 2) end
    return vnode
end

-- 正向快速 Fourier 变换入口
-- @param vec vector 节点或 Lua 数组 (分量为实数或复数)
-- @param opts 选项表 (precision 有效位数, algorithm 算法选择)
-- @return vector 节点, 每个分量为 complex(re, im)
function M.fft(vec, opts)
    return fft_core(vec, opts, false, "fft")
end

-- 逆向快速 Fourier 变换入口 (含 1/N 归一化)
-- @param vec vector 节点或 Lua 数组 (分量为实数或复数)
-- @param opts 选项表 (precision 有效位数, algorithm 算法选择)
-- @return vector 节点, 每个分量为 complex(re, im)
function M.inverse_fft(vec, opts)
    return fft_core(vec, opts, true, "inverse_fft")
end

-- 零填充辅助: 把向量补零到不小于 n 的最小 4 的幂 (1,4,16,64,...), 原分量按 15 位有效数字舍入
-- @param vec vector 节点或 Lua 数组
-- @return vector 节点, 长度为 next_pow4(n)
function M.fft_pad(vec)
    local items = vector_items(vec, "fft_pad")
    local n = #items
    if n < 1 then error("fft_pad: requires a nonempty vector", 2) end
    local prec = 15
    -- 目标长度: 1, 4, 16, 64, ...
    local target = next_pow4(n)
    local out = {}
    for i = 1, n do
        local r, i2 = parse_complex_entry(items[i], "fft_pad")
        if r ~= r or i2 ~= i2 or r == HUGE or r == -HUGE or i2 == HUGE or i2 == -HUGE then
            error("fft_pad: entries must be finite numeric scalars", 2)
        end
        out[i] = complex_node(r, i2, prec)
    end
    -- 尾部补零到目标长度
    for i = n + 1, target do out[i] = complex_node(0.0, 0.0, prec) end
    return E.vector(out)
end


return M
