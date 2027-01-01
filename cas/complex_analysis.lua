-- cas.complex_analysis: 复数运算与复分析
--
-- 约定
--   * 虚数单位是符号 I（core 已支持 I^k 化简）。复数也可用 call("complex", re, im) 表示。
--   * 本模块把一切非 I 符号视为实参数，对表达式做 "实部 + i*虚部" 的代数分离。
--   * 输出统一用 complex(re, im) 节点；当虚部化简为 0 时直接返回实数节点 re
--     （因此纯实数结果不会包成 complex(x,0)）。
--   * 无法分离的嵌套复函数调用保留为同名 call（如 real_part(f(z))）。
--
-- 导出（全部参数/返回值为 AST 节点，除注明外；var 可为字符串或符号节点）:
--   real_part(e)                      -> 节点      Re(e)
--   imag_part(e)                      -> 节点      Im(e)
--   conjugate(e)                      -> 节点      conj(e)
--   modulus(e)                        -> 节点      |e|
--   argument(e)                       -> 节点      arg(e)（主值 (-pi, pi]；e=0 报错）
--   complex_add(a, b)                 -> 节点      a + b
--   complex_subtract(a, b)            -> 节点      a - b
--   complex_multiply(a, b)            -> 节点      a * b
--   complex_divide(a, b)              -> 节点      a / b（b=0 报错）
--   polar_form(radius, angle)         -> 节点      radius*(cos(angle) + i*sin(angle))
--   nth_roots(e, n)                   -> vector    全部 n 个 n 次方根（n 正整数，k=0 为主根）
--   quadratic_roots(a, b, c)          -> vector    a*z^2+b*z+c=0 的两个根（+sqrt 在前）
--   circle_locus(center, radius, z)   -> 关系节点  |z - center| = radius
--   perpendicular_bisector_locus(p, q, z) -> 关系节点 |z - p| = |z - q|
--   residue(expr, z, center)          -> 节点      expr 在 z=center 的留数（Laurent 系数 -1）
--   cauchy_integral(expr, z, center, n) -> 节点    2*pi*I * Res_{z=center}( expr/(z-center)^n )，n>=1 整数
--   is_analytic(expr, z)              -> bool 节点/未求值 call
--       可判定时返回 true/false；无法判定（如未知函数 f(z)）返回未求值
--       call("is_analytic", expr, z)。
--   complex_log(e, side)              -> 节点      主值 ln(e)，side 控制支割线上下侧
--   branch_log10(e, side)             -> 节点      主值 log10(e)
--   branch_sqrt(e, side)              -> 节点      主值 sqrt(e)
--   branch_pow(base, exponent, side)  -> 节点      base^exponent（取主值分支）
--   branch_asin / branch_acos / branch_atan / branch_asinh / branch_acosh / branch_atanh(e, side)
--                                     -> 节点      对应反函数的指定支割侧取值
--   别名: branch_log、branch_ln 与 complex_log 等价。

local E = require("cas.expr")
local Nd = require("cas.node")
local N = require("cas.numbers")
local R = N.R
local S = require("cas.simplify")
local SE = require("cas.series")
local Num = require("cas.numeric")

local M = {}

------------------------------------------------------------------------------
-- 常量
------------------------------------------------------------------------------
local ZERO = E.num(0)
local ONE = E.num(1)
local TWO = E.num(2)
local NEG_ONE = E.num(-1)
local HALF = E.div(ONE, TWO)
local PI = E.sym("pi")
local I = E.sym("I")

------------------------------------------------------------------------------
-- 基础工具
------------------------------------------------------------------------------

-- 判断是否为 AST 节点（带字符串字段 k 的表）（任意 -> boolean）
local function is_node(x)
    return type(x) == "table" and type(x.k) == "string"
end

-- 把数字/字符串/节点统一转成 AST 节点，无法识别时报错（number|string|node, 调用方名 -> 节点）
local function coerce(e, who)
    if type(e) == "number" then return E.num(e) end
    if type(e) == "string" then return E.parse(e) end
    if is_node(e) then return e end
    error("complex_analysis" .. (who and ("." .. who) or "") .. ": expected an expression node/string/number", 3)
end

-- 节点是否字面上等于 0（只看 num/float，nil 视为非零）（节点|nil -> boolean）
local function is_zero(e)
    if e == nil then return false end
    if e.k == "num" then return R.is_zero(e.r) end
    if e.k == "float" then return e.v == 0 end
    return false
end

-- 节点是否字面上等于 1（只看 num/float）（节点 -> boolean）
local function is_one(e)
    if e.k == "num" then return R.is_one(e.r) end
    if e.k == "float" then return e.v == 1 end
    return false
end

------------------------------------------------------------------------------
-- 支切割方向约定
--   side = "upper"/"above"/"principal"/"right"/"+"  -> 从上半平面（或割线右侧）逼近
--   side = "lower"/"below"/"left"/"-"               -> 从下半平面（或割线左侧）逼近
--   split()/argument() 等隐式路径：负实部上的带符号零 E.float(-0.0) 表示下侧，
--   E.float(0.0) 表示上侧，精确的 num 0 表示主值（principal）。
------------------------------------------------------------------------------
local active_side = nil

-- 把多种方向写法规范化为 "upper"/"lower"，nil 原样返回（boolean|number|string|nil -> string|nil）
local function norm_side(side)
    if side == nil then return nil end
    if type(side) == "boolean" then return side and "upper" or "lower" end
    if type(side) == "number" then
        if side > 0 then return "upper" elseif side < 0 then return "lower" end
    end
    if type(side) == "string" then
        local t = side:lower()
        if t == "upper" or t == "above" or t == "principal" or t == "right" or t == "+" then return "upper" end
        if t == "lower" or t == "below" or t == "left" or t == "-" then return "lower" end
    end
    error("complex_analysis: invalid branch side '" .. tostring(side) .. "'", 3)
end

-- 是否为负零浮点 -0.0（借 1/v 的符号区分 ±0）（节点|nil -> boolean）
local function is_neg_zero(e)
    return e ~= nil and e.k == "float" and e.v == 0 and (1 / e.v) < 0
end

-- 当前路径是否应取割线下侧：显式 active_side 优先，否则看虚部是否负零（节点|nil -> boolean）
local function side_lower(b)
    if active_side ~= nil then return active_side == "lower" end
    return is_neg_zero(b)
end

-- 由零值浮点推断逼近方向：-0.0 为下侧，+0.0 为上侧，其余返回 nil（节点 -> string|nil）
local function zero_side(b)
    if b ~= nil and b.k == "float" and b.v == 0 then
        if (1 / b.v) < 0 then return "lower" end
        return "upper"
    end
    return nil
end

-- 综合显式方向与零值符号得到有效方向（节点 -> string|nil）
local function effective_side(b)
    if active_side ~= nil then return active_side end
    return zero_side(b)
end

-- 在指定支割方向下执行计算，结束后恢复原方向；异常原样重抛
-- @param side boolean|number|string|nil 方向描述，nil 表示沿用当前方向
-- @param fn   function 无参计算闭包
-- @return 透传 fn 的返回值
local function with_side(side, fn)
    local s = norm_side(side)
    local prev = active_side
    if s ~= nil then active_side = s end
    local ok, a, b = pcall(fn)
    active_side = prev
    if not ok then error(a, 0) end
    return a, b
end

-- 强制在给定方向下执行计算（忽略并覆盖原有方向），结束后恢复
-- @param side string|nil "upper" 或 "lower"
-- @param fn   function 无参计算闭包
-- @return 透传 fn 的返回值
local function in_side(side, fn)
    local prev = active_side
    active_side = side
    local ok, a, b = pcall(fn)
    active_side = prev
    if not ok then error(a, 0) end
    return a, b
end

-- 取整数节点的 Lua 整数，非整数节点返回 nil（节点 -> integer|nil）
local function int_of(e)
    if e and e.k == "num" and R.is_int(e.r) then
        return N.I.to_int(R.num(e.r))
    end
    return nil
end

-- 推断实数表达式的符号，供分支选择与化简使用
-- @param e 节点|nil 待判断的表达式
-- @return number|nil 1 / -1 / 0，无法确定时为 nil
local function sign_of(e)
    if e == nil then return nil end
    local k = e.k
    if k == "num" then return R.cmp(e.r, R.zero) end
    if k == "float" then
        if e.v > 0 then return 1 elseif e.v < 0 then return -1 else return 0 end
    end
    if k == "mul" then
        local s = 1
        for i = 1, #e.args do
            local t = sign_of(e.args[i])
            if t == nil then return nil end
            if t == 0 then return 0 end
            s = s * t
        end
        return s
    end
    if k == "pow" then
        local sb = sign_of(e.b)
        if sb == nil then return nil end
        if e.e.k == "num" then
            if R.is_int(e.e.r) then
                local n = N.I.to_int(R.num(e.e.r))
                if n then
                    if sb == 0 then return (n == 0) and 1 or 0 end
                    if n % 2 == 0 then return 1 end
                    return sb
                end
            else
                if sb > 0 then return 1 end
                if sb == 0 and R.cmp(e.e.r, R.zero) > 0 then return 0 end
            end
        end
        return nil
    end
    if k == "sym" then
        if e.name == "pi" or e.name == "e" or e.name == "phi" then return 1 end
        return nil
    end
    if k == "call" then
        if e.name == "exp" or e.name == "abs" or e.name == "cosh" then return 1 end
        if e.name == "gamma" then return nil end
        return nil
    end
    -- 数值常量表达式（如 2 - sqrt(3)）的符号
    local ok, v = pcall(Num.evaluate_number, e)
    if ok and type(v) == "number" and v == v then
        if v > 0 then return 1 elseif v < 0 then return -1 else return 0 end
    end
    return nil
end

-- 轻量强化简：先化简，规模不大时再展开化简（把 (2+2*sqrt(2))/2 变成 sqrt(2)+1）
-- @param e 节点|nil 待化简表达式
-- @return 节点|nil 化简结果；展开失败时回退到普通化简结果
local function strong(e)
    if e == nil then return e end
    e = E.simplify(e)
    -- 规模过大时跳过展开，避免表达式膨胀拖慢计算
    local ok, sz = pcall(Nd.size, e)
    if ok and sz and sz > 120 then return e end
    local ok2, v = pcall(function() return E.simplify(E.expand(e)) end)
    if ok2 and v ~= nil then return v end
    return e
end

-- 由实部/虚部构造结果节点；虚部为 0 时退化为纯实数节点
-- @param re,im    节点 实部与虚部
-- @param do_strong boolean|nil 是否额外做强化简
-- @return 节点 complex(re, im)；虚部为零时直接返回 re
local function mk(re, im, do_strong)
    re = E.simplify(re)
    im = E.simplify(im)
    if do_strong then
        re = strong(re)
        im = strong(im)
    end
    if is_zero(im) then return re end
    return E.call("complex", re, im)
end

-- 取变量名：符号节点取其名字，字符串原样返回，其余类型报错（节点|字符串 -> string）
local function varname(v, who)
    if type(v) == "string" then return v end
    if is_node(v) and v.k == "sym" then return v.name end
    error("complex_analysis" .. (who and ("." .. who) or "") .. ": variable must be a symbol or string", 3)
end

-- 取整数参数，接受 Lua 数值或整数节点（integer|node, 调用方名 -> integer）
local function integer_arg(n, who)
    if type(n) == "number" then
        if math.type(n) == "integer" then return n end
        local iv = math.tointeger(n)
        if iv then return iv end
        error("complex_analysis." .. who .. ": expected an integer", 3)
    end
    n = coerce(n, who)
    local iv = int_of(n)
    if iv == nil then error("complex_analysis." .. who .. ": expected an integer", 3) end
    return iv
end

-- 判断节点是否为未求值的 call（级数/留数等），用于决定是否保留原调用（节点 -> boolean）
local function is_unresolved(e)
    if e ~= nil and e.k == "call" then
        local n = e.name
        return n == "undefined" or n == "series_coefficient" or n == "laurent_series"
            or n == "series" or n == "residue" or n == "cauchy_integral" or n == "unevaluated"
            or n == "nth_roots" or n == "quadratic_roots" or n == "complex_add"
            or n == "complex_subtract" or n == "complex_multiply" or n == "complex_divide"
    end
    return false
end

------------------------------------------------------------------------------
-- 复数对 (re, im) 运算
------------------------------------------------------------------------------

-- 复数乘法 (a+bi)(c+di) = (ac-bd) + (ad+bc)i（四个节点 -> re, im 节点）
local function cmul_pairs(a, b, c, d)
    local re = E.sub(E.mul(a, c), E.mul(b, d))
    local im = E.add(E.mul(a, d), E.mul(b, c))
    return E.simplify(re), E.simplify(im)
end

-- 复数加法 (a+bi)+(c+di)（四个节点 -> re, im 节点）
local function cadd_pairs(a, b, c, d)
    return E.simplify(E.add(a, c)), E.simplify(E.add(b, d))
end

-- 复数减法 (a+bi)-(c+di)（四个节点 -> re, im 节点）
local function csub_pairs(a, b, c, d)
    return E.simplify(E.sub(a, c)), E.simplify(E.sub(b, d))
end

-- 复数除法 (a+bi)/(c+di)，分母有理化 c^2+d^2；分母为零时报错（四个节点 -> re, im 节点）
local function cdiv_pairs(a, b, c, d)
    local den = E.add(E.mul(c, c), E.mul(d, d))
    if is_zero(den) then
        error("complex_analysis: division by zero", 0)
    end
    local re = E.div(E.add(E.mul(a, c), E.mul(b, d)), den)
    local im = E.div(E.sub(E.mul(b, c), E.mul(a, d)), den)
    return E.simplify(re), E.simplify(im)
end

-- 复数模 |a+bi|；b=0 时保留符号信息（已知负值直接取 -a，未知则留 abs）（a, b 节点 -> 节点）
local function cmod(a, b)
    if is_zero(b) then
        local sa = sign_of(a)
        if sa and sa < 0 then return E.neg(a) end
        return E.call("abs", a)
    end
    return E.simplify(E.sqrt(E.add(E.mul(a, a), E.mul(b, b))))
end

-- 辐角主值 arg(a+bi) ∈ (-pi, pi]；a=b=0 时报错
-- @param a,b 节点 实部与虚部
-- @return 节点 辐角；无法判定符号时保留未求值的 arg/atan2 调用
local function arg_node(a, b)
    if is_zero(a) and is_zero(b) then
        error("complex_analysis: argument of zero is undefined", 0)
    end
    if is_zero(b) then
        local s = sign_of(a)
        if s == nil then return E.call("arg", a) end
        if s > 0 then return ZERO end
        if s < 0 then return side_lower(b) and E.neg(PI) or PI end
        error("complex_analysis: argument of zero is undefined", 0)
    end
    if is_zero(a) then
        local s = sign_of(b)
        if s == nil then
            local ok, v = pcall(Num.evaluate_number, b)
            if ok and type(v) == "number" and v == v then
                if v > 0 then s = 1 elseif v < 0 then s = -1 else s = 0 end
            end
        end
        if s == nil then return E.call("atan2", b, a) end
        if s > 0 then return E.div(PI, TWO) end
        if s < 0 then return E.neg(E.div(PI, TWO)) end
        error("complex_analysis: argument of zero is undefined", 0)
    end
    -- 常见精确角
    if E.equals(a, b) then return E.div(PI, E.num(4)) end
    if E.equals(a, E.neg(b)) then return E.div(E.mul(E.num(3), PI), E.num(4)) end
    -- 其余: atan2(虚部, 实部)
    return E.call("atan2", b, a)
end

-- 复平方根主值 sqrt(a+bi)，虚部的符号决定取哪一支
-- @param a,b 节点 被开方数的实部与虚部
-- @return 节点, 节点 根的实部与虚部
local function csqrt_pair(a, b)
    if is_zero(b) then
        if is_zero(a) then return ZERO, ZERO end
        local s = sign_of(a)
        if s and s < 0 then
            local im = E.sqrt(E.neg(a))
            if side_lower(b) then im = E.neg(im) end
            return ZERO, im
        end
        return E.sqrt(a), ZERO
    end
    local m = cmod(a, b)
    local re = E.sqrt(E.div(E.add(m, a), TWO))
    local inner = E.sqrt(E.div(E.sub(m, a), TWO))
    local s = sign_of(b)
    local im
    if s and s < 0 then
        im = E.neg(inner)
    elseif s and s > 0 then
        im = inner
    else
        im = E.mul(E.call("sign", b), inner)
    end
    return E.simplify(re), E.simplify(im)
end

-- 复指数 exp(a+bi) = e^a (cos b + i sin b)（a, b 节点 -> re, im 节点）
local function cexp_pair(a, b)
    local ea = E.call("exp", a)
    return E.simplify(E.mul(ea, E.call("cos", b))),
           E.simplify(E.mul(ea, E.call("sin", b)))
end

-- 复对数主值 ln(a+bi) = ln|z| + i arg(z)；z=0 报错（a, b 节点 -> re, im 节点）
local function cln_pair(a, b)
    local m = cmod(a, b)
    if is_zero(m) then error("complex_analysis: logarithm of zero is undefined", 0) end
    local re = E.call("ln", m)
    local im = arg_node(a, b)
    return re, im
end

-- 复数幂 (a+bi)^(p+qi)，取主值分支
-- @param a,b 节点 底数的实部与虚部
-- @param p,q 节点 指数的实部与虚部
-- @return 节点, 节点 幂的实部与虚部
local function cpow_pair(a, b, p, q)
    if is_zero(q) then
        local n = int_of(p)
        if n ~= nil then
            if n == 0 then return ONE, ZERO end
            if n < 0 then
                if is_zero(a) and is_zero(b) then
                    error("complex_analysis: division by zero in negative power", 0)
                end
                -- 负整数指数化成正指数求幂再取倒数，避免走 exp/ln 引入分支问题
                local rr, ri = cpow_pair(a, b, E.num(-n), ZERO)
                return cdiv_pairs(ONE, ZERO, rr, ri)
            end
            if n > 100000 then
                error("complex_analysis: exponent is too large", 0)
            end
            -- 快速幂：平方求底、按二进制位乘入结果
            local rr, ri = ONE, ZERO
            local br, bi = a, b
            local k = n
            while k > 0 do
                if k % 2 == 1 then rr, ri = cmul_pairs(rr, ri, br, bi) end
                k = k // 2
                if k > 0 then br, bi = cmul_pairs(br, bi, br, bi) end
            end
            return rr, ri
        end
        if is_zero(b) then
            -- 实数底、非整数实指数
            if is_zero(a) then
                local sp = sign_of(p)
                if sp and sp < 0 then error("complex_analysis: division by zero", 0) end
                if sp == 0 then return ONE, ZERO end
                return ZERO, ZERO
            end
            local s = sign_of(a)
            if s and s < 0 then
                -- 主值: |a|^p * exp(i*pi*p)
                local r = E.pow(E.neg(a), p)
                local re = E.mul(r, E.call("cos", E.mul(p, PI)))
                local im = E.mul(r, E.call("sin", E.mul(p, PI)))
                if side_lower(b) then im = E.neg(im) end
                return E.simplify(re), E.simplify(im)
            end
            return E.pow(a, p), ZERO
        end
        -- 有理指数 p=k/2^s 先反复开方，可保持精确根式
        if p.k == "num" and not R.is_int(p.r) then
            local num = N.I.to_int(R.num(p.r))
            local den = N.I.to_int(R.den(p.r))
            if num and den and den > 1 then
                local d, s = den, 0
                while d % 2 == 0 do d = d // 2; s = s + 1 end
                if d == 1 and s <= 4 then
                    local sr, si = a, b
                    for _ = 1, s do sr, si = csqrt_pair(sr, si) end
                    return cpow_pair(sr, si, E.num(num), ZERO)
                end
            end
        end
        -- 一般主值: exp(p * ln(z))
        local lr, li = cln_pair(a, b)
        return cexp_pair(E.mul(p, lr), E.mul(p, li))
    end
    -- 复指数: exp(w * ln(z))
    local lr, li = cln_pair(a, b)
    local wr, wi = cmul_pairs(p, q, lr, li)
    return cexp_pair(wr, wi)
end

------------------------------------------------------------------------------
-- 反三角 / 反双曲（主值支，带支割方向）
------------------------------------------------------------------------------

-- 尝试把节点数值化成实数，失败或得到非实数时返回 nil（节点 -> number|nil）
local function numeric_real_of(x)
    local ok, v = pcall(Num.evaluate_number, x)
    if ok and type(v) == "number" and v == v then return v end
    return nil
end

-- 判断实数参数是否落在该反函数的实值定义域内（符号参数保守视为在定义域内）
-- @param name string 反函数名（asin/acos/atanh/acosh 之一才有约束）
-- @param x    节点 参数
-- @return boolean 在实值定义域内为 true
local function real_unary_ok(name, x)
    if name == "asin" or name == "acos" or name == "atanh" then
        local v = numeric_real_of(x)
        if v ~= nil then return math.abs(v) <= 1 end
        return true
    elseif name == "acosh" then
        local v = numeric_real_of(x)
        if v ~= nil then return v >= 1 end
        return true
    end
    return true
end

-- 把浮点零替换成精确的 num 0，避免 ±0.0 干扰后续符号判断（节点 -> 节点）
local function strip_zero_float(x)
    if x.k == "float" and x.v == 0 then return ZERO end
    return x
end

-- asin z = -i ln(i z + sqrt(1 - z^2))（主值支）
-- @param a,b 节点 参数 z 的实部与虚部
-- @return 节点, 节点 asin z 的实部与虚部
local function c_asin(a, b)
    local ez = is_zero(b) and effective_side(b) or nil
    b = strip_zero_float(b)
    a = strip_zero_float(a)
    local z2r, z2i = cmul_pairs(a, b, a, b)
    local o_r, o_i = csub_pairs(ONE, ZERO, z2r, z2i)
    local sr, si
    if is_zero(b) and is_zero(o_i) and sign_of(o_r) ~= nil and sign_of(o_r) < 0 then
        -- 参数在实轴割线 |x|>=1 上：sqrt(1-z^2) 取哪一侧取决于 z 的逼近方向以及 Re z 的符号
        local sa = sign_of(a)
        local zside = ez or "upper"   -- 主值约定 = 从上侧 (+i0) 逼近
        local inner_lower
        if sa == nil then
            inner_lower = (zside == "lower")
        elseif sa > 0 then
            inner_lower = (zside == "upper")
        else
            inner_lower = (zside == "lower")
        end
        sr, si = in_side(inner_lower and "lower" or "upper", function() return csqrt_pair(o_r, o_i) end)
    else
        sr, si = csqrt_pair(o_r, o_i)
    end
    local tr, ti = cadd_pairs(E.neg(b), a, sr, si)
    if is_zero(tr) and is_zero(ti) then return ZERO, ZERO end
    local lr, li = cln_pair(tr, ti)
    -- -i (lr + i li) = li - i lr
    return E.simplify(li), E.simplify(E.neg(lr))
end

-- acos z = pi/2 - asin z
-- @param a,b 节点 参数 z 的实部与虚部
-- @return 节点, 节点 acos z 的实部与虚部
local function c_acos(a, b)
    local rr, ri = c_asin(a, b)
    return E.simplify(E.sub(E.div(PI, TWO), rr)), E.simplify(E.neg(ri))
end

-- atan z = (1/(2i)) [ln(1 + i z) - ln(1 - i z)]（主值支）
-- @param a,b 节点 参数 z 的实部与虚部
-- @return 节点, 节点 atan z 的实部与虚部
local function c_atan(a, b)
    local s = nil
    if b.k == "float" and b.v == 0 then b = ZERO end
    if a.k == "float" and a.v == 0 then s = zero_side(a); a = ZERO end
    -- 计算体：在已确定支割侧后按 1/(2i)[ln(1+iz) - ln(1-iz)] 展开
    local function body()
        local p1r, p1i = E.sub(ONE, b), a              -- 1 + i z = (1 - b) + i a
        local p2r, p2i = E.add(ONE, b), E.neg(a)       -- 1 - i z = (1 + b) - i a
        local l1r, l1i = cln_pair(p1r, p1i)
        local l2r, l2i = cln_pair(p2r, p2i)
        local dr, di = csub_pairs(l1r, l1i, l2r, l2i)
        -- 1/(2i) = -i/2: (x + i y)(-i/2) = y/2 - i x/2
        return E.simplify(E.div(di, TWO)), E.simplify(E.neg(E.div(dr, TWO)))
    end
    if s ~= nil then return in_side(s, body) end
    return body()
end

-- asinh z = ln(z + sqrt(1 + z^2))（主值支）
-- @param a,b 节点 参数 z 的实部与虚部
-- @return 节点, 节点 asinh z 的实部与虚部
local function c_asinh(a, b)
    local s = nil
    if b.k == "float" and b.v == 0 then
        s = zero_side(b); b = ZERO
    elseif a.k == "float" and a.v == 0 then
        s = zero_side(a)
    end
    a = strip_zero_float(a)
    -- 计算体：z + sqrt(1 + z^2) 取对数
    local function body()
        local z2r, z2i = cmul_pairs(a, b, a, b)
        local o_r, o_i = cadd_pairs(ONE, ZERO, z2r, z2i)
        local sr, si = csqrt_pair(o_r, o_i)
        local tr, ti = cadd_pairs(a, b, sr, si)
        if is_zero(tr) and is_zero(ti) then return ZERO, ZERO end
        return cln_pair(tr, ti)
    end
    if s ~= nil then return in_side(s, body) end
    return body()
end

-- acosh z = ln(z + sqrt(z - 1) sqrt(z + 1))（主值支）
-- @param a,b 节点 参数 z 的实部与虚部
-- @return 节点, 节点 acosh z 的实部与虚部
local function c_acosh(a, b)
    local s = nil
    if b.k == "float" and b.v == 0 then s = zero_side(b); b = ZERO end
    a = strip_zero_float(a)
    -- 计算体：拆成 sqrt(z-1)*sqrt(z+1) 两支开方，避免直接开方时的分支选取问题
    local function body()
        local am1r, am1i = csub_pairs(a, b, ONE, ZERO)
        local ap1r, ap1i = cadd_pairs(a, b, ONE, ZERO)
        local s1r, s1i = csqrt_pair(am1r, am1i)
        local s2r, s2i = csqrt_pair(ap1r, ap1i)
        local pr, pi = cmul_pairs(s1r, s1i, s2r, s2i)
        local tr, ti = cadd_pairs(a, b, pr, pi)
        if is_zero(tr) and is_zero(ti) then return ZERO, ZERO end
        return cln_pair(tr, ti)
    end
    if s ~= nil then return in_side(s, body) end
    return body()
end

-- atanh z = (1/2) ln((1 + z)/(1 - z))（主值支；z=1 为极点报错）
-- @param a,b 节点 参数 z 的实部与虚部
-- @return 节点, 节点 atanh z 的实部与虚部
local function c_atanh(a, b)
    local s = is_zero(b) and effective_side(b) or nil
    b = strip_zero_float(b)
    a = strip_zero_float(a)
    local nr, ni = cadd_pairs(ONE, ZERO, a, b)
    local dr, di = csub_pairs(ONE, ZERO, a, b)
    if is_zero(dr) and is_zero(di) then
        error("complex_analysis: atanh pole (z = 1)", 0)
    end
    local qr, qi = cdiv_pairs(nr, ni, dr, di)
    local lr, li
    if s ~= nil and is_zero(qi) then
        lr, li = in_side(s, function() return cln_pair(qr, qi) end)
    else
        lr, li = cln_pair(qr, qi)
    end
    return E.simplify(E.mul(HALF, lr)), E.simplify(E.mul(HALF, li))
end

------------------------------------------------------------------------------
-- 表达式 -> (re, im)
------------------------------------------------------------------------------

-- 前向声明：表达式分离的主函数，供下面的辅助函数和递归调用共用
local split

-- cos(a+bi) = cos a cosh b - i sin a sinh b（a, b 节点 -> re, im 节点）
local function trig_cos_split(a, b)
    return E.mul(E.call("cos", a), E.call("cosh", b)),
           E.neg(E.mul(E.call("sin", a), E.call("sinh", b)))
end

-- sin(a+bi) = sin a cosh b + i cos a sinh b（a, b 节点 -> re, im 节点）
local function trig_sin_split(a, b)
    return E.mul(E.call("sin", a), E.call("cosh", b)),
           E.mul(E.call("cos", a), E.call("sinh", b))
end

-- sinh(a+bi) = sinh a cos b + i cosh a sin b（a, b 节点 -> re, im 节点）
local function trig_sinh_split(a, b)
    return E.mul(E.call("sinh", a), E.call("cos", b)),
           E.mul(E.call("cosh", a), E.call("sin", b))
end

-- cosh(a+bi) = cosh a cos b + i sinh a sin b（a, b 节点 -> re, im 节点）
local function trig_cosh_split(a, b)
    return E.mul(E.call("cosh", a), E.call("cos", b)),
           E.mul(E.call("sinh", a), E.call("sin", b))
end

-- 视为全纯、可直接对复参数求值的一元函数名集合
local HOLOMORPHIC_CALLS = {
    exp = true, sin = true, cos = true, tan = true, cot = true, sec = true, csc = true,
    sinh = true, cosh = true, tanh = true, asin = true, acos = true, atan = true,
    asinh = true, acosh = true, atanh = true, ln = true, log10 = true,
    erf = true, erfc = true, gamma = true, expm1 = true, log1p = true,
}

-- 把一元函数在复参数上按公式展开为 (re, im)
-- @param name string 函数名
-- @param ps   table 已拆好的参数列表，ps[i] = { re, im }
-- @return 节点, 节点|nil 实部与虚部；不支持的函数返回 nil
local function eval_complex_call(name, ps)
    if #ps ~= 1 then return nil end
    local a, b = ps[1][1], ps[1][2]
    if name == "exp" then
        return cexp_pair(a, b)
    elseif name == "sin" then
        return trig_sin_split(a, b)
    elseif name == "cos" then
        return trig_cos_split(a, b)
    elseif name == "sinh" then
        return trig_sinh_split(a, b)
    elseif name == "cosh" then
        return trig_cosh_split(a, b)
    elseif name == "tan" then
        local sr, si = trig_sin_split(a, b)
        local cr, ci = trig_cos_split(a, b)
        return cdiv_pairs(sr, si, cr, ci)
    elseif name == "tanh" then
        local sr, si = trig_sinh_split(a, b)
        local cr, ci = trig_cosh_split(a, b)
        return cdiv_pairs(sr, si, cr, ci)
    elseif name == "cot" then
        local sr, si = trig_sin_split(a, b)
        local cr, ci = trig_cos_split(a, b)
        return cdiv_pairs(cr, ci, sr, si)
    elseif name == "sec" then
        local cr, ci = trig_cos_split(a, b)
        return cdiv_pairs(ONE, ZERO, cr, ci)
    elseif name == "csc" then
        local sr, si = trig_sin_split(a, b)
        return cdiv_pairs(ONE, ZERO, sr, si)
    elseif name == "ln" then
        return cln_pair(a, b)
    elseif name == "log10" then
        local lr, li = cln_pair(a, b)
        local d = E.call("ln", E.num(10))
        return E.simplify(E.div(lr, d)), E.simplify(E.div(li, d))
    elseif name == "sqrt" then
        return csqrt_pair(a, b)
    elseif name == "asin" then
        return c_asin(a, b)
    elseif name == "acos" then
        return c_acos(a, b)
    elseif name == "atan" then
        return c_atan(a, b)
    elseif name == "asinh" then
        return c_asinh(a, b)
    elseif name == "acosh" then
        return c_acosh(a, b)
    elseif name == "atanh" then
        return c_atanh(a, b)
    elseif name == "expm1" then
        local er, ei = cexp_pair(a, b)
        return E.sub(er, ONE), ei
    else
        return nil
    end
end

-- 把表达式分离为 (实部, 虚部)；把一切非 I 符号当作实参数递归处理
-- @param e 节点 待分离的表达式
-- @return 节点|nil 实部；无法分离时为 nil
-- @return 节点|nil 虚部（与实部同为 nil 或同为节点）
split = function(e)
    local k = e.k
    if k == "num" or k == "float" then return e, ZERO end
    if k == "sym" then
        if e.name == "I" then return ZERO, ONE end
        return e, ZERO
    end
    if k == "add" then
        local re, im = ZERO, ZERO
        for i = 1, #e.args do
            local ar, ai = split(e.args[i])
            if ar == nil then return nil end
            re = E.add(re, ar)
            im = E.add(im, ai)
        end
        return E.simplify(re), E.simplify(im)
    end
    if k == "mul" then
        local re, im = ONE, ZERO
        for i = 1, #e.args do
            local ar, ai = split(e.args[i])
            if ar == nil then return nil end
            re, im = cmul_pairs(re, im, ar, ai)
        end
        return re, im
    end
    if k == "pow" then
        local ar, ai = split(e.b)
        if ar == nil then return nil end
        local pr, pi = split(e.e)
        if pr == nil then return nil end
        return cpow_pair(ar, ai, pr, pi)
    end
    if k == "call" then
        local name = e.name
        local args = e.args
        if name == "complex" then
            if #args == 1 then return split(args[1]) end
            if #args ~= 2 then return nil end
            local ar, ai = split(args[1])
            if ar == nil then return nil end
            local br, bi = split(args[2])
            if br == nil then return nil end
            -- a + I*b, a=ar+i*ai, b=br+i*bi
            if br.k == "float" and br.v == 0 and is_zero(ai) and is_zero(bi) then
                return E.simplify(ar), br
            end
            if ar.k == "float" and ar.v == 0 and is_zero(ai) and is_zero(bi) then
                return ar, E.simplify(E.add(ai, br))
            end
            return E.simplify(E.sub(ar, bi)), E.simplify(E.add(ai, br))
        elseif name == "conjugate" or name == "conj" then
            if #args ~= 1 then return nil end
            local ar, ai = split(args[1])
            if ar == nil then return nil end
            return ar, E.neg(ai)
        elseif name == "real_part" or name == "Re" or name == "re" then
            if #args ~= 1 then return nil end
            local ar = split(args[1])
            if ar == nil then return nil end
            return ar, ZERO
        elseif name == "imag_part" or name == "Im" or name == "im" then
            if #args ~= 1 then return nil end
            local ar, ai = split(args[1])
            if ar == nil then return nil end
            return ai, ZERO
        elseif name == "abs" or name == "modulus" then
            if #args ~= 1 then return nil end
            local ar, ai = split(args[1])
            if ar == nil then return nil end
            return cmod(ar, ai), ZERO
        elseif name == "arg" or name == "argument" then
            if #args ~= 1 then return nil end
            local ar, ai = split(args[1])
            if ar == nil then return nil end
            return arg_node(ar, ai), ZERO
        end

        -- 一般函数: 先拆参数
        local ps = {}
        local all_real = true
        for i = 1, #args do
            local ar, ai = split(args[i])
            if ar == nil then return nil end
            ps[i] = { ar, ai }
            if not is_zero(ai) then all_real = false end
        end
        if all_real then
            local realargs = {}
            for i = 1, #args do realargs[i] = ps[i][1] end
            local trigger_complex = false
            if name == "ln" or name == "log10" then
                local s = sign_of(ps[1][1])
                if s == 0 then return nil end -- ln(0) 由 core 处理，但这里直接走复分支也无意义
                if s and s < 0 then trigger_complex = true end
            elseif name == "sqrt" then
                local s = sign_of(ps[1][1])
                if s and s < 0 then trigger_complex = true end
            elseif name == "asin" or name == "acos" or name == "atanh" or name == "acosh" then
                if not real_unary_ok(name, ps[1][1]) then trigger_complex = true end
            end
            -- 实参落在实值定义域内时保留原调用形式，避免把实数结果改写成 exp/ln 形式
            if not trigger_complex then
                return E.call(name, realargs), ZERO
            end
        end
        local rr, ri = eval_complex_call(name, ps)
        if rr == nil then return nil end
        return E.simplify(rr), E.simplify(ri)
    end
    return nil
end

------------------------------------------------------------------------------
-- 公共 API: 分解类
------------------------------------------------------------------------------

-- 统一入口：coerce 后分离实虚部，无法分离时返回 nil（表达式, 调用方名 -> re, im, 节点 | nil）
local function call_or_fail(name, orig, ...)
    local e = coerce(orig, name)
    local re, im = split(e)
    if re == nil then return nil end
    return re, im, e
end

-- 取实部 Re(e)，无法分离时保留未求值调用
-- @param e 节点|字符串|数字 表达式
-- @return 节点 实部；无法分离时为 real_part(e)
function M.real_part(e)
    e = coerce(e, "real_part")
    local re = split(e)
    if re == nil then return E.call("real_part", e) end
    return E.simplify(re)
end

-- 取虚部 Im(e)，无法分离时保留未求值调用
-- @param e 节点|字符串|数字 表达式
-- @return 节点 虚部；无法分离时为 imag_part(e)
function M.imag_part(e)
    e = coerce(e, "imag_part")
    local re, im = split(e)
    if re == nil then return E.call("imag_part", e) end
    return E.simplify(im)
end

-- 共轭 conj(e)
-- @param e 节点|字符串|数字 表达式
-- @return 节点 共轭；无法分离时为 conjugate(e)
function M.conjugate(e)
    e = coerce(e, "conjugate")
    local re, im = split(e)
    if re == nil then return E.call("conjugate", e) end
    return mk(re, E.neg(im))
end

-- 模 |e|
-- @param e 节点|字符串|数字 表达式
-- @return 节点 模长；无法分离时为 abs(e)
function M.modulus(e)
    e = coerce(e, "modulus")
    local re, im = split(e)
    if re == nil then return E.call("abs", e) end
    return cmod(re, im)
end

-- 辐角主值 arg(e) ∈ (-pi, pi]；e=0 时报错
-- @param e 节点|字符串|数字 表达式
-- @return 节点 辐角；无法分离时为 arg(e)
function M.argument(e)
    e = coerce(e, "argument")
    local re, im = split(e)
    if re == nil then return E.call("arg", e) end
    return arg_node(re, im)
end

------------------------------------------------------------------------------
-- 公共 API: 四则运算
------------------------------------------------------------------------------

-- 复数加法 a + b
-- @param a,b 节点|字符串|数字 加数
-- @return 节点 和；虚部为零时返回实数节点，无法分离时为未求值的 complex_add
function M.complex_add(a, b)
    a = coerce(a, "complex_add"); b = coerce(b, "complex_add")
    local ar, ai = split(a)
    local br, bi = split(b)
    if ar == nil or br == nil then return E.call("complex_add", a, b) end
    local re, im = cadd_pairs(ar, ai, br, bi)
    return mk(re, im)
end

-- 复数减法 a - b
-- @param a,b 节点|字符串|数字 被减数与减数
-- @return 节点 差；虚部为零时返回实数节点，无法分离时为未求值的 complex_subtract
function M.complex_subtract(a, b)
    a = coerce(a, "complex_subtract"); b = coerce(b, "complex_subtract")
    local ar, ai = split(a)
    local br, bi = split(b)
    if ar == nil or br == nil then return E.call("complex_subtract", a, b) end
    local re, im = csub_pairs(ar, ai, br, bi)
    return mk(re, im)
end

-- 复数乘法 a * b
-- @param a,b 节点|字符串|数字 因子
-- @return 节点 积；虚部为零时返回实数节点，无法分离时为未求值的 complex_multiply
function M.complex_multiply(a, b)
    a = coerce(a, "complex_multiply"); b = coerce(b, "complex_multiply")
    local ar, ai = split(a)
    local br, bi = split(b)
    if ar == nil or br == nil then return E.call("complex_multiply", a, b) end
    local re, im = cmul_pairs(ar, ai, br, bi)
    return mk(re, im)
end

-- 复数除法 a / b（b = 0 时报错）
-- @param a,b 节点|字符串|数字 被除数与除数
-- @return 节点 商；虚部为零时返回实数节点，无法分离时为未求值的 complex_divide
function M.complex_divide(a, b)
    a = coerce(a, "complex_divide"); b = coerce(b, "complex_divide")
    local ar, ai = split(a)
    local br, bi = split(b)
    if ar == nil or br == nil then return E.call("complex_divide", a, b) end
    local re, im = cdiv_pairs(ar, ai, br, bi)
    return mk(re, im)
end

-- 极坐标形式 radius*(cos angle + i*sin angle)
-- @param radius 节点|字符串|数字 半径
-- @param angle  节点|字符串|数字 辐角（弧度）
-- @return 节点 代数形式复数；虚部为零时返回实数节点
function M.polar_form(radius, angle)
    radius = coerce(radius, "polar_form"); angle = coerce(angle, "polar_form")
    local re = E.mul(radius, E.call("cos", angle))
    local im = E.mul(radius, E.call("sin", angle))
    return mk(re, im, true)
end

------------------------------------------------------------------------------
-- 根
------------------------------------------------------------------------------

-- 全部 n 个 n 次方根，按 w * exp(2*pi*i*k/n) 排列，k=0 为主根
-- @param e 节点|字符串|数字 被开方数
-- @param n integer|节点 次数，须为正整数（上限 10000）
-- @return vector 节点 长度为 n 的根向量；无法分离时返回未求值的 nth_roots
function M.nth_roots(e, n)
    e = coerce(e, "nth_roots")
    local deg = integer_arg(n, "nth_roots")
    if deg <= 0 then error("complex_analysis.nth_roots: degree must be positive", 2) end
    if deg > 10000 then error("complex_analysis.nth_roots: degree too large", 2) end
    local re, im = split(e)
    if re == nil then return E.call("nth_roots", e, E.num(deg)) end
    -- 0 的 n 次方根全部为 0
    if is_zero(re) and is_zero(im) then
        local roots = {}
        for k = 1, deg do roots[k] = ZERO end
        return E.vector(roots)
    end
    -- 先取主根，再依次乘以单位根的幂得到其余各根
    local rr, ri = cpow_pair(re, im, E.div(ONE, E.num(deg)), ZERO)
    local roots = { mk(rr, ri, true) }
    for k = 1, deg - 1 do
        local ang = E.div(E.mul(E.num(2 * k), PI), E.num(deg))
        local c = E.call("cos", ang)
        local s = E.call("sin", ang)
        local wr, wi = cmul_pairs(rr, ri, c, s)
        roots[#roots + 1] = mk(wr, wi, true)
    end
    return E.vector(roots)
end

-- 二次方程 a*z^2 + b*z + c = 0 的两个根（+sqrt 在前）
-- @param a,b,c 节点|字符串|数字 系数（a 不得为 0）
-- @return vector 节点 两根组成的向量；无法分离时返回未求值的 quadratic_roots
function M.quadratic_roots(a, b, c)
    a = coerce(a, "quadratic_roots"); b = coerce(b, "quadratic_roots"); c = coerce(c, "quadratic_roots")
    local ar, ai = split(a)
    local br, bi = split(b)
    local cr, ci = split(c)
    if ar == nil or br == nil or cr == nil then
        return E.call("quadratic_roots", a, b, c)
    end
    if is_zero(ar) and is_zero(ai) then
        error("complex_analysis.quadratic_roots: leading coefficient must be nonzero", 2)
    end
    -- D = b^2 - 4ac
    local b2r, b2i = cmul_pairs(br, bi, br, bi)
    local acr, aci = cmul_pairs(ar, ai, cr, ci)
    local f4r, f4i = cmul_pairs(E.num(4), ZERO, acr, aci)
    local dr, di = csub_pairs(b2r, b2i, f4r, f4i)
    local sr, si = csqrt_pair(dr, di)
    local nbr, nbi = E.neg(br), E.neg(bi)
    local p1r, p1i = cadd_pairs(nbr, nbi, sr, si)
    local p2r, p2i = csub_pairs(nbr, nbi, sr, si)
    local denr, deni = cmul_pairs(TWO, ZERO, ar, ai)
    if is_zero(denr) and is_zero(deni) then
        error("complex_analysis.quadratic_roots: leading coefficient must be nonzero", 2)
    end
    -- 分母为实数时直接逐部相除，配合强化简得到更紧凑的根式
    local function div_strong(nr, ni, dr2, di2)
        if is_zero(di2) then
            return strong(E.div(nr, dr2)), strong(E.div(ni, dr2))
        end
        local x, y = cdiv_pairs(nr, ni, dr2, di2)
        return strong(x), strong(y)
    end
    local r1r, r1i = div_strong(p1r, p1i, denr, deni)
    local r2r, r2i = div_strong(p2r, p2i, denr, deni)
    return E.vector({ mk(r1r, r1i), mk(r2r, r2i) })
end

------------------------------------------------------------------------------
-- 轨迹
------------------------------------------------------------------------------

-- 圆轨迹 |z - center| = radius
-- @param center 节点|字符串|数字 圆心
-- @param radius 节点|字符串|数字 半径
-- @param z      字符串|符号节点 动点变量名
-- @return 关系节点 abs(z - center) = radius
function M.circle_locus(center, radius, z)
    center = coerce(center, "circle_locus")
    radius = coerce(radius, "circle_locus")
    local zv
    if type(z) == "string" then zv = E.sym(z)
    elseif is_node(z) and z.k == "sym" then zv = z
    else error("complex_analysis.circle_locus: z must be a symbol/string", 2) end
    local dist = E.call("abs", E.sub(zv, center))
    return E.rel("=", dist, radius)
end

-- 线段 pq 的垂直平分线轨迹 |z - p| = |z - q|
-- @param p,q 节点|字符串|数字 两个定点
-- @param z   字符串|符号节点 动点变量名
-- @return 关系节点 abs(z - p) = abs(z - q)
function M.perpendicular_bisector_locus(p, q, z)
    p = coerce(p, "perpendicular_bisector_locus")
    q = coerce(q, "perpendicular_bisector_locus")
    local zv
    if type(z) == "string" then zv = E.sym(z)
    elseif is_node(z) and z.k == "sym" then zv = z
    else error("complex_analysis.perpendicular_bisector_locus: z must be a symbol/string", 2) end
    local left = E.call("abs", E.sub(zv, p))
    local right = E.call("abs", E.sub(zv, q))
    return E.rel("=", left, right)
end

------------------------------------------------------------------------------
-- 留数与柯西积分
------------------------------------------------------------------------------

-- 生成未占用过的符号名并登记到 used（used 表, 基础名 -> 新符号名）
local function fresh_symbol(used, base)
    local name = base
    local i = 0
    while used[name] do
        i = i + 1
        name = base .. i
    end
    used[name] = true
    return name
end

-- 递归收集表达式里的全部符号名写入 set（节点, set 表 -> 无返回值）
local function collect_symbols(e, set)
    if type(e) ~= "table" or type(e.k) ~= "string" then return end
    if e.k == "sym" then set[e.name] = true; return end
    for _, c in ipairs(Nd.children(e)) do collect_symbols(c, set) end
end

-- 把 f(t) 拆为 Σ t^p * F(1/t)，F 在 u=0 解析；用于本质奇点的留数
-- @param e     节点 待拆分表达式
-- @param tname string 展开变量名 t
-- @param uname string 倒数变量名 u（u = 1/t）
-- @param depth integer 递归深度，超过上限放弃
-- @return table|nil 项列表 { { p = 整数, F = 节点 }, ... }；无法拆分时为 nil
local function decompose_u(e, tname, uname, depth)
    if depth > 80 then return nil end
    if not Nd.depends(e, tname) then return { { p = 0, F = e } } end
    if e.k == "sym" then
        if e.name == tname then return { { p = 1, F = ONE } } end
        return { { p = 0, F = e } }
    end
    if e.k == "add" then
        local out = {}
        for i = 1, #e.args do
            local d = decompose_u(e.args[i], tname, uname, depth + 1)
            if d == nil then return nil end
            for j = 1, #d do out[#out + 1] = d[j] end
        end
        return out
    end
    if e.k == "mul" then
        local acc = { { p = 0, F = ONE } }
        for i = 1, #e.args do
            local d = decompose_u(e.args[i], tname, uname, depth + 1)
            if d == nil then return nil end
            local new = {}
            for a = 1, #acc do
                for b = 1, #d do
                    local p = acc[a].p + d[b].p
                    -- 幂次超出窗口直接放弃，防止项数爆炸
                    if p > 500 or p < -500 then return nil end
                    new[#new + 1] = { p = p, F = E.mul(acc[a].F, d[b].F) }
                end
            end
            acc = new
        end
        return acc
    end
    if e.k == "pow" then
        if e.b.k == "sym" and e.b.name == tname and not Nd.depends(e.e, tname) then
            local n = int_of(e.e)
            if n ~= nil and n <= 500 and n >= -500 then
                return { { p = n, F = ONE } }
            end
        end
        return nil
    end
    if e.k == "call" then
        local name = e.name
        if #e.args == 1 and (name == "exp" or name == "sin" or name == "cos"
            or name == "sinh" or name == "cosh" or name == "tanh"
            or name == "sec" or name == "csc" or name == "cot") then
            local arg = e.args[1]
            local arg_u = E.subs(arg, tname, E.div(ONE, E.sym(uname)))
            if Nd.depends(arg_u, tname) then return nil end
            -- 代入后仍含 t 说明不是纯 1/t 的函数；常数项求不出来也放弃
            local c0 = SE.series_coefficient(arg_u, uname, 0)
            if is_unresolved(c0) then return nil end
            return { { p = 0, F = E.call(name, arg_u) } }
        end
        return nil
    end
    return nil
end

-- 判断表达式是否含 t 的负幂次（即含 1/t 的极点因子）（节点, 变量名 -> boolean）
local function has_negative_t(e, tname)
    if not Nd.depends(e, tname) then return false end
    local k = e.k
    if k == "pow" then
        if e.e.k == "num" and R.cmp(e.e.r, R.zero) < 0 and Nd.depends(e.b, tname) then
            return true
        end
        return has_negative_t(e.b, tname) or has_negative_t(e.e, tname)
    elseif k == "add" or k == "mul" then
        for i = 1, #e.args do
            if has_negative_t(e.args[i], tname) then return true end
        end
        return false
    elseif k == "call" then
        for i = 1, #e.args do
            if has_negative_t(e.args[i], tname) then return true end
        end
        return false
    end
    return false
end

-- 在负幂次参数上会产生本质奇点的函数名集合
local ESSENTIAL_NAMES = {
    exp = true, sin = true, cos = true, sinh = true, cosh = true,
    tan = true, tanh = true, sec = true, csc = true, cot = true,
}

-- 判断表达式是否含本质奇点（如 exp(1/t)、sin(1/t)）（节点, 变量名 -> boolean）
local function has_essential(e, tname)
    if not Nd.depends(e, tname) then return false end
    local k = e.k
    if k == "call" then
        if ESSENTIAL_NAMES[e.name] and #e.args >= 1 then
            for i = 1, #e.args do
                if Nd.depends(e.args[i], tname) and has_negative_t(e.args[i], tname) then
                    return true
                end
            end
        end
        for i = 1, #e.args do
            if has_essential(e.args[i], tname) then return true end
        end
        return false
    elseif k == "add" or k == "mul" then
        for i = 1, #e.args do
            if has_essential(e.args[i], tname) then return true end
        end
        return false
    elseif k == "pow" then
        return has_essential(e.b, tname) or has_essential(e.e, tname)
    end
    return false
end

-- 把 complex(a,b) 改写为 a + I*b，供级数模块识别系数（节点 -> 节点）
local function replace_complex(e)
    local k = e.k
    if k == "call" then
        if e.name == "complex" then
            if #e.args == 1 then return replace_complex(e.args[1]) end
            if #e.args == 2 then
                local a = replace_complex(e.args[1])
                local b = replace_complex(e.args[2])
                return E.add(a, E.mul(I, b))
            end
        end
        local args = {}
        for i = 1, #e.args do args[i] = replace_complex(e.args[i]) end
        return E.call(e.name, args)
    elseif k == "add" or k == "mul" then
        local args = {}
        for i = 1, #e.args do args[i] = replace_complex(e.args[i]) end
        if k == "add" then return E.add(args) end
        return E.mul(args)
    elseif k == "pow" then
        return E.pow(replace_complex(e.b), replace_complex(e.e))
    elseif k == "vector" then
        local items = {}
        for i = 1, #e.items do items[i] = replace_complex(e.items[i]) end
        return E.vector(items)
    end
    return e
end

-- 由 decompose_u 的分解结果取各项 u^{-p-1} 系数并求和，即 t^{-1} 的系数（分解结果, u 变量名 -> 节点|nil）
local function residue_from_decomp(d, uname)
    local sum = ZERO
    for i = 1, #d do
        local n = d[i].p + 1
        if n >= 0 then
            local c = SE.series_coefficient(d[i].F, uname, n)
            if is_unresolved(c) then return nil end
            sum = E.add(sum, c)
        end
    end
    return E.simplify(sum)
end

-- 尝试把节点数值化成 (实部, 虚部) 两个数，失败返回 nil（节点 -> number, number | nil）
local function num_pair_of(node)
    local ok, v = pcall(Num.evaluate_number, node)
    if ok and type(v) == "number" and v == v then return v, 0.0 end
    local ok2, z = pcall(Num.evaluate_complex, node)
    if ok2 and type(z) == "table" and type(z[1]) == "number" and z[1] == z[1] and z[2] == z[2] then
        return z[1], z[2]
    end
    return nil
end

-- 非全纯（依赖共轭/模/辐角/实虚部）的函数名集合
local NON_HOLOMORPHIC = {
    abs = true, modulus = true, conjugate = true, conj = true,
    real_part = true, imag_part = true, arg = true, argument = true,
    Re = true, Im = true, re = true, im = true,
}

-- 判断表达式在给定中心是否落在主值支割线 / 支点上（此时留数、绕积分没有全纯邻域）
-- @param expr  节点 待检查的表达式
-- @param vname string 积分变量名
-- @param center 节点 展开中心（已替换掉变量）
-- @return boolean 落在支割线/支点上为 true
local function branch_cut_at(expr, vname, center)
    local hit = false
    local tol = 1e-9
    local map = { [vname] = center }
    -- 把函数参数代入 center 后数值化，再按对应函数的支割线判据检查
    local function check_arg(argnode, pred)
        if hit then return end
        local sub = Nd.subs_raw(argnode, map)
        local re, im = num_pair_of(sub)
        if re ~= nil and pred(re, im) then hit = true end
    end
    -- 深度优先扫描表达式树，一旦 hit 置位就提前返回
    local function scan(n)
        if hit or type(n) ~= "table" or type(n.k) ~= "string" then return end
        if n.k == "call" then
            local name = n.name
            if NON_HOLOMORPHIC[name] then
                for _, c in ipairs(n.args) do
                    if Nd.depends(c, vname) then hit = true; return end
                end
            end
            if #n.args == 1 then
                if name == "ln" or name == "log10" or name == "sqrt" then
                    check_arg(n.args[1], function(re, im)
                        return math.abs(im) <= tol and re <= 0
                    end)
                elseif name == "asin" or name == "acos" or name == "atanh" then
                    check_arg(n.args[1], function(re, im)
                        return math.abs(im) <= tol and math.abs(re) >= 1 - tol
                    end)
                elseif name == "acosh" then
                    check_arg(n.args[1], function(re, im)
                        return math.abs(im) <= tol and re <= 1 + tol
                    end)
                elseif name == "atan" or name == "asinh" then
                    check_arg(n.args[1], function(re, im)
                        return math.abs(re) <= tol and math.abs(im) >= 1 - tol
                    end)
                end
            end
            for _, c in ipairs(n.args) do scan(c) end
        elseif n.k == "pow" then
            local e = n.e
            -- 非整数次幂按 exp(e*ln(b)) 处理，底数为非正实数时同样在割线上
            if not (e and e.k == "num" and R.is_int(e.r)) then
                check_arg(n.b, function(re, im)
                    return math.abs(im) <= tol and re <= 0
                end)
            end
            scan(n.b); scan(n.e)
        elseif n.k == "rel" then
            scan(n.lhs); scan(n.rhs)
        else
            for _, c in ipairs(Nd.children(n)) do scan(c) end
        end
    end
    scan(expr)
    return hit
end

-- 表达式在 z = center 处的留数（Laurent 展开的 t^{-1} 系数）
-- @param expr   节点|字符串|数字 被展开的表达式
-- @param z      字符串|符号节点 变量
-- @param center 节点|字符串|数字 展开中心（不得含变量 z）
-- @return 节点 留数；落在支割线上或无法判定时返回未求值的 residue 调用
function M.residue(expr, z, center)
    expr = coerce(expr, "residue")
    local vname = varname(z, "residue")
    center = coerce(center, "residue")
    if Nd.depends(center, vname) then
        error("complex_analysis.residue: center must not depend on the variable", 2)
    end
    if branch_cut_at(expr, vname, center) then
        return E.call("residue", expr, E.sym(vname), center)
    end
    center = replace_complex(center)
    local used = {}
    collect_symbols(expr, used)
    collect_symbols(center, used)
    used[vname] = true
    local tname = fresh_symbol(used, "t")
    local uname = fresh_symbol(used, "u")
    local tnode = E.sym(tname)
    local unode = E.sym(uname)

    local target = replace_complex(expr)
    -- 中心平移并重命名为新变量 z = t + center
    local f = E.subs(target, vname, E.add(tnode, center))
    f = E.simplify(E.expand(f))

    if has_essential(f, tname) then
        -- 本质奇点: 尝试 Σ t^p F(1/t) 形式
        local fexp = E.simplify(E.expand(f))
        local d = decompose_u(fexp, tname, uname, 0)
        if d ~= nil then
            local r = residue_from_decomp(d, uname)
            if r ~= nil then
                local rr, ri = split(r)
                if rr ~= nil then return mk(rr, ri, true) end
                return r
            end
        end
        return E.call("residue", expr, E.sym(vname), center)
    end

    local coef = SE.series_coefficient(f, tname, -1)
    if not is_unresolved(coef) then
        local rr, ri = split(coef)
        if rr ~= nil then return mk(rr, ri, true) end
        return E.simplify(coef)
    end
    return E.call("residue", expr, E.sym(vname), center)
end

-- 柯西积分公式: 2*pi*I * Res_{z=center}( expr / (z-center)^n )
-- @param expr   节点|字符串|数字 被积函数表达式
-- @param z      字符串|符号节点 积分变量
-- @param center 节点|字符串|数字 展开中心（不得含变量 z）
-- @param n      integer|节点 分母阶数，须为正整数
-- @return 节点 积分值；落在支割线上或无法求值时返回未求值的 cauchy_integral 调用
function M.cauchy_integral(expr, z, center, n)
    expr = coerce(expr, "cauchy_integral")
    local vname = varname(z, "cauchy_integral")
    center = coerce(center, "cauchy_integral")
    local order = integer_arg(n, "cauchy_integral")
    if order <= 0 then
        error("complex_analysis.cauchy_integral: order must be positive", 2)
    end
    if Nd.depends(center, vname) then
        error("complex_analysis.cauchy_integral: center must not depend on the variable", 2)
    end
    local zv = E.sym(vname)
    if branch_cut_at(expr, vname, center) then
        return E.call("cauchy_integral", expr, zv, center, E.num(order))
    end
    local den = E.pow(E.sub(zv, center), E.num(order))
    local f = E.simplify(E.div(expr, den))
    local res = M.residue(f, vname, center)
    if is_unresolved(res) then
        return E.call("cauchy_integral", expr, zv, center, E.num(order))
    end
    local rr, ri = split(res)
    if rr == nil then
        return E.call("cauchy_integral", expr, zv, center, E.num(order))
    end
    -- 乘以 2*pi*I: (rr + i ri) * i*2*pi = -2*pi*ri + i*2*pi*rr
    local two_pi = E.mul(TWO, PI)
    local re = E.neg(E.mul(two_pi, ri))
    local im = E.mul(two_pi, rr)
    return mk(re, im, true)
end

------------------------------------------------------------------------------
-- 解析性 (全纯性) 判定
------------------------------------------------------------------------------

-- 对复合节点逐个子节点应用 f 并重建同类节点；任一子节点返回 nil 则整体返回 nil
-- @param e 节点 待变换节点
-- @param f function 子节点变换函数（节点 -> 节点|nil）
-- @return 节点|nil 重建后的节点
local function map_children(e, f)
    if e.k == "add" or e.k == "mul" then
        local args = {}
        for i = 1, #e.args do
            local v = f(e.args[i])
            if v == nil then return nil end
            args[i] = v
        end
        return (e.k == "add") and E.add(args) or E.mul(args)
    elseif e.k == "pow" then
        local b = f(e.b); if b == nil then return nil end
        local ex = f(e.e); if ex == nil then return nil end
        return E.pow(b, ex)
    elseif e.k == "call" then
        local args = {}
        for i = 1, #e.args do
            local v = f(e.args[i])
            if v == nil then return nil end
            args[i] = v
        end
        return E.call(e.name, args)
    elseif e.k == "rel" then
        local l = f(e.lhs); if l == nil then return nil end
        local r = f(e.rhs); if r == nil then return nil end
        return E.rel(e.op, l, r)
    elseif e.k == "vector" then
        local items = {}
        for i = 1, #e.items do
            local v = f(e.items[i])
            if v == nil then return nil end
            items[i] = v
        end
        return E.vector(items)
    elseif e.k == "matrix" then
        local items = {}
        for i = 1, #e.items do
            local v = f(e.items[i])
            if v == nil then return nil end
            items[i] = v
        end
        return E.matrix(e.rows, e.cols, items)
    end
    -- num/float/sym/inf/bool 等直接返回
    return e
end

-- 判断表达式关于 z 是否解析（全纯）：把 z 与 conj(z) 当作独立变量 z、w，检查化简后是否仍依赖 w
-- @param expr 节点|字符串|数字 标量表达式
-- @param z    字符串|符号节点 自变量
-- @return bool 节点 true/false；无法判定时为未求值的 is_analytic 调用
function M.is_analytic(expr, z)
    expr = coerce(expr, "is_analytic")
    local vname = varname(z, "is_analytic")
    if expr.k == "vector" or expr.k == "matrix" then
        error("complex_analysis.is_analytic: expression must be scalar", 2)
    end
    local used = {}
    collect_symbols(expr, used)
    used[vname] = true
    local wname = fresh_symbol(used, "__conj_z")
    local zn = E.sym(vname)
    local wn = E.sym(wname)
    local diff_mod = require("cas.diff")

    -- 把 z 与 conj(z) 视为独立变量 z, w
    local swap_zw
    swap_zw = function(e)
        if not Nd.depends(e, vname) and not Nd.depends(e, wname) then return e end
        if e.k == "sym" then
            if e.name == vname then return wn end
            if e.name == wname then return zn end
            return e
        end
        return map_children(e, swap_zw)
    end

    -- 用 z、w 重写表达式：共轭与实虚部/模/辐角都改写成 z、w 的有理式或根式
    local rep
    rep = function(e)
        if not Nd.depends(e, vname) and not Nd.depends(e, wname) then return e end
        local k = e.k
        if k == "sym" then
            if e.name == vname then return zn end
            if e.name == wname then return wn end
            return e
        end
        if k == "call" then
            local name = e.name
            local args = e.args
            if name == "conjugate" or name == "conj" then
                if #args ~= 1 then return nil end
                local u = rep(args[1]); if u == nil then return nil end
                return swap_zw(u)
            elseif name == "real_part" or name == "Re" or name == "re" then
                if #args ~= 1 then return nil end
                local u = rep(args[1]); if u == nil then return nil end
                return E.div(E.add(u, swap_zw(u)), TWO)
            elseif name == "imag_part" or name == "Im" or name == "im" then
                if #args ~= 1 then return nil end
                local u = rep(args[1]); if u == nil then return nil end
                return E.div(E.sub(u, swap_zw(u)), E.mul(TWO, I))
            elseif name == "abs" or name == "modulus" then
                if #args ~= 1 then return nil end
                local u = rep(args[1]); if u == nil then return nil end
                return E.sqrt(E.mul(u, swap_zw(u)))
            elseif name == "arg" or name == "argument" then
                if #args ~= 1 then return nil end
                local u = rep(args[1]); if u == nil then return nil end
                local uc = swap_zw(u)
                return E.div(E.sub(E.call("ln", u), E.call("ln", uc)), E.mul(TWO, I))
            elseif name == "complex" then
                if #args == 1 then return rep(args[1]) end
                if #args ~= 2 then return nil end
                local a = rep(args[1]); if a == nil then return nil end
                local b = rep(args[2]); if b == nil then return nil end
                return E.add(a, E.mul(I, b))
            elseif HOLOMORPHIC_CALLS[name] then
                local args2 = {}
                for i = 1, #args do
                    local v = rep(args[i])
                    if v == nil then return nil end
                    args2[i] = v
                end
                return E.call(name, args2)
            else
                return nil
            end
        end
        -- add/mul/pow/rel/...
        return map_children(e, rep)
    end

    local R_zw = rep(expr)
    if R_zw == nil then
        return E.call("is_analytic", expr, zn)
    end
    local simplified = E.simplify(E.expand(E.simplify(R_zw)))
    -- 化简后不再含 w，说明不依赖 conj(z)，即全纯
    if not Nd.depends(simplified, wname) then
        return E.bool(true)
    end
    local d = diff_mod.diff(simplified, wname)
    if is_unresolved(d) or (d.k == "call" and d.name == "diff") then
        return E.call("is_analytic", expr, zn)
    end
    -- 对 w 的偏导恒为零同样说明与 conj(z) 无关
    d = E.simplify(E.expand(E.simplify(d)))
    if is_zero(d) then return E.bool(true) end
    return E.bool(false)
end

------------------------------------------------------------------------------
-- 支切割显式 API (主值；side = "upper"/"lower" 等控制割线上下侧)
------------------------------------------------------------------------------

-- 主值复对数 ln(e)，可用 side 指定割线一侧
-- @param e    节点|字符串|数字 表达式
-- @param side boolean|number|string|nil 支割侧；nil 时从主值（上侧）取
-- @return 节点 ln(e)；e 为 0 时报错，无法分离时返回未求值的 ln(e)
function M.complex_log(e, side)
    e = coerce(e, "complex_log")
    return with_side(side, function()
        local a, b = split(e)
        if a == nil then return E.call("ln", e) end
        if is_zero(a) and is_zero(b) then
            error("complex_analysis: logarithm of zero is undefined", 0)
        end
        if is_zero(b) and sign_of(a) == nil then
            return E.call("ln", a)
        end
        local rr, ri = cln_pair(a, b)
        return mk(rr, ri, true)
    end)
end

-- 别名：branch_log、branch_ln 与 complex_log 等价
M.branch_log = M.complex_log
M.branch_ln = M.complex_log

-- 主值复对数 log10(e)，可用 side 指定割线一侧
-- @param e    节点|字符串|数字 表达式
-- @param side boolean|number|string|nil 支割侧
-- @return 节点 log10(e)；e 为 0 时报错
function M.branch_log10(e, side)
    e = coerce(e, "branch_log10")
    return with_side(side, function()
        local a, b = split(e)
        if a == nil then return E.call("log10", e) end
        if is_zero(a) and is_zero(b) then
            error("complex_analysis: logarithm of zero is undefined", 0)
        end
        local rr, ri = cln_pair(a, b)
        local d = E.call("ln", E.num(10))
        return mk(E.div(rr, d), E.div(ri, d), true)
    end)
end

-- 主值平方根 sqrt(e)，可用 side 指定割线一侧
-- @param e    节点|字符串|数字 表达式
-- @param side boolean|number|string|nil 支割侧
-- @return 节点 sqrt(e)；非负实数直接保留 sqrt 形式
function M.branch_sqrt(e, side)
    e = coerce(e, "branch_sqrt")
    return with_side(side, function()
        local a, b = split(e)
        if a == nil then return E.call("sqrt", e) end
        if is_zero(b) then
            local sg = sign_of(a)
            if sg and sg >= 0 then return E.sqrt(a) end
        end
        local rr, ri = csqrt_pair(a, b)
        return mk(rr, ri, true)
    end)
end

-- 主值幂 base^exponent，可用 side 指定割线一侧
-- @param base     节点|字符串|数字 底数
-- @param exponent 节点|字符串|数字 指数
-- @param side     boolean|number|string|nil 支割侧
-- @return 节点 幂值；0 的负次幂报错
function M.branch_pow(base, exponent, side)
    base = coerce(base, "branch_pow")
    exponent = coerce(exponent, "branch_pow")
    return with_side(side, function()
        local a, b = split(base)
        if a == nil then return E.call("pow", base, exponent) end
        local ep, eq = split(exponent)
        if ep == nil then return E.call("pow", base, exponent) end
        if is_zero(a) and is_zero(b) then
            if is_zero(ep) then return ONE end
            if sign_of(ep) and sign_of(ep) < 0 then
                error("complex_analysis: division by zero in negative power", 0)
            end
            return ZERO
        end
        local rr, ri = cpow_pair(a, b, ep, eq)
        return mk(rr, ri, true)
    end)
end

-- 反三角/反双曲主值支的复数实现分发表
local BRANCH_UNARY = {
    asin = c_asin, acos = c_acos, atan = c_atan,
    asinh = c_asinh, acosh = c_acosh, atanh = c_atanh,
}

-- 反三角/反双曲函数带支割侧的公共实现
-- @param name string 函数名（BRANCH_UNARY 的键）
-- @param e    节点|字符串|数字 参数
-- @param side boolean|number|string|nil 支割侧
-- @param who  string 调用方名称，用于 coerce 报错
-- @return 节点 函数值；实参落在实值定义域内时保留原调用形式
local function branch_unary(name, e, side, who)
    e = coerce(e, who)
    return with_side(side, function()
        local a, b = split(e)
        if a == nil then return E.call(name, e) end
        if is_zero(b) then
            local sg = sign_of(a)
            if sg == nil then return E.call(name, a) end
            if name == "atan" or name == "asinh" then
                return E.call(name, a)
            end
            if numeric_real_of(a) ~= nil and real_unary_ok(name, a) then
                return E.call(name, a)
            end
        end
        local rr, ri = BRANCH_UNARY[name](a, b)
        return mk(rr, ri, true)
    end)
end

-- asin 主值（带支割侧）（e, side -> 节点）
function M.branch_asin(e, side) return branch_unary("asin", e, side, "branch_asin") end
-- acos 主值（带支割侧）（e, side -> 节点）
function M.branch_acos(e, side) return branch_unary("acos", e, side, "branch_acos") end
-- atan 主值（带支割侧）（e, side -> 节点）
function M.branch_atan(e, side) return branch_unary("atan", e, side, "branch_atan") end
-- asinh 主值（带支割侧）（e, side -> 节点）
function M.branch_asinh(e, side) return branch_unary("asinh", e, side, "branch_asinh") end
-- acosh 主值（带支割侧）（e, side -> 节点）
function M.branch_acosh(e, side) return branch_unary("acosh", e, side, "branch_acosh") end
-- atanh 主值（带支割侧）（e, side -> 节点）
function M.branch_atanh(e, side) return branch_unary("atanh", e, side, "branch_atanh") end

return M
