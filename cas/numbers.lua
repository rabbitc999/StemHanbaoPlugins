-- cas.numbers: 精确有理数 (Rat)
-- 底层整数直接使用 Lua 5.4 内置的 64 位有符号整数 (Lua integer):
--   Rat : { n = integer, d = integer }   d > 0, gcd(|n|, d) = 1
-- 对外整数接口 M.I: 直接操作 Lua integer, 函数名与参数形式保持不变。
-- 导出: M.I 整数接口, M.R 有理数接口, M.rat / M.rat_norm / M.to_rat。
--   运算超出 [-2^63, 2^63-1] 范围时抛出 "integer overflow" 错误 (不再提供任意精度)。
local M = {}

------------------------------------------------------------------------------
-- 运行环境补全: lupa 内置 Lua 5.4 缺少部分 math 函数时的纯 Lua 回退 (宿主已提供则保留)
------------------------------------------------------------------------------
-- 双曲正弦回退（x -> number）
if not math.sinh then math.sinh = function(x) return (math.exp(x) - math.exp(-x)) / 2 end end
-- 双曲余弦回退（x -> number）
if not math.cosh then math.cosh = function(x) return (math.exp(x) + math.exp(-x)) / 2 end end
-- 双曲正切回退（x -> number）
if not math.tanh then math.tanh = function(x) local e = math.exp(2 * x); return (e - 1) / (e + 1) end end
-- 反双曲正弦回退（x -> number）
if not math.asinh then math.asinh = function(x) return math.log(x + math.sqrt(x * x + 1)) end end
-- 反双曲余弦回退（x -> number）
if not math.acosh then math.acosh = function(x) return math.log(x + math.sqrt(x * x - 1)) end end
-- 反双曲正切回退（x -> number）
if not math.atanh then math.atanh = function(x) return 0.5 * math.log((1 + x) / (1 - x)) end end
if not math.lcm then
    -- 最小公倍数回退: 先辗转求 gcd 再按 |a|/gcd*|b| 计算（a, b -> integer）
    math.lcm = function(a, b)
        if a == 0 or b == 0 then return 0 end
        local x, y = math.abs(a), math.abs(b)
        while y ~= 0 do x, y = y, x % y end
        return (math.abs(a) // x) * math.abs(b)
    end
end

------------------------------------------------------------------------------
-- 常量与前瞻声明
------------------------------------------------------------------------------
local MAX = math.maxinteger
local MIN = math.mininteger
local MIN_ABS_STR = "9223372036854775808"   -- |MIN|
local MAX_STR = "9223372036854775807"

-- 前瞻声明: toint 依赖 int_from_string, 若干整数运算也因互相引用而以函数变量形式延后赋值
local int_from_string, int_add, int_sub, int_mul, int_neg, int_div, int_divmod

------------------------------------------------------------------------------
-- 整数基础 (Lua integer)
------------------------------------------------------------------------------

-- 把 number/string 规整为 Lua integer, 其余类型或非整值抛错
-- @param v number|string 待转换的值
-- @return integer 对应的 Lua integer
local function toint(v)
    local t = type(v)
    if t == "number" then
        if math.type(v) == "integer" then return v end
        local i = math.tointeger(v)
        if i ~= nil then return i end
        error("not an integer: " .. tostring(v), 3)
    elseif t == "string" then
        return int_from_string(v)
    elseif t == "table" then
        error("not an integer: table", 3)
    end
    error("not an integer: " .. t, 3)
end

-- 解析十进制整数字符串为 Lua integer, 支持首尾空白、正负号与前导零
-- @param s string|number 数字文本 (number 直接转整数)
-- @return integer 解析结果, 越界时报 integer overflow
int_from_string = function(s)
    if type(s) == "number" then return toint(s) end
    if type(s) ~= "string" then error("invalid integer: " .. tostring(s)) end
    s = s:match("^%s*(.-)%s*$")
    local sign, digits = s:match("^([+-]?)(%d+)$")
    if not digits then error("invalid integer: " .. s) end
    digits = digits:gsub("^0+", "")
    if digits == "" then return 0 end
    local limit = (sign == "-") and MIN_ABS_STR or MAX_STR
    -- 先按位数与字典序拦截越界绝对值: tonumber 对超大整数会退化成浮点, 无法可靠判界
    if #digits > #limit or (#digits == #limit and digits > limit) then
        error("integer overflow: " .. s)
    end
    -- |MIN| = 2^63 没有对应的正数, 单独按负向构造
    if sign == "-" and digits == MIN_ABS_STR then return MIN end
    local v = tonumber(digits)
    v = math.tointeger(v)
    if v == nil then error("integer overflow: " .. s) end
    if sign == "-" then v = -v end
    return v
end

-- 恒等转换: 可接受的整数表示 -> Lua integer（n -> integer）
local function int_from_int(n)
    return toint(n)
end

-- 转十进制字符串（a -> string）
local function int_tostring(a)
    a = toint(a)
    return tostring(a)
end

-- 转 Lua 浮点数（a -> number）
local function int_to_number(a)
    return toint(a) + 0.0
end

-- 取整数值, 现为恒等返回（a -> integer）
local function int_to_int(a)
    return toint(a)
end

-- 加法内核: 两操作数均已是 Lua integer, 检测回绕后返回
-- @param a integer 左操作数
-- @param b integer 右操作数
-- @return integer 和, 溢出时抛错
local function int_add_impl(a, b)
    local r = a + b
    -- 同号相加而结果异号(或为零)即发生回绕
    if (a > 0 and b > 0 and r < 0) or (a < 0 and b < 0 and r >= 0) then
        error("integer overflow in add")
    end
    return r
end
-- 整数加法（a, b -> integer）
int_add = function(a, b) return int_add_impl(toint(a), toint(b)) end

-- 整数减法: 先按边界判断是否溢出再相减
-- @param a integer 被减数
-- @param b integer 减数
-- @return integer 差
int_sub = function(a, b)
    a = toint(a); b = toint(b)
    -- b 为负只需防上溢 (a > MAX + b), b 为正只需防下溢 (a < MIN + b)
    if b < 0 then
        if a > MAX + b then error("integer overflow in sub") end
    elseif b > 0 then
        if a < MIN + b then error("integer overflow in sub") end
    end
    return a - b
end

-- 整数乘法: 先处理 0 与 MIN 两个特殊值, 再用绝对值与 MAX // q 预判溢出
-- @param a integer 左操作数
-- @param b integer 右操作数
-- @return integer 积
int_mul = function(a, b)
    a = toint(a); b = toint(b)
    if a == 0 or b == 0 then return 0 end
    -- MIN 取负会溢出, 只有 MIN * 1 合法, 其余直接报溢出
    if a == MIN then
        if b == 1 then return MIN end
        error("integer overflow in mul")
    end
    if b == MIN then
        if a == 1 then return MIN end
        error("integer overflow in mul")
    end
    local neg = (a < 0) ~= (b < 0)
    local p = a < 0 and -a or a
    local q = b < 0 and -b or b
    -- 用 p > MAX // q 预判 p*q 是否越界, 避免相乘回绕
    if p > MAX // q then error("integer overflow in mul") end
    local r = p * q
    if neg then return -r end
    return r
end

-- 取负, MIN 没有正数对应故溢出（a -> integer）
int_neg = function(a)
    a = toint(a)
    if a == MIN then error("integer overflow in neg") end
    return -a
end

-- 取绝对值, MIN 溢出（a -> integer）
local function int_abs(a)
    a = toint(a)
    if a == MIN then error("integer overflow in abs") end
    return a < 0 and -a or a
end

-- 按绝对值比较两个整数（a, b -> -1|0|1）
-- |MIN| = 2^63 无法用 integer 表示, 单独先处理
local function int_cmp_abs(a, b)
    if a == MIN or b == MIN then
        if a == MIN and b == MIN then return 0 end
        return a == MIN and 1 or -1
    end
    local pa = a < 0 and -a or a
    local pb = b < 0 and -b or b
    if pa ~= pb then return pa < pb and -1 or 1 end
    return 0
end

-- 整数比较（a, b -> -1|0|1）
local function int_cmp(a, b)
    a = toint(a); b = toint(b)
    if a ~= b then return a < b and -1 or 1 end
    return 0
end

-- 是否为零（a -> boolean）
local function int_is_zero(a) return toint(a) == 0 end
-- 是否为一（a -> boolean）
local function int_is_one(a) return toint(a) == 1 end

-- 截断除法 (向零取整): 返回商和余数, 余数符号与被除数一致
-- @param a integer 被除数
-- @param b integer 除数 (为 0 时报错)
-- @return integer 商 (向零取整)
-- @return integer 余数 (与 a 同号或为 0)
int_divmod = function(a, b)
    a = toint(a); b = toint(b)
    if b == 0 then error("division by zero") end
    if a == 0 then return 0, 0 end
    if a == MIN and b == -1 then error("integer overflow in div") end
    local q = a // b
    local r = a % b
    -- Lua 的 // 与 % 向下取整, 异号且有余数时把商加 1、余数减 b 校正为向零截断
    if r ~= 0 and ((a < 0) ~= (b < 0)) then
        q = q + 1
        r = r - b
    end
    return q, r
end

-- 整数除法, 只返回商（a, b -> integer）
int_div = function(a, b)
    local q = int_divmod(a, b)
    return q
end

-- 整数取余, 只返回余数（a, b -> integer）
local function int_mod(a, b)
    local _, r = int_divmod(a, b)
    return r
end

-- 辗转相除求最大公约数, 返回非负值（a, b -> integer）
local function int_gcd(a, b)
    a = int_abs(a); b = int_abs(b)
    while b ~= 0 do
        a, b = b, a % b
    end
    return a
end

-- 最小公倍数: 先除以 gcd 再相乘, 减小中间溢出（a, b -> integer）
local function int_lcm(a, b)
    a = toint(a); b = toint(b)
    if a == 0 or b == 0 then return 0 end
    local g = int_gcd(a, b)
    return int_mul(int_div(int_abs(a), g), int_abs(b))
end

-- 非负整数幂, 二进制快速幂
-- @param a integer 底数
-- @param e integer|table 指数 (非负; 也接受整数 Rat)
-- @return integer 幂值, 溢出时抛错
local function int_pow(a, e)
    a = toint(a)
    if type(e) == "table" then e = int_to_int(e) end
    e = toint(e)
    if e < 0 then error("negative exponent in int_pow") end
    local result = 1
    local base = a
    -- 二进制快速幂: 指数最低位为 1 时乘入 result, 每轮指数右移并平方底数
    while e > 0 do
        if (e & 1) == 1 then result = int_mul(result, base) end
        e = e >> 1
        if e > 0 then base = int_mul(base, base) end
    end
    return result
end

-- 整数平方根: 返回 floor(sqrt(a)) 以及是否精确
-- @param a integer 非负数
-- @return integer 下取整的平方根
-- @return boolean a 是否为完全平方数
local function int_isqrt(a)
    a = toint(a)
    if a < 0 then error("sqrt of negative") end
    if a < 2 then return a, true end
    local x = math.tointeger(math.floor(math.sqrt(a)))
    if x == nil then x = 1 end
    if x < 1 then x = 1 end
    -- 以浮点开方为起点: 用 x > MAX // x 代替 x*x > MAX 防止溢出, 向下修正
    while x > MAX // x or x * x > a do x = x - 1 end
    local y = x + 1
    -- 再向上修正到 (x+1)^2 > a, 此时 x 即 floor(sqrt(a))
    while y <= MAX // y and y * y <= a do
        x = y
        y = x + 1
    end
    return x, x * x == a
end

-- 非负整数幂比较: 判断 x^n <= a 是否成立 (x >= 1)
-- @param x integer 底数
-- @param n integer 指数
-- @param a integer 比较上界
-- @return boolean x^n <= a 是否成立
local function le_pow(x, n, a)
    if x <= 1 then return true end
    if n > 63 then return false end
    local p = 1
    for _ = 1, n do
        -- 用 p > a // x 预判 p*x 是否超过 a, 避免乘法溢出
        if p > a // x then return false end
        p = p * x
    end
    return true
end

-- 整数 n 次根: 返回 floor(a^(1/n)) (向零取整), 以及是否精确
-- @param a integer 被开方数 (负值仅在 n 为奇数时有实根)
-- @param n integer 根指数, 必须为正整数
-- @return integer|nil 根; 偶次根对负数返回 nil
-- @return boolean 是否为完全 n 次幂
local function int_iroot(a, n)
    n = math.tointeger(n)
    if not n or n <= 0 then error("invalid root index") end
    a = toint(a)
    if n == 1 then return a, true end
    if a < 0 then
        if n % 2 == 0 then return nil, false end
        if a == MIN then
            -- |MIN| = 2^63, 超出正数范围, 单独处理
            if 63 % n == 0 then
                local r = 1 << (63 // n)
                return -r, true
            end
            -- 2^63 无法用 integer 表示, 这里用浮点乘方估算再由下面的循环下调, 保证 x^n <= 2^63
            local x = math.floor(2 ^ (63 / n))
            -- 以浮点连乘计算 xx 的 n 次幂, 仅在 |MIN| 分支做估算校正（xx -> float）
            local function p2(xx)
                local p = 1.0
                for _ = 1, n do p = p * xx end
                return p
            end
            while x > 0 and p2(x) > 9223372036854775808.0 do x = x - 1 end
            return -x, false
        end
        local r, exact = int_iroot(-a, n)
        if r == nil then return nil, false end
        return -r, exact
    end
    if a == 0 then return 0, true end
    if a == 1 then return 1, true end
    -- 浮点估算初值, 下面先把它修正为满足 hi^n > a 的开区间上界
    local est = a ^ (1 / n)
    local hi = math.floor(est) + 1
    hi = math.tointeger(hi) or MAX
    if hi > MAX then hi = MAX end
    if hi < 2 then hi = 2 end
    if hi > a then hi = a end
    -- 浮点估计偏小时逐步上调 hi, 直到 hi^n > a
    while le_pow(hi, n, a) do
        if hi >= MAX then break end
        hi = hi + 1
    end
    -- 二分: lo^n <= a < hi^n
    local lo = 1
    while hi - lo > 1 do
        local mid = lo + (hi - lo) // 2
        if le_pow(mid, n, a) then lo = mid else hi = mid end
    end
    if lo == 1 then return 1, a == 1 end
    -- 精确性检查: lo^n == a
    local p = 1
    local exact = true
    for _ = 1, n do
        if p > a // lo then exact = false; break end
        p = p * lo
    end
    if exact then exact = (p == a) end
    return lo, exact
end

------------------------------------------------------------------------------
-- 导出: 整数接口 M.I (各函数接受 integer|string|number, 统一返回 Lua integer)
------------------------------------------------------------------------------
M.I = {
    from_int = int_from_int,
    from_string = int_from_string,
    tostring = int_tostring,
    to_number = int_to_number,
    to_int = int_to_int,
    add = int_add, sub = int_sub, mul = int_mul, divmod = int_divmod,
    div = int_div, mod = int_mod, gcd = int_gcd, lcm = int_lcm,
    neg = int_neg, abs = int_abs, cmp = int_cmp, cmp_abs = int_cmp_abs,
    pow = int_pow, isqrt = int_isqrt, iroot = int_iroot,
    is_zero = int_is_zero, is_one = int_is_one,
    ZERO = 0, ONE = 1,
}

------------------------------------------------------------------------------
-- 有理数 (n, d 均为 Lua integer, d > 0, 既约)
------------------------------------------------------------------------------

-- 共享的有理数常量 (只读约定: 调用方不得原地修改)
local R_ZERO = { n = 0, d = 1 }
local R_ONE = { n = 1, d = 1 }
local R_NEG_ONE = { n = -1, d = 1 }

-- 规范化有理数: 把符号统一到分子并约分, 零返回共享常量 R_ZERO
-- @param n integer 候选分子
-- @param d integer 候选分母 (非 0, 由调用方保证)
-- @return table 既约有理数 { n = integer, d = integer }, d > 0
local function rat_norm(n, d)
    if n == 0 then return R_ZERO end
    if d < 0 then
        n = int_neg(n)
        d = int_neg(d)
    end
    local g = int_gcd(n, d)
    if g ~= 1 then
        n = n // g
        d = d // g
    end
    return { n = n, d = d }
end

-- 构造有理数: 已是 { n, d } 表时原样返回, 否则规整参数后约分
-- @param n integer|string|table 分子, 或已有有理数表
-- @param d integer|string|nil 分母, 省略时取 1
-- @return table 既约有理数 { n, d }, d > 0
local function rat(n, d)
    -- 快速路径: 传入的已是规范有理数表, 直接复用, 不再重新约分
    if type(n) == "table" and n.n ~= nil and n.d ~= nil and d == nil then return n end
    n = toint(n)
    if d == nil then d = 1 else d = toint(d) end
    if d == 0 then error("division by zero") end
    if d < 0 then
        n = int_neg(n)
        d = int_neg(d)
    end
    if n == 0 then return R_ZERO end
    local g = int_gcd(n, d)
    if g ~= 1 then
        n = n // g
        d = d // g
    end
    return { n = n, d = d }
end

-- 是否为零（r -> boolean）
local function rat_is_zero(r) return r.n == 0 end
-- 是否等于 1（r -> boolean）
local function rat_is_one(r) return r.n == 1 and r.d == 1 end
-- 是否为整数, 即分母为 1（r -> boolean）
local function rat_is_int(r) return r.d == 1 end

-- 加法: 先求分母 gcd, 用 lcm 代替分母直乘, 减少中间结果溢出
-- @param a table 有理数 { n, d }
-- @param b table 有理数 { n, d }
-- @return table 既约有理数 (a + b)
local function rat_add(a, b)
    if a.n == 0 then return b end
    if b.n == 0 then return a end
    local d1, d2 = a.d, b.d
    if d1 == d2 then return rat_norm(int_add(a.n, b.n), d1) end
    local g = int_gcd(d1, d2)
    local d1g = d1 // g
    local d2g = d2 // g
    local n = int_add(int_mul(a.n, d2g), int_mul(b.n, d1g))
    if n == 0 then return R_ZERO end
    local l = int_mul(d1g, d2) -- lcm(d1, d2)
    -- gcd(n, l) 必然整除 g, 只需与 g 约分
    local g2 = int_gcd(n, g)
    if g2 ~= 1 then
        n = n // g2
        l = l // g2
    end
    return { n = n, d = l }
end

-- 减法: 取 b 的相反数再做加法（a, b -> 有理数）
local function rat_sub(a, b)
    if b.n == 0 then return a end
    return rat_add(a, { n = int_neg(b.n), d = b.d })
end

-- 乘法: 先交叉约分再相乘, 避免中间乘积提前溢出
-- @param a table 有理数 { n, d }
-- @param b table 有理数 { n, d }
-- @return table 既约有理数 (a * b)
local function rat_mul(a, b)
    if a.n == 0 or b.n == 0 then return R_ZERO end
    local g1 = int_gcd(a.n, b.d)
    local g2 = int_gcd(b.n, a.d)
    local n1, d2 = a.n // g1, b.d // g1
    local n2, d1 = b.n // g2, a.d // g2
    return { n = int_mul(n1, n2), d = int_mul(d1, d2) }
end

-- 除法: 交叉约分后再相乘, 并把结果分母整理为正
-- @param a table 有理数 (被除数)
-- @param b table 有理数 (除数, 分子非 0)
-- @return table 既约有理数 (a / b)
local function rat_div(a, b)
    if b.n == 0 then error("division by zero") end
    if a.n == 0 then return R_ZERO end
    local g1 = int_gcd(a.n, b.n)
    local g2 = int_gcd(b.d, a.d)
    local n = int_mul(a.n // g1, b.d // g2)
    local d = int_mul(a.d // g2, b.n // g1)
    if d < 0 then
        n = int_neg(n)
        d = int_neg(d)
    end
    return { n = n, d = d }
end

-- 取相反数（a -> 有理数）
local function rat_neg(a)
    if a.n == 0 then return a end
    return { n = int_neg(a.n), d = a.d }
end

-- 取绝对值（a -> 有理数）
local function rat_abs(a)
    if a.n >= 0 then return a end
    return { n = int_neg(a.n), d = a.d }
end

-- 取倒数, 零没有倒数（a -> 有理数）
local function rat_inv(a)
    if a.n == 0 then error("division by zero") end
    local n, d = a.d, a.n
    if d < 0 then
        n = int_neg(n)
        d = int_neg(d)
    end
    return { n = n, d = d }
end

-- 比较: 用连分数式整数除法逐位比较, 避免交叉相乘溢出 (分母恒正)
-- @param a table 有理数 { n, d }
-- @param b table 有理数 { n, d }
-- @return integer -1/0/1 表示 a < b、a == b、a > b
local function rat_cmp(a, b)
    local an, ad, bn, bd = a.n, a.d, b.n, b.d
    local flip = 1
    while true do
        local qa = an // ad
        local qb = bn // bd
        -- 整数商首次不同即定序, flip 记录此前取倒数造成的序反转
        if qa ~= qb then
            local c = qa < qb and -1 or 1
            return flip * c
        end
        local ra = an - qa * ad
        local rb = bn - qb * bd
        -- 有一方小数部分为 0: 另一方非零则其为大者; 双方都为 0 则相等
        if ra == 0 or rb == 0 then
            if ra == 0 and rb == 0 then return 0 end
            local c = (ra == 0) and -1 or 1
            return flip * c
        end
        -- 取小数部分的倒数继续比较: b 的倒数放左、a 的倒数放右, 并翻转符号抵消序反转
        an, ad, bn, bd = bd, rb, ad, ra
        flip = -flip
    end
end

-- 有理数幂: 负指数先取倒数, 再对分子分母分别乘方
-- @param a table 有理数 { n, d }
-- @param e integer|table 整数指数 (也接受整数 Rat)
-- @return table 既约有理数 (a ^ e)
local function rat_pow(a, e)
    if type(e) == "table" then e = int_to_int(e) end
    e = toint(e)
    if e == 0 then return R_ONE end
    if a.n == 0 then
        if e < 0 then error("division by zero") end
        return R_ZERO
    end
    if e < 0 then
        a = rat_inv(a)
        e = -e
    end
    if a.n == 1 and a.d == 1 then return R_ONE end
    return rat_norm(int_pow(a.n, e), int_pow(a.d, e))
end

-- 转十进制文本: 分母为 1 时只写分子（a -> string）
local function rat_tostring(a)
    if a.d == 1 then return tostring(a.n) end
    return tostring(a.n) .. "/" .. tostring(a.d)
end

-- 转浮点近似值（a -> number）
local function rat_to_number(a)
    if a.n == 0 then return 0.0 end
    return a.n / a.d
end

-- 取分子（a -> integer）
local function rat_num(a) return a.n end
-- 取分母（a -> integer）
local function rat_den(a) return a.d end

-- 向下取整为有理数（a -> 有理数）
local function rat_floor(a)
    if a.d == 1 then return a end
    return rat(a.n // a.d, 1)
end

-- 向上取整为有理数（a -> 有理数）
local function rat_ceil(a)
    if a.d == 1 then return a end
    local q = a.n // a.d
    if a.n % a.d ~= 0 then q = q + 1 end
    return rat(q, 1)
end

-- 精确开方: 分子分母分别开方, 均为完全平方时返回其正平方根, 否则返回 nil
-- @param a table 有理数 { n, d }
-- @return table|nil 平方根有理数; 负数或不是完全平方时返回 nil
local function rat_sqrt(a)
    if a.n < 0 then return nil end
    local rn, en = int_isqrt(a.n)
    if not en then return nil end
    local rd, ed = int_isqrt(a.d)
    if not ed then return nil end
    return rat_norm(rn, rd)
end

-- 精确 n 次根: 分子分母分别开 n 次方, 均为完全 n 次幂时返回根
-- @param a table 有理数 { n, d } (负数仅奇次根可处理)
-- @param n integer 根指数 (正整数)
-- @return table|nil 精确根; 不满足条件时返回 nil
local function rat_nthroot(a, n)
    n = math.tointeger(n)
    if not n or n <= 0 then return nil end
    if a.n < 0 and n % 2 == 0 then return nil end
    local rn, en = int_iroot(a.n, n)
    if rn == nil or not en then return nil end
    local rd, ed = int_iroot(a.d, n)
    if not ed then return nil end
    return rat_norm(rn, rd)
end

-- 解析数字文本: 可选符号, 整数, 分式 "a/b", 有限小数 "1.25", 循环小数 "0.(3)" 与 "1.2(34)", 科学计数法 "1e-10"
-- @param s string 数字文本 (允许首尾空白)
-- @return table 既约有理数 { n, d }
local function rat_from_string(s)
    s = s:match("^%s*(.-)%s*$")
    -- 先剥离符号, 后面只解析非负文本, 最后再统一施加符号
    local sign = 1
    if s:sub(1, 1) == "-" then sign = -1; s = s:sub(2)
    elseif s:sub(1, 1) == "+" then s = s:sub(2) end
    -- 分式 a/b
    local num, den = s:match("^(%d+)%s*/%s*(%d+)$")
    if num then
        local n = int_from_string(num)
        if sign < 0 then n = int_neg(n) end
        return rat(n, int_from_string(den))
    end
    if s:match("^%d+$") then
        local n = int_from_string(s)
        if sign < 0 then n = int_neg(n) end
        return rat(n, 1)
    end
    -- 科学计数法: 把小数点按指数移位后按普通小数处理 (如 "1e-10", "1.5e+3", "2.5E-2")
    local mant, ex = s:match("^([%d%.]+)[eE]([+-]?%d+)$")
    if mant then
        local digits = mant:gsub("%.", "")
        if digits ~= "" and digits:match("^%d+$") and not mant:match("^%.") and not mant:match("%.%.") then
            local e = tonumber(ex)
            local ip = mant:match("^(%d*)") or ""
            -- 小数点位置 = 整数部分位数 + 指数, 据此把数字串重新拼接
            local point = #ip + e
            if point <= 0 then
                s = "0." .. string.rep("0", -point) .. digits
            elseif point >= #digits then
                s = digits .. string.rep("0", point - #digits) .. ".0"
            else
                s = digits:sub(1, point) .. "." .. digits:sub(point + 1)
            end
        end
    end
    -- 小数: 整数部分 [. 小数部分] [( 循环节 )]
    local ip, frac, rep = s:match("^(%d*)%.(%d*)(.*)$")
    if not ip then error("invalid rational: " .. s) end
    if ip == "" and frac == "" then error("invalid rational: " .. s) end
    if rep ~= "" then
        local r2 = rep:match("^%((%d+)%)$")
        if not r2 then error("invalid rational: " .. s) end
        rep = r2
    else
        rep = ""
    end
    local ipn = (ip ~= "") and int_from_string(ip) or 0
    local frac_n = #frac
    local rep_n = #rep
    if rep_n == 0 then
        local fn = (frac ~= "") and int_from_string(frac) or 0
        local d = int_pow(10, frac_n)
        local n = int_add(int_mul(ipn, d), fn)
        if sign < 0 then n = int_neg(n) end
        return rat(n, d)
    else
        local fn = (frac ~= "") and int_from_string(frac) or 0
        local rn = int_from_string(rep)
        local d10 = int_pow(10, frac_n)
        local dr = int_sub(int_pow(10, rep_n), 1)
        -- 循环小数: 整数部分*10^f + 不循环部分 + rep/(10^r-1), 通分后分母为 10^f*(10^r-1)
        local n = int_add(int_mul(int_mul(ipn, d10), dr), int_add(int_mul(fn, dr), rn))
        local d = int_mul(d10, dr)
        if sign < 0 then n = int_neg(n) end
        return rat(n, d)
    end
end

-- 对外导出: 最终构造器 rat, 内部规范化函数 rat_norm, 以及有理数运算表 M.R
M.rat = rat
M.rat_norm = rat_norm
M.R = {
    zero = R_ZERO, one = R_ONE, neg_one = R_NEG_ONE, rat = rat,
    add = rat_add, sub = rat_sub, mul = rat_mul, div = rat_div,
    neg = rat_neg, abs = rat_abs, inv = rat_inv, cmp = rat_cmp,
    pow = rat_pow, tostring = rat_tostring, to_number = rat_to_number,
    num = rat_num, den = rat_den, floor = rat_floor, ceil = rat_ceil,
    sqrt = rat_sqrt, nthroot = rat_nthroot, from_string = rat_from_string,
    is_zero = rat_is_zero, is_one = rat_is_one, is_int = rat_is_int,
}

-- 便捷构造: 从 number/string/Rat 得到有理数
-- @param x table|number|string 有理数表、Lua 数值或数字文本
-- @return table 既约有理数 { n, d }
function M.to_rat(x)
    if type(x) == "table" then
        if x.n ~= nil and x.d ~= nil then return x end
    end
    if type(x) == "number" then
        if math.type(x) == "integer" then return rat(x, 1) end
        -- 浮点转精确有理: 用十进制短表示
        local s = string.format("%.17g", x)
        return rat_from_string(s)
    end
    if type(x) == "string" then return rat_from_string(x) end
    error("cannot convert to rational")
end

return M
