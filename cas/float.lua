-- cas.float: 双精度浮点 (Lua double) 封装
--
-- 说明:
--   * 不再使用任意精度十进制 (原 cas.bigfloat 已移除), 数值直接以 Lua double 表示。
--   * 导出表名为 FLOAT (FLOAT = require("cas.float")), 保留与旧 BigFloat 模块一致的函数接口。
--   * precision 仅作为兼容参数保留: 表示参与舍入/显示的有效位数, 范围为 1..17 (受 double 精度限制)。
--
-- 导出 API (FLOAT = require("cas.float")):
--   FLOAT.set_precision(n) / FLOAT.get_precision() / FLOAT.DEFAULT_PRECISION / FLOAT.MIN_PRECISION / FLOAT.MAX_PRECISION
--   FLOAT.from(x)            -- 通用构造: number | string | Rat | AST 节点
--   FLOAT.from_string(s)     -- 十进制串: 可选符号, 整数/小数/科学计数(e/E), 以及分式 "a/b"
--   FLOAT.from_number(x)     -- Lua number (integer 或 double)
--   FLOAT.from_rat(r)        -- 精确有理数 {n=integer,d=integer} -> double (n/d)
--   FLOAT.from_int(n)        -- Lua 整数 (或整数字符串)
--   FLOAT.from_node(node)    -- AST 节点 -> double (num/float/decimal 节点)
--   FLOAT.tostring(x)        -- 十进制字符串 (%.17g; 零为 "0")
--   FLOAT.to_number(x)       -- 恒等返回 Lua double
--   FLOAT.to_rat(x)          -- 近似精确有理数 (按 "%.17g" 十进制串转 Rat)
--   FLOAT.to_node(x)         -- AST: call("decimal", { sym("<十进制串>") })
--   FLOAT.round(x, n?)       -- 四舍五入到 n 位有效数字 (默认当前精度)
--   FLOAT.add(a,b) FLOAT.sub(a,b) FLOAT.mul(a,b) FLOAT.div(a,b) FLOAT.sqrt(a) FLOAT.pow(a,b)
--   FLOAT.neg(a) FLOAT.abs(a)
--   FLOAT.cmp(a,b) -> -1|0|1;  FLOAT.lt FLOAT.le FLOAT.gt FLOAT.ge FLOAT.eq FLOAT.ne
--   FLOAT.sign(x) -> -1|0|1;  FLOAT.is_zero(x);  FLOAT.is_neg(x);  FLOAT.is_positive(x)
--   FLOAT.pow10(k)           -- 10^k (k 整数)
--   FLOAT.ZERO / FLOAT.ONE   -- 常量
--
-- 限制: 仅支持实数 (NaN/Infinity 抛错); 有效数字约 15-17 位。
local FLOAT = {}

------------------------------------------------------------------------------
-- 精度设置与常量
------------------------------------------------------------------------------
local MIN_PRECISION, MAX_PRECISION = 1, 17
local DEFAULT_PRECISION = 15
-- 兼容旧接口的精度参数: 仅作为 round 的默认有效位数
local precision = DEFAULT_PRECISION

FLOAT.DEFAULT_PRECISION = DEFAULT_PRECISION
FLOAT.MIN_PRECISION = MIN_PRECISION
FLOAT.MAX_PRECISION = MAX_PRECISION

-- 读取当前有效位数精度
-- @return integer 当前精度 (1..17)
function FLOAT.get_precision()
  return precision
end

-- 设置有效位数精度, 仅影响 round 的默认位数
-- @param n integer 新精度, 必须为 1..17 的整数
-- @return integer 设置后的精度
function FLOAT.set_precision(n)
  -- 上界 17 来自 double 的十进制往返精度, 设置更大位数没有意义
  if type(n) ~= "number" or n ~= math.floor(n) or n < MIN_PRECISION or n > MAX_PRECISION then
    error("cas.float: precision must be an integer in [" .. MIN_PRECISION .. "," .. MAX_PRECISION .. "]", 2)
  end
  precision = n
  return precision
end

-- 常量: 零与一, 同时挂到导出表
local ZERO = 0.0
local ONE = 1.0
FLOAT.ZERO = ZERO
FLOAT.ONE = ONE

------------------------------------------------------------------------------
-- 输入校验与构造
------------------------------------------------------------------------------
-- 校验有限性: NaN 或无穷时报错, 否则原样返回
-- @param v number 待检查的数值结果
-- @param where string 调用者名称, 用于拼错误信息
-- @return number 校验通过的 v
local function check_finite(v, where)
  -- NaN 是唯一不等于自身的值, 用自比较判定
  if v ~= v then
    error("cas.float: " .. where .. ": NaN result", 2)
  end
  if v == math.huge or v == -math.huge then
    error("cas.float: " .. where .. ": overflow", 2)
  end
  return v
end

-- 解析十进制文本或分式 "a/b" 为 double, 结果必须是有限数
-- @param str string 数字文本 (允许首尾空白)
-- @return number double 结果
local function from_string(str)
  if type(str) ~= "string" then
    error("cas.float: from_string expects a string", 2)
  end
  local s = str:match("^%s*(.-)%s*$")
  if s == "" then error("cas.float: empty decimal string", 2) end
  -- 分式 a/b
  local fn, fd = s:match("^([+-]?%d+)%s*/%s*(%d+)$")
  if fn then
    local n, d = tonumber(fn), tonumber(fd)
    if n == nil or d == nil then error("cas.float: invalid number string: " .. tostring(str), 2) end
    if d == 0 then error("cas.float: rational with zero denominator", 2) end
    return check_finite(n / d, "from_string")
  end
  local v = tonumber(s)
  if v == nil then
    error("cas.float: invalid number string: " .. tostring(str), 2)
  end
  return check_finite(v, "from_string")
end
-- 导出解析函数（str -> number）
FLOAT.from_string = from_string

-- 有理数表转 double (n/d)
-- @param r table 有理数 { n = integer, d = integer }, d 非 0
-- @return number double 结果
function FLOAT.from_rat(r)
  if type(r) ~= "table" or r.n == nil or r.d == nil then
    error("cas.float: from_rat expects a rational {n=integer, d=integer}", 2)
  end
  local n = tonumber(r.n)
  local d = tonumber(r.d)
  if n == nil or d == nil then
    error("cas.float: from_rat expects numeric n and d", 2)
  end
  if d == 0 then error("cas.float: rational with zero denominator", 2) end
  return check_finite(n / d, "from_rat")
end

-- Lua 数值转 double, 拒绝 NaN 与无穷
-- @param x number Lua number (integer 会被转成 double)
-- @return number double 结果
function FLOAT.from_number(x)
  if type(x) ~= "number" then
    error("cas.float: from_number expects a Lua number", 2)
  end
  if x ~= x then error("cas.float: cannot convert NaN", 2) end
  if x == math.huge or x == -math.huge then
    error("cas.float: cannot convert infinity", 2)
  end
  return x + 0.0
end

-- 整数或整数字符串转 double
-- @param n number|string 整数; 字符串走 from_string 解析
-- @return number double 结果
function FLOAT.from_int(n)
  if type(n) == "string" then return from_string(n) end
  if type(n) ~= "number" then
    error("cas.float: from_int expects an integer", 2)
  end
  return check_finite(n + 0.0, "from_int")
end

-- 通用构造: number | string | Rat | AST 节点
-- @param x number|string|table 待转换值; table 可为有理数表或 AST 节点
-- @return number double 结果
function FLOAT.from(x)
  local t = type(x)
  if t == "number" then return FLOAT.from_number(x) end
  if t == "string" then return from_string(x) end
  if t == "table" then
    if x.n ~= nil and x.d ~= nil then return FLOAT.from_rat(x) end
    -- AST 节点分派: num/float 取其数值, sym 与 call("decimal") 按其十进制串解析
    local k = x.k
    if k == "num" then return FLOAT.from_rat(x.r) end
    if k == "float" then return FLOAT.from_number(x.v) end
    if k == "sym" then return from_string(x.name) end
    if k == "call" then
      if x.name == "decimal" and #x.args == 1 then
        local a = x.args[1]
        if type(a) == "table" then
          if a.k == "sym" then return from_string(a.name) end
          if a.k == "num" or a.k == "float" then return FLOAT.from(a) end
        end
      end
      if x.name == "complex" then
        error("cas.float: complex value is not a real scalar", 2)
      end
    end
    error("cas.float: cannot convert table" .. (k and (" of kind " .. tostring(k)) or ""), 2)
  end
  error("cas.float: cannot convert value of type " .. t, 2)
end

-- AST 节点转 double, 与 from 同一实现（node -> number）
FLOAT.from_node = FLOAT.from

------------------------------------------------------------------------------
-- 算术
------------------------------------------------------------------------------

-- 取负（a -> number）
function FLOAT.neg(a)
  return -a
end

-- 绝对值（a -> number）
function FLOAT.abs(a)
  return math.abs(a)
end

-- 加法, 结果非有限则报错（a, b -> number）
function FLOAT.add(a, b)
  return check_finite(a + b, "add")
end

-- 减法, 结果非有限则报错（a, b -> number）
function FLOAT.sub(a, b)
  return check_finite(a - b, "sub")
end

-- 乘法, 结果非有限则报错（a, b -> number）
function FLOAT.mul(a, b)
  return check_finite(a * b, "mul")
end

-- 除法, 除数为 0 或结果非有限则报错（a, b -> number）
function FLOAT.div(a, b)
  if b == 0 then error("cas.float: division by zero", 2) end
  return check_finite(a / b, "div")
end

-- 平方根, 负数报错（a -> number）
function FLOAT.sqrt(a)
  if a < 0 then error("cas.float: sqrt of negative value", 2) end
  return math.sqrt(a)
end

-- 幂运算, 0 的负次幂报错, 结果非有限也报错（a, b -> number）
function FLOAT.pow(a, b)
  if a == 0 and b < 0 then error("cas.float: division by zero in pow", 2) end
  local r = a ^ b
  return check_finite(r, "pow")
end

------------------------------------------------------------------------------
-- 比较与判定
------------------------------------------------------------------------------

-- 符号函数（a -> -1|0|1）
function FLOAT.sign(a)
  if a > 0 then return 1 elseif a < 0 then return -1 else return 0 end
end

-- 是否为零（a -> boolean）
function FLOAT.is_zero(a)
  return a == 0
end

-- 是否为负（a -> boolean）
function FLOAT.is_neg(a)
  return a < 0
end

-- 是否为正（a -> boolean）
function FLOAT.is_positive(a)
  return a > 0
end

-- 比较大小（a, b -> -1|0|1）
function FLOAT.cmp(a, b)
  if a < b then return -1 elseif a > b then return 1 else return 0 end
end

-- 等于（a, b -> boolean）
function FLOAT.eq(a, b) return a == b end
-- 小于（a, b -> boolean）
function FLOAT.lt(a, b) return a < b end
-- 小于等于（a, b -> boolean）
function FLOAT.le(a, b) return a <= b end
-- 大于（a, b -> boolean）
function FLOAT.gt(a, b) return a > b end
-- 大于等于（a, b -> boolean）
function FLOAT.ge(a, b) return a >= b end
-- 不等于（a, b -> boolean）
function FLOAT.ne(a, b) return a ~= b end

------------------------------------------------------------------------------
-- 转换与舍入
------------------------------------------------------------------------------

-- 转十进制字符串: 零固定为 "0", 其余用 %.17g 保留 double 往返精度（a -> string）
function FLOAT.tostring(a)
  if a == 0 then return "0" end
  return string.format("%.17g", a)
end

-- 恒等返回 Lua double（a -> number）
function FLOAT.to_number(a)
  return a
end

-- 近似转有理数: 经 "%.17g" 十进制串再精确解析（a -> table）
function FLOAT.to_rat(a)
  -- 延迟加载, 避免与有理数模块形成初始化期循环依赖
  local N = require("cas.numbers")
  if a == 0 then return N.R.zero end
  return N.R.from_string(string.format("%.17g", a))
end

-- 四舍五入到 n 位有效数字
-- @param a number 待舍入值
-- @param n integer|nil 有效位数 (1..17), 省略时取当前精度
-- @return number 舍入结果
function FLOAT.round(a, n)
  n = n or precision
  if type(n) ~= "number" or n ~= math.floor(n) or n < 1 or n > MAX_PRECISION then
    error("cas.float: round digits must be an integer in [1," .. MAX_PRECISION .. "]", 2)
  end
  -- 零统一返回 +0.0, 避免格式化产生 "-0"
  if a == 0 then return 0.0 end
  -- 借科学计数格式保留 n 位有效数字, 触发二进制到十进制的正确舍入, 再转回 double
  return tonumber(string.format("%." .. tostring(n - 1) .. "e", a))
end

-- 计算 10 的整数次幂
-- @param k integer 指数, 允许范围 -308..308
-- @return number 10.0^k
function FLOAT.pow10(k)
  if type(k) ~= "number" or k ~= math.floor(k) then
    error("cas.float: pow10 expects an integer exponent", 2)
  end
  if k > 308 or k < -308 then
    error("cas.float: pow10 exponent out of supported range", 2)
  end
  return 10.0 ^ k
end

-- 构造 AST 十进制节点: call("decimal", { sym("<十进制串>") })
-- @param a number 数值
-- @return table AST 节点
function FLOAT.to_node(a)
  local Nd = require("cas.node")
  -- 字面量用规范化后的 tostring 结果, 与 FLOAT.from 的 call 分支互逆
  return Nd.call_raw("decimal", { Nd.sym(FLOAT.tostring(a)) })
end

return FLOAT
