-- cas_ops：calculator 的符号运算分发模块。
-- 把包内 cas/ 目录的符号运算库包装成字符串进出接口：常用运算走友好参数，
-- 其余命令按 CAS 命令名 + 位置参数 + 选项通用分发，参数校验、错误清洗、
-- 结果截断与 LaTeX 转换都在这里收口，main.lua 只负责 JSON 信封。
-- 边界：只做纯符号与数值近似运算，不访问任何宿主能力；表达式长度、
-- 展开阶数与返回文本都有上限，运算超时由宿主 Lua 指令预算兜底。

-- ---- 常量与限制 ----

local MAX_EXPR_CHARS = 2000
local MAX_ARG_CHARS = 8000
local MAX_BATCH_ITEMS = 32
local MAX_RESULT_CHARS = 4000
local MAX_ORDER = 30
local DEFAULT_ORDER = 6
local DEFAULT_PRECISION = 10
local MAX_PRECISION = 15

-- ---- 参数与错误工具 ----

--- 取去空白后的字符串参数；非字符串返回 nil。
---@param value any 原始参数
---@return string|nil 文本
local function text(value)
  if type(value) == 'string' then return value:match('^%s*(.-)%s*$') end
  if type(value) == 'number' then return tostring(value) end
  return nil
end

--- 取表达式参数并做空值与长度校验。
---@param args table 工具参数
---@return string|nil 表达式文本
---@return string|nil 错误说明
local function get_expr(args)
  local src = text(args.expr)
  if not src or src == '' then return nil, strings.get('error_missing_expr') end
  if #src > MAX_EXPR_CHARS then return nil, strings.get('error_expr_too_long') end
  return src
end

--- 取主变量名，缺省为 x；只接受字母开头的标识符，避免与运算符混淆。
---@param args table 工具参数
---@return string|nil 变量名
---@return string|nil 错误说明
local function var_arg(args)
  local v = text(args.var)
  if not v or v == '' then return 'x' end
  if not v:match('^[%a_][%w_]*$') then
    return nil, strings.get('error_bad_var', v)
  end
  return v
end

--- 取整数参数并在区间内夹紧；非整数直接报错。
---@param args table 工具参数
---@param key string 参数名
---@param default number 缺省值
---@param lo number 下限
---@param hi number 上限
---@return number|nil 整数
---@return string|nil 错误说明
local function int_arg(args, key, default, lo, hi)
  local raw = args[key]
  if raw == nil or raw == '' then return default end
  local n = tonumber(raw)
  if not n or n ~= math.floor(n) then
    return nil, strings.get('error_bad_param', key)
  end
  n = math.tointeger(n) or n
  if n < lo then n = lo end
  if n > hi then n = hi end
  return n
end

--- 取枚举参数并校验取值。
---@param args table 工具参数
---@param key string 参数名
---@param default string 缺省值
---@param allowed table 允许值集合（值为 true）
---@param choices string 给模型看的可选值说明
---@return string|nil 取值
---@return string|nil 错误说明
local function enum_arg(args, key, default, allowed, choices)
  local v = text(args[key])
  if not v or v == '' then return default end
  if not allowed[v] then
    return nil, strings.get('error_bad_option', key, choices)
  end
  return v
end

--- 把模型常用的无穷写法归一化为表达式语法支持的 infinity(1) / infinity(-1)。
---@param src string 原始文本
---@return string 解析器接受的表达式文本
local function normalize_inf(src)
  local low = src:lower():gsub('%s+', '')
  if low == 'inf' or low == '+inf' or low == 'oo' or low == '+oo'
    or low == 'infinity' or low == '+infinity' then
    return 'infinity(1)'
  end
  if low == '-inf' or low == '-oo' or low == '-infinity' then
    return 'infinity(-1)'
  end
  return src
end

--- 清洗错误文本：去掉内部模块路径、行号与 chunk 名前缀，只留可读原因。
---@param err any 原始错误
---@return string 清洗后的原因
local function clean_error(err)
  local s = tostring(err or '')
  s = s:gsub('^.-cas[/\\][%w_]+%.lua:%d+:%s*', '')
  s = s:gsub('^.-cas[/\\.][%w_]+:%d+:%s*', '')
  s = s:gsub('^.-%.lua:%d+:%s*', '')
  return s
end

-- ---- 命令分派与输出 ----

--- 取 CAS 命令层模块（内含全部命令处理函数）。
local function cli()
  return require('cas.cli')
end

--- 把节点或标量结果转成展示文本，节点结果同时给出 LaTeX 形式。
--- 节点转 LaTeX 失败不影响文本结果，只省略 latex 字段。
---@param res any 命令返回值
---@return string 展示文本
---@return string|nil LaTeX 文本
local function format_result(res)
  if res == nil then return '', nil end
  local ty = type(res)
  if ty == 'table' then
    if type(res.k) == 'string' then
      local expr = require('cas.expr')
      local plain = expr.tostring(res)
      local latex
      local ok, converted = pcall(function()
        return require('cas.latex').tostring(res)
      end)
      if ok and type(converted) == 'string' and converted ~= '' then
        latex = converted
      end
      return plain, latex
    end
    local ok, encoded = pcall(json.encode, res)
    if ok and type(encoded) == 'string' then return encoded, nil end
    return tostring(res), nil
  end
  if ty == 'boolean' then return res and 'true' or 'false', nil end
  return tostring(res), nil
end

--- 调用 CAS 命令层的一个处理函数并统一包装错误。
---@param cmd string 命令名
---@param pos table 位置参数数组
---@param opts table 选项名到值数组的映射
---@return string|nil 结果文本
---@return string|nil LaTeX 文本
---@return string|nil 错误说明
local function call(cmd, pos, opts)
  local handlers = cli().handlers
  local fn = handlers[cmd]
  if not fn then return nil, nil, strings.get('error_unknown_op', cmd) end
  local ok, res = pcall(fn, pos or {}, opts or {})
  if not ok then
    return nil, nil, strings.get('error_cas_failed', clean_error(res))
  end
  local out, latex = format_result(res)
  return out, latex, nil
end

--- 把通用 options 表转成 CAS 命令层要求的 选项名 -> 值数组 结构。
--- 值为表时按数组视为可重复选项，其余标量转字符串作为单值。
---@param raw any 工具传入的 options
---@return table|nil 选项表
---@return string|nil 错误说明
local function build_options(raw)
  local opts = {}
  if raw == nil then return opts end
  if type(raw) ~= 'table' then
    return nil, strings.get('error_bad_param', 'options')
  end
  for k, v in pairs(raw) do
    local key = tostring(k)
    local list = {}
    if type(v) == 'table' then
      for _, item in ipairs(v) do
        local ty = type(item)
        if ty ~= 'string' and ty ~= 'number' and ty ~= 'boolean' then
          return nil, strings.get('error_bad_param', 'options.' .. key)
        end
        list[#list + 1] = tostring(item)
      end
    elseif v ~= nil then
      local ty = type(v)
      if ty ~= 'string' and ty ~= 'number' and ty ~= 'boolean' then
        return nil, strings.get('error_bad_param', 'options.' .. key)
      end
      list[1] = tostring(v)
    end
    if #list > 0 then opts[key] = list end
  end
  return opts
end

--- 组装通用命令的位置参数：优先用 args 数组，缺省时取 expr 作第一个参数。
---@param args table 工具参数
---@return table|nil 位置参数数组
---@return string|nil 错误说明
local function build_pos(args)
  local pos = {}
  local total = 0
  if type(args.args) == 'table' then
    for _, item in ipairs(args.args) do
      local ty = type(item)
      if ty ~= 'string' and ty ~= 'number' and ty ~= 'boolean' then
        return nil, strings.get('error_bad_param', 'args')
      end
      local s = tostring(item)
      total = total + #s
      if total > MAX_ARG_CHARS then return nil, strings.get('error_expr_too_long') end
      pos[#pos + 1] = s
    end
  elseif args.expr ~= nil then
    local src, err = get_expr(args)
    if not src then return nil, err end
    pos[1] = src
  end
  return pos
end

-- ---- 常用运算（友好参数） ----

local handlers = {}

--- 化简：等价于 CAS simplify 命令，约分收起时可能带条件。
handlers.simplify = function(args)
  local src, err = get_expr(args)
  if not src then return nil, nil, err end
  return call('simplify', { src }, {})
end

--- 展开：等价于 CAS expand 命令。
handlers.expand = function(args)
  local src, err = get_expr(args)
  if not src then return nil, nil, err end
  return call('expand', { src }, {})
end

--- 因式分解：指定 var 时按该变量分解，缺省对全部符号分解。
handlers.factor = function(args)
  local src, err = get_expr(args)
  if not src then return nil, nil, err end
  local raw_var = text(args.var)
  if raw_var and raw_var ~= '' then
    local v, verr = var_arg(args)
    if not v then return nil, nil, verr end
    return call('factor', { src, v }, {})
  end
  return call('factor', { src }, {})
end

--- 求导：给了 at 就求该点的导数值。
handlers.diff = function(args)
  local src, err = get_expr(args)
  if not src then return nil, nil, err end
  local v, verr = var_arg(args)
  if not v then return nil, nil, verr end
  local opts = {}
  local at = text(args.at)
  if at and at ~= '' then opts.at = { at } end
  return call('diff', { src, v }, opts)
end

--- 积分：lower 与 upper 都给时算定积分，否则算不定积分。
handlers.integrate = function(args)
  local src, err = get_expr(args)
  if not src then return nil, nil, err end
  local v, verr = var_arg(args)
  if not v then return nil, nil, verr end
  local lo, hi = text(args.lower), text(args.upper)
  local has_lo = lo ~= nil and lo ~= ''
  local has_hi = hi ~= nil and hi ~= ''
  if has_lo or has_hi then
    if not (has_lo and has_hi) then
      return nil, nil, strings.get('error_missing_bounds', 'integrate')
    end
    return call('integrate', { src, v, normalize_inf(lo), normalize_inf(hi) }, {})
  end
  return call('integrate', { src, v }, {})
end

--- 极限：必须给趋近点，可选 side 与 domain。
handlers.limit = function(args)
  local src, err = get_expr(args)
  if not src then return nil, nil, err end
  local v, verr = var_arg(args)
  if not v then return nil, nil, verr end
  local point = text(args.point)
  if not point or point == '' then
    return nil, nil, strings.get('error_missing_point')
  end
  local side, serr = enum_arg(args, 'side', 'both',
    { both = true, left = true, right = true }, 'both、left、right')
  if not side then return nil, nil, serr end
  local domain, derr = enum_arg(args, 'domain', 'real',
    { real = true, complex = true }, 'real、complex')
  if not domain then return nil, nil, derr end
  return call('limit', { src, v, normalize_inf(point) },
    { side = { side }, domain = { domain } })
end

--- 级数展开：默认在 0 处展开到 x^(order-1)，给非零 point 时改为该中心。
handlers.series = function(args)
  local src, err = get_expr(args)
  if not src then return nil, nil, err end
  local v, verr = var_arg(args)
  if not v then return nil, nil, verr end
  local order, oerr = int_arg(args, 'order', DEFAULT_ORDER, 1, MAX_ORDER)
  if not order then return nil, nil, oerr end
  local point = text(args.point)
  if point and point ~= '' and point ~= '0' then
    return call('laurent_series',
      { src, v, normalize_inf(point), '0', tostring(order) }, {})
  end
  return call('series', { src, v, tostring(order) }, {})
end

--- 解方程：原始表达式串直接交给求解器，保留分式分母信息；缺省视为等于 0。
handlers.solve = function(args)
  local src, err = get_expr(args)
  if not src then return nil, nil, err end
  local v, verr = var_arg(args)
  if not v then return nil, nil, verr end
  local domain, derr = enum_arg(args, 'domain', 'real',
    { real = true, complex = true }, 'real、complex')
  if not domain then return nil, nil, derr end
  return call('solve', { src, v }, { domain = { domain } })
end

--- 求根：返回升序根向量，重根按重数重复出现。
handlers.roots = function(args)
  local src, err = get_expr(args)
  if not src then return nil, nil, err end
  local v, verr = var_arg(args)
  if not v then return nil, nil, verr end
  local domain, derr = enum_arg(args, 'domain', 'real',
    { real = true, complex = true }, 'real、complex')
  if not domain then return nil, nil, derr end
  return call('roots', { src, v }, { domain = { domain } })
end

--- 求和：lower 与 upper 必须同时给出，支持符号上下限。
handlers.sum = function(args)
  local src, err = get_expr(args)
  if not src then return nil, nil, err end
  local v, verr = var_arg(args)
  if not v then return nil, nil, verr end
  local lo, hi = text(args.lower), text(args.upper)
  if not lo or lo == '' or not hi or hi == '' then
    return nil, nil, strings.get('error_missing_bounds', 'sum')
  end
  return call('sum', { src, v, normalize_inf(lo), normalize_inf(hi) }, {})
end

--- 数值近似：把表达式求成指定有效数字的浮点数。
handlers.evalf = function(args)
  local src, err = get_expr(args)
  if not src then return nil, nil, err end
  local digits, perr = int_arg(args, 'precision', DEFAULT_PRECISION, 1, MAX_PRECISION)
  if not digits then return nil, nil, perr end
  return call('eval', { src }, { precision = { tostring(digits) } })
end

--- LaTeX 输出：只返回公式文本，不带外层 $ 符号。
handlers.latex = function(args)
  local src, err = get_expr(args)
  if not src then return nil, nil, err end
  return call('latex', { src }, {})
end

--- 真假判定：返回 true / false / undetermined。
handlers.truth = function(args)
  local src, err = get_expr(args)
  if not src then return nil, nil, err end
  return call('truth', { src }, {})
end

-- ---- 命令帮助 ----

--- 帮助：不带参数列出全部命令名，带 args[0] 或 expr 时返回该命令的用法说明。
---@param args table 工具参数
---@return string|nil 帮助文本
---@return string|nil LaTeX 文本（恒为空）
---@return string|nil 错误说明
local function help_op(args)
  local c = cli()
  local topic
  if type(args.args) == 'table' and args.args[1] ~= nil then
    topic = text(args.args[1])
  elseif args.expr ~= nil then
    topic = text(args.expr)
  end
  if topic and topic ~= '' then
    local usage = c.usage_text and c.usage_text[topic]
    if not usage then return nil, nil, strings.get('error_unknown_op', topic) end
    return usage, nil, nil
  end
  local names = {}
  for name in pairs(c.handlers) do names[#names + 1] = name end
  table.sort(names)
  return table.concat(names, ', '), nil, nil
end

-- ---- 批量与对外入口 ----

--- 取批量表达式数组：exprs 优先，也兼容把数组直接传给 expr；校验每项与总长度。
---@param args table 工具参数
---@return string[]|nil 表达式数组
---@return string|nil 错误说明
local function batch_exprs(args)
  local raw = args.exprs
  if raw == nil then raw = args.expr end
  if type(raw) ~= 'table' then return nil, strings.get('error_missing_expr') end
  local list = {}
  local total = 0
  for _, item in ipairs(raw) do
    local ty = type(item)
    if ty ~= 'string' and ty ~= 'number' then
      return nil, strings.get('error_bad_exprs')
    end
    local s = text(item)
    if not s or s == '' then return nil, strings.get('error_missing_expr') end
    if #s > MAX_EXPR_CHARS then return nil, strings.get('error_expr_too_long') end
    total = total + #s
    if total > MAX_ARG_CHARS then return nil, strings.get('error_expr_too_long') end
    if #list >= MAX_BATCH_ITEMS then
      return nil, strings.get('error_too_many_exprs')
    end
    list[#list + 1] = s
  end
  if #list == 0 then return nil, strings.get('error_missing_expr') end
  return list, nil
end

--- 截断过长的结果文本。
---@param value string|nil 文本
---@return string 截断后的文本
local function clip(value)
  local s = tostring(value or '')
  if #s > MAX_RESULT_CHARS then s = s:sub(1, MAX_RESULT_CHARS) .. '...' end
  return s
end

--- 对一批表达式执行同一个常用运算，逐项返回结果与错误。
---@param handler function 常用运算处理函数
---@param args table 原始工具参数
---@return table results 结果项数组
local function run_batch(handler, args)
  local list, err = batch_exprs(args)
  if not list then return { error = err } end
  local results = {}
  for i, src in ipairs(list) do
    -- 浅拷贝参数并覆盖 expr，让同一个常用运算处理函数逐项复用其余参数。
    local copy = {}
    for k, v in pairs(args) do copy[k] = v end
    copy.expr = src
    copy.exprs = nil
    local ok, out, latex, call_err = pcall(handler, copy)
    if not ok then
      results[i] = { ok = false, error = strings.get('error_cas_failed', clean_error(out)) }
    elseif call_err ~= nil then
      results[i] = { ok = false, error = call_err }
    else
      local item = { ok = true, result = clip(out) }
      if type(latex) == 'string' then item.latex = clip(latex) end
      results[i] = item
    end
  end
  return { results = results }
end

--- 执行一次符号运算。
--- 先匹配常用运算处理器，其余按 CAS 命令名通用分发；help 单独走帮助入口。
--- 常用运算传 exprs 数组（或把数组传给 expr）时批量逐项计算，返回 { results = ... }；
--- 单表达式返回 { result = 文本, latex = 文本或 nil }。
---@param args table 已解码的工具参数
---@return table|nil 结果载荷
---@return string|nil 错误说明
local function run(args)
  if type(args) ~= 'table' then return nil, strings.get('error_invalid_json') end
  local op = text(args.op)
  if not op or op == '' then return nil, strings.get('error_missing_op') end
  local batch = type(args.expr) == 'table' or type(args.exprs) == 'table'
  if batch then
    local handler = handlers[op]
    if op == 'help' or not handler then
      return nil, strings.get('error_batch_unsupported')
    end
    local payload = run_batch(handler, args)
    if payload.error ~= nil then return nil, payload.error end
    return payload, nil
  end
  local ok, out, latex, err = pcall(function()
    if op == 'help' then return help_op(args) end
    local handler = handlers[op]
    if handler then return handler(args) end
    local c = cli()
    if op == 'version' then return '0.4.0', nil, nil end
    if not c.handlers[op] then return nil, nil, strings.get('error_unknown_op', op) end
    local pos, perr = build_pos(args)
    if not pos then return nil, nil, perr end
    local opts, oerr = build_options(args.options)
    if not opts then return nil, nil, oerr end
    return call(op, pos, opts)
  end)
  if not ok then
    return nil, strings.get('error_cas_failed', clean_error(out))
  end
  if err ~= nil then return nil, err end
  local payload = { result = clip(out) }
  if type(latex) == 'string' then payload.latex = clip(latex) end
  return payload, nil
end

return { run = run }
