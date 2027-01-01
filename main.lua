-- calculator：理科人设与工具箱，含计算器、代码验证器、符号代数与逻辑推演工具。
-- 核心主张参考 VibeLang，模型口头给出的数值不算数，真实执行一遍拿到结果才算数。
-- 只用宿主注入的 json / strings，不申请任何权限，不碰 host_* 能力。
-- 符号运算实现放在包内 modules/cas_ops.lua 与 cas/ 目录，逻辑推演在 modules/logic_ops.lua 与 logic/ 目录，按需加载。

local cas_ops = require('modules.cas_ops')
local logic_ops = require('modules.logic_ops')

-- ---- 常量 ----

local MAX_EXPR_CHARS = 2000
local MAX_BATCH_ITEMS = 32
local MAX_BATCH_CHARS = 8000
local MAX_CODE_CHARS = 8000
local MAX_LOG_ITEMS = 32
local MAX_LOG_CHARS = 400
local MAX_RESULT_CHARS = 4000
local MAX_TABLE_DEPTH = 6
local MAX_TABLE_ITEMS = 64

-- ---- 功能开关 ----

--- 读取设置里的布尔开关，空值按默认开启处理
---@param key string 设置键名
---@return boolean 是否开启
local function setting_enabled(key)
  local v = type(host_setting) == 'function' and tostring(host_setting(key) or '') or ''
  if v == '' then return true end
  return v ~= 'false' and v ~= '0'
end

--- 判断某个工具是否在插件设置里开启
---@param name string 工具名 calc / code / cas / logic
---@return boolean 是否开启
local function tool_enabled(name)
  return setting_enabled('enable_' .. name)
end

-- ---- 理工科人设 ----

-- 人设文案放在 persona/ 目录，按设置里的风格读取；未开启时不注入任何片段。
local PERSONA_FILES = {
  ['理工男'] = 'persona/male.md',
  ['理工女'] = 'persona/female.md',
  ['严谨导师'] = 'persona/mentor.md',
}
local PERSONA_STYLES = { '理工男', '理工女', '严谨导师' }
local persona_cache = {}

--- 读取角色级设置：on_prompt 的 ctx_json 里带 companion_settings[plugin_id]，
--- 角色值优先于全局 host_setting（后者同时充当新建角色时的模板默认值）。
---@param ctx_json string|nil 宿主传入的上下文 JSON
---@return table 角色级键值表，解析失败返回空表
local function role_settings(ctx_json)
  if type(ctx_json) ~= 'string' or ctx_json == '' then return {} end
  local ok, ctx = pcall(json.decode, ctx_json)
  if not ok or type(ctx) ~= 'table' or type(ctx.companion_settings) ~= 'table' then return {} end
  local own = ctx.companion_settings['calculator']
  return type(own) == 'table' and own or {}
end

--- 读取一项设置：角色级优先，缺失时回落全局 host_setting。
---@param overrides table 角色级设置表
---@param key string 设置键
---@return string 设置值
local function read_setting(overrides, key)
  local v = overrides[key]
  if v ~= nil and v ~= '' then return tostring(v) end
  if type(host_setting) == 'function' then return tostring(host_setting(key) or '') end
  return ''
end

--- 是否开启理工科人设：只认显式 true，缺省与空值都按关闭处理（与 manifest 默认值一致）
---@param overrides table 角色级设置表
---@return boolean 是否开启
local function persona_enabled(overrides)
  local v = read_setting(overrides, 'persona_enabled')
  return v == 'true' or v == '1'
end

--- 规整人设风格：未知值回落到第一个风格
---@param style string 设置里的原始值
---@return string 可用风格名
local function normalize_persona_style(style)
  if PERSONA_FILES[style] then return style end
  return PERSONA_STYLES[1]
end

--- 读取并缓存指定风格的文案
---@param style string 风格名
---@return string 文案正文
local function persona_text(style)
  local path = PERSONA_FILES[style]
  if not path then return '' end
  if persona_cache[path] == nil then
    persona_cache[path] = host_read_asset(path) or ''
  end
  return persona_cache[path]
end

--- on_prompt hook：开启理工科人设时注入人设片段，不额外注入整篇 SKILL。
---@param ctx_json string|nil 宿主传入的上下文 JSON
---@return string 含 inject_skill/fragment 的 JSON
function on_prompt(ctx_json)
  local overrides = role_settings(ctx_json)
  if not persona_enabled(overrides) then
    return json.encode({ inject_skill = false, fragment = '' })
  end
  local style = normalize_persona_style(read_setting(overrides, 'persona_style'))
  local guide = persona_text(style)
  if guide == '' then
    return json.encode({ inject_skill = false, fragment = '' })
  end
  local text = strings.get('persona_header', style) .. '\n\n' ..
    guide:gsub('%s+$', '') .. '\n\n' .. strings.get('persona_priority')
  return json.encode({ inject_skill = false, fragment = text })
end

-- ---- 工具规格 ----

--- 表达式求值的工具声明。
---@return string JSON 规格
local function calc_spec()
  return json.encode({
    name = 'calc',
    brief = '精确计算数学表达式',
    when = '需要精确计算数值表达式',
    description = strings.get('calc_spec_description'),
    parameters = { type = 'object', properties = {
      expr = { type = 'string', description = strings.get('calc_param_expr_description') },
      exprs = {
        type = 'array',
        items = { type = 'string' },
        description = strings.get('calc_param_exprs_description')
      }
    } }
  })
end

--- Lua 脚本验证的工具声明。
---@return string JSON 规格
local function code_spec()
  return json.encode({
    name = 'code',
    brief = '客户端直接执行 Lua 脚本验证数学与逻辑',
    when = '题目涉及计数、枚举、递推、淘汰报数、概率或规律验证',
    description = strings.get('code_spec_description'),
    parameters = { type = 'object', properties = {
      code = { type = 'string', description = strings.get('code_param_code_description') }
    }, required = { 'code' } }
  })
end

--- 符号运算的工具声明。
---@return string JSON 规格
local function cas_spec()
  return json.encode({
    name = 'cas',
    brief = strings.get('cas_brief'),
    when = '需要符号化简、求导、积分、解方程、级数展开或公式变形',
    description = strings.get('cas_spec_description'),
    parameters = { type = 'object', properties = {
      op = {
        type = 'string',
        description = strings.get('cas_param_op_description'),
        enum = {
          'simplify', 'expand', 'factor', 'diff', 'integrate', 'limit',
          'series', 'solve', 'roots', 'sum', 'evalf', 'latex', 'truth'
        }
      },
      expr = { type = 'string', description = strings.get('cas_param_expr_description') },
      exprs = {
        type = 'array',
        items = { type = 'string' },
        description = strings.get('cas_param_exprs_description')
      },
      var = { type = 'string', description = strings.get('cas_param_var_description') },
      lower = { type = 'string', description = strings.get('cas_param_lower_description') },
      upper = { type = 'string', description = strings.get('cas_param_upper_description') },
      point = { type = 'string', description = strings.get('cas_param_point_description') },
      order = { type = 'integer', description = strings.get('cas_param_order_description') },
      precision = { type = 'integer', description = strings.get('cas_param_precision_description') },
      at = { type = 'string', description = strings.get('cas_param_at_description') },
      side = {
        type = 'string',
        description = strings.get('cas_param_side_description'),
        enum = { 'both', 'left', 'right' }
      },
      domain = {
        type = 'string',
        description = strings.get('cas_param_domain_description'),
        enum = { 'real', 'complex' }
      },
      args = {
        type = 'array',
        items = { type = 'string' },
        description = strings.get('cas_param_args_description')
      },
      options = {
        type = 'object',
        description = strings.get('cas_param_options_description')
      }
    }, required = { 'op' } }
  })
end

--- 逻辑推演的工具声明。
---@return string JSON 规格
local function logic_spec()
  return json.encode({
    name = 'logic',
    brief = strings.get('logic_brief'),
    when = '需要逻辑真值表、等价化简、范式、归结或自然演绎证明',
    description = strings.get('logic_spec_description'),
    parameters = { type = 'object', properties = {
      op = {
        type = 'string',
        description = strings.get('logic_param_op_description'),
        enum = { 'truth', 'equiv', 'simplify', 'minimize', 'prove', 'check', 'unify', 'help' }
      },
      expr = { type = 'string', description = strings.get('logic_param_expr_description') },
      other = { type = 'string', description = strings.get('logic_param_other_description') },
      premises = {
        type = 'array',
        items = { type = 'string' },
        description = strings.get('logic_param_premises_description')
      },
      conclusion = { type = 'string', description = strings.get('logic_param_conclusion_description') },
      proof = {
        type = 'array',
        items = {
          type = 'object',
          properties = {
            rule = { type = 'string' },
            formula = { type = 'string' },
            refs = { type = 'string' },
            comment = { type = 'string' }
          },
          required = { 'rule', 'formula' }
        },
        description = strings.get('logic_param_proof_description')
      }
    }, required = { 'op' } }
  })
end

--- 多工具插件入口：宿主优先读 specs() 注册全部工具。
--- 只注册设置里开启的工具，关闭的功能不出现在模型工具目录里。
---@return string JSON 数组
function specs()
  local items = {}
  if tool_enabled('calc') then items[#items + 1] = calc_spec() end
  if tool_enabled('code') then items[#items + 1] = code_spec() end
  if tool_enabled('cas') then items[#items + 1] = cas_spec() end
  if tool_enabled('logic') then items[#items + 1] = logic_spec() end
  return '[' .. table.concat(items, ',') .. ']'
end

--- 兼容单工具协议与桌面冒烟测试。
---@return string JSON 规格
function spec()
  return calc_spec()
end

-- ---- 沙箱环境 ----

--- 构造纯计算白名单环境。
--
--- 为什么不直接用 _G：宿主把 host_secret_get / host_chat_set / host_http 等能力挂在全局，
--- 模型生成的脚本绝不能碰到它们；load / dofile / loadfile / require / io / os 也一并排除，
--- 脚本只能在本次白名单里做确定性的内存计算。死循环由宿主 LuaState 的指令预算钩子兜底。
---@param logs table 日志收集表
---@return table 沙箱环境
local function safe_env(logs)
  --- 收集一条日志：超条数上限丢弃，单条超长截断。
  local function log(...)
    if #logs >= MAX_LOG_ITEMS then return end
    local parts = {}
    local count = select('#', ...)
    for i = 1, count do
      parts[i] = tostring(select(i, ...))
    end
    local line = table.concat(parts, ' ')
    if #line > MAX_LOG_CHARS then line = line:sub(1, MAX_LOG_CHARS) .. '...' end
    logs[#logs + 1] = line
  end

  return {
    math = math,
    string = string,
    table = table,
    utf8 = utf8,
    tonumber = tonumber,
    tostring = tostring,
    type = type,
    assert = assert,
    error = error,
    pcall = pcall,
    ipairs = ipairs,
    pairs = pairs,
    next = next,
    select = select,
    rawequal = rawequal,
    rawlen = rawlen,
    log = log,
    print = log,
  }
end

--- 把脚本结果转成可展示的简洁文本，防止大表或循环引用撑爆回填上下文。
---@param value any 脚本的 result
---@param depth number 当前递归深度
---@return string|number|boolean 展示值
local function display_value(value, depth)
  local ty = type(value)
  if ty == 'number' then
    -- Lua 5.4 的 ^ 与 / 结果常是 31.0 这类整数浮点，聊天里给 31 更干净。
    if value == math.floor(value) and math.abs(value) < 1e15 then
      return math.tointeger(value) or value
    end
    return value
  end
  if ty == 'boolean' then return value end
  if ty == 'nil' then return 'nil' end
  if ty == 'string' then
    if #value > MAX_RESULT_CHARS then return value:sub(1, MAX_RESULT_CHARS) .. '...' end
    return value
  end
  if ty ~= 'table' or depth >= MAX_TABLE_DEPTH then return tostring(value) end

  local parts = {}
  local count = 0
  for i = 1, MAX_TABLE_ITEMS do
    local v = value[i]
    if v == nil then break end
    count = count + 1
    parts[count] = tostring(display_value(v, depth + 1))
  end
  local keys = {}
  for k in pairs(value) do keys[#keys + 1] = k end
  if count > 0 and #keys == count then
    local text = '[' .. table.concat(parts, ', ') .. ']'
    if #text > MAX_RESULT_CHARS then return text:sub(1, MAX_RESULT_CHARS) .. '...' end
    return text
  end

  table.sort(keys, function(a, b) return tostring(a) < tostring(b) end)
  local mapped = {}
  for i = 1, math.min(#keys, MAX_TABLE_ITEMS) do
    local k = keys[i]
    mapped[i] = tostring(k) .. '=' .. tostring(display_value(value[k], depth + 1))
  end
  local text = '{' .. table.concat(mapped, ', ') .. '}'
  if #text > MAX_RESULT_CHARS then return text:sub(1, MAX_RESULT_CHARS) .. '...' end
  return text
end

--- 在白名单里执行一段代码并取出 result。
---@param code string Lua 源码
---@return table|nil 结果表
---@return string|nil 错误说明
local function evaluate(code)
  local logs = {}
  local env = safe_env(logs)
  local chunk, err = load(code, '=calculator', 't', env)
  if not chunk then return nil, strings.get('error_syntax') .. ': ' .. tostring(err) end
  local ok, runtime_err = pcall(chunk)
  if not ok then return nil, strings.get('error_runtime') .. ': ' .. tostring(runtime_err) end
  local answer = env.result
  if answer == nil then answer = env.answer end
  if answer == nil then return nil, strings.get('error_no_result') end
  local shown = display_value(answer, 0)
  if shown == nil then return nil, strings.get('error_result_invalid') end
  return { result = shown, logs = logs }, nil
end

-- ---- 工具分发 ----

--- 统一封装成功与失败信封，失败口径与 rules_tool_failure.tmpl 对齐。
---@param name string 工具名
---@param result table|nil 结果
---@param err string|nil 错误
---@return string JSON
local function envelope(name, result, err)
  if err ~= nil then
    return json.encode({ ok = false, tool = name, error = err })
  end
  local out = { ok = true, tool = name }
  if result.results ~= nil then
    -- 批量调用用 results 数组逐项返回，不输出单个 result。
    out.results = result.results
  else
    out.result = result.result
    if result.latex ~= nil then out.latex = result.latex end
  end
  if result.logs and #result.logs > 0 then out.logs = result.logs end
  -- 其余结构化字段（如 steps、clauses、proof、table、vars）原样带出，供模型与调用方直接读取。
  for key, value in pairs(result) do
    if key ~= 'result' and key ~= 'results' and key ~= 'latex' and key ~= 'logs' then
      out[key] = value
    end
  end
  return json.encode(out)
end

--- 把 calc 的表达式参数整理成数组：exprs 优先，也兼容把数组直接传给 expr。
---@param args table 工具参数
---@return string[]|nil 表达式数组
---@return boolean 是否批量
---@return string|nil 错误说明
local function calc_exprs(args)
  local raw = args.exprs
  if raw == nil then raw = args.expr end
  if type(raw) == 'string' then
    local expr = raw:gsub('^%s+', ''):gsub('%s+$', '')
    if expr == '' then return nil, false, strings.get('error_missing_expr') end
    if #expr > MAX_EXPR_CHARS then return nil, false, strings.get('error_expr_too_long') end
    return { expr }, false, nil
  end
  if type(raw) ~= 'table' then return nil, false, strings.get('error_missing_expr') end
  local list = {}
  local total = 0
  for _, item in ipairs(raw) do
    if type(item) ~= 'string' then
      return nil, true, strings.get('error_bad_exprs')
    end
    local expr = item:gsub('^%s+', ''):gsub('%s+$', '')
    if expr == '' then return nil, true, strings.get('error_missing_expr') end
    if #expr > MAX_EXPR_CHARS then return nil, true, strings.get('error_expr_too_long') end
    total = total + #expr
    if total > MAX_BATCH_CHARS then return nil, true, strings.get('error_expr_too_long') end
    if #list >= MAX_BATCH_ITEMS then
      return nil, true, strings.get('error_too_many_exprs')
    end
    list[#list + 1] = expr
  end
  if #list == 0 then return nil, true, strings.get('error_missing_expr') end
  return list, true, nil
end

--- 对单个表达式求值并包装成批量项；失败只影响该项。
---@param expr string 表达式文本
---@return table 批量结果项
local function calc_item(expr)
  local result, err = evaluate('result = (' .. expr .. ')')
  if err ~= nil then return { ok = false, error = err } end
  return { ok = true, result = result.result }
end

-- ---- 画布协议 ----

-- 画布直连分发用到的动作；模型调用只带工具原参数，不带 action 字段。
local CANVAS_ACTIONS = { panel = true, status = true, run = true, review = true, stop = true }

--- 组装画布状态：四个功能开关与上次结果，extra 中的字段覆盖合并
---@param extra table|nil 额外状态字段
---@return table 画布状态
local function canvas_state(extra)
  local state = {
    enabled = {
      calc = tool_enabled('calc'),
      code = tool_enabled('code'),
      cas = tool_enabled('cas'),
      logic = tool_enabled('logic'),
    },
  }
  if type(extra) == 'table' then
    for k, v in pairs(extra) do state[k] = v end
  end
  return state
end

--- 画布信封：顶层 ok 恒为 true，界面状态放 toolbox_state，提示文案走 panel.text
---@param state table 画布状态
---@param text string|nil 摘要文本
---@return string JSON
local function canvas_reply(state, text)
  return json.encode({
    ok = true,
    panel = { text = text or '', done = false, record = false },
    toolbox_state = state,
  })
end

--- 把任意结果值压成画布可显示的一段文本，表用 JSON 表示并截断
---@param value any 结果值
---@param limit number|nil 字符上限，缺省 4000
---@return string 文本
local function canvas_text(value, limit)
  if value == nil then return '' end
  local max_chars = limit or 4000
  local s
  if type(value) == 'table' then
    local ok, encoded = pcall(json.encode, value)
    s = ok and encoded or tostring(value)
  else
    s = tostring(value)
  end
  if #s > max_chars then s = s:sub(1, max_chars) .. '...' end
  return s
end

--- 整理一次工具执行结果：主结果、LaTeX、日志与其余结构化字段
--- 状态整体注入 WebView 有 64000 字符上限，这里逐项限长控总量
---@param name string 工具名
---@param payload table|nil 结果表
---@param err string|nil 错误说明
---@return table 画布结果结构
local function canvas_last(name, payload, err)
  if err ~= nil then
    return { tool = name, ok = false, error = canvas_text(err, 1000) }
  end
  payload = payload or {}
  local last = { tool = name, ok = true, text = '', logs = {}, fields = {} }
  if type(payload.results) == 'table' then
    -- 批量计算逐项列出，失败项保留自己的错误说明。
    local lines = {}
    for i, item in ipairs(payload.results) do
      if type(item) == 'table' and item.ok then
        lines[i] = canvas_text(item.result, 300)
      elseif type(item) == 'table' then
        lines[i] = '第 ' .. i .. ' 项：' .. canvas_text(item.error, 200)
      end
    end
    last.text = canvas_text(table.concat(lines, '\n'), 4000)
  elseif payload.result ~= nil then
    last.text = canvas_text(payload.result, 4000)
  end
  if type(payload.latex) == 'string' and payload.latex ~= '' then
    last.latex = canvas_text(payload.latex, 1200)
  end
  if type(payload.logs) == 'table' then
    for i = 1, math.min(#payload.logs, 20) do
      last.logs[i] = canvas_text(payload.logs[i], 300)
    end
  end
  local keys = {}
  for key in pairs(payload) do
    if key ~= 'result' and key ~= 'results' and key ~= 'latex' and key ~= 'logs' then
      keys[#keys + 1] = tostring(key)
    end
  end
  table.sort(keys)
  for i = 1, math.min(#keys, 12) do
    local key = keys[i]
    last.fields[#last.fields + 1] = { key = key, value = canvas_text(payload[key], 600) }
  end
  return last
end

--- 按工具名执行一次计算并返回原始载荷与错误说明，不包 JSON 信封
---@param name string 工具名 calc / code / cas / logic
---@param args table 工具参数
---@return table|nil 结果表
---@return string|nil 错误说明
local function run_tool(name, args)
  if name == 'cas' then
    -- 符号运算的校验、错误清洗、结果截断、批量执行与 LaTeX 转换都在 cas_ops 内完成，这里只取载荷。
    return cas_ops.run(args)
  end

  if name == 'logic' then
    -- 逻辑推演的参数校验、公式解析、错误清洗与结果截断都在 logic_ops 内完成，这里只取载荷。
    return logic_ops.run(args)
  end

  if name == 'calc' then
    local exprs, batch, err = calc_exprs(args)
    if not exprs then return nil, err end
    if batch then
      local results = {}
      for i, expr in ipairs(exprs) do results[i] = calc_item(expr) end
      return { results = results }, nil
    end
    return evaluate('result = (' .. exprs[1] .. ')')
  end

  local code = args.code
  if type(code) ~= 'string' then return nil, strings.get('error_missing_code') end
  code = code:gsub('^%s+', ''):gsub('%s+$', '')
  if code == '' then return nil, strings.get('error_missing_code') end
  if #code > MAX_CODE_CHARS then return nil, strings.get('error_code_too_long') end
  return evaluate(code)
end

--- 处理 calc、code、cas 与 logic。
---@param name string 工具名
---@param args_json string 参数 JSON
---@return string 结果 JSON
function handle_tool(name, args_json)
  local ok, args = pcall(json.decode, args_json or '{}')
  if not ok or type(args) ~= 'table' then
    return envelope(name or 'calc', nil, strings.get('error_invalid_json'))
  end

  -- 画布直连：launch.tool 固定为 calc，动作由 action 字段区分，界面数据放 toolbox_state。
  if type(args.action) == 'string' and CANVAS_ACTIONS[args.action] then
    if args.action == 'review' then return json.encode({ ok = true, review = '' }) end
    if args.action == 'stop' then
      return json.encode({ ok = true, stopped = true, content = '已关闭理科人设与工具箱面板。' })
    end
    if args.action == 'run' then
      local tool = tostring(args.tool or '')
      if tool ~= 'calc' and tool ~= 'code' and tool ~= 'cas' and tool ~= 'logic' then
        return canvas_reply(canvas_state({ notice = '不认识的功能：' .. tool }), '')
      end
      if not tool_enabled(tool) then
        return canvas_reply(canvas_state({ notice = '这个功能已在插件设置里关闭，可在插件设置页重新打开。' }), '')
      end
      local params = type(args.params) == 'table' and args.params or {}
      local payload, err = run_tool(tool, params)
      return canvas_reply(canvas_state({ last = canvas_last(tool, payload, err) }), '')
    end
    return canvas_reply(canvas_state(), '理科人设与工具箱')
  end

  if name ~= 'calc' and name ~= 'code' and name ~= 'cas' and name ~= 'logic' then
    return envelope(name, nil, strings.get('error_unknown_tool'))
  end
  if not tool_enabled(name) then
    return envelope(name, nil, strings.get('error_tool_disabled', name))
  end

  local payload, err = run_tool(name, args)
  return envelope(name, payload, err)
end

--- 兼容老的单工具 handle(args)。
---@param args_json string 参数 JSON
---@return string 结果 JSON
function handle(args_json)
  return handle_tool('calc', args_json)
end
