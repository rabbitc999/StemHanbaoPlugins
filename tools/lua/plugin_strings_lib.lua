-- 插件长文案库：从本插件目录的 string.lua 读取长字符串，并提供安全的占位符格式化。
--
-- 为什么用 Lua 表而不是 TOML：长文案本身就是 Lua 字符串，直接用 string.lua 返回一张表，
-- 可以自然使用 `-- ---- 段落 ----` 注释、长括号字符串和 \n / \t 转义，既不用重复转义，
-- 也不会出现 TOML 与 Lua 注释语法混用导致的编辑器报错；程序代码与文案彻底分离。
--
-- 只依赖沙箱开放的 base/string/table 与 host_read_asset；两端（Android / CLI）
-- 注入同一份源码，同一份 string.lua 行为完全一致。

local strings = {}
local type, tostring, tonumber = type, tostring, tonumber
local ssub, sfind, sformat = string.sub, string.find, string.format
local concat = table.concat

-- ---- 占位符格式化 ----

--- 按 format spec 把单个参数转成字符串。
--- 支持 {:2F} / {:2f} / {:.2}（保留 2 位小数）、{:3d} / {:02d}（整数宽度）、{:s} / {:x}。
local function format_arg(arg, spec)
  if spec == nil or spec == '' then return tostring(arg) end
  local low = spec:lower()
  local dec = spec:match('^%.(%d+)$') or low:match('^(%d+)[fF]$')
  if dec then
    return sformat('%.' .. dec .. 'f', tonumber(arg) or 0)
  end
  local width, kind = low:match('^(%d*)([dsx])$')
  if width then
    local fmt = '%' .. width .. kind
    if kind == 'd' or kind == 'x' then
      return sformat(fmt, tonumber(arg) or 0)
    end
    return sformat(fmt, tostring(arg))
  end
  return tostring(arg)
end

--- 按占位符规则格式化模板。
--- `{}` 顺序取参、`{1}` 取第 2 个参数（0 基）、`{:2F}` 保留 2 位小数、
--- `{1:2F}` 可组合；`{{` / `}}` 输出字面花括号。缺失参数输出空串而非报错。
---@param template string 模板
---@param ... any 位置参数
---@return string 格式化结果
function strings.format(template, ...)
  local args = { ... }
  local tpl = tostring(template or '')
  local out, i, n, auto = {}, 1, #tpl, 0
  while i <= n do
    local c = ssub(tpl, i, i)
    if c == '{' and ssub(tpl, i + 1, i + 1) == '{' then
      out[#out + 1] = '{'
      i = i + 2
    elseif c == '}' and ssub(tpl, i + 1, i + 1) == '}' then
      out[#out + 1] = '}'
      i = i + 2
    elseif c == '{' then
      local e = sfind(tpl, '}', i + 1, true)
      if not e then
        out[#out + 1] = c
        i = i + 1
      else
        local body = ssub(tpl, i + 1, e - 1)
        local idx_s = body:match('^[^:]*') or ''
        local spec = body:match('^[^:]*:(.*)$') or ''
        local idx
        if idx_s == '' then
          auto = auto + 1
          idx = auto
        else
          idx = (tonumber(idx_s) or -1) + 1
        end
        local arg = args[idx]
        out[#out + 1] = (arg == nil) and '' or format_arg(arg, spec)
        i = e + 1
      end
    else
      out[#out + 1] = c
      i = i + 1
    end
  end
  return concat(out)
end

-- ---- 文案表读取 ----

local cache = nil

--- 求值一份 string.lua 源码（顶层 key = '文案' 赋值，不需要 return / 外层大括号），
--- 在独立 env 中执行以隔离插件全局表；语法错误时返回空表而不拖垮插件。
---@param source string Lua 文案源码
---@return table 文案表
function strings.load(source)
  local env = setmetatable({}, { __index = _G })
  local chunk = load(tostring(source or ''), '=string.lua', 't', env)
  if not chunk then return {} end
  if not pcall(chunk) then return {} end
  setmetatable(env, nil)
  return env
end

--- 读取并缓存本插件 string.lua；缺失时返回空表，不影响插件加载。
---@return table 文案表
function strings.table()
  if cache ~= nil then return cache end
  local text = (type(host_read_asset) == 'function') and host_read_asset('string.lua') or ''
  cache = (type(text) == 'string' and text ~= '') and strings.load(text) or {}
  return cache
end

--- 取一条文案并按占位符格式化。
--- `strings.get('spec_desc')` 返回原文；`strings.get('sum', 1, 2, 3)` 代入参数。
--- key 不存在时返回空串，避免 nil 拼接触发运行时错误。
---@param key string 文案键名（支持点分路径）
---@param ... any 格式化参数
---@return string 文案
function strings.get(key, ...)
  local node = strings.table()
  for seg in tostring(key or ''):gmatch('[^%.]+') do
    if type(node) ~= 'table' then return '' end
    node = node[seg]
  end
  if type(node) ~= 'string' then return '' end
  local args = { ... }
  if #args == 0 then return node end
  return strings.format(node, table.unpack(args, 1, #args))
end

--- 判断文案键是否存在（便于插件按配置选不同文案）。
---@param key string 文案键名
---@return boolean 是否存在
function strings.has(key)
  local node = strings.table()
  for seg in tostring(key or ''):gmatch('[^%.]+') do
    if type(node) ~= 'table' then return false end
    node = node[seg]
  end
  return type(node) == 'string'
end

_G.strings = strings
return strings
