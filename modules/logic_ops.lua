-- logic_ops：calculator 的逻辑推演分发模块。
-- 把包内 logic/core.lua 的数理逻辑库包装成字符串进出接口：真值表判定、
-- 等值判定、化简流水线、最小化、归结反驳、自然演绎检查与合一。
-- 边界：纯内存符号推演，不访问任何宿主能力；公式、前提与证明行数都有上限，
-- 归结步数受步数上限约束，超长结果统一截断后返回。

-- ---- 常量与限制 ----

local logic = require('logic.core')

local MAX_FORMULA_CHARS = 2000
local MAX_TOTAL_CHARS = 8000
local MAX_PREMISES = 32
local MAX_PROOF_LINES = 200
local MAX_RESULT_CHARS = 4000
local MAX_TRUTH_VARS = 8
local MAX_RESOLVE_STEPS = 300
local MAX_LIST_ITEMS = 64

-- ---- 参数与错误工具 ----

--- 取去空白后的字符串参数；非字符串数字转文本，其余返回 nil。
---@param value any 原始参数
---@return string|nil 文本
local function text(value)
  if type(value) == 'string' then return value:match('^%s*(.-)%s*$') end
  if type(value) == 'number' then return tostring(value) end
  return nil
end

--- 取公式参数并做空值与长度校验。
---@param args table 工具参数
---@param key string 参数名
---@param missing_key string 缺参时的文案键
---@return string|nil 公式文本
---@return string|nil 错误说明
local function get_formula(args, key, missing_key)
  local src = text(args[key])
  if not src or src == '' then return nil, strings.get(missing_key) end
  if #src > MAX_FORMULA_CHARS then return nil, strings.get('error_formula_too_long') end
  return src
end

--- 清洗错误文本：去掉内部模块路径、行号与 chunk 名前缀，只留可读原因。
---@param err any 原始错误
---@return string 清洗后的原因
local function clean_error(err)
  local s = tostring(err or '')
  s = s:gsub('^.-logic[/\\][%w_]+%.lua:%d+:%s*', '')
  s = s:gsub('^.-logic[/\\.][%w_]+:%d+:%s*', '')
  s = s:gsub('^.-%.lua:%d+:%s*', '')
  return s
end

--- 截断过长的结果文本。
---@param value string|nil 文本
---@return string 截断后的文本
local function clip(value)
  local s = tostring(value or '')
  if #s > MAX_RESULT_CHARS then s = s:sub(1, MAX_RESULT_CHARS) .. '...' end
  return s
end

--- 把字符串数组拼成逐行文本并截断，供模型直接阅读。
---@param items string[] 行文本
---@return string 行文本
local function join_lines(items)
  return clip(table.concat(items, '\n'))
end

--- 判断公式是否含量词。
---@param f table 公式 AST
---@return boolean 是否含量词
local function has_quantifier(f)
  local tag = f.tag
  if tag == 'all' or tag == 'ex' then return true end
  if tag == 'not' then return has_quantifier(f.arg) end
  if tag == 'and' or tag == 'or' or tag == 'imp' or tag == 'iff' then
    return has_quantifier(f.a) or has_quantifier(f.b)
  end
  return false
end

--- 判断公式里是否出现带参数的谓词，这类公式不适合按命题变量求真值表。
---@param f table 公式 AST
---@return boolean 是否出现带参谓词
local function has_pred_args(f)
  local tag = f.tag
  if tag == 'pred' then return #f.args > 0 end
  if tag == 'not' then return has_pred_args(f.arg) end
  if tag == 'and' or tag == 'or' or tag == 'imp' or tag == 'iff' then
    return has_pred_args(f.a) or has_pred_args(f.b)
  end
  if tag == 'all' or tag == 'ex' then return has_pred_args(f.body) end
  return false
end

--- 解析公式文本，失败时返回清洗后的原因。
---@param src string 公式文本
---@param free boolean 是否把未绑定的小写名按变量处理
---@return table|nil 公式 AST
---@return string|nil 错误说明
local function parse_formula(src, free)
  local ok, f
  if free then
    ok, f = pcall(logic.parse_free, src)
  else
    ok, f = pcall(logic.parse, src)
  end
  if not ok then return nil, strings.get('error_logic_parse', clean_error(f)) end
  return f
end

--- 校验命题公式：不能含量词或带参数的谓词。
---@param f table 公式 AST
---@return string|nil 错误说明
local function check_prop_only(f)
  if has_quantifier(f) or has_pred_args(f) then
    return strings.get('error_prop_only')
  end
  return nil
end

--- 取命题变量名并按字典序排序。
---@param f table 公式 AST
---@return string[]|nil 变量名数组
---@return string|nil 错误说明
local function prop_vars_of(f)
  local set = logic.prop_vars(f)
  local vs = {}
  for k in pairs(set) do vs[#vs + 1] = k end
  table.sort(vs)
  if #vs > MAX_TRUTH_VARS then
    return nil, strings.get('error_too_many_vars', tostring(MAX_TRUTH_VARS))
  end
  return vs
end

--- 把一组变量赋值格式化成 P=true, Q=false 这种可读文本。
---@param vs string[] 变量名数组
---@param env table 赋值表
---@return string 赋值文本
local function assignment_text(vs, env)
  local parts = {}
  for i, v in ipairs(vs) do
    parts[i] = v .. '=' .. (env[v] and 'true' or 'false')
  end
  return table.concat(parts, ', ')
end

--- 把 Quine-McCluskey 的模式转成可读合取项文本。
---@param pat number[] 每位取 0、1 或 2（2 表示无关）
---@param vs string[] 变量名数组
---@return string 合取项文本
local function pattern_text(pat, vs)
  local lits = {}
  for i = 1, #pat do
    if pat[i] ~= 2 then
      lits[#lits + 1] = pat[i] == 1 and vs[i] or ('¬' .. vs[i])
    end
  end
  if #lits == 0 then return '⊤' end
  return table.concat(lits, ' ∧ ')
end

--- 把子句列表拼成逐行文本。
---@param clauses table 子句数组
---@return string 子句集文本
local function clauses_text(clauses)
  local lines = {}
  local count = math.min(#clauses, MAX_LIST_ITEMS)
  for i = 1, count do
    local it = clauses[i]
    if type(it) == 'table' and it.tag == nil then
      lines[i] = logic.clause_str(it[1]) .. '  ← ' .. tostring(it[2] or '')
    else
      lines[i] = logic.clause_str(it)
    end
  end
  if #clauses > count then lines[#lines + 1] = '...' end
  return join_lines(lines)
end

-- ---- 各运算处理函数 ----

local handlers = {}

--- 真值表：判定重言式、矛盾式或可满足式，并给出变量赋值与真值表。
handlers.truth = function(args)
  local src, serr = get_formula(args, 'expr', 'error_missing_formula')
  if not src then return nil, serr end
  local f, perr = parse_formula(src, false)
  if not f then return nil, perr end
  local cerr = check_prop_only(f)
  if cerr then return nil, cerr end
  local vs, verr = prop_vars_of(f)
  if not vs then return nil, verr end
  local _, rows = logic.truth_table(f)
  local true_n = 0
  local first_true = nil
  for _, r in ipairs(rows) do
    if r.value then
      true_n = true_n + 1
      if first_true == nil then first_true = r.env end
    end
  end
  local total = #rows
  local verdict
  if true_n == total then
    verdict = '重言式（永真）'
  elseif true_n == 0 then
    verdict = '矛盾式（永假）'
  else
    verdict = '可满足式（' .. total .. ' 组赋值中 ' .. true_n .. ' 组为真）'
  end
  local payload = {
    result = verdict,
    vars = vs,
    tautology = true_n == total,
    contradiction = true_n == 0,
    satisfiable = true_n > 0,
    true_count = true_n,
    false_count = total - true_n
  }
  if first_true ~= nil then payload.model = assignment_text(vs, first_true) end
  if #vs <= 6 then
    local lines = {}
    if #vs > 0 then
      lines[#lines + 1] = table.concat(vs, ' | ') .. ' | 值'
    else
      lines[#lines + 1] = '值'
    end
    for _, r in ipairs(rows) do
      local cells = {}
      for i, v in ipairs(vs) do cells[i] = r.env[v] and 'T' or 'F' end
      cells[#cells + 1] = r.value and 'T' or 'F'
      lines[#lines + 1] = table.concat(cells, ' | ')
    end
    payload.table = clip(table.concat(lines, '\n'))
  end
  return payload
end

--- 等值判定：判断两个命题公式是否等值，不等值时给出反例赋值。
handlers.equiv = function(args)
  local a_src, aerr = get_formula(args, 'expr', 'error_missing_formula')
  if not a_src then return nil, aerr end
  local b_src, berr = get_formula(args, 'other', 'error_missing_other')
  if not b_src then return nil, berr end
  local fa, perr = parse_formula(a_src, false)
  if not fa then return nil, perr end
  local fb, ferr = parse_formula(b_src, false)
  if not fb then return nil, ferr end
  local cerr = check_prop_only(fa) or check_prop_only(fb)
  if cerr then return nil, cerr end
  local set = logic.prop_vars(fa)
  for k in pairs(logic.prop_vars(fb)) do set[k] = true end
  local vs = {}
  for k in pairs(set) do vs[#vs + 1] = k end
  table.sort(vs)
  if #vs > MAX_TRUTH_VARS then
    return nil, strings.get('error_too_many_vars', tostring(MAX_TRUTH_VARS))
  end
  if logic.is_equivalent(fa, fb) then
    return { result = '等价', equivalent = true, vars = vs }
  end
  local n = #vs
  local counterexample = ''
  for mask = 0, (1 << n) - 1 do
    local env = {}
    for i = 1, n do
      env[vs[i]] = (((mask >> (n - i)) & 1) == 1)
    end
    if logic.evaluate(fa, env) ~= logic.evaluate(fb, env) then
      counterexample = assignment_text(vs, env)
      break
    end
  end
  return {
    result = '不等价，反例：' .. counterexample,
    equivalent = false,
    vars = vs,
    counterexample = counterexample
  }
end

--- 化简：命题公式走 消去↔ → 消去→ → NNF → 子句集 → CNF；
--- 谓词公式再走 标准化 → 前束范式 → Skolem 化 → 子句集，返回前束范式。
handlers.simplify = function(args)
  local src, serr = get_formula(args, 'expr', 'error_missing_formula')
  if not src then return nil, serr end
  local f, perr = parse_formula(src, false)
  if not f then return nil, perr end
  local steps = { '原式：' .. logic.fmt(f) }
  local g1 = logic.elim_iff(f)
  local g2 = logic.elim_imp(g1)
  local g3 = logic.simplify_bool(logic.nnf(g2))
  steps[#steps + 1] = '消去 ↔：' .. logic.fmt(g1)
  steps[#steps + 1] = '消去 →：' .. logic.fmt(g2)
  steps[#steps + 1] = 'NNF：' .. logic.fmt(g3)
  if g3.tag == 'top' then
    steps[#steps + 1] = '化简结果：⊤（重言式）'
    return { result = '⊤', steps = steps, clauses = '', tautology = true }
  end
  if g3.tag == 'bot' then
    steps[#steps + 1] = '化简结果：⊥（矛盾式）'
    return { result = '⊥', steps = steps, clauses = '', contradiction = true }
  end

  local has_quant = has_quantifier(g3)
  local fresh = logic.Fresh.new(logic.all_names(g3))
  local std = logic.standardize(g3, fresh)
  local quants, matrix = logic.pull(std)
  local display_form
  if has_quant then
    local prenex = logic.fmt_prenex(quants, matrix)
    steps[#steps + 1] = '标准化：' .. logic.fmt(std)
    steps[#steps + 1] = '前束范式：' .. prenex
    local sk = logic.skolemize(quants, matrix, fresh)
    steps[#steps + 1] = 'Skolem 化：' .. logic.fmt(sk)
    local cl = logic.clausify(logic.simplify_bool(sk))
    display_form = prenex
    local clause_lines = {}
    for i, c in ipairs(cl) do clause_lines[i] = logic.clause_str(c) end
    local ctext = join_lines(clause_lines)
    steps[#steps + 1] = '子句集：' .. (ctext ~= '' and ctext or '（空集）')
    return {
      result = clip(display_form),
      steps = steps,
      clauses = ctext,
      prenex = clip(display_form)
    }
  end
  local _, pmatrix = logic.pull(std)
  local cl = logic.clausify(pmatrix)
  local clause_lines = {}
  for i, c in ipairs(cl) do clause_lines[i] = logic.clause_str(c) end
  local cnf = '⊤'
  if #cl > 0 then
    local parts = {}
    for i, s in ipairs(clause_lines) do parts[i] = '(' .. s .. ')' end
    cnf = table.concat(parts, ' ∧ ')
  end
  local ctext = join_lines(clause_lines)
  steps[#steps + 1] = '子句集：' .. (ctext ~= '' and ctext or '（空集，恒真）')
  steps[#steps + 1] = 'CNF：' .. cnf
  return {
    result = clip(cnf),
    steps = steps,
    clauses = ctext
  }
end

--- 最小化：用 Quine-McCluskey 求命题公式的最小 DNF，并校验与原式等值。
handlers.minimize = function(args)
  local src, serr = get_formula(args, 'expr', 'error_missing_formula')
  if not src then return nil, serr end
  local f, perr = parse_formula(src, false)
  if not f then return nil, perr end
  local cerr = check_prop_only(f)
  if cerr then return nil, cerr end
  local vs, verr = prop_vars_of(f)
  if not vs then return nil, verr end
  local ms = logic.minterms_of(f, vs)
  local patterns = logic.qm_minimize(#vs, ms)
  local dnf = logic.patterns_to_dnf(patterns, vs)
  local implicants = {}
  for i = 1, math.min(#patterns, MAX_LIST_ITEMS) do
    implicants[i] = pattern_text(patterns[i], vs)
  end
  local mtext = {}
  for i, m in ipairs(ms) do mtext[i] = tostring(m) end
  return {
    result = clip(logic.fmt(dnf)),
    vars = vs,
    minterms = ms,
    minterm_text = 'Σm(' .. table.concat(mtext, ', ') .. ')',
    implicants = implicants,
    equivalent = logic.is_equivalent(f, dnf)
  }
end

--- 归结反驳：把前提与结论的否定化成子句集，归结出空子句即证明结论。
handlers.prove = function(args)
  local premises = {}
  local total = 0
  local raw = args.premises
  if raw == nil and type(args.expr) == 'string' then raw = { args.expr } end
  if type(raw) ~= 'table' then
    return nil, strings.get('error_missing_premises')
  end
  for _, item in ipairs(raw) do
    local src = type(item) == 'string' and item:match('^%s*(.-)%s*$') or nil
    if not src or src == '' then return nil, strings.get('error_bad_premises') end
    if #src > MAX_FORMULA_CHARS then return nil, strings.get('error_formula_too_long') end
    total = total + #src
    if total > MAX_TOTAL_CHARS then return nil, strings.get('error_formula_too_long') end
    if #premises >= MAX_PREMISES then return nil, strings.get('error_too_many_premises') end
    premises[#premises + 1] = src
  end
  if #premises == 0 then return nil, strings.get('error_missing_premises') end
  local conclusion, cerr = get_formula(args, 'conclusion', 'error_missing_conclusion')
  if not conclusion then return nil, cerr end

  local items = {}
  for i, src in ipairs(premises) do
    local f, perr = parse_formula(src, false)
    if not f then return nil, perr end
    items[#items + 1] = { f, 'P' .. i .. ': ' .. src }
  end
  local cf, cferr = parse_formula(conclusion, false)
  if not cf then return nil, cferr end
  items[#items + 1] = { logic.Not(cf), '¬C: ¬(' .. conclusion .. ')' }

  local clauses = logic.to_clause_set(items)
  local clause_text = clauses_text(clauses)
  local steps, target = logic.resolve_proof(clauses, MAX_RESOLVE_STEPS)
  if steps == nil then
    return {
      result = '未找到反驳：在步数上限内无法由现有前提推出该结论，请检查公式写法或补充前提',
      proved = false,
      clauses = clause_text
    }
  end
  return {
    result = '得证：前提与结论的否定合取后归结出空子句',
    proved = true,
    proof = clip(logic.render_resolution_proof(steps, target)),
    clauses = clause_text,
    step_count = #steps
  }
end

--- 自然演绎检查：按 Fitch 风格规则逐行检查证明，通过时返回结论与排版后的证明。
handlers.check = function(args)
  local raw = args.proof
  if type(raw) ~= 'table' then return nil, strings.get('error_missing_proof') end
  if #raw == 0 then return nil, strings.get('error_missing_proof') end
  if #raw > MAX_PROOF_LINES then
    return nil, strings.get('error_too_many_proof_lines', tostring(MAX_PROOF_LINES))
  end
  local lines = {}
  for i, item in ipairs(raw) do
    local idx = tostring(i)
    if type(item) ~= 'table' then
      return nil, strings.get('error_bad_proof_line', idx)
    end
    local rule = text(item.rule)
    local formula = type(item.formula) == 'string' and item.formula:match('^%s*(.-)%s*$') or nil
    if not rule or rule == '' or not formula or formula == '' then
      return nil, strings.get('error_bad_proof_line', idx)
    end
    if #formula > MAX_FORMULA_CHARS then return nil, strings.get('error_formula_too_long') end
    local refs = ''
    if type(item.refs) == 'string' then
      refs = item.refs:match('^%s*(.-)%s*$')
    elseif type(item.refs) == 'number' then
      refs = tostring(item.refs)
    elseif item.refs ~= nil then
      return nil, strings.get('error_bad_proof_line', idx)
    end
    local comment = ''
    if type(item.comment) == 'string' then comment = item.comment:match('^%s*(.-)%s*$') end
    lines[#lines + 1] = logic.NDLine(rule, formula, refs, comment)
  end
  local ok, checked = pcall(logic.check_nd, lines)
  if not ok then
    return nil, strings.get('error_proof_failed', clean_error(checked))
  end
  local conclusion = logic.fmt(checked[#checked].formula)
  return {
    result = '证明检查通过，结论：' .. conclusion,
    conclusion = conclusion,
    proof = clip(logic.render_nd(checked)),
    line_count = #checked
  }
end

--- 合一：求两个谓词原子公式的最一般合一式 MGU。
handlers.unify = function(args)
  local a_src, aerr = get_formula(args, 'expr', 'error_missing_formula')
  if not a_src then return nil, aerr end
  local b_src, berr = get_formula(args, 'other', 'error_missing_other')
  if not b_src then return nil, berr end
  local fa, perr = parse_formula(a_src, true)
  if not fa then return nil, perr end
  local fb, ferr = parse_formula(b_src, true)
  if not fb then return nil, ferr end
  if fa.tag ~= 'pred' or fb.tag ~= 'pred'
    or fa.name ~= fb.name or #fa.args ~= #fb.args then
    return nil, strings.get('error_bad_unify_atom')
  end
  local s = logic.mgu({ { fa, fb } })
  if s == nil then
    return {
      result = '不可合一：结构不匹配或 occurs check 失败',
      unifiable = false
    }
  end
  local subst = logic.fmt_subst(s)
  local inst = logic.fmt(logic.apply_atom(fa, s))
  return {
    result = '可合一，MGU = ' .. subst .. '；实例化后 = ' .. inst,
    unifiable = true,
    mgu = subst,
    instance = inst
  }
end

--- 帮助：列出全部运算名与简短说明。
handlers.help = function()
  return { result = strings.get('logic_help_text') }
end

-- ---- 对外入口 ----

--- 执行一次逻辑推演。
--- 按 op 分派到对应处理器，统一包装错误并清洗内部路径。
---@param args table 已解码的工具参数
---@return table|nil 结果载荷
---@return string|nil 错误说明
local function run(args)
  if type(args) ~= 'table' then return nil, strings.get('error_invalid_json') end
  local op = text(args.op)
  if not op or op == '' then return nil, strings.get('error_missing_op') end
  local handler = handlers[op]
  if not handler then
    return nil, strings.get('error_unknown_logic_op', op)
  end
  local ok, payload, err = pcall(handler, args)
  if not ok then
    return nil, strings.get('error_logic_failed', clean_error(payload))
  end
  if err ~= nil then return nil, err end
  return payload, nil
end

return { run = run }
