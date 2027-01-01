-- logic/core：理科人设与工具箱的数理逻辑核心库。
-- 纯 Lua 5.4 实现，分两层：命题逻辑（真值表、等值化简、最小化、归结反驳）
-- 与谓词逻辑（前束范式、Skolem 化、子句化、合一、归结反驳、自然演绎检查）。
-- 边界：只做内存里的符号推演，不访问任何宿主能力，也不读写文件。
-- 语法约定：联结词 ¬ ~ ! ∧ & ∨ | → -> ↔ <->，量词 ∀ forall ∃ exists；
-- 量词辖域延伸到最右端，想只约束一个子公式时加括号。

local M = {}

-- ======================================================================
-- 第 0 部分：一阶逻辑的抽象语法（命题逻辑是它的特例：谓词无参数）
-- AST 用带 tag 的 table 表示
-- ======================================================================

local function Var(name) return { tag = "var", name = name } end
local function Const(name) return { tag = "const", name = name } end
local function Func(name, args) return { tag = "func", name = name, args = args or {} } end
local function Pred(name, args) return { tag = "pred", name = name, args = args or {} } end
local function Not(arg) return { tag = "not", arg = arg } end
local function And(a, b) return { tag = "and", a = a, b = b } end
local function Or(a, b) return { tag = "or", a = a, b = b } end
local function Imp(a, b) return { tag = "imp", a = a, b = b } end
local function Iff(a, b) return { tag = "iff", a = a, b = b } end
local function All(var, body) return { tag = "all", var = var, body = body } end
local function Ex(var, body) return { tag = "ex", var = var, body = body } end
local function Top() return { tag = "top" } end
local function Bot() return { tag = "bot" } end

-- ----------------------------------------------------------------------
-- 结构相等
-- ----------------------------------------------------------------------

local function eq(x, y)
  if x == y then return true end
  if type(x) ~= "table" or type(y) ~= "table" then return false end
  if x.tag ~= y.tag then return false end
  local t = x.tag
  if t == "var" or t == "const" then
    return x.name == y.name
  elseif t == "pred" or t == "func" then
    if x.name ~= y.name then return false end
    local ax, ay = x.args, y.args
    if #ax ~= #ay then return false end
    for i = 1, #ax do
      if not eq(ax[i], ay[i]) then return false end
    end
    return true
  elseif t == "not" then
    return eq(x.arg, y.arg)
  elseif t == "and" or t == "or" or t == "imp" or t == "iff" then
    return eq(x.a, y.a) and eq(x.b, y.b)
  elseif t == "all" or t == "ex" then
    return x.var == y.var and eq(x.body, y.body)
  elseif t == "top" or t == "bot" then
    return true
  end
  return false
end

-- ----------------------------------------------------------------------
-- 打印
-- ----------------------------------------------------------------------

local function fmt_term(t)
  if t.tag == "var" or t.tag == "const" then
    return t.name
  elseif t.tag == "func" then
    if #t.args == 0 then return t.name end
    local parts = {}
    for i = 1, #t.args do parts[i] = fmt_term(t.args[i]) end
    return t.name .. "(" .. table.concat(parts, ", ") .. ")"
  end
  error("无法打印项: " .. tostring(t.tag), 0)
end

local fmt -- 前向声明（fmt 内部递归调用自身）

fmt = function(f, prec)
  prec = prec or 0
  local tag = f.tag
  local s, p
  if tag == "top" then
    s, p = "⊤", 10
  elseif tag == "bot" then
    s, p = "⊥", 10
  elseif tag == "pred" then
    if #f.args == 0 then
      s = f.name
    else
      local parts = {}
      for i = 1, #f.args do parts[i] = fmt_term(f.args[i]) end
      s = f.name .. "(" .. table.concat(parts, ", ") .. ")"
    end
    p = 10
  elseif tag == "not" then
    s, p = "¬" .. fmt(f.arg, 9), 9
  elseif tag == "all" then
    s, p = "∀" .. f.var .. ". " .. fmt(f.body, 9), 8
  elseif tag == "ex" then
    s, p = "∃" .. f.var .. ". " .. fmt(f.body, 9), 8
  elseif tag == "and" then
    s, p = fmt(f.a, 7) .. " ∧ " .. fmt(f.b, 8), 7
  elseif tag == "or" then
    s, p = fmt(f.a, 6) .. " ∨ " .. fmt(f.b, 7), 6
  elseif tag == "imp" then
    s, p = fmt(f.a, 6) .. " → " .. fmt(f.b, 5), 5
  elseif tag == "iff" then
    s, p = fmt(f.a, 6) .. " ↔ " .. fmt(f.b, 6), 4
  else
    error("无法打印: " .. tostring(tag), 0)
  end
  if p >= prec then return s end
  return "(" .. s .. ")"
end

-- ======================================================================
-- 第 1 部分：词法分析与递归下降解析
-- ======================================================================

local SYMBOLS = {
  "<->", "->",
  "↔", "→", "⊃", "≡", "∧", "∨", "¬", "∀", "∃", "⊤", "⊥",
  "&", "|", "!", "~", "(", ")", ",", ".", ":",
}

local function tokenize(text)
  local toks, i, n = {}, 1, #text
  while i <= n do
    local c = text:sub(i, i)
    if c:match("%s") then
      i = i + 1
    else
      local id = text:match("^[A-Za-z_][A-Za-z0-9_']*", i)
      if id then
        toks[#toks + 1] = id
        i = i + #id
      else
        local found = nil
        for _, s in ipairs(SYMBOLS) do
          if text:sub(i, i + #s - 1) == s then
            found = s
            break
          end
        end
        if not found then
          error(string.format("无法识别的字符 %q（位置 %d）", c, i), 0)
        end
        toks[#toks + 1] = found
        i = i + #found
      end
    end
  end
  return toks
end

local function new_parser(text, default_var)
  return { toks = tokenize(text), i = 1, bound = {}, default_var = default_var and true or false }
end

local function p_peek(p, k) return p.toks[p.i + (k or 0)] end

local function p_take(p)
  local t = p.toks[p.i]
  if t == nil then error("公式意外结束", 0) end
  p.i = p.i + 1
  return t
end

local function p_accept(p, ...)
  local t = p.toks[p.i]
  local n = select("#", ...)
  for j = 1, n do
    if t == select(j, ...) then
      p.i = p.i + 1
      return true
    end
  end
  return false
end

local function p_expect(p, sym)
  if not p_accept(p, sym) then
    error(string.format("期望 %q，实际得到 %s", sym, tostring(p_peek(p))), 0)
  end
end

local p_formula, p_bicond, p_cond, p_disj, p_conj, p_unary, p_quant, p_atom, p_term

p_formula = function(p) return p_bicond(p) end

p_bicond = function(p)
  local left = p_cond(p)
  while p_peek(p) == "<->" or p_peek(p) == "↔" or p_peek(p) == "≡" do
    p_take(p)
    left = Iff(left, p_cond(p))
  end
  return left
end

p_cond = function(p)
  local left = p_disj(p)
  if p_peek(p) == "->" or p_peek(p) == "→" or p_peek(p) == "⊃" then
    p_take(p)
    return Imp(left, p_cond(p))            -- → 右结合
  end
  return left
end

p_disj = function(p)
  local left = p_conj(p)
  while p_peek(p) == "|" or p_peek(p) == "∨" do
    p_take(p)
    left = Or(left, p_conj(p))
  end
  return left
end

p_conj = function(p)
  local left = p_unary(p)
  while p_peek(p) == "&" or p_peek(p) == "∧" do
    p_take(p)
    left = And(left, p_unary(p))
  end
  return left
end

p_quant = function(p, tag)
  local name = p_take(p)
  if not name:match("^[A-Za-z_][A-Za-z0-9_']*$") then
    error("量词后应为变量名，得到 " .. tostring(name), 0)
  end
  p_accept(p, ".", ":")                    -- 可选的 "."
  p.bound[name] = (p.bound[name] or 0) + 1
  local body = p_formula(p)                -- 辖域延伸到最右
  p.bound[name] = p.bound[name] - 1
  if p.bound[name] == 0 then p.bound[name] = nil end
  return { tag = tag, var = name, body = body }
end

p_unary = function(p)
  local tok = p_peek(p)
  if tok == "~" or tok == "¬" or tok == "!" then
    p_take(p)
    return Not(p_unary(p))
  end
  if tok == "forall" or tok == "∀" then
    p_take(p)
    return p_quant(p, "all")
  end
  if tok == "exists" or tok == "∃" then
    p_take(p)
    return p_quant(p, "ex")
  end
  return p_atom(p)
end

p_atom = function(p)
  local tok = p_peek(p)
  if tok == "(" then
    p_take(p)
    local f = p_formula(p)
    p_expect(p, ")")
    return f
  elseif tok == "⊤" then
    p_take(p)
    return Top()
  elseif tok == "⊥" then
    p_take(p)
    return Bot()
  end
  if tok == nil or not tok:match("^[A-Za-z_]") then
    error("期望原子公式，得到 " .. tostring(tok), 0)
  end
  local name = p_take(p)
  if p_peek(p) == "(" then
    p_take(p)
    local args = {}
    if p_peek(p) ~= ")" then
      args[#args + 1] = p_term(p)
      while p_accept(p, ",") do args[#args + 1] = p_term(p) end
    end
    p_expect(p, ")")
    return Pred(name, args)
  end
  return Pred(name, {})
end

p_term = function(p)
  local tok = p_take(p)
  if not tok:match("^[A-Za-z_]") then
    error("期望项，得到 " .. tostring(tok), 0)
  end
  if p_peek(p) == "(" then
    p_take(p)
    local args = {}
    if p_peek(p) ~= ")" then
      args[#args + 1] = p_term(p)
      while p_accept(p, ",") do args[#args + 1] = p_term(p) end
    end
    p_expect(p, ")")
    return Func(tok, args)
  end
  if (p.bound[tok] or 0) > 0 then return Var(tok) end
  if p.default_var and tok:sub(1, 1):match("%l") then return Var(tok) end
  return Const(tok)
end

local function parse(text, default_var)
  local p = new_parser(text, default_var)
  local f = p_formula(p)
  if p_peek(p) ~= nil then
    error("多余的符号 " .. tostring(p_peek(p)), 0)
  end
  return f
end

local function parse_free(text)
  return parse(text, true)
end

-- ======================================================================
-- 第 2 部分：公式操作 —— 替换、自由变量、常量
-- ======================================================================

local function subst_term(t, name, repl)
  if t.tag == "var" then
    if t.name == name then return repl end
    return t
  elseif t.tag == "func" then
    local args = {}
    for i = 1, #t.args do args[i] = subst_term(t.args[i], name, repl) end
    return Func(t.name, args)
  end
  return t
end

-- 把自由出现的变量 name 替换成项 repl（不做捕获避免：所有调用点都在变量已标准化的前提下）
local function subst(f, name, repl)
  local tag = f.tag
  if tag == "pred" then
    local args = {}
    for i = 1, #f.args do args[i] = subst_term(f.args[i], name, repl) end
    return Pred(f.name, args)
  elseif tag == "not" then
    return Not(subst(f.arg, name, repl))
  elseif tag == "and" or tag == "or" or tag == "imp" or tag == "iff" then
    return { tag = tag, a = subst(f.a, name, repl), b = subst(f.b, name, repl) }
  elseif tag == "all" or tag == "ex" then
    if f.var == name then return f end
    return { tag = tag, var = f.var, body = subst(f.body, name, repl) }
  end
  return f
end

local function set_copy(a)
  local r = {}
  for k in pairs(a) do r[k] = true end
  return r
end

local function set_union(a, b)
  local r = {}
  for k in pairs(a) do r[k] = true end
  for k in pairs(b) do r[k] = true end
  return r
end

local function set_minus(a, b)
  local r = {}
  for k in pairs(a) do
    if not b[k] then r[k] = true end
  end
  return r
end

local function set_size(a)
  local c = 0
  for _ in pairs(a) do c = c + 1 end
  return c
end

local function sorted_keys(s)
  local ks = {}
  for k in pairs(s) do ks[#ks + 1] = k end
  table.sort(ks)
  return ks
end

local function free_vars(f)
  local acc = {}
  local function tv(t, bound)
    if t.tag == "var" then
      if not bound[t.name] then acc[t.name] = true end
    elseif t.tag == "func" then
      for _, a in ipairs(t.args) do tv(a, bound) end
    end
  end
  local function go(g, bound)
    local tag = g.tag
    if tag == "pred" then
      for _, t in ipairs(g.args) do tv(t, bound) end
    elseif tag == "not" then
      go(g.arg, bound)
    elseif tag == "and" or tag == "or" or tag == "imp" or tag == "iff" then
      go(g.a, bound)
      go(g.b, bound)
    elseif tag == "all" or tag == "ex" then
      local b = set_copy(bound)
      b[g.var] = true
      go(g.body, b)
    end
  end
  go(f, {})
  return acc
end

local function consts_of(f)
  local acc = {}
  local function tv(t)
    if t.tag == "const" then
      acc[t.name] = true
    elseif t.tag == "func" then
      acc[t.name] = true
      for _, a in ipairs(t.args) do tv(a) end
    end
  end
  local function go(g)
    local tag = g.tag
    if tag == "pred" then
      for _, t in ipairs(g.args) do tv(t) end
    elseif tag == "not" then
      go(g.arg)
    elseif tag == "and" or tag == "or" or tag == "imp" or tag == "iff" then
      go(g.a)
      go(g.b)
    elseif tag == "all" or tag == "ex" then
      go(g.body)
    end
  end
  go(f)
  return acc
end

local function all_names(f)
  local acc = {}
  local function tv(t)
    acc[t.name] = true
    if t.tag == "func" then
      for _, a in ipairs(t.args) do tv(a) end
    end
  end
  local function go(g)
    local tag = g.tag
    if tag == "pred" then
      acc[g.name] = true
      for _, t in ipairs(g.args) do tv(t) end
    elseif tag == "not" then
      go(g.arg)
    elseif tag == "and" or tag == "or" or tag == "imp" or tag == "iff" then
      go(g.a)
      go(g.b)
    elseif tag == "all" or tag == "ex" then
      acc[g.var] = true
      go(g.body)
    end
  end
  go(f)
  return acc
end

-- 项的规范键（区分变量/常量/函数）
local function term_key(t)
  if t.tag == "var" then
    return "?" .. t.name
  elseif t.tag == "const" then
    return t.name
  else
    local parts = {}
    for i = 1, #t.args do parts[i] = term_key(t.args[i]) end
    return t.name .. "(" .. table.concat(parts, ",") .. ")"
  end
end

local function all_terms(f)
  local acc = {}
  local function tv(t)
    local k = term_key(t)
    if not acc[k] then acc[k] = t end
    if t.tag == "func" then
      for _, a in ipairs(t.args) do tv(a) end
    end
  end
  local function go(g)
    local tag = g.tag
    if tag == "pred" then
      for _, t in ipairs(g.args) do tv(t) end
    elseif tag == "not" then
      go(g.arg)
    elseif tag == "and" or tag == "or" or tag == "imp" or tag == "iff" then
      go(g.a)
      go(g.b)
    elseif tag == "all" or tag == "ex" then
      go(g.body)
    end
  end
  go(f)
  return acc
end

-- 名字生成器：保证生成的标识符与原公式中任何名字都不冲突
local Fresh = {}
Fresh.__index = Fresh

function Fresh.new(used)
  local self = setmetatable({ used = {}, count = 0 }, Fresh)
  if used then
    for k in pairs(used) do self.used[k] = true end
  end
  return self
end

function Fresh:gen(base)
  base = base or "x"
  while true do
    self.count = self.count + 1
    local cand = base .. tostring(self.count)
    if not self.used[cand] then
      self.used[cand] = true
      return cand
    end
  end
end

-- 便捷构造：Fresh.new(all_names(f)) 用文本名作 base
local function fresh_from(f)
  return Fresh.new(all_names(f))
end

-- ======================================================================
-- 第 3 部分：化简流水线 —— 消去 →/↔、NNF、常量化简、标准化、前束、Skolem、CNF
-- ======================================================================

-- 消除等价：A ↔ B  ≡  (A → B) ∧ (B → A)
local function elim_iff(f)
  local tag = f.tag
  if tag == "iff" then
    local a, b = elim_iff(f.a), elim_iff(f.b)
    return And(Imp(a, b), Imp(b, a))
  elseif tag == "not" then
    return Not(elim_iff(f.arg))
  elseif tag == "and" or tag == "or" or tag == "imp" then
    return { tag = tag, a = elim_iff(f.a), b = elim_iff(f.b) }
  elseif tag == "all" or tag == "ex" then
    return { tag = tag, var = f.var, body = elim_iff(f.body) }
  end
  return f
end

-- 消除蕴含：A → B  ≡  ¬A ∨ B
local function elim_imp(f)
  local tag = f.tag
  if tag == "imp" then
    local a, b = elim_imp(f.a), elim_imp(f.b)
    return Or(Not(a), b)
  elseif tag == "not" then
    return Not(elim_imp(f.arg))
  elseif tag == "and" or tag == "or" then
    return { tag = tag, a = elim_imp(f.a), b = elim_imp(f.b) }
  elseif tag == "all" or tag == "ex" then
    return { tag = tag, var = f.var, body = elim_imp(f.body) }
  end
  return f
end

local function _nnf(f, neg)
  local tag = f.tag
  if tag == "pred" then
    if neg then return Not(f) end
    return f
  elseif tag == "top" then
    if neg then return Bot() end
    return Top()
  elseif tag == "bot" then
    if neg then return Top() end
    return Bot()
  elseif tag == "not" then
    return _nnf(f.arg, not neg)
  elseif tag == "and" then
    if neg then return Or(_nnf(f.a, true), _nnf(f.b, true)) end
    return And(_nnf(f.a, false), _nnf(f.b, false))
  elseif tag == "or" then
    if neg then return And(_nnf(f.a, true), _nnf(f.b, true)) end
    return Or(_nnf(f.a, false), _nnf(f.b, false))
  elseif tag == "all" then
    -- ¬∀x φ ≡ ∃x ¬φ
    if neg then return Ex(f.var, _nnf(f.body, true)) end
    return All(f.var, _nnf(f.body, false))
  elseif tag == "ex" then
    -- ¬∃x φ ≡ ∀x ¬φ
    if neg then return All(f.var, _nnf(f.body, true)) end
    return Ex(f.var, _nnf(f.body, false))
  end
  error("不是 NNF 可处理的公式: " .. tostring(tag), 0)
end

-- 否定范式：¬ 只出现在原子谓词前面，且量词只以 ∀/∃ 正向出现
local function nnf(f)
  if f.tag == "imp" or f.tag == "iff" then
    error("请先调用 elim_iff / elim_imp", 0)
  end
  return _nnf(f, false)
end

-- 命题常量的化简（⊤/⊥ 的消去律）
local function simplify_bool(f)
  local tag = f.tag
  if tag == "not" then
    local a = simplify_bool(f.arg)
    if a.tag == "top" then return Bot() end
    if a.tag == "bot" then return Top() end
    return Not(a)
  elseif tag == "and" then
    local a, b = simplify_bool(f.a), simplify_bool(f.b)
    if a.tag == "bot" or b.tag == "bot" then return Bot() end
    if a.tag == "top" then return b end
    if b.tag == "top" then return a end
    return And(a, b)
  elseif tag == "or" then
    local a, b = simplify_bool(f.a), simplify_bool(f.b)
    if a.tag == "top" or b.tag == "top" then return Top() end
    if a.tag == "bot" then return b end
    if b.tag == "bot" then return a end
    return Or(a, b)
  elseif tag == "imp" then
    local a, b = simplify_bool(f.a), simplify_bool(f.b)
    if a.tag == "bot" or b.tag == "top" then return Top() end
    if a.tag == "top" then return b end
    if b.tag == "bot" then return Not(a) end
    return Imp(a, b)
  elseif tag == "iff" then
    local a, b = simplify_bool(f.a), simplify_bool(f.b)
    if a.tag == "top" then return b end
    if b.tag == "top" then return a end
    if a.tag == "bot" then return Not(b) end
    if b.tag == "bot" then return Not(a) end
    return Iff(a, b)
  elseif tag == "all" or tag == "ex" then
    local b = simplify_bool(f.body)
    if b.tag == "top" then return Top() end
    if b.tag == "bot" then return Bot() end
    return { tag = tag, var = f.var, body = b }
  end
  return f
end

-- 变量标准化：让每个量词绑定一个全局唯一的变量名
local function standardize(f, fresh)
  local tag = f.tag
  if tag == "all" or tag == "ex" then
    local nv = fresh:gen(f.var)                        -- 先给外层编号
    local body = standardize(f.body, fresh)            -- 内层量词先改名
    return { tag = tag, var = nv, body = subst(body, f.var, Var(nv)) }
  elseif tag == "not" then
    return Not(standardize(f.arg, fresh))
  elseif tag == "and" or tag == "or" or tag == "imp" or tag == "iff" then
    return { tag = tag, a = standardize(f.a, fresh), b = standardize(f.b, fresh) }
  end
  return f
end

-- 把量词逐个前移到公式最前面（前提：变量已标准化，故不会发生变量捕获）
local function pull(f)
  local tag = f.tag
  if tag == "all" or tag == "ex" then
    local qs, m = pull(f.body)
    local out = { { kind = tag, var = f.var } }
    for i = 1, #qs do out[#out + 1] = qs[i] end
    return out, m
  elseif tag == "and" or tag == "or" then
    local q1, m1 = pull(f.a)
    local q2, m2 = pull(f.b)
    local out = {}
    for i = 1, #q1 do out[#out + 1] = q1[i] end
    for i = 1, #q2 do out[#out + 1] = q2[i] end
    return out, { tag = tag, a = m1, b = m2 }
  end
  return {}, f
end

-- 返回 (量词前缀表, 母式)
local function to_prenex(f, fresh)
  local g = simplify_bool(nnf(elim_imp(elim_iff(f))))
  g = standardize(g, fresh)
  local quants, matrix = pull(g)
  return quants, matrix
end

local function fmt_prenex(quants, matrix)
  local parts = {}
  for _, q in ipairs(quants) do
    parts[#parts + 1] = (q.kind == "all" and "∀" or "∃") .. q.var .. " "
  end
  return table.concat(parts) .. fmt(matrix, 9)
end

-- Skolem 化：消去存在量词
local function skolemize(quants, matrix, fresh)
  local univ = {}
  local mapping = {}
  for _, q in ipairs(quants) do
    if q.kind == "all" then
      univ[#univ + 1] = q.var
    else
      if #univ > 0 then
        local args = {}
        for i = 1, #univ do args[i] = Var(univ[i]) end
        mapping[#mapping + 1] = { q.var, Func(fresh:gen("sk"), args) }
      else
        mapping[#mapping + 1] = { q.var, Const(fresh:gen("c")) }
      end
    end
  end
  local out = matrix
  for _, mt in ipairs(mapping) do
    out = subst(out, mt[1], mt[2])
  end
  return out
end

-- ----------------------------------------------------------------------
-- 子句（clause）表示：文字的集合
-- ----------------------------------------------------------------------

local function Lit(neg, atom) return { neg = neg, atom = atom } end

local function atom_key(a)
  local parts = {}
  for i = 1, #a.args do parts[i] = term_key(a.args[i]) end
  return a.name .. "(" .. table.concat(parts, ",") .. ")"
end

local function lit_key(l)
  if l.neg then return "~" .. atom_key(l.atom) end
  return atom_key(l.atom)
end

local function lit_str(l)
  if l.neg then return "¬" .. fmt(l.atom) end
  return fmt(l.atom)
end

-- 子句：{ lits = {Lit...}, map = {key->Lit}, key = 规范键 }
local function mk_clause(lits)
  local map, arr = {}, {}
  for _, l in ipairs(lits) do
    local k = lit_key(l)
    if not map[k] then
      map[k] = l
      arr[#arr + 1] = l
    end
  end
  local keys = {}
  for k in pairs(map) do keys[#keys + 1] = k end
  table.sort(keys)
  return { lits = arr, map = map, key = "{" .. table.concat(keys, "\1") .. "}" }
end

local EMPTY_CLAUSE = mk_clause({})

local function is_taut(c)
  local pos, neg = {}, {}
  for _, l in ipairs(c.lits) do
    local k = atom_key(l.atom)
    if l.neg then neg[k] = true else pos[k] = true end
  end
  for k in pairs(pos) do
    if neg[k] then return true end
  end
  return false
end

local function clause_str(c)
  if #c.lits == 0 then return "□" end
  local arr = {}
  for i, l in ipairs(c.lits) do arr[i] = l end
  table.sort(arr, function(x, y)
    if x.neg ~= y.neg then return x.neg end
    return lit_str(x) < lit_str(y)
  end)
  local parts = {}
  for i = 1, #arr do parts[i] = lit_str(arr[i]) end
  return table.concat(parts, " ∨ ")
end

-- 把 NNF 母式转成子句集合（集合语义自动去重）。返回 子句key→子句 的映射
local function _cnf(f)
  local tag = f.tag
  if tag == "pred" then
    local c = mk_clause({ Lit(false, f) })
    return { [c.key] = c }
  elseif tag == "not" and f.arg.tag == "pred" then
    local c = mk_clause({ Lit(true, f.arg) })
    return { [c.key] = c }
  elseif tag == "top" then
    return {}
  elseif tag == "bot" then
    return { [EMPTY_CLAUSE.key] = EMPTY_CLAUSE }
  elseif tag == "and" then
    local L, R = _cnf(f.a), _cnf(f.b)
    for k, v in pairs(R) do L[k] = v end
    return L
  elseif tag == "or" then
    local L, R = _cnf(f.a), _cnf(f.b)
    local out = {}
    local has_l, has_r = next(L) ~= nil, next(R) ~= nil
    if not has_l or not has_r then return {} end
    for _, c1 in pairs(L) do
      for _, c2 in pairs(R) do
        local lits = {}
        for _, l in ipairs(c1.lits) do lits[#lits + 1] = l end
        for _, l in ipairs(c2.lits) do lits[#lits + 1] = l end
        local c = mk_clause(lits)
        out[c.key] = c
      end
    end
    return out
  end
  error("CNF 转换遇到意外节点: " .. tostring(tag), 0)
end

local function clausify(matrix)
  local raw = _cnf(matrix)
  local out = {}
  for _, c in pairs(raw) do
    if not is_taut(c) then out[#out + 1] = c end
  end
  table.sort(out, function(a, b)
    if #a.lits ~= #b.lits then return #a.lits < #b.lits end
    return clause_str(a) < clause_str(b)
  end)
  return out
end

-- items: { {formula, label}, ... }，返回 clauses: { {clause, label}, ... }
local function to_clause_set(items)
  local fresh = Fresh.new({})
  for _, it in ipairs(items) do
    local names = all_names(it[1])
    for k in pairs(names) do fresh.used[k] = true end
  end
  local out = {}
  for _, it in ipairs(items) do
    local f = it[1]
    local g = simplify_bool(nnf(elim_imp(elim_iff(f))))
    g = standardize(g, fresh)
    local quants, matrix = pull(g)
    matrix = skolemize(quants, matrix, fresh)
    matrix = simplify_bool(matrix)
    for _, c in ipairs(clausify(matrix)) do
      out[#out + 1] = { c, it[2] }
    end
  end
  return out, fresh
end

-- ======================================================================
-- 第 4 部分：命题逻辑 —— 真值表、等值、Quine–McCluskey 最小化
-- ======================================================================

local function prop_vars(f)
  local acc = {}
  local function go(g)
    local tag = g.tag
    if tag == "pred" then
      acc[fmt(g)] = true
    elseif tag == "not" then
      go(g.arg)
    elseif tag == "and" or tag == "or" or tag == "imp" or tag == "iff" then
      go(g.a)
      go(g.b)
    end
  end
  go(f)
  return acc
end

local function evaluate(f, env)
  local tag = f.tag
  if tag == "top" then return true end
  if tag == "bot" then return false end
  if tag == "not" then return not evaluate(f.arg, env) end
  if tag == "and" then return evaluate(f.a, env) and evaluate(f.b, env) end
  if tag == "or" then return evaluate(f.a, env) or evaluate(f.b, env) end
  if tag == "imp" then return (not evaluate(f.a, env)) or evaluate(f.b, env) end
  if tag == "iff" then return evaluate(f.a, env) == evaluate(f.b, env) end
  if tag == "pred" then
    if #f.args == 0 then
      local v = env[f.name]
      if v == nil then error("环境中缺少命题变量 " .. f.name, 0) end
      return v
    end
    local key = fmt(f)
    local v = env[key]
    if v == nil then error("环境中缺少命题变量 " .. key, 0) end
    return v
  end
  error("无法求值: " .. tostring(tag), 0)
end

local function truth_table(f)
  local vs = sorted_keys(prop_vars(f))
  local n = #vs
  local rows = {}
  local total = 1 << n
  for mask = 0, total - 1 do
    local env = {}
    for i = 1, n do
      env[vs[i]] = (((mask >> (n - i)) & 1) == 1)
    end
    rows[#rows + 1] = { env = env, value = evaluate(f, env) }
  end
  return vs, rows
end

local function is_tautology(f)
  local _, rows = truth_table(f)
  for _, r in ipairs(rows) do
    if not r.value then return false end
  end
  return true
end

local function is_contradiction(f)
  local _, rows = truth_table(f)
  for _, r in ipairs(rows) do
    if r.value then return false end
  end
  return true
end

local function is_equivalent(a, b)
  local pv = prop_vars(a)
  for k in pairs(prop_vars(b)) do pv[k] = true end
  local vs = sorted_keys(pv)
  local n = #vs
  for mask = 0, (1 << n) - 1 do
    local env = {}
    for i = 1, n do env[vs[i]] = (((mask >> (n - i)) & 1) == 1) end
    if evaluate(a, env) ~= evaluate(b, env) then return false end
  end
  return true
end

local function minterms_of(f, vs)
  local ms = {}
  local n = #vs
  for mask = 0, (1 << n) - 1 do
    local env = {}
    for i = 1, n do env[vs[i]] = (((mask >> (n - i)) & 1) == 1) end
    if evaluate(f, env) then ms[#ms + 1] = mask end
  end
  return ms
end

-- 最小项 m 的 n 位二进制（最高位是变量 1），元素取 0/1，2 表示 '-'
local function bits_of(m, n)
  local out = {}
  for i = 1, n do
    out[i] = (m >> (n - i)) & 1
  end
  return out
end

local function pat_key(p)
  return table.concat(p, ",")
end

local function pat_str(p)
  local parts = {}
  for i = 1, #p do
    parts[i] = (p[i] == 2) and "-" or tostring(p[i])
  end
  return "(" .. table.concat(parts, ",") .. ")"
end

-- 合并两个只在一位上不同的二进制模式；可合并返回新模式（该位记为 2 即 '-'）
local function combine(a, b)
  local pos = nil
  for i = 1, #a do
    if a[i] ~= b[i] then
      if pos ~= nil then return nil end
      pos = i
    end
  end
  if pos == nil then return nil end
  if a[pos] == 2 or b[pos] == 2 then return nil end
  local out = {}
  for i = 1, #a do out[i] = a[i] end
  out[pos] = 2
  return out
end

-- Quine–McCluskey 最小化
local function qm_minimize(nvars, minterms, dontcares)
  local mins = {}
  local nmin = 0
  for _, m in ipairs(minterms) do
    if not mins[m] then mins[m] = true; nmin = nmin + 1 end
  end
  if nmin == 0 then return {} end
  local dc = {}
  for _, m in ipairs(dontcares or {}) do dc[m] = true end
  local init = {}
  for m in pairs(mins) do init[#init + 1] = m end
  for m in pairs(dc) do
    if not mins[m] then init[#init + 1] = m end
  end
  table.sort(init)
  local terms = {}
  for i, m in ipairs(init) do
    local cov = {}
    cov[m] = true
    terms[i] = { pat = bits_of(m, nvars), cov = cov }
  end
  local primes = {}
  while #terms > 0 do
    local used = {}
    local nxt = {}
    for i = 1, #terms do
      for j = i + 1, #terms do
        local merged = combine(terms[i].pat, terms[j].pat)
        if merged then
          used[i] = true
          used[j] = true
          local k = pat_key(merged)
          if not nxt[k] then nxt[k] = { pat = merged, cov = {} } end
          for m in pairs(terms[i].cov) do nxt[k].cov[m] = true end
          for m in pairs(terms[j].cov) do nxt[k].cov[m] = true end
        end
      end
    end
    for i, t in ipairs(terms) do
      if not used[i] then
        local k = pat_key(t.pat)
        if not primes[k] then primes[k] = { pat = t.pat, cov = {} } end
        for m in pairs(t.cov) do primes[k].cov[m] = true end
      end
    end
    terms = {}
    for _, v in pairs(nxt) do terms[#terms + 1] = v end
  end

  local cov_list = {}
  for _, pr in pairs(primes) do
    local c, any = {}, false
    for m in pairs(pr.cov) do
      if mins[m] then c[m] = true; any = true end
    end
    if any then cov_list[#cov_list + 1] = { pat = pr.pat, cov = c } end
  end
  if #cov_list == 0 then return {} end
  table.sort(cov_list, function(x, y) return pat_key(x.pat) < pat_key(y.pat) end)

  local function nlit(p)
    local c = 0
    for i = 1, #p do if p[i] ~= 2 then c = c + 1 end end
    return c
  end
  local function covered_all(covered)
    for m in pairs(mins) do
      if not covered[m] then return false end
    end
    return true
  end
  local function chosen_has(chosen, idx)
    for _, v in ipairs(chosen) do if v == idx then return true end end
    return false
  end

  local best_key, best_chosen = nil, nil
  local function dfs(covered, chosen, tcount)
    if covered_all(covered) then
      local lc = 0
      for _, i in ipairs(chosen) do lc = lc + nlit(cov_list[i].pat) end
      if best_key == nil or tcount < best_key[1]
        or (tcount == best_key[1] and lc < best_key[2]) then
        best_key = { tcount, lc }
        best_chosen = {}
        for i, v in ipairs(chosen) do best_chosen[i] = v end
      end
      return
    end
    if best_key ~= nil and tcount >= best_key[1] then return end
    local rem = nil
    for m in pairs(mins) do
      if not covered[m] and (rem == nil or m < rem) then rem = m end
    end
    for i, cv in ipairs(cov_list) do
      if cv.cov[rem] and not chosen_has(chosen, i) then
        local nc = {}
        for m in pairs(covered) do nc[m] = true end
        for m in pairs(cv.cov) do nc[m] = true end
        chosen[#chosen + 1] = i
        dfs(nc, chosen, tcount + 1)
        chosen[#chosen] = nil
      end
    end
  end
  dfs({}, {}, 0)

  local res = {}
  for _, i in ipairs(best_chosen) do res[#res + 1] = cov_list[i].pat end
  return res
end

local function pattern_to_formula(pattern, vs)
  local lits = {}
  for i = 1, #pattern do
    local bit = pattern[i]
    if bit ~= 2 then
      if bit == 1 then
        lits[#lits + 1] = Pred(vs[i], {})
      else
        lits[#lits + 1] = Not(Pred(vs[i], {}))
      end
    end
  end
  if #lits == 0 then return Top() end
  local out = lits[1]
  for i = 2, #lits do out = And(out, lits[i]) end
  return out
end

local function patterns_to_dnf(patterns, vs)
  if #patterns == 0 then return Bot() end
  local out = pattern_to_formula(patterns[1], vs)
  for i = 2, #patterns do
    out = Or(out, pattern_to_formula(patterns[i], vs))
  end
  return out
end

-- ======================================================================
-- 第 5 部分：合一（Robinson unification）
-- ======================================================================

local function deref(t, s)
  while t.tag == "var" and s[t.name] do
    t = s[t.name]
  end
  return t
end

local function apply_term(t, s)
  t = deref(t, s)
  if t.tag == "func" then
    local args = {}
    for i = 1, #t.args do args[i] = apply_term(t.args[i], s) end
    return Func(t.name, args)
  end
  return t
end

local function apply_atom(a, s)
  local args = {}
  for i = 1, #a.args do args[i] = apply_term(a.args[i], s) end
  return Pred(a.name, args)
end

local function apply_lit(l, s)
  return Lit(l.neg, apply_atom(l.atom, s))
end

local function occurs(v, t, s)
  t = deref(t, s)
  if t.tag == "var" then return t.name == v end
  if t.tag == "func" then
    for _, a in ipairs(t.args) do
      if occurs(v, a, s) then return true end
    end
  end
  return false
end

local function unify_terms(t1, t2, s)
  t1, t2 = deref(t1, s), deref(t2, s)
  if eq(t1, t2) then return true end
  if t1.tag == "var" then
    if occurs(t1.name, t2, s) then return false end
    s[t1.name] = t2
    return true
  end
  if t2.tag == "var" then
    if occurs(t2.name, t1, s) then return false end
    s[t2.name] = t1
    return true
  end
  if t1.tag == "func" and t2.tag == "func" then
    if t1.name ~= t2.name or #t1.args ~= #t2.args then return false end
    for i = 1, #t1.args do
      if not unify_terms(t1.args[i], t2.args[i], s) then return false end
    end
    return true
  end
  return false
end

local function unify_atoms(a1, a2, s)
  if a1.name ~= a2.name or #a1.args ~= #a2.args then return false end
  for i = 1, #a1.args do
    if not unify_terms(a1.args[i], a2.args[i], s) then return false end
  end
  return true
end

-- atoms: { {atom1, atom2}, ... } → 最一般合一式表（var名→Term）或 nil
local function mgu(atoms)
  local s = {}
  for _, pair in ipairs(atoms) do
    if not unify_atoms(pair[1], pair[2], s) then return nil end
  end
  return s
end

local function fmt_subst(s)
  local keys = sorted_keys(s)
  if #keys == 0 then return "∅" end
  local parts = {}
  for i, k in ipairs(keys) do
    parts[i] = k .. " ↦ " .. fmt_term(apply_term(s[k], s))
  end
  return "{" .. table.concat(parts, ", ") .. "}"
end

-- ======================================================================
-- 第 6 部分：归结反驳证明器
-- ======================================================================

local function clause_vars(c)
  local acc = {}
  local function tv(t)
    if t.tag == "var" then
      acc[t.name] = true
    elseif t.tag == "func" then
      for _, a in ipairs(t.args) do tv(a) end
    end
  end
  for _, l in ipairs(c.lits) do
    for _, t in ipairs(l.atom.args) do tv(t) end
  end
  return acc
end

-- 变量分离：若两个子句有同名变量，把 c2 里冲突的变量改名（加撇号）
local function apart(c1, c2)
  local v1, v2 = clause_vars(c1), clause_vars(c2)
  local clash = {}
  for v in pairs(v1) do
    if v2[v] then clash[#clash + 1] = v end
  end
  if #clash == 0 then return c1, c2 end
  local taken = {}
  for v in pairs(v1) do taken[v] = true end
  for v in pairs(v2) do taken[v] = true end
  local s = {}
  for _, v in ipairs(clash) do
    local nv = v .. "'"
    while taken[nv] do nv = nv .. "'" end
    taken[nv] = true
    s[v] = Var(nv)
  end
  local lits = {}
  for _, l in ipairs(c2.lits) do lits[#lits + 1] = apply_lit(l, s) end
  return c1, mk_clause(lits)
end

-- 所有可能的归结式（对每一对互补文字尝试合一）
local function resolve_pair(c1, c2)
  local out = {}
  for _, l1 in ipairs(c1.lits) do
    for _, l2 in ipairs(c2.lits) do
      if l1.neg ~= l2.neg
        and l1.atom.name == l2.atom.name
        and #l1.atom.args == #l2.atom.args then
        local s = {}
        if unify_atoms(l1.atom, l2.atom, s) then
          local lits = {}
          local k1, k2 = lit_key(l1), lit_key(l2)
          for _, l in ipairs(c1.lits) do
            if lit_key(l) ~= k1 then lits[#lits + 1] = apply_lit(l, s) end
          end
          for _, l in ipairs(c2.lits) do
            if lit_key(l) ~= k2 then lits[#lits + 1] = apply_lit(l, s) end
          end
          local nc = mk_clause(lits)
          if not is_taut(nc) then out[#out + 1] = { nc, s } end
        end
      end
    end
  end
  return out
end

-- 因子（factoring）：把子句里两个同号、可合一的文字合并成一个更短的子句
local function factor(c)
  local out = {}
  local lits = c.lits
  for i = 1, #lits do
    for j = i + 1, #lits do
      if lits[i].neg == lits[j].neg and lits[i].atom.name == lits[j].atom.name then
        local s = {}
        if unify_atoms(lits[i].atom, lits[j].atom, s) then
          local nl = {}
          for _, l in ipairs(lits) do nl[#nl + 1] = apply_lit(l, s) end
          local nc = mk_clause(nl)
          if #nc.lits < #lits and not is_taut(nc) then
            out[#out + 1] = { nc, s }
          end
        end
      end
    end
  end
  return out
end

-- 归结反驳：输入子句集，若不可满足返回 (steps, 空子句编号)，否则返回 nil
local function resolve_proof(items, max_steps)
  max_steps = max_steps or 300
  local steps = {}
  local seen = {}

  for _, it in ipairs(items) do
    local c, label = it[1], it[2] or ""
    if not seen[c.key] then
      steps[#steps + 1] = {
        idx = #steps + 1, clause = c, kind = "axiom",
        parents = {}, mgu = {}, comment = label, used = {},
      }
      seen[c.key] = #steps
    end
  end

  for _, s in ipairs(steps) do
    if #s.clause.lits == 0 then return steps, s.idx end
  end

  local queue, head = {}, 1
  for _, s in ipairs(steps) do queue[#queue + 1] = s.idx end
  local processed = {}

  local function get(i) return steps[i] end

  while head <= #queue do
    local cur = queue[head]
    head = head + 1
    local cur_clause = get(cur).clause
    local partners = {}
    for _, pid in ipairs(processed) do partners[#partners + 1] = pid end
    partners[#partners + 1] = cur

    for _, pid in ipairs(partners) do
      local p_clause = get(pid).clause
      local a, b = apart(cur_clause, p_clause)

      local results = resolve_pair(a, b)
      for _, r in ipairs(results) do
        local nc, s = r[1], r[2]
        if #steps >= max_steps then return nil end
        if #nc.lits == 0 then
          local idx = #steps + 1
          steps[idx] = {
            idx = idx, clause = nc, kind = "resolve",
            parents = { cur, pid }, mgu = s, comment = "", used = { a, b },
          }
          return steps, idx
        end
        if not seen[nc.key] then
          local idx = #steps + 1
          steps[idx] = {
            idx = idx, clause = nc, kind = "resolve",
            parents = { cur, pid }, mgu = s, comment = "", used = { a, b },
          }
          seen[nc.key] = idx
          queue[#queue + 1] = idx
        end
      end

      local facts = factor(a)
      for _, r in ipairs(facts) do
        local nc, s = r[1], r[2]
        if #steps >= max_steps then return nil end
        if #nc.lits == 0 then
          local idx = #steps + 1
          steps[idx] = {
            idx = idx, clause = nc, kind = "factor",
            parents = { cur }, mgu = s, comment = "", used = { a },
          }
          return steps, idx
        end
        if not seen[nc.key] then
          local idx = #steps + 1
          steps[idx] = {
            idx = idx, clause = nc, kind = "factor",
            parents = { cur }, mgu = s, comment = "", used = { a },
          }
          seen[nc.key] = idx
          queue[#queue + 1] = idx
        end
      end
    end

    processed[#processed + 1] = cur
  end
  return nil
end

local function render_resolution_proof(steps, target)
  local out = {}
  for _, s in ipairs(steps) do
    if s.kind == "axiom" then
      local tail = ""
      if s.comment ~= "" then tail = "   ← " .. s.comment end
      out[#out + 1] = string.format("[%2d] 公理        %s%s", s.idx, clause_str(s.clause), tail)
    elseif s.kind == "factor" then
      out[#out + 1] = string.format("[%2d] 因子 [%d]  σ = %s", s.idx, s.parents[1], fmt_subst(s.mgu))
      out[#out + 1] = "     ⇒  " .. clause_str(s.clause)
    else
      out[#out + 1] = string.format("[%2d] 归结 [%d],[%d]  σ = %s",
        s.idx, s.parents[1], s.parents[2], fmt_subst(s.mgu))
      out[#out + 1] = "     ⇒  " .. clause_str(s.clause)
    end
  end
  out[#out + 1] = ""
  out[#out + 1] = string.format("归结出空子句 □（编号 %d）⇒ 子句集不可满足 ⇒ 原命题得证。", target)
  return table.concat(out, "\n")
end

-- ======================================================================
-- 第 7 部分：自然演绎（Fitch 风格）证明检查器
-- ======================================================================

local function NDLine(rule, formula, refs, comment)
  return { rule = rule, formula = formula, refs = refs or "", comment = comment or "" }
end

local function parse_refs(text)
  local groups = {}
  text = text:gsub(";", "|")
  for part in text:gmatch("[^|]+") do
    part = part:match("^%s*(.-)%s*$")
    if part ~= "" then
      local a, b = part:match("^(%d+)%s*%-%s*(%d+)$")
      if a then
        groups[#groups + 1] = { "range", tonumber(a), tonumber(b) }
      else
        local nums = {}
        for x in part:gmatch("%d+") do nums[#nums + 1] = tonumber(x) end
        if #nums == 1 then
          groups[#groups + 1] = { "single", nums[1] }
        else
          groups[#groups + 1] = { "multi", nums }
        end
      end
    end
  end
  return groups
end

local function check_nd(proof)
  local checked = {}
  local current_n = 0
  local current_rule = ""

  local function fail(msg)
    error(string.format("第 %d 行 [%s]: %s", current_n, current_rule, msg), 0)
  end

  local function L(i)
    if type(i) ~= "number" then
      fail("缺少行号引用或引用数量不够，请检查 refs")
    end
    if i < 1 or i > #checked then
      fail("引用了不存在的行 " .. tostring(i))
    end
    return checked[i]
  end

  for n, ln in ipairs(proof) do
    current_n = n
    current_rule = tostring(ln.rule or ""):lower():match("^%s*(.-)%s*$")
    local okp, f = pcall(parse, ln.formula)
    if not okp then fail("公式解析失败: " .. tostring(f)) end
    local groups = parse_refs(ln.refs or "")
    local rule = current_rule

    local function err(msg)
      fail(msg)
    end

    local function ints(k)
      k = k or 1
      local g = groups[k]
      if g == nil then err("缺少行号引用") end
      if g[1] == "single" then
        return { g[2] }
      elseif g[1] == "multi" then
        local r = {}
        for i, v in ipairs(g[2]) do r[i] = v end
        return r
      else
        local r = {}
        for v = g[2], g[3] do r[#r + 1] = v end
        return r
      end
    end

    local function rng(k)
      k = k or 1
      local g = groups[k]
      if g == nil or g[1] ~= "range" then
        err(string.format("子证明引用应形如 a-b，得到 %q", ln.refs))
      end
      return g[2], g[3]
    end

    local assumptions

    if rule == "premise" then
      assumptions = {}

    elseif rule == "assume" then
      assumptions = { [n] = true }

    elseif rule == "reit" then
      local la = L(ints(1)[1])
      if not eq(f, la.formula) then
        err("重复引用必须保持公式不变，得到 " .. fmt(f))
      end
      assumptions = set_copy(la.assumptions)

    elseif rule == "and-i" then
      local ia = ints(1)
      local a, b = ia[1], ia[2]
      local la, lb = L(a), L(b)
      local ok = f.tag == "and" and ((eq(f.a, la.formula) and eq(f.b, lb.formula))
        or (eq(f.a, lb.formula) and eq(f.b, la.formula)))
      if not ok then
        err(string.format("A∧B 的两个合取项必须来自 %d,%d", a, b))
      end
      assumptions = set_union(la.assumptions, lb.assumptions)

    elseif rule == "and-e1" or rule == "and-e2" then
      local la = L(ints(1)[1])
      if la.formula.tag ~= "and" then
        err("需要引用一条合取式，得到 " .. fmt(la.formula))
      end
      local want = (rule == "and-e1") and la.formula.a or la.formula.b
      if not eq(f, want) then
        err("应为 " .. fmt(want) .. "，得到 " .. fmt(f))
      end
      assumptions = set_copy(la.assumptions)

    elseif rule == "or-i1" or rule == "or-i2" then
      local la = L(ints(1)[1])
      if f.tag ~= "or" then
        err("结论应为析取式，得到 " .. fmt(f))
      end
      local want = (rule == "or-i1") and f.a or f.b
      if not eq(la.formula, want) then
        err("左/右析取项应为 " .. fmt(want) .. "，得到 " .. fmt(la.formula))
      end
      assumptions = set_copy(la.assumptions)

    elseif rule == "or-e" then
      local a = ints(1)[1]
      local b, c = rng(2)
      local d, e = rng(3)
      local la, lb, lc, ld, le = L(a), L(b), L(c), L(d), L(e)
      if la.formula.tag ~= "or" then
        err("主前提应为析取式，得到 " .. fmt(la.formula))
      end
      if lb.rule ~= "assume" or ld.rule ~= "assume" then
        err("两个子证明必须以 assume 开头")
      end
      if not eq(lb.formula, la.formula.a) or not eq(ld.formula, la.formula.b) then
        err("子证明的假设应分别是析取式的两个析取项")
      end
      if not eq(lc.formula, f) or not eq(le.formula, f) then
        err("两个子证明的结论都应为 " .. fmt(f))
      end
      assumptions = set_union(set_union(la.assumptions, set_minus(lc.assumptions, { [b] = true })),
        set_minus(le.assumptions, { [d] = true }))

    elseif rule == "imp-e" then
      local ia = ints(1)
      local a, b = ia[1], ia[2]
      local la, lb = L(a), L(b)
      local ok = false
      if la.formula.tag == "imp" and eq(la.formula.a, lb.formula) and eq(la.formula.b, f) then
        ok = true
      elseif lb.formula.tag == "imp" and eq(lb.formula.a, la.formula) and eq(lb.formula.b, f) then
        ok = true
      end
      if not ok then
        err(string.format("无法由 %s 与 %s 推出 %s", fmt(la.formula), fmt(lb.formula), fmt(f)))
      end
      assumptions = set_union(la.assumptions, lb.assumptions)

    elseif rule == "imp-i" then
      local a, b = rng(1)
      local la, lb = L(a), L(b)
      if la.rule ~= "assume" then
        err(string.format("子证明第 %d 行必须是 assume", a))
      end
      local want = Imp(la.formula, lb.formula)
      if not eq(f, want) then
        err("应为 " .. fmt(want) .. "，得到 " .. fmt(f))
      end
      assumptions = set_minus(lb.assumptions, { [a] = true })

    elseif rule == "not-e" then
      local ia = ints(1)
      local a, b = ia[1], ia[2]
      local la, lb = L(a), L(b)
      local ok = (la.formula.tag == "not" and eq(la.formula.arg, lb.formula))
        or (lb.formula.tag == "not" and eq(lb.formula.arg, la.formula))
      if not ok then
        err(string.format("%s 与 %s 不是一对矛盾式", fmt(la.formula), fmt(lb.formula)))
      end
      if f.tag ~= "bot" then err("结论应为 ⊥") end
      assumptions = set_union(la.assumptions, lb.assumptions)

    elseif rule == "not-i" then
      local a, b = rng(1)
      local la, lb = L(a), L(b)
      if la.rule ~= "assume" then
        err(string.format("子证明第 %d 行必须是 assume", a))
      end
      if lb.formula.tag ~= "bot" then
        err("子证明的结论必须是 ⊥")
      end
      local want = Not(la.formula)
      if not eq(f, want) then
        err("应为 " .. fmt(want) .. "，得到 " .. fmt(f))
      end
      assumptions = set_minus(lb.assumptions, { [a] = true })

    elseif rule == "raa" then
      local a, b = rng(1)
      local la, lb = L(a), L(b)
      if la.rule ~= "assume" or la.formula.tag ~= "not" then
        err("RAA 的子证明必须以 assume ¬A 开头")
      end
      if lb.formula.tag ~= "bot" then
        err("RAA 的子证明必须推出 ⊥")
      end
      if not eq(f, la.formula.arg) then
        err("应为 " .. fmt(la.formula.arg) .. "，得到 " .. fmt(f))
      end
      assumptions = set_minus(lb.assumptions, { [a] = true })

    elseif rule == "bot-e" then
      local la = L(ints(1)[1])
      if la.formula.tag ~= "bot" then err("⊥E 必须引用 ⊥") end
      assumptions = set_copy(la.assumptions)

    elseif rule == "iff-i" then
      local ia = ints(1)
      local a, b = ia[1], ia[2]
      local la, lb = L(a), L(b)
      if la.formula.tag ~= "imp" or lb.formula.tag ~= "imp" then
        err("需要两条蕴含式")
      end
      local A, B = f.a, f.b
      local ok = (eq(la.formula.a, A) and eq(la.formula.b, B) and eq(lb.formula.a, B) and eq(lb.formula.b, A))
        or (eq(la.formula.a, B) and eq(la.formula.b, A) and eq(lb.formula.a, A) and eq(lb.formula.b, B))
      if not ok then
        err(string.format("两条蕴含式应分别为 A→B 与 B→A（A=%s，B=%s）", fmt(A), fmt(B)))
      end
      assumptions = set_union(la.assumptions, lb.assumptions)

    elseif rule == "iff-e1" or rule == "iff-e2" then
      local ia = ints(1)
      local a, b = ia[1], ia[2]
      local la, lb = L(a), L(b)
      if la.formula.tag ~= "iff" then
        err("需要引用一条等价式，得到 " .. fmt(la.formula))
      end
      local A, B = la.formula.a, la.formula.b
      if rule == "iff-e1" then
        if not eq(lb.formula, A) or not eq(f, B) then
          err(string.format("应为 %s ⊢ %s", fmt(A), fmt(B)))
        end
      else
        if not eq(lb.formula, B) or not eq(f, A) then
          err(string.format("应为 %s ⊢ %s", fmt(B), fmt(A)))
        end
      end
      assumptions = set_union(la.assumptions, lb.assumptions)

    elseif rule == "dni" then
      local la = L(ints(1)[1])
      local ok = la.formula.tag == "not" and la.formula.arg.tag == "not" and eq(la.formula.arg.arg, f)
      if not ok then err("应为 ¬¬A ⊢ A") end
      assumptions = set_copy(la.assumptions)

    elseif rule == "dn" then
      local la = L(ints(1)[1])
      local ok = f.tag == "not" and f.arg.tag == "not" and eq(f.arg.arg, la.formula)
      if not ok then err("应为 A ⊢ ¬¬A") end
      assumptions = set_copy(la.assumptions)

    elseif rule == "all-i" then
      local la = L(ints(1)[1])
      if f.tag ~= "all" then
        err("结论应为 ∀x. φ，得到 " .. fmt(f))
      end
      local body, var = f.body, f.var
      local const = nil
      local cs = consts_of(la.formula)
      for _, c in ipairs(sorted_keys(cs)) do
        if eq(subst(body, var, Const(c)), la.formula) then
          const = c
          break
        end
      end
      if const == nil then
        if not eq(body, la.formula) then
          err(string.format("无法从 %s 概括出 %s", fmt(la.formula), fmt(f)))
        end
      else
        for h in pairs(la.assumptions) do
          local c2 = consts_of(L(h).formula)
          if c2[const] then
            err(string.format("常量 %s 出现在尚未消除的假设 %d 中", const, h))
          end
        end
      end
      assumptions = set_copy(la.assumptions)

    elseif rule == "all-e" then
      local la = L(ints(1)[1])
      if la.formula.tag ~= "all" then
        err("需要一条全称式，得到 " .. fmt(la.formula))
      end
      local var, body = la.formula.var, la.formula.body
      local ok = eq(body, f)
      if not ok then
        local cands = all_terms(f)
        local cs = consts_of(f)
        for _, c in ipairs(sorted_keys(cs)) do
          cands["$" .. c] = Const(c)
        end
        for _, t in pairs(cands) do
          if eq(subst(body, var, t), f) then ok = true; break end
        end
      end
      if not ok then
        err(string.format("无法从 %s 实例化出 %s", fmt(la.formula), fmt(f)))
      end
      assumptions = set_copy(la.assumptions)

    elseif rule == "ex-i" then
      local la = L(ints(1)[1])
      if f.tag ~= "ex" then
        err("结论应为 ∃x. φ，得到 " .. fmt(f))
      end
      local var, body = f.var, f.body
      local ok = eq(body, la.formula)
      if not ok then
        local cands = all_terms(la.formula)
        local cs = consts_of(la.formula)
        for _, c in ipairs(sorted_keys(cs)) do
          cands["$" .. c] = Const(c)
        end
        for _, t in pairs(cands) do
          if eq(subst(body, var, t), la.formula) then ok = true; break end
        end
      end
      if not ok then
        err(string.format("无法从 %s 得到 %s", fmt(la.formula), fmt(f)))
      end
      assumptions = set_copy(la.assumptions)

    elseif rule == "ex-e" then
      local a = ints(1)[1]
      local b, c = rng(2)
      local la, lb, lc = L(a), L(b), L(c)
      if la.formula.tag ~= "ex" then
        err("主前提应为存在式，得到 " .. fmt(la.formula))
      end
      if lb.rule ~= "assume" then
        err(string.format("第 %d 行必须是 assume", b))
      end
      if not eq(lc.formula, f) then
        err(string.format("子证明的结论应为 %s，得到 %s", fmt(f), fmt(lc.formula)))
      end
      local var, body = la.formula.var, la.formula.body
      local const = nil
      local cb = consts_of(lb.formula)
      for _, cand in ipairs(sorted_keys(cb)) do
        if eq(subst(body, var, Const(cand)), lb.formula) then
          const = cand
          break
        end
      end
      if const == nil then
        err(string.format("假设 %s 不是 %s 的常量化实例", fmt(lb.formula), fmt(la.formula)))
      end
      if consts_of(f)[const] then
        err(string.format("新常量 %s 出现在了结论中", const))
      end
      for h in pairs(la.assumptions) do
        if consts_of(L(h).formula)[const] then
          err(string.format("常量 %s 出现在前提假设 %d 中", const, h))
        end
      end
      for h in pairs(lc.assumptions) do
        if h ~= b and consts_of(L(h).formula)[const] then
          err(string.format("常量 %s 出现在子证明内其它假设 %d 中", const, h))
        end
      end
      assumptions = set_union(la.assumptions, set_minus(lc.assumptions, { [b] = true }))

    else
      err("未知规则")
    end

    checked[#checked + 1] = {
      n = n, formula = f, rule = rule, refs_text = ln.refs, assumptions = assumptions,
    }
  end

  return checked
end

local function render_nd(checked)
  local lines = {}
  for _, c in ipairs(checked) do
    local depth = set_size(c.assumptions)
    local pref = string.rep("  ", depth)
    local fs = fmt(c.formula)
    local w = utf8.len(fs) or #fs
    local left = string.format("%2d. %s%s", c.n, pref, fs)
    local pad = math.max(1, 40 - w - #pref)
    local tail = c.rule .. ((c.refs_text ~= "" and ("  " .. c.refs_text)) or "")
    lines[#lines + 1] = left .. string.rep(" ", pad) .. tail
  end
  return table.concat(lines, "\n")
end

-- ----------------------------------------------------------------------
-- 模块导出：供 logic_ops 按需调用
-- ----------------------------------------------------------------------

M.Var, M.Const, M.Func, M.Pred = Var, Const, Func, Pred
M.Not, M.And, M.Or, M.Imp, M.Iff, M.All, M.Ex, M.Top, M.Bot = Not, And, Or, Imp, Iff, All, Ex, Top, Bot
M.eq = eq
M.fmt_term, M.fmt = fmt_term, fmt
M.tokenize, M.parse, M.parse_free = tokenize, parse, parse_free
M.subst_term, M.subst = subst_term, subst
M.free_vars, M.consts_of, M.all_names, M.all_terms = free_vars, consts_of, all_names, all_terms
M.Fresh = Fresh
M.elim_iff, M.elim_imp, M.nnf, M.simplify_bool = elim_iff, elim_imp, nnf, simplify_bool
M.standardize, M.pull, M.to_prenex, M.fmt_prenex, M.skolemize = standardize, pull, to_prenex, fmt_prenex, skolemize
M.clause_str, M.is_taut, M.clausify, M.to_clause_set = clause_str, is_taut, clausify, to_clause_set
M.prop_vars, M.evaluate, M.truth_table = prop_vars, evaluate, truth_table
M.is_tautology, M.is_contradiction, M.is_equivalent = is_tautology, is_contradiction, is_equivalent
M.minterms_of, M.qm_minimize, M.patterns_to_dnf, M.pattern_to_formula = minterms_of, qm_minimize, patterns_to_dnf, pattern_to_formula
M.mgu, M.unify_atoms, M.unify_terms, M.apply_atom, M.apply_term, M.apply_lit, M.fmt_subst = mgu, unify_atoms, unify_terms, apply_atom, apply_term, apply_lit, fmt_subst
M.resolve_proof, M.render_resolution_proof = resolve_proof, render_resolution_proof
M.NDLine, M.check_nd, M.render_nd = NDLine, check_nd, render_nd

return M
