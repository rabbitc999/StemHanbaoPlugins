-- cas.series_ext: 级数运算（系数向量）、收敛判别、序列上下极限与 0+ 阶比较
--
-- 导出函数（全部返回 AST 节点；无法判定/不满足前提时返回同名未求值 call 节点，
-- 例如 convergence_test(sin(n), n)、compare_scales(a, b, x)，不会猜测错误结果）:
--   compare_scales(left, right, var)             在 var->0+ 比较两者量级（模长阶）:
--                                                返回 num(-1|0|1)：left 比 right 高阶(衰减更慢/增长更快)为 1，
--                                                同阶(比值趋于有限非零常数)为 0，低阶为 -1。
--                                                例: exp(-1/x) vs x^10 -> -1，x^2*ln(x)^2 vs x^2*ln(x) -> 1，
--                                                sin(x)-x vs x^3 -> 0。
--   convergence_radius(term_or_vector, index)    幂级数收敛半径 R = 1/limsup |a_n|^(1/n)（Cauchy-Hadamard）:
--                                                * term 为通项 a_index（含 index 的表达式），返回半径节点；
--                                                  例: "2^n" -> 1/2，"(-3)^n" -> 1/3，"n^n" -> 0，
--                                                  "(1/n)^n" -> infinity(1)，"q^n" -> 1/abs(q)。
--                                                * term_or_vector 为 vector(...) 系数向量时返回 infinity(1)
--                                                  （多项式只有有限项，收敛半径无穷；系数不得依赖 index）。
--   convergence_test(term, index)                正项/交错级数 Σ term(n) 的收敛判别:
--                                                返回 call("convergent", sym(method)) 或
--                                                call("divergent", sym(method))；
--                                                method ∈ {"geometric","power","ratio","term","leibniz",
--                                                          "raabe","comparison","root"}。
--                                                例: "(1/2)^n" -> convergent(geometric)，
--                                                "(-1)^n/n" -> convergent(leibniz)，
--                                                "1/(n*ln(n))" -> divergent(power)，
--                                                "1/(n^2+3)" -> convergent(raabe)，
--                                                "1/(n+2)" -> divergent(comparison)，
--                                                "exp(-n^2)" -> convergent(ratio)，
--                                                "((3*n+2)/(n+1))^n" -> divergent(root)。
--   lim_sup(term, index), lim_inf(term, index)   index->+infinity 的序列上/下极限:
--                                                返回数值、infinity(1)/infinity(-1) 或符号表达式；
--                                                能处理 (-1)^index 型奇偶振荡（返回上下极限两端）。
--                                                例: "(-1)^n" -> 1 / -1，"(-1)^n/n" -> 0 / 0，
--                                                "n^2" -> infinity(1) / infinity(1)，"tanh(n)" -> 1 / 1。
--   add_series(c1, c2)                           系数向量逐项相加，长度取 max；
--                                                返回 vector(...)（系数已化简）。
--   multiply_series(c1, c2, order?)              柯西乘积截断到 order 项（次数 0..order-1）；
--                                                order 省略时按参考实现由两端非零首项与长度推导
--                                                （一般取较短的已知前缀长度）；返回 vector(...)（长度 order）。
--   compose_series(c1, c2, order?)               级数复合 c1(c2(x))，要求 c2(0)=0（否则返回未求值）；
--                                                order 省略时按参考实现推导；返回 vector(...)（长度 order）。
--   revert_series(c1, order?)                    级数反演（Lagrange 反演）：求 g 使 c1(g(x))=x，
--                                                要求 c1(0)=0 且 c1'(0)≠0（否则返回未求值）；
--                                                order 省略时取 #c1；返回 vector(...)（长度 order）。
--                                                例: revert_series(vector(0,1,1), 5) -> vector(0,1,-1,2,-5)。
--
-- 参数约定:
--   * index/var 可为字符串 "x"/"n" 或符号节点 E.sym("x")。
--   * 系数向量 c 可为 vector(...) 节点或 Lua 数组 {c0, c1, ...}（第 1 个元素是常数项）；
--     元素可为数字、字符串或 AST 节点；返回总是 E.vector(...) 节点。
--   * order 为正整数（数字或 num 节点）；省略时用默认规则。
--   * 本模块不提供假设系统（a>0 等）；符号参数按一般符号处理，无法判定时返回未求值 call。
--   * compare_scales 的阶比较针对模长：abs(...) 外层参与比较时被视作取模；复数相位振荡
--     （如 exp(I/x)）模长为 1，视为与常数同阶。

local E = require("cas.expr")
local Nd = require("cas.node")
local N = require("cas.numbers")
local R = N.R
local D = require("cas.numeric")
local L = require("cas.limit")
local Srs = require("cas.series")

local M = {}

local ZERO = E.num(0)
local ONE = E.num(1)

------------------------------------------------------------------------------
-- 通用小工具：变量名、节点转换、数值判定
------------------------------------------------------------------------------

-- 变量名归一化：字符串或符号节点 -> 字符串；其他类型直接报错
-- @param v 变量名或符号节点
-- @return string 变量名
local function varname(v)
  if type(v) == "string" then return v end
  if type(v) == "table" and v.k == "sym" then return v.name end
  error("series_ext: variable must be a string or symbol node", 2)
end

-- 输入统一转成节点：字符串解析为表达式，数字转 num 节点，节点原样返回
-- @param x 字符串/数字/节点
-- @return table 表达式节点
local function to_node(x)
  if type(x) == "string" then return E.parse(x) end
  if type(x) == "number" then return E.num(x) end
  return x
end

-- 判断节点是否依赖指定符号（nil/非表视为不依赖）
-- @param e 表达式节点
-- @param name 符号名
-- @return boolean 是否依赖
local function depends(e, name)
  if e == nil or type(e) ~= "table" then return false end
  return Nd.depends(e, name)
end

-- 构造同名未求值 call 节点：数字参数转 num 节点，nil 参数补 0
-- @param name 函数名
-- @return table call 节点
local function uneval(name, ...)
  local args = { ... }
  for i = 1, #args do
    if type(args[i]) == "number" then args[i] = E.num(args[i]) end
    if args[i] == nil then args[i] = ZERO end
  end
  return Nd.call_raw(name, args)
end

-- 判断极限结果是否为未求值形态（nil / limit 节点 / limit 或 undefined 调用）
-- @param r 结果节点或 nil
-- @return boolean 是否为未求值
local function is_uneval_limit(r)
  if r == nil then return true end
  if r.k == "limit" then return true end
  if r.k == "call" and (r.name == "limit" or r.name == "undefined") then return true end
  return false
end

-- 化简后判断节点是否为数值 0（nil 视为 false）
-- @param e 表达式节点或 nil
-- @return boolean 是否为 0
local function is_zero(e)
  if e == nil then return false end
  e = E.simplify(e)
  if e.k == "num" then return R.is_zero(e.r) end
  if e.k == "float" then return e.v == 0 end
  return false
end

-- 化简后判断节点是否为数值 1
-- @param e 表达式节点
-- @return boolean 是否为 1
local function is_one(e)
  e = E.simplify(e)
  if e.k == "num" then return R.is_one(e.r) end
  if e.k == "float" then return e.v == 1 end
  return false
end

-- 判断节点是否为无穷节点（inf）
-- @param e 表达式节点
-- @return boolean 是否为 inf
local function is_inf(e)
  return type(e) == "table" and e.k == "inf"
end

-- 节点对应的实数（无法求值返回 nil）；无穷返回 ±math.huge
-- @param e 表达式节点
-- @return number|nil 实数值
local function real_value(e)
  if e == nil then return nil end
  if e.k == "num" then return R.to_number(e.r) end
  if e.k == "float" then return e.v end
  if e.k == "inf" then return e.s > 0 and math.huge or -math.huge end
  local ok, z = pcall(D.evaluate_complex, e)
  if ok and type(z) == "table" and math.abs(z[2]) < 1e-12 then return z[1] end
  return nil
end

-- 常数（数值/复数）的模长；返回 Lua 数、math.huge 或 nil（不能求值）
-- @param e 表达式节点
-- @return number|nil 模长
local function modulus_value(e)
  if e == nil then return nil end
  if e.k == "inf" then return math.huge end
  local ok, z = pcall(D.evaluate_complex, e)
  if ok and type(z) == "table" then
    local re, im = z[1], z[2]
    if re == re and im == im and math.abs(re) ~= math.huge and math.abs(im) ~= math.huge then
      return math.sqrt(re * re + im * im)
    end
  end
  -- 复数求值失败时对纯实数表达式退回实数求值
  local ok2, v = pcall(D.evaluate_number, e)
  if ok2 and type(v) == "number" and v == v then
    if math.abs(v) == math.huge then return math.huge end
    return math.abs(v)
  end
  return nil
end

-- 常量节点的模长节点：能数值求出则 num/inf，否则保留 abs(e)
-- @param e 表达式节点
-- @return table 模长节点
local function modulus_node(e)
  local m = modulus_value(e)
  if m == nil then return E.call("abs", e) end
  if m == math.huge then return E.inf(1) end
  return E.num(m)
end

-- 把 Lua 浮点数转成较精确的有理数节点（连分数逼近，简单分数如 1/3、1/5 可精确还原）
-- @param v Lua 数
-- @return table|nil 有理数节点；nan/inf 返回 nil
local function rational_node(v)
  if v ~= v or v == math.huge or v == -math.huge then return nil end
  if v == math.floor(v) and math.abs(v) < 1e15 then return E.num(v) end
  local sign = (v < 0) and -1 or 1
  local av = math.abs(v)
  local h0, h1, k0, k1 = 0, 1, 1, 0
  local b = av
  for _ = 1, 32 do
    local a = math.floor(b)
    local h2 = a * h1 + h0
    local k2 = a * k1 + k0
    if k2 > 1000000000 then break end
    h0, h1, k0, k1 = h1, h2, k1, k2
    if k1 > 0 and math.abs(av - h1 / k1) < 1e-12 * math.max(1, av) then break end
    local frac = b - a
    if frac < 1e-15 then break end
    b = 1 / frac
  end
  if k1 == 0 then return E.num(v) end
  if k1 == 1 then return E.num(sign * h1) end
  return E.simplify(E.div(E.num(sign * h1), E.num(k1)))
end

-- 安全求极限：内部用 pcall 保护，出错时返回 nil
-- @param e 表达式节点
-- @param var 极限变量
-- @param point 趋近点节点
-- @param opts 选项表（同 cas.limit 的 opts）
-- @return table|nil 极限结果节点
local function limit_safe(e, var, point, opts)
  local ok, r = pcall(L.limit, e, var, point, opts)
  if ok then return r end
  return nil
end

-- 整数提取（num 节点/数字/字符串）；失败返回 nil
-- @param x 数字、num 节点或字符串
-- @return integer|nil 整数值
local function to_int(x)
  if type(x) == "number" then
    if x == math.floor(x) then return math.tointeger(x) end
    return nil
  end
  if type(x) == "table" and x.k == "num" and R.is_int(x.r) then
    return N.I.to_int(R.num(x.r))
  end
  if type(x) == "string" then return to_int(E.parse(x)) end
  return nil
end

-- 提取数值：Lua 数原样返回，num 节点转浮点
-- @param e 数字或节点
-- @return number|nil 数值
local function rat_value(e)
  if type(e) == "number" then return e end
  if type(e) == "table" and (e.k == "num") then
    local ok, v = pcall(R.to_number, e.r)
    if ok then return v end
  end
  return nil
end

-- 仿射函数 e = slope*n + offset（slope 为数值，offset 为节点）；不是仿射返回 nil
-- @param e 表达式节点
-- @param n 符号名
-- @return number|table|nil 成功返回 slope（数）与 offset（节点）；失败返回 nil
local function affine_in(e, n)
  e = E.simplify(e)
  if e.k == "sym" and e.name == n then return 1, ZERO end
  if not depends(e, n) then return 0, e end
  if e.k == "add" then
    local s, off = 0, ZERO
    for i = 1, #e.args do
      local s1, o1 = affine_in(e.args[i], n)
      if not s1 then return nil end
      s = s + s1
      off = E.add(off, o1)
    end
    return s, E.simplify(off)
  elseif e.k == "mul" then
    -- e = c * (s*n + o): 先收集常数因子 c 与唯一的线性因子
    local c, s, off = ONE, nil, ONE
    for i = 1, #e.args do
      local f = e.args[i]
      if depends(f, n) then
        local s1, o1 = affine_in(f, n)
        if not s1 or s ~= nil then return nil end
        s = s1
        off = o1
      else
        c = E.mul(c, f)
      end
    end
    if s == nil then return 0, E.simplify(c) end
    local cv = real_value(c)
    if cv == nil then return nil end
    return s * cv, E.simplify(E.mul(c, off))
  elseif e.k == "pow" then
    if e.b.k == "sym" and e.b.name == n then
      local p = rat_value(e.e)
      if p == 1 then return 1, ZERO end
    end
    return nil
  end
  return nil
end

-- 把符号 n 替换为数值 val 的 num 节点后化简
-- @param e 表达式节点
-- @param n 符号名
-- @param val Lua 数
-- @return table 替换后的节点
local function subs_num(e, n, val)
  return E.subs(e, n, E.num(val))
end

-- 整数多项式/整数表达式在 n=0,1,2,3 的奇偶性模式；返回 {a, b} 表示 (-1)^(a*n+b)，失败 nil
--   a 为奇偶随 n 变化的周期（模 2），b 为 n=0 时的奇偶位
-- @param e 表达式节点
-- @param n 符号名
-- @return table|nil 模式 { a, b }
local function parity_pattern(e, n)
  local vals = {}
  for i = 0, 3 do
    local ok, v = pcall(D.evaluate_number, subs_num(e, n, i))
    if not ok or type(v) ~= "number" or math.abs(v - math.floor(v)) > 1e-9 or math.abs(v) > 1e15 then
      return nil
    end
    vals[i] = math.floor(v + 0.5) % 2
  end
  local b = vals[0]
  local a = (vals[1] - b) % 2
  for i = 2, 3 do
    if (a * i + b) % 2 ~= vals[i] then return nil end
  end
  return { a = a, b = b }
end

-- 把 e 写成符号模式 (-1)^(a*n+b) * 幅值（幅值去掉符号振荡因子，通常为正）
-- @param e 表达式节点
-- @param n 符号名
-- @return table, table|nil 成功返回 pattern { a, b } 与幅值节点；失败返回 nil, nil
local function split_sign(e, n)
  e = E.simplify(e)
  local pat = { a = 0, b = 0 }
  local amps = {}
  -- 两个 (-1)^(a*n+b) 因子的指数相加（模 2 归并）
  local function pat_mul(p)
    pat.a = (pat.a + p.a) % 2
    pat.b = (pat.b + p.b) % 2
  end
  -- 递归提取乘积中的符号因子：负常数记入 pat.b，其余常数/非符号因子收进 amps
  -- @param x 待处理子表达式
  -- @param inv boolean 是否处于倒数/不可拆位置（为 true 时拒绝拆符号）
  -- @return boolean 是否成功拆分
  local function walk(x, inv)
    x = E.simplify(x)
    if not depends(x, n) then
      -- 常量负号/负常数
      if x.k == "num" and R.to_number(x.r) < 0 then
        pat.b = (pat.b + 1) % 2
        amps[#amps + 1] = E.neg(x)
      else
        amps[#amps + 1] = x
      end
      return true
    end
    if inv then return false end
    if x.k == "mul" then
      for i = 1, #x.args do
        if not walk(x.args[i], false) then return false end
      end
      return true
    elseif x.k == "pow" then
      -- (-1)^g(n) 或负常数底数的 g(n) 次幂
      local base = x.b
      local is_neg_one = (base.k == "num" and R.to_number(base.r) == -1)
      local neg_const = (base.k == "num" and R.to_number(base.r) < 0)
      if is_neg_one or neg_const then
        local p = parity_pattern(x.e, n)
        if not p then return false end
        pat_mul(p)
        if neg_const and not is_neg_one then
          amps[#amps + 1] = E.pow(E.neg(base), x.e)
        end
        return true
      end
      -- 底数含 n 的幂通常不是符号因子，整体作为幅值
      amps[#amps + 1] = x
      return true
    elseif x.k == "add" then
      amps[#amps + 1] = x
      return true
    elseif x.k == "call" then
      amps[#amps + 1] = x
      return true
    else
      amps[#amps + 1] = x
      return true
    end
  end
  if not walk(e, false) then return nil, nil end
  local amp = ONE
  for i = 1, #amps do amp = E.mul(amp, amps[i]) end
  amp = E.simplify(amp)
  return pat, amp
end

-- 判断是否为“纯幂-对数”表达式 c*n^p*ln(n)^q*ln(ln(n))^r（不允许和式/根号内和式）
-- @param e 表达式节点
-- @param n 符号名
-- @return table|nil 成功返回 { coef, p, q, r, hasll }；不匹配返回 nil
local function strict_powerlog(e, n)
  e = E.simplify(e)
  local coef = ONE
  local p, q, r = 0, 0, 0
  local hasll = false
  local ok = true
  -- 按当前累积幂次 pw 展开乘积/幂，把 n、ln n、ln ln n 的指数分别累加到 p/q/r
  -- @param x 子表达式
  -- @param pw 外层幂次（数）
  -- @return nil 原地更新闭包变量，失败时置 ok = false
  local function walk(x, pw)
    x = E.simplify(x)
    if x.k == "num" or x.k == "float" or not depends(x, n) then
      if pw == 1 then coef = E.mul(coef, x)
      else coef = E.mul(coef, E.pow(x, E.num(pw))) end
      return
    end
    if x.k == "sym" then
      if x.name == n then p = p + pw; return end
      coef = E.mul(coef, E.pow(x, E.num(pw))); return
    end
    if x.k == "mul" then
      for i = 1, #x.args do walk(x.args[i], pw) end
      return
    end
    if x.k == "pow" then
      if depends(x.e, n) then ok = false; return end
      local ep = rat_value(x.e)
      if not ep then ok = false; return end
      walk(x.b, pw * ep)
      return
    end
    if x.k == "call" then
      if x.name == "ln" and #x.args == 1 then
        local a = x.args[1]
        if a.k == "sym" and a.name == n then
          q = q + pw; return
        end
        if a.k == "call" and a.name == "ln" and #a.args == 1 and a.args[1].k == "sym" and a.args[1].name == n then
          r = r + pw; hasll = true; return
        end
        ok = false; return
      end
      ok = false; return
    end
    ok = false
  end
  walk(e, 1)
  if not ok then return nil end
  return { coef = E.simplify(coef), p = p, q = q, r = r, hasll = hasll }
end

-- 比较两个幂-对数阶 coef*n^p*ln(n)^q*ln(ln n)^r 的增长强弱：a 是否优于（更大阶）b
-- @param a, b 幂-对数结构 { coef, p, q, r }
-- @return boolean a 的阶是否高于 b
local function pl_better(a, b)
  if a.p ~= b.p then return a.p > b.p end
  if a.q ~= b.q then return a.q > b.q end
  return a.r > b.r
end

local pl_asym
-- 幂-对数渐近结构 { coef, p, q, r }：把 e 近似为 coef * n^p * ln(n)^q * ln(ln n)^r
--   用于非纯幂-对数的有理式/根式的支配项分析；无法表示时返回 nil
-- @param e 表达式节点
-- @param n 符号名
-- @return table|nil 渐近结构
pl_asym = function(e, n)
  e = E.simplify(e)
  if not depends(e, n) then return { coef = e, p = 0, q = 0, r = 0 } end
  if e.k == "sym" then
    if e.name == n then return { coef = ONE, p = 1, q = 0, r = 0 } end
    return { coef = e, p = 0, q = 0, r = 0 }
  end
  if e.k == "num" or e.k == "float" then return { coef = e, p = 0, q = 0, r = 0 } end
  if e.k == "mul" then
    local acc = { coef = ONE, p = 0, q = 0, r = 0 }
    for i = 1, #e.args do
      local d = pl_asym(e.args[i], n)
      if not d then return nil end
      acc.coef = E.mul(acc.coef, d.coef)
      acc.p = acc.p + d.p; acc.q = acc.q + d.q; acc.r = acc.r + d.r
    end
    acc.coef = E.simplify(acc.coef)
    return acc
  end
  if e.k == "pow" then
    if depends(e.e, n) then return nil end
    local c = rat_value(e.e)
    if not c then return nil end
    local d = pl_asym(e.b, n)
    if not d then return nil end
    return {
      coef = E.simplify(E.pow(d.coef, e.e)),
      p = d.p * c, q = d.q * c, r = d.r * c,
    }
  end
  if e.k == "add" then
    local best
    for i = 1, #e.args do
      local d = pl_asym(e.args[i], n)
      if not d then return nil end
      if not best then best = d
      elseif pl_better(d, best) then best = { coef = d.coef, p = d.p, q = d.q, r = d.r }
      elseif not pl_better(best, d) then
        best = { coef = E.add(best.coef, d.coef), p = best.p, q = best.q, r = best.r }
      end
    end
    if not best then return nil end
    best.coef = E.simplify(best.coef)
    return best
  end
  if e.k == "call" then
    if e.name == "ln" and #e.args == 1 then
      local a = e.args[1]
      if a.k == "sym" and a.name == n then return { coef = ONE, p = 0, q = 1, r = 0 } end
      if a.k == "call" and a.name == "ln" and #a.args == 1 and a.args[1].k == "sym" and a.args[1].name == n then
        return { coef = ONE, p = 0, q = 0, r = 1 }
      end
      local d = pl_asym(a, n)
      if not d then return nil end
      if d.p ~= 0 then return { coef = ONE, p = 0, q = 1, r = 0 } end
      if d.q ~= 0 then return { coef = ONE, p = 0, q = 0, r = 1 } end
      return { coef = E.call("ln", d.coef), p = 0, q = 0, r = 0 }
    elseif e.name == "sqrt" and #e.args == 1 then
      local d = pl_asym(E.pow(e.args[1], E.num(0.5)), n)
      return d
    elseif e.name == "abs" and #e.args == 1 then
      local d = pl_asym(e.args[1], n)
      if not d then return nil end
      return { coef = E.call("abs", d.coef), p = d.p, q = d.q, r = d.r }
    end
    return nil
  end
  return nil
end

-- 几何因子分解: e = weight * base^n 型（base 可为关于 n 的函数的 n 次幂）
-- @param e 表达式节点
-- @param n 符号名
-- @return table, table|nil 成功返回 base 与 weight 节点；含非仿射指数时返回 nil, nil
local function geom_decomp(e, n)
  e = E.simplify(e)
  local base, weight = ONE, ONE
  local ok = true
  -- 递归遍历乘积因子：把仿射指数的幂/exp 并入 base，其余因子并入 weight
  -- @param x 子表达式
  -- @return nil 原地更新 base/weight，失败时置 ok = false
  local function walk(x)
    x = E.simplify(x)
    if not depends(x, n) then
      weight = E.mul(weight, x)
      return
    end
    if x.k == "mul" then
      for i = 1, #x.args do walk(x.args[i]) end
      return
    end
    if x.k == "pow" then
      if not depends(x.b, n) then
        local slope, off = affine_in(x.e, n)
        if not slope then ok = false; return end
        local bn = x.b
        if bn.k == "num" and R.to_number(bn.r) <= 0 and slope ~= math.floor(slope) then
          ok = false; return
        end
        if bn.k == "num" and R.to_number(bn.r) == 0 then ok = false; return end
        base = E.mul(base, E.pow(bn, E.num(slope)))
        if not (off.k == "num" and R.to_number(off.r) == 0) then
          weight = E.mul(weight, E.pow(bn, off))
        end
        return
      else
        -- 底数依赖 n：不构成指数底，作为普通权重
        weight = E.mul(weight, x)
        return
      end
    end
    if x.k == "call" and x.name == "exp" and #x.args == 1 then
      local slope, off = affine_in(x.args[1], n)
      if not slope then ok = false; return end
      if slope ~= 0 then
        base = E.mul(base, E.call("exp", E.num(slope)))
      end
      if not (off.k == "num" and R.to_number(off.r) == 0) then
        weight = E.mul(weight, E.call("exp", off))
      end
      return
    end
    weight = E.mul(weight, x)
  end
  walk(e)
  if not ok then return nil, nil end
  base = E.simplify(base)
  weight = E.simplify(weight)
  return base, weight
end

------------------------------------------------------------------------------
-- 系数向量级数运算
------------------------------------------------------------------------------
-- 把系数向量参数统一取成节点数组：接受 vector 节点、Lua 数组或字符串
-- @param x vector 节点、Lua 数组或字符串表达式
-- @return table|nil 系数节点数组；无法识别时为 nil
local function vector_entries(x)
  if type(x) == "string" then x = E.parse(x) end
  if type(x) ~= "table" then return nil end
  if x.k == "vector" then
    local out = {}
    for i = 1, #x.items do out[i] = x.items[i] end
    return out
  end
  if x.k == nil then
    local out = {}
    for i = 1, #x do out[i] = to_node(x[i]) end
    return out
  end
  return nil
end

-- 把输入转成 vector 节点（已是非 vector 节点则原样返回；否则由数组构造）
-- @param x vector 节点、Lua 数组或其他节点
-- @return table vector 节点
local function entries_node(x)
  if type(x) == "table" and x.k ~= nil then return x end
  local ent = vector_entries(x) or {}
  return E.vector(ent)
end

-- 两个系数相加（nil 视为缺省项，结果化简）
-- @param a, b 系数节点或 nil
-- @return table 和节点
local function coeff_add(a, b)
  if a == nil then return E.simplify(b) end
  if b == nil then return E.simplify(a) end
  return E.simplify(E.add(a, b))
end

-- 截断卷积：两个系数数组（1-based，索引 1 为常数项）相乘，取前 order 项
-- @param a, b 系数节点数组
-- @param order 保留的项数（次数 0..order-1）
-- @return table 长度为 order 的系数数组
local function conv(a, b, order)
  local out = {}
  for k = 0, order - 1 do
    local s = ZERO
    local lo = math.max(1, (k + 1) - (#b - 1) + 1)
    -- 0-based: a[j] (0-based) * b[k-j]; arrays 1-based: a index j+1, b index k-j+1
    for j = 0, k do
      local av = a[j + 1]
      local bv = b[k - j + 1]
      if av ~= nil and bv ~= nil then s = E.add(s, E.mul(av, bv)) end
    end
    out[k + 1] = E.simplify(s)
  end
  return out
end

-- 系数向量逐项相加，长度取两者较大值，缺项补 nil 后由 coeff_add 化简
-- @param c1, c2 系数向量（vector 节点或数组）
-- @return table vector 节点；参数非法时返回未求值的 add_series(...)
function M.add_series(c1, c2)
  local a, b = vector_entries(c1), vector_entries(c2)
  if not a or not b then return uneval("add_series", entries_node(c1), entries_node(c2)) end
  local len = math.max(#a, #b)
  local out = {}
  for i = 1, len do out[i] = coeff_add(a[i], b[i]) end
  return E.vector(out)
end

-- 返回零基下标 i >= start 使 a[i+1] 非零；越界返回 #a
-- @param a 系数数组
-- @param start 起始零基下标
-- @return integer 首个非零项下标
local function valuation(a, start)
  local i = start
  while i < #a and is_zero(a[i + 1]) do i = i + 1 end
  return i
end

-- 级数柯西乘积，截断到 order 项（次数 0..order-1）
--   order 省略时按两端首个非零项位置与可配对的已知前缀长度推导
-- @param c1, c2 系数向量（vector 节点或数组）
-- @param order 可选的截断项数（正整数或 num 节点）
-- @return table vector 节点；参数非法或 order 非正时返回未求值的 multiply_series(...)
function M.multiply_series(c1, c2, order)
  local a, b = vector_entries(c1), vector_entries(c2)
  if not a or not b then return uneval("multiply_series", entries_node(c1), entries_node(c2), order or 0) end
  local ord
  if order ~= nil then
    ord = to_int(order)
    if not ord or ord <= 0 then
      return uneval("multiply_series", entries_node(c1), entries_node(c2), order)
    end
  else
    local i, j = valuation(a, 0), valuation(b, 0)
    local count = math.min(#a - i, #b - j)
    if count < 0 then count = 0 end
    ord = i + j + count
    if ord <= 0 then return E.vector({}) end
  end
  return E.vector(conv(a, b, ord))
end

-- 级数复合 f(g(x))：要求内层 g(0)=0（否则返回未求值）
--   order 省略时按 f 的最低非零项位置 r 与 g 的阶 v 推导默认项数
-- @param c1 外层系数向量 f
-- @param c2 内层系数向量 g
-- @param order 可选的截断项数（正整数或 num 节点）
-- @return table vector 节点；参数非法或 g(0) != 0 时返回未求值的 compose_series(...)
function M.compose_series(c1, c2, order)
  local f, g = vector_entries(c1), vector_entries(c2)
  local fnode, gnode = entries_node(c1), entries_node(c2)
  if not f or not g then return uneval("compose_series", fnode, gnode, order or 0) end
  if #g >= 1 and not is_zero(g[1]) then
    return uneval("compose_series", fnode, gnode, order or 0)
  end
  local ord
  if order ~= nil then
    ord = to_int(order)
    if not ord or ord <= 0 then return uneval("compose_series", fnode, gnode, order) end
  else
    -- 参考实现默认阶: offset=(r-1)*v, tail=min(#f-(r-1), ...)*v 形式
    local v = valuation(g, 1)          -- g 的最低非零项次数（零基）
    if v < 1 then v = 1 end
    local r = valuation(f, 1)
    if r < 1 then r = 1 end
    local offset = (r - 1) * v
    local remaining = #f - (r - 1)
    local tail
    if remaining > math.floor(#g / v) then tail = #g else tail = remaining * v end
    ord = offset + tail
    if ord <= 0 then ord = #f end
  end
  -- Horner: result = 0; for k = ord-1 down to 0: result = result*g + f[k]
  local res = {}
  for i = 1, ord do res[i] = ZERO end
  local top = math.min(#f, ord)
  -- 从最高非零系数开始
  local started = false
  for k = top, 1, -1 do
    local fk = f[k]
    if started or not is_zero(fk) or k == 1 then
      if started then
        res = conv(res, g, ord)
      end
      started = true
      res[1] = E.simplify(E.add(res[1], fk))
    end
  end
  if not started then res = {}; for i = 1, ord do res[i] = ZERO end end
  return E.vector(res)
end

-- 级数反演（Lagrange 反演）：求 g 使 c1(g(x)) = x，要求 c1(0)=0 且 c1'(0) != 0
--   由 h = f/x、u = 1/h 递推 g_n = [x^(n-1)] u^n / n
-- @param c1 系数向量（vector 节点或数组）
-- @param order 可选的反演项数（正整数或 num 节点），省略时取 #c1
-- @return table vector 节点；不满足前提时返回未求值的 revert_series(...)
function M.revert_series(c1, order)
  local f = vector_entries(c1)
  local fnode = entries_node(c1)
  if not f then return uneval("revert_series", fnode, order or 0) end
  local ord
  if order ~= nil then
    ord = to_int(order)
    if not ord or ord <= 0 then return uneval("revert_series", fnode, order) end
  else
    ord = #f
  end
  if #f < 2 or not is_zero(f[1]) or is_zero(f[2]) then
    return uneval("revert_series", fnode, order or ord)
  end
  local a1 = E.simplify(f[2])
  -- h(x) = f(x)/x: h 的零基系数 h_j = f_{j+2}
  local h = {}
  for j = 0, ord - 1 do
    local idx = j + 2
    h[j + 1] = (idx <= #f) and E.simplify(f[idx]) or ZERO
  end
  -- u = 1/h (截断到 ord 项)
  local u = {}
  u[1] = E.simplify(E.div(ONE, h[1]))
  for k = 1, ord - 1 do
    local s = ZERO
    for j = 1, k do
      if h[j + 1] ~= nil and u[k - j + 1] ~= nil then
        s = E.add(s, E.mul(h[j + 1], u[k - j + 1]))
      end
    end
    u[k + 1] = E.simplify(E.div(E.neg(s), h[1]))
  end
  local res = {}
  for i = 1, ord do res[i] = ZERO end
  if ord >= 2 then
    local pw = {}
    for i = 1, ord do pw[i] = (i <= #u) and u[i] or ZERO end
    for nn = 1, ord - 1 do
      if nn > 1 then pw = conv(pw, u, ord) end
      res[nn + 1] = E.simplify(E.div(pw[nn], E.num(nn)))
    end
  end
  return E.vector(res)
end

------------------------------------------------------------------------------
-- 收敛半径
------------------------------------------------------------------------------
-- 返回 { deg, coef } 表示多项式(或有理幂)的渐近主项 c*n^deg；失败 nil
-- @param e 表达式节点
-- @param n 符号名
-- @return table|nil 主项 { deg = 数, coef = 节点 }
local function poly_pow_lead(e, n)
  e = E.simplify(e)
  if not depends(e, n) then return { deg = 0, coef = e } end
  if e.k == "sym" and e.name == n then return { deg = 1, coef = ONE } end
  if e.k == "mul" then
    local d, c = 0, ONE
    for i = 1, #e.args do
      local t = poly_pow_lead(e.args[i], n)
      if not t then return nil end
      d = d + t.deg; c = E.mul(c, t.coef)
    end
    return { deg = d, coef = E.simplify(c) }
  end
  if e.k == "pow" and not depends(e.e, n) then
    local t = poly_pow_lead(e.b, n)
    local c = rat_value(e.e)
    if not t or not c then return nil end
    return { deg = t.deg * c, coef = E.simplify(E.pow(t.coef, e.e)) }
  end
  if e.k == "add" then
    local best
    for i = 1, #e.args do
      local t = poly_pow_lead(e.args[i], n)
      if not t then return nil end
      if not best or t.deg > best.deg then best = { deg = t.deg, coef = t.coef }
      elseif t.deg == best.deg then best.coef = E.add(best.coef, t.coef) end
    end
    if not best then return nil end
    best.coef = E.simplify(best.coef)
    return best
  end
  return nil
end

-- |base| 的精确节点形式（有理数取反/复数取模/数值求值，求不出时退回 abs(base)）
-- @param base 常数节点或 nil
-- @return table|nil 模长节点
local function exact_abs_node(base)
  if base == nil then return nil end
  if is_inf(base) then return E.inf(1) end
  if base.k == "num" then
    local v = R.to_number(base.r)
    if v < 0 then return E.neg(base) end
    return base
  end
  if base.k == "call" and base.name == "complex" and #base.args == 2 then
    local re, im = base.args[1], base.args[2]
    local sq = E.add(E.pow(re, E.num(2)), E.pow(im, E.num(2)))
    return E.simplify(E.sqrt(sq))
  end
  local m = modulus_value(base)
  if m ~= nil then
    if m == math.huge then return E.inf(1) end
    local r = rational_node(m)
    if r then return E.simplify(r) end
  end
  return E.call("abs", base)
end

-- 宽松的零判定：Lua 数直接比较，节点化简后判断
-- @param e 数字或节点
-- @return boolean 是否为 0
local function is_zero_node(e)
  if type(e) == "number" then return e == 0 end
  return is_zero(e)
end

local growth_rate
-- 增长速率 lim |a_n|^(1/n)，用于 Cauchy-Hadamard 收敛半径
-- @param e 通项表达式节点
-- @param n 指标符号名
-- @return table|number|nil 根值节点、math.huge（发散到无穷）、0 或 nil（无法判定）
growth_rate = function(e, n)
  e = E.simplify(e)
  if is_zero(e) then return 0 end
  if not depends(e, n) then return ONE end
  if e.k == "sym" then
    if e.name == n then return ONE end
    return nil
  end
  if e.k == "mul" then
    local g = ONE
    for i = 1, #e.args do
      local gi = growth_rate(e.args[i], n)
      if gi == nil then return nil end
      if gi == math.huge then
        if is_zero_node(g) then return nil end
        g = math.huge
      elseif type(gi) == "number" and gi == 0 then
        g = ZERO
      elseif g == math.huge then
        -- 保持 inf
      else
        g = E.simplify(E.mul(g, gi))
      end
    end
    return g
  end
  if e.k == "pow" then
    local base, ex = e.b, e.e
    if not depends(ex, n) then
      -- 常数指数：多项式/有理幂增长，根值 → 1
      return ONE
    end
    local slope = affine_in(ex, n)
    if not slope then return nil end
    local Lnode
    if depends(base, n) then
      local r = limit_safe(base, n, E.inf(1))
      if is_uneval_limit(r) or depends(r, n) or r.k == "call" then
        return nil
      end
      Lnode = r
    else
      Lnode = base
    end
    if is_inf(Lnode) then
      if Lnode.s > 0 then
        return slope > 0 and math.huge or 0
      end
      return nil
    end
    local m = modulus_value(Lnode)
    if m == nil then
      -- 符号底数（如 q^n）
      local ab = exact_abs_node(base)
      if ab == nil then return nil end
      return E.simplify(E.pow(ab, rational_node(slope) or E.num(slope)))
    end
    if m == 0 then return slope > 0 and 0 or math.huge end
    if m == 1 then return ONE end
    local ab = exact_abs_node(Lnode)
    if ab == nil then return nil end
    return E.simplify(E.pow(ab, rational_node(slope) or E.num(slope)))
  end
  if e.k == "call" and e.name == "exp" and #e.args == 1 then
    local g = e.args[1]
    local d = pl_asym(g, n)
    if not d then
      local slope = affine_in(g, n)
      if slope then return E.call("exp", rational_node(slope) or E.num(slope)) end
      return nil
    end
    if d.p > 1 then
      local c = real_value(d.coef)
      if not c then return nil end
      return c > 0 and math.huge or 0
    elseif d.p == 1 then
      local c = real_value(d.coef)
      if c then
        if c == math.huge then return math.huge end
        if c == -math.huge then return 0 end
        return E.call("exp", rational_node(c) or E.num(c))
      end
      return E.call("exp", d.coef)
    else
      return ONE
    end
  end
  if e.k == "call" then
    -- sin/cos/gamma/digamma 等非幂-对数型不判定
    return nil
  end
  if e.k == "num" or e.k == "float" then return ONE end
  return nil
end

-- 由根值 g = lim |a_n|^(1/n) 求收敛半径 R = 1/g（g 为 0/inf 时取相应极限）
-- @param g 根值（数、inf 节点或其他节点）
-- @return table 收敛半径节点
local function radius_from_growth(g)
  if type(g) == "number" then
    if g == math.huge then return ZERO end
    if g == 0 then return E.inf(1) end
    local r = rational_node(1 / g)
    return r or E.num(1 / g)
  end
  if is_inf(g) then return ZERO end
  if is_zero(g) then return E.inf(1) end
  return E.simplify(E.div(ONE, g))
end

-- 幂级数收敛半径 R = 1/limsup |a_n|^(1/n)（Cauchy-Hadamard）
--   系数向量（有限项多项式）返回 infinity(1)；通项则经 growth_rate 求根值后取倒数
-- @param term_or_vector 通项表达式或系数向量（vector 节点/数组/字符串）
-- @param index 指标变量（字符串或符号节点）
-- @return table 收敛半径节点；无法判定时返回未求值的 convergence_radius(...)
function M.convergence_radius(term_or_vector, index)
  local n = varname(index)
  local raw = term_or_vector
  if type(raw) == "string" then
    -- 字符串可能是 "vector(...)" 或普通表达式
    local okp, parsed = pcall(E.parse, raw)
    if okp then raw = parsed end
  end
  -- 系数向量（vector 节点或 Lua 数组）
  local entries = nil
  if type(raw) == "table" and raw.k == "vector" then
    entries = raw.items
  elseif type(raw) == "table" and raw.k == nil then
    entries = {}
    for i = 1, #raw do entries[i] = to_node(raw[i]) end
  end
  if entries then
    for i = 1, #entries do
      if depends(entries[i], n) then
        return uneval("convergence_radius", entries_node(raw), E.sym(n))
      end
    end
    return E.inf(1)
  end
  local e = to_node(term_or_vector)
  local ok, g = pcall(growth_rate, e, n)
  if not ok or g == nil then
    return uneval("convergence_radius", e, E.sym(n))
  end
  local ok2, r = pcall(radius_from_growth, g)
  if not ok2 or r == nil then
    return uneval("convergence_radius", e, E.sym(n))
  end
  return E.simplify(r)
end

------------------------------------------------------------------------------
-- 序列上下极限
------------------------------------------------------------------------------
-- 基本（实数/符号）序列极限：返回节点或 nil；用 limit + pl_asym 兜底
-- @param a 数列通项节点（关于 n）
-- @param n 指标符号名
-- @return table|nil 极限节点（含 infinity），无法判定时为 nil
local function basic_seq_limit(a, n)
  a = E.simplify(a)
  if not depends(a, n) then
    if a.k == "call" and a.name == "complex" then return nil end
    return a
  end
  -- tanh(n)/tanh(k n) 特判（核心 limit 对 tanh(n) 误给 infinity(1)）
  if a.k == "call" and a.name == "tanh" and #a.args == 1 then
    local slope = affine_in(a.args[1], n)
    if slope then
      if slope > 0 then return ONE end
      if slope < 0 then return E.num(-1) end
    end
  end
  local r = limit_safe(a, n, E.inf(1))
  if not is_uneval_limit(r) then
    if r.k == "num" or r.k == "float" or r.k == "inf" then return r end
    if not depends(r, n) then return r end
  end
  -- 兜底: pl_asym
  local d = pl_asym(a, n)
  if d then
    if d.p > 0 then
      local c = real_value(d.coef)
      if c and c < 0 then return E.inf(-1) end
      return E.inf(1)
    elseif d.p < 0 then
      return ZERO
    else
      if d.q > 0 then return E.inf(1) end
      if d.q < 0 then return ZERO end
      if d.q == 0 and d.p == 0 then
        local c = real_value(d.coef)
        if c then return E.num(c) end
      end
    end
  end
  -- exp(poly) 增长
  if a.k == "call" and a.name == "exp" and #a.args == 1 then
    local g = pl_asym(a.args[1], n)
    if g then
      local c = real_value(g.coef)
      if g.p > 0 then
        if c and c < 0 then return ZERO end
        return E.inf(1)
      end
    end
  end
  -- 几何幂 b^(s*n+o): b 为常数（|b| != 1）
  if a.k == "pow" and not depends(a.b, n) then
    local slope = affine_in(a.e, n)
    if slope and slope ~= 0 then
      local m = modulus_value(a.b)
      if m ~= nil and m ~= math.huge and m ~= 1 then
        if m < 1 then
          return slope > 0 and ZERO or E.inf(1)
        else
          return slope > 0 and E.inf(1) or ZERO
        end
      end
    end
  end
  return nil
end

-- 判断节点是否为负无穷（inf 且 s < 0）
-- @param v 表达式节点或 nil
-- @return boolean 是否为 -inf
local function is_neg_inf_node(v)
  return is_inf(v) and v.s < 0
end

-- 取极限值节点的绝对值形式（数值取反、inf 原样、其他包一层 abs(...)）
-- @param alim 极限值节点
-- @return table 绝对值节点
local function abs_constant_node(alim)
  if alim.k == "inf" then return alim end
  if alim.k == "num" then
    if R.to_number(alim.r) < 0 then return E.neg(alim) end
    return alim
  end
  if alim.k == "float" then
    if alim.v < 0 then return E.neg(alim) end
    return alim
  end
  return E.call("abs", alim)
end

-- 序列上/下极限的统一实现：拆出 (-1)^(a*n+b) 符号振荡后对幅值求极限，
--   交替情形按 upper 取 +|L| 或 -|L|；无法判定返回未求值的 lim_sup/lim_inf
-- @param term 通项（字符串、数字或节点）
-- @param index 指标变量（字符串或符号节点）
-- @param upper boolean 为 true 求上极限，false 求下极限
-- @return table 极限节点（数值、infinity 或符号）
local function seq_extreme(term, index, upper)
  local n = varname(index)
  local e = to_node(term)
  local ok, res = pcall(function()
    e = E.simplify(e)
    if is_zero(e) then return ZERO end
    if not depends(e, n) then
      if e.k == "call" and e.name == "complex" then return nil end
      return e
    end
    -- 拆分 (-1)^g 型符号振荡
    local pat, amp = split_sign(e, n)
    if pat and amp ~= nil then
      local alim = basic_seq_limit(amp, n)
      if alim == nil or is_uneval_limit(alim) then return nil end
      if pat.a == 0 and pat.b == 0 then
        return alim
      end
      if pat.a == 0 and pat.b == 1 then
        -- 恒定负号: -amp
        if alim.k == "inf" then return E.inf(-alim.s) end
        return E.simplify(E.neg(alim))
      end
      -- 交替: ±|L|
      if alim.k == "inf" then
        if alim.s > 0 then return upper and E.inf(1) or E.inf(-1) end
        return nil
      end
      local ab = abs_constant_node(alim)
      if upper then return ab end
      return E.simplify(E.neg(ab))
    end
    -- 无法拆分: 直接求极限
    local lim = basic_seq_limit(e, n)
    if lim == nil or is_uneval_limit(lim) then return nil end
    return lim
  end)
  if not ok or res == nil then
    return uneval(upper and "lim_sup" or "lim_inf", e, E.sym(n))
  end
  return res
end

-- 序列上极限（index -> +infinity），能处理 (-1)^index 型奇偶振荡
-- @param term 通项（字符串、数字或节点）
-- @param index 指标变量（字符串或符号节点）
-- @return table 上极限节点；无法判定时返回未求值的 lim_sup(...)
function M.lim_sup(term, index)
  return seq_extreme(term, index, true)
end

-- 序列下极限（index -> +infinity），能处理 (-1)^index 型奇偶振荡
-- @param term 通项（字符串、数字或节点）
-- @param index 指标变量（字符串或符号节点）
-- @return table 下极限节点；无法判定时返回未求值的 lim_inf(...)
function M.lim_inf(term, index)
  return seq_extreme(term, index, false)
end

------------------------------------------------------------------------------
-- 收敛判别
------------------------------------------------------------------------------
-- 判别方法名白名单：analyze_convergence 返回的方法名须落在此表内
local METHOD_NAMES = {
  geometric = "geometric", power = "power", ratio = "ratio", term = "term",
  leibniz = "leibniz", raabe = "raabe", comparison = "comparison", root = "root",
}

-- 把 (是否收敛, 方法名) 组装成 convergent(method) 或 divergent(method) 节点
-- @param converges boolean 是否收敛
-- @param method string 判别方法名
-- @return table call 节点
local function cf_verdict(converges, method)
  return E.call(converges and "convergent" or "divergent", E.sym(method))
end

-- 幂-对数判别 (p,q,r)：按 p、q、r 与 -1 的比较给出收敛性与方法名
--   allow_comparison 为 true 时（含有理式修正的项）边界情形统一归入 comparison
-- @param d 幂-对数结构 { p, q, r, hasll }
-- @param allow_comparison boolean 是否允许把边界判给 comparison
-- @return boolean, string 是否收敛与方法名
local function powerlog_verdict(d, allow_comparison)
  if d.p > -1 then return false, "power" end
  if d.p < -1 then return true, "power" end
  -- p == -1
  if d.q > -1 then return false, "power" end
  if d.q < -1 then return true, "power" end
  -- q == -1
  if d.hasll then
    if d.r < -1 then return true, "comparison" end
    return false, "comparison"
  end
  if allow_comparison then
    -- 非纯幂-对数(有有理式修正): 边界 -> comparison
    if d.r ~= nil and d.r < -1 then return true, "comparison" end
    return false, "comparison"
  end
  -- 纯幂-对数 p=-1,q=-1 无 ln ln: 1/(n ln n) 发散(power)
  if d.r and d.r < -1 then return true, "comparison" end
  return false, "power"
end

-- 一般幂-对数 (p,q,r) 的判别：p > -1 用 raabe 判发散，p < -1 用 raabe 判收敛，
--   p == -1 的边界按 q、r 与 -1 的比较归入 comparison
-- @param d 幂-对数结构 { p, q, r }
-- @return boolean, string 是否收敛与方法名
local function general_powerlog_verdict(d)
  if d.p < -1 then return true, "raabe" end
  if d.p > -1 then return false, "raabe" end
  -- p == -1 -> 比值边界，用 comparison（积分阶）
  if d.q < -1 then return true, "comparison" end
  if d.q > -1 then return false, "comparison" end
  if d.r < -1 then return true, "comparison" end
  return false, "comparison"
end

-- 尝试对形如 exp(g(n)) 或 exp(g)*w 的项做比值判别（g 为多项式/幂-对数，非仿射）
--   delta(n) = g(n+1) - g(n) 的极限符号决定项趋于 0 还是发散
-- @param a 通项节点
-- @param n 指标符号名
-- @return boolean, string|nil 收敛性与方法名 "ratio"；不适用时为 nil
local function exp_ratio_verdict(a, n)
  -- 分解出 exp 因子
  local factors = (a.k == "mul") and a.args or { a }
  local gsum, rest = nil, {}
  for i = 1, #factors do
    local f = factors[i]
    if f.k == "call" and f.name == "exp" and #f.args == 1 and depends(f.args[1], n) then
      if gsum == nil then gsum = f.args[1] else gsum = E.add(gsum, f.args[1]) end
    else
      rest[#rest + 1] = f
    end
  end
  if gsum == nil then return nil end
  local g = E.simplify(gsum)
  -- 仿射部分应已由 geometric 处理；这里只处理非仿射（次数>=2 或分式）
  local slope = affine_in(g, n)
  if slope then return nil end
  -- delta(n) = g(n+1) - g(n)
  local nnode = E.sym(n)
  local nplus = E.add(nnode, ONE)
  local delta = E.simplify(E.sub(Nd.subs_raw(g, { [n] = nplus }), g))
  local dl = basic_seq_limit(delta, n)
  if dl == nil then return nil end
  if dl.k == "inf" then
    if dl.s > 0 then return false, "ratio" end
    return true, "ratio"
  end
  local v = real_value(dl)
  if v == nil then return nil end
  if v < 0 then return true, "ratio" end
  if v > 0 then return false, "ratio" end
  return nil
end

-- 根值判别: pow(A(n), affine(n)) 或 n 为底的可判形式
--   比较 |A(n)|^(斜率) 与 1 的大小给出收敛性
-- @param a 通项节点
-- @param n 指标符号名
-- @return boolean, string|nil 收敛性与方法名 "root"；不适用时为 nil
local function root_verdict(a, n)
  if a.k ~= "pow" then return nil end
  local slope, off = affine_in(a.e, n)
  if not slope or slope == 0 then return nil end
  if not depends(a.b, n) then return nil end
  -- |base| 的极限
  local lim = limit_safe(a.b, n, E.inf(1))
  if lim == nil then return nil end
  if lim.k == "call" and lim.name == "undefined" then lim = nil end
  if lim == nil or depends(lim, n) then return nil end
  local m = modulus_value(lim)
  if m == nil then return nil end
  if m == math.huge then
    return slope > 0 and false or true, "root"
  end
  if m == 0 then
    return slope > 0 and true or false, "root"
  end
  local ok, growth = pcall(function() return m ^ slope end)
  if not ok then return nil end
  if growth < 1 then return true, "root" end
  if growth > 1 then return false, "root" end
  return nil
end

-- 级数收敛性分析主流程：几何因子 -> 符号振荡拆分 -> 交替(Leibniz) -> 根值 ->
--   指数比值 -> 严格幂-对数 -> 一般幂-对数渐近，按顺序尝试，全部不适用时返回 nil
-- @param e 通项节点（已化简）
-- @param n 指标符号名
-- @return boolean|nil, string|nil 是否收敛与方法名；无法判定时均为 nil
local function analyze_convergence(e, n)
  e = E.simplify(e)
  if is_zero(e) then return true, "term" end
  if not depends(e, n) then return false, "power" end
  -- 1) 几何因子
  local base, weight = geom_decomp(e, n)
  if base ~= nil then
    local bdep = depends(base, n)
    if not bdep then
      local m = modulus_value(base)
      if m ~= nil then
        if m == math.huge then return false, (depends(weight, n) and "ratio" or "geometric") end
        local wdep = depends(weight, n)
        if m == 0 then return true, "term" end
        if m ~= 1 then
          if m < 1 then
            return true, (wdep and "ratio" or "geometric")
          else
            return false, (wdep and "ratio" or "geometric")
          end
        else
          -- |base| == 1
          if not wdep then
            -- 纯几何 |b|=1：参考实现返回 divergent(geometric)（(-1)^n 等）
            if is_zero(weight) then return true, "term" end
            return false, "geometric"
          end
          -- 带权: 用符号分解处理（落入后面）
        end
      end
    end
  end
  -- 2) 拆分符号振荡
  local pat, amp = split_sign(e, n)
  if not pat or amp == nil then return nil end
  local alternating = (pat.a == 1)
  local neg_only = (pat.a == 0 and pat.b == 1)

  -- 3) 交替级数（Leibniz / Term）
  if alternating then
    -- 振幅需趋于 0
    local alim = basic_seq_limit(amp, n)
    local tends0 = false
    if alim ~= nil then
      if is_zero(alim) then tends0 = true end
    end
    if not tends0 then
      local d = pl_asym(amp, n)
      if d and d.p < 0 then tends0 = true end
      if d and d.p == 0 and d.q < 0 then tends0 = true end
    end
    if tends0 then return true, "leibniz" end
    -- 振幅不趋于0（极限存在非零或无穷）→ divergent(term)
    if alim ~= nil then
      if alim.k == "inf" or real_value(alim) ~= nil then return false, "term" end
    end
    local d = pl_asym(amp, n)
    if d and (d.p > 0 or (d.p == 0 and d.q >= 0)) then return false, "term" end
    return nil
  end

  -- 非交替（可能整体带负号）：以下按正振幅处理
  -- 4) 根值判别
  local rv, rm = root_verdict(amp, n)
  if rv ~= nil then return rv, rm end

  -- 5) 指数型比值判别
  local ev, em = exp_ratio_verdict(amp, n)
  if ev ~= nil then return ev, em end

  -- 6) 严格幂-对数（p,q,r）
  local strict = strict_powerlog(amp, n)
  if strict then
    if strict.hasll then
      -- 含 ln ln: 与 comparison 处理一致（p=-1 时看 q,r）
      local conv, meth = powerlog_verdict(strict, true)
      return conv, meth
    end
    local conv, meth = powerlog_verdict(strict, false)
    return conv, meth
  end

  -- 7) 一般幂-对数渐近（有理式/根式等）
  local d = pl_asym(amp, n)
  if d then
    local conv, meth = general_powerlog_verdict(d)
    return conv, meth
  end

  return nil
end

-- 正项/交错级数 sum term(index) 的收敛判别
-- @param term 通项（字符串、数字或节点）
-- @param index 指标变量（字符串或符号节点）
-- @return table convergent(method) 或 divergent(method) 节点；无法判定时返回未求值的 convergence_test(...)
function M.convergence_test(term, index)
  local n = varname(index)
  local e = to_node(term)
  local ok, conv, meth = pcall(analyze_convergence, e, n)
  if not ok or conv == nil or meth == nil then
    return uneval("convergence_test", e, E.sym(n))
  end
  return cf_verdict(conv, METHOD_NAMES[meth] or meth)
end

------------------------------------------------------------------------------
-- compare_scales: 0+ 处量级比较
------------------------------------------------------------------------------
-- 去掉最外层 abs(...)（量级比较按模长进行，abs 只表示取模）
-- @param e 表达式节点
-- @return table 去掉外层 abs 后的节点
local function strip_abs(e)
  e = E.simplify(e)
  if e.k == "call" and e.name == "abs" and #e.args == 1 then
    return strip_abs(e.args[1])
  end
  return e
end

-- 乘法/幂指数结构提取: 返回 rate (指数率) 与 prefactor (非指数部分)；失败 nil
-- 约定 e ~ prefactor * exp(rate)，rate 可为关于 x 的表达式，prefactor 为幂-对数型
-- @param e 表达式节点
-- @param x 展开点变量符号名
-- @return node, node|nil 成功返回 rate 与 prefactor 节点；无法分解时返回 nil
local function rate_decomp(e, x)
  e = E.simplify(e)
  if not depends(e, x) then return ZERO, e end
  if e.k == "mul" then
    local rsum, pprod = ZERO, ONE
    for i = 1, #e.args do
      local r, p = rate_decomp(e.args[i], x)
      if not r then return nil end
      rsum = E.add(rsum, r)
      pprod = E.mul(pprod, p)
    end
    return E.simplify(rsum), E.simplify(pprod)
  end
  if e.k == "call" and e.name == "exp" and #e.args == 1 then
    local g = E.simplify(e.args[1])
    if not depends(g, x) then return ZERO, e end
    return g, ONE
  end
  if e.k == "pow" then
    local r, p = rate_decomp(e.b, x)
    local c = rat_value(e.e)
    if not r then
      -- 常数底数、指数依赖 x：b^h = exp(h ln b)
      if not depends(e.b, x) and depends(e.e, x) then
        local h = e.e
        local sl = affine_in(h, x)
        if not sl and not depends(e.e, x) then return nil end
        if not depends(e.b, x) then
          local lnb = E.call("ln", e.b)
          return E.simplify(E.mul(h, lnb)), ONE
        end
      end
      return nil
    end
    if is_zero(r) then
      return ZERO, e
    end
    if not c then return nil end
    return E.simplify(E.mul(E.num(c), r)), E.simplify(E.pow(p, E.num(c)))
  end
  if e.k == "add" then
    -- 和式：若各项都不含本质指数率则整体作为 prefactor；否则不处理
    for i = 1, #e.args do
      local r, p = rate_decomp(e.args[i], x)
      if r == nil then return nil end
      if not is_zero(r) then
        -- 只允许 exp(小量) 型; 无法判断是否发散 → 放弃
        local d = pl_asym(r, x)
        if not d or d.p ~= 0 or d.q ~= 0 then return nil end
      end
    end
    return ZERO, e
  end
  return ZERO, e
end

-- 判断表达式在 x->0+ 的行为: 返回 "posinf","neginf","zero","osc" 或数值
--   先做复数数值采样看趋势，再以单侧解析极限兜底
-- @param f 表达式节点
-- @param x 变量符号名
-- @return string|number|nil 行为分类或极限数值；无法判定时为 nil
local function classify_variation(f, x)
  f = E.simplify(f)
  if is_zero(f) then return "zero" end
  if not depends(f, x) then
    local v = real_value(f)
    if v == nil then return "osc" end
    if v == 0 then return "zero" end
    return v
  end
  -- 1) 数值采样（复数）：在 x = 10^-1 .. 10^-5 上评估并看趋势
  local samples = {}
  for k = 1, 5 do
    local xv = E.div(ONE, E.num(10 ^ k))
    local ok, z = pcall(D.evaluate_complex, E.subs(f, x, xv))
    if ok and type(z) == "table" and z[1] == z[1] and z[2] == z[2]
       and math.abs(z[1]) ~= math.huge and math.abs(z[2]) ~= math.huge then
      samples[#samples + 1] = z
    end
  end
  if #samples >= 2 then
    -- 复数模长 -> 实数值
    local function mag(z) return math.sqrt(z[1] * z[1] + z[2] * z[2]) end
    local first, last = samples[1], samples[#samples]
    local m1, m2 = mag(first), mag(last)
    -- 增长发散
    if m2 > 1e6 or (m2 > 10 and m2 > 3 * m1) then
      if math.abs(last[1]) > 1e-9 * math.abs(last[2]) then
        return last[1] > 0 and "posinf" or "neginf"
      end
      return "osc"
    end
    -- 衰减到 0
    if m2 < 1e-6 or (m2 < 0.01 and m2 < 0.1 * m1) then return "zero" end
    -- 趋于有限常数
    local prev = samples[#samples - 1]
    if math.abs(last[2]) < 1e-9 and math.abs(prev[2]) < 1e-9 then
      if math.abs(last[1] - prev[1]) <= 1e-3 * math.max(1, math.abs(last[1])) then
        if math.abs(last[1]) < 1e-9 then return "zero" end
        return last[1]
      end
    end
  end
  -- 2) 解析极限兜底
  local r = limit_safe(f, x, E.num(0), { dir = "right" })
  if not is_uneval_limit(r) then
    if r.k == "inf" then
      if r.s > 0 then return "posinf" else return "neginf" end
    end
    if r.k == "num" then
      local v = R.to_number(r.r)
      if v == 0 then return "zero" end
      return v
    end
  end
  return nil
end

-- 把 classify_variation 的分类结果映射成三值序：1（增）/-1（减）/0（同阶），无法判定 nil
-- @param v 分类结果（"posinf"/"neginf"/"zero"/"osc" 或数值）
-- @return integer|nil 比较值
local function cmp_num(v)
  if v == "posinf" then return 1 end
  if v == "neginf" then return -1 end
  if v == "zero" then return -1 end
  if type(v) == "number" then
    if v == 0 then return -1 end
    return 0
  end
  if v == "osc" then return 0 end
  return nil
end

-- 尝试极限判定 q = left/right 的相对阶: 返回 -1/0/1 或 nil
-- @param q 比值表达式节点
-- @param x 变量符号名
-- @return integer|nil 1（比值趋于无穷）/ 0（有限非零）/ -1（趋于 0）
local function ratio_limit_cmp(q, x)
  if q == nil then return nil end
  local r = limit_safe(q, x, E.num(0), { dir = "right" })
  if r ~= nil then
    if r.k == "inf" then
      -- 比值 → ±inf: 模长无穷，left 更大
      return 1
    elseif r.k == "num" then
      local v = R.to_number(r.r)
      if v == 0 then return -1 end
      return 0
    elseif r.k == "float" then
      if r.v == 0 then return -1 end
      return 0
    end
  end
  return nil
end

-- 用幂-对数渐近结构比较两式在 x->0+ 的阶：依次比较 p、q、r 指数，均相同则同阶
-- @param left, right 表达式节点
-- @param x 变量符号名
-- @return integer|nil 1 / 0 / -1；任一侧无法得到渐近结构时为 nil
local function powerlog_compare(left, right, x)
  local dl = pl_asym(left, x)
  local dr = pl_asym(right, x)
  if dl and dr then
    if dl.p ~= dr.p then return dl.p > dr.p and 1 or -1 end
    if dl.q ~= dr.q then return dl.q > dr.q and 1 or -1 end
    if dl.r ~= dr.r then return dl.r > dr.r and 1 or -1 end
    -- 同阶: 系数比值趋于常数
    return 0
  end
  return nil
end

-- 数值采样比较 log|L| - log|R| 随 x=10^-k 的趋势：差值持续增大则 left 更高阶
-- @param left, right 表达式节点
-- @param x 变量符号名
-- @return integer|nil 1 / -1 / 0；采样失败时为 nil
local function numeric_scale_cmp(left, right, x)
  local ds = {}
  for k = 2, 6 do
    local xv = E.div(ONE, E.num(10 ^ k))
    local okL, zl = pcall(D.evaluate_complex, E.subs(left, x, xv))
    local okR, zr = pcall(D.evaluate_complex, E.subs(right, x, xv))
    if not (okL and okR and type(zl) == "table" and type(zr) == "table") then return nil end
    local ml = math.sqrt(zl[1] ^ 2 + zl[2] ^ 2)
    local mr = math.sqrt(zr[1] ^ 2 + zr[2] ^ 2)
    if ml ~= ml or mr ~= mr then return nil end
    local d
    if ml == 0 and mr == 0 then d = 0
    elseif ml == 0 then d = -math.huge
    elseif mr == 0 then d = math.huge
    else d = math.log(ml) - math.log(mr) end
    ds[#ds + 1] = d
  end
  local n = #ds
  local d1, d2 = ds[n - 2], ds[n]
  if d2 == math.huge then return 1 end
  if d2 == -math.huge then return -1 end
  local delta = d2 - d1
  if math.abs(delta) < 1e-3 then
    -- 稳定: 同阶；但若持续大幅正/负且变化小…… 已稳定说明 ratio 常数
    return 0
  end
  if delta > 0 then return 1 else return -1 end
end

-- 在 var->0+ 比较 left 与 right 的量级（按模长）：高阶返回 1，同阶 0，低阶 -1
--   依次尝试指数率比较 -> 比值极限 -> 幂-对数渐近 -> 数值采样
-- @param left, right 待比较的表达式（字符串、数字或节点）
-- @param var 变量（字符串或符号节点）
-- @return table num(-1|0|1) 节点；无法判定时返回未求值的 compare_scales(...)
function M.compare_scales(left, right, var)
  local x = varname(var)
  local l0, r0 = to_node(left), to_node(right)
  local ok, res = pcall(function()
    local l, r = strip_abs(l0), strip_abs(r0)
    if is_zero(l) and is_zero(r) then return 0 end
    if is_zero(l) then return -1 end
    if is_zero(r) then return 1 end
    -- 指数率比较（处理本质奇点/快速衰减）
    local rl, pl = rate_decomp(l, x)
    local rr, pr = rate_decomp(r, x)
    if rl and rr then
      local dr = E.simplify(E.sub(rl, rr))
      if not is_zero(dr) then
        local cls = classify_variation(dr, x)
        if cls == "posinf" then return 1 end
        if cls == "neginf" then return -1 end
        if type(cls) == "number" then
          if cls > 0 then return 1 end
          if cls < 0 then return -1 end
          -- 有界非零 → 同阶（指数率相差常数 = 常数因子）
          return 0
        end
        if cls == "osc" then
          -- 纯虚/振荡指数率：模长 1，继续比较 prefactor
        elseif cls == "zero" then
          -- 指数率差趋于 0
        else
          return nil
        end
      end
      -- exp(dr)→1: 比较 prefactor（先比值极限，再幂-对数渐近，再数值采样）
      if is_one(pl) and is_one(pr) then return 0 end
      local q = E.simplify(E.div(pl, pr))
      local c = ratio_limit_cmp(q, x)
      if c ~= nil then return c end
      local c2 = ratio_limit_cmp(E.simplify(E.div(pr, pl)), x)
      if c2 ~= nil then return -c2 end
      local pc = powerlog_compare(pl, pr, x)
      if pc then return pc end
      local nc = numeric_scale_cmp(pl, pr, x)
      if nc then return nc end
      return nil
    end
    -- 无本质指数率: 比值极限
    local q = E.simplify(E.div(l, r))
    local c = ratio_limit_cmp(q, x)
    if c ~= nil then return c end
    -- 倒数极限
    local c2 = ratio_limit_cmp(E.simplify(E.div(r, l)), x)
    if c2 ~= nil then return -c2 end
    -- 幂-对数渐近比较
    local pc = powerlog_compare(l, r, x)
    if pc then return pc end
    -- 数值采样
    local nc = numeric_scale_cmp(l, r, x)
    if nc then return nc end
    return nil
  end)
  if not ok or res == nil then
    return uneval("compare_scales", l0, r0, E.sym(x))
  end
  return E.num(res)
end

-- 供其他模块复用的内部工具函数表
M._internal = {
  vector_entries = vector_entries,
  split_sign = split_sign,
  geom_decomp = geom_decomp,
  strict_powerlog = strict_powerlog,
  pl_asym = pl_asym,
  basic_seq_limit = basic_seq_limit,
  growth_rate = growth_rate,
  affine_in = affine_in,
}

return M
