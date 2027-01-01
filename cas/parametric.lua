--[[
cas.parametric — 含参数一元不等式求解（parametric_inequality）

最终导出（主 Agent 据此写 CLI 包装）：

  M.parametric_inequality(expr, var, relation, params) -> 节点
  M._internal                           测试用内部函数（sign_cases / prune_guards）

参数含义
  expr      : 待与 0 比较的表达式（字符串或 AST 节点）；也接受关系节点（如解析 "a*x+1>0"），
              此时 F = lhs - rhs，relation 省略时沿用该关系的方向。
  var       : 主变量（字符串 "x" 或符号节点 {k="sym"}）；求解关于它的解集。
  relation  : "gt" | "ge" | "lt" | "le"（也接受 ">" ">=" "<" "<=" "greater" "greater_equal"
              "less" "less_equal" "gte"/"lte"/"geq"/"leq"）；语义为 expr relation 0。
              缺省时若 expr 为关系节点则取其方向，否则报错。
  params    : 参数名列表（Lua 数组，元素为字符串或符号节点）；可省略/为空。
              列表中可含与 var 同名的项（忽略）；未列出但出现在表达式中的自由符号
              会自动补入参数表（按名字排序追加，常量 pi/phi/I/e 除外）。

返回值（节点）
  成功时返回:
      interval_cases(case(SET, GUARD1, ..., GUARDn), case(...), ...)

    - 每个 case 是一个分支：SET 为关于主变量 x 的解集，后面跟该分支成立的参数条件（合取）。
    - SET 统一为 interval_union(interval(lo, hi, lo_closed, hi_closed), ...)：
        空集        interval_union()
        整条实轴    interval_union(interval(infinity(-1), infinity(1), 0, 0))
        单点 {r}    interval_union(interval(r, r, 1, 1))
        端点含闭性用布尔 lo_closed/hi_closed（格式化后为 0/1 或 true/false）。
    - 参数条件节点（"property guard"）统一为 call 节点 NAME(SUBJECT)，语义：
        real(E)        : E 为实数；每个参数 p 都会在每个分支最前面放一个 real(p) 作为定义域前提
        positive(E)    : E > 0
        negative(E)    : E < 0
        zero(E)        : E = 0
        nonzero(E)     : E ≠ 0
        nonnegative(E) : E ≥ 0
        nonpositive(E) : E ≤ 0
      其中 SUBJECT 是关于参数的化简表达式（通常是系数、判别式或其因式）。
    - 分支语义：一个分支对参数取值生效当且仅当它后面的所有 GUARD 都成立。
      所有分支的生效域互不相交，并覆盖“表达式有实义”的全部参数取值（因此对每个使
      expr 有定义的参数值，恰有一个分支生效；被排除的奇点/定义域外取值没有分支生效）。
      分支可能带空解集（用于完整划分参数空间），不要丢弃。
    - 若表达式含参数分母/偶次根等定义域限制，相应的 nonzero(E) / nonnegative(E) /
      positive(E) 会并入每个分支的条件（与符号条件自动化简合并）。

  无法处理时返回未求值节点:
      parametric_inequality_unevaluated(EXPR, sym(VAR), sym(RELKEY), parameters(sym(p1), ...))
    其中 RELKEY 为规范化的 "gt"|"ge"|"lt"|"le"，EXPR 为原始表达式节点（若 expr 是关系节点
    则为该关系节点本身）。主 Agent 可据此打印 unevaluated(parametric_inequality(...))。

已实现能力
  - 关于 x 的多项式（系数为参数表达式，支持参数分母如 x/a）：
      * 常数（0 次）：按参数符号给出 全实轴/空集 分支；
      * 一次：按首项系数符号分类，根 -c0/c1；c1=0 时退化到常数情形；
      * 二次：按 c2 符号、判别式 D=c1^2-4*c2*c0 的符号分类；D 为（常数倍）完全平方
        或有平方因子时先提取平方部分并对平方因子符号分类，端点可化简为含参数的有理式
        （如 x^2-(a+1)*x+a<0 得到 a>1 -> (1,a)，a<1 -> (a,1)，a=1 -> 空集）；
      * 三次及以上：仅处理单项式 c*x^n 与二项式 c*x^n+d（实奇偶次根分类），
        以及完全不含参数的情形（委托 cas.solve.inequality）。
  - 参数条件化简：同一主题的符号条件取交集（如 positive 与 nonzero 合并）；
    若某条件的主体是单个参数的线性式（有理系数），按参数实轴上下界/等式合并收紧，
    剔除被蕴含的冗余条件，并剪掉矛盾分支（例如 a<0 与 1-4a=0 同时出现时该分支被删除）。
  - 不含参数的表达式直接复用 cas.solve.inequality（多项式/有理函数/一部分初等函数）。
  - 含参数绝对值 c*|g|+R 与 0 比较（c 为数值或参数表达式，g 关于 x 线性）:
    按 c 的符号分支、T=-R/c 的符号分支归约到 g^2 与 T^2 的二次不等式递归求解
    （如 |x|-a<=0、a*|x|+1<=0、|x-a|<0 等）；条件矛盾的分支自动去除。
  - 含参数有理分式 P/Q 与 0 比较（分母含 x，系数可为参数）:
    P/Q 与 0 比较 <=> P*Q 与 0 比较（Q!=0），分支携带分母非零条件；
    严格不等式在 Q 为 x 的一次式时在闭区间端点/整轴上挖去极点
    （如 1/(x-a)>0 -> (a,+inf)；x/(x-a)>=0 在 a>0 时 -> (-inf,0] U (a,+inf)）。
  - 区间规范化: 输出前对 interval_union 内部区间排序、合并重叠/相邻区间、去空区间，
    其余输出形状与旧版保持一致。

已知限制
  - 不处理根式/超越函数（如 sin(x)+a>0、sqrt(x)-a>0）以及嵌套/多绝对值项：
    返回未求值节点（不含参数且分母含 x 时委托 solve.inequality，可处理一部分）。
  - 有理分式的严格不等式在 Q 的次数 > 1 时只按 P*Q 方向求解，未剔除实极点；
    分式/绝对值递归受 ctx.max_depth 限制，超出时返回未求值节点。
  - 三次以上非二项式且含参数时返回未求值节点。
  - 多参数的非线性条件不做区间分解，保留为 positive/negative/... 条件表达式；
    单参数的非线性条件（如判别式 a^2-3a+1）也不转为区间端点，仅保留符号条件；
    仅单参数线性条件会被合并/收紧。
  - 正定二次因式识别仅针对常数项/判别式明确的情形（如 a^2+1 恒正）。

示例（tostring 输出近似）：
  parametric_inequality("a*x+1", "x", "gt", {"a"}) 得 3 个分支：
    case(interval_union(interval(-1/a, infinity(1), 0, 0)), real(a), positive(a))
    case(interval_union(interval(infinity(-1), infinity(1), 0, 0)), real(a), zero(a))
    case(interval_union(interval(infinity(-1), -1/a, 0, 0)), real(a), negative(a))
  parametric_inequality("x^2-(a+1)*x+a", "x", "lt", {"a"}) 得 3 个分支：
    case(interval_union(interval(1, a, 0, 0)), real(a), positive(a - 1))
    case(interval_union(), real(a), zero(a - 1))
    case(interval_union(interval(a, 1, 0, 0)), real(a), negative(a - 1))
  parametric_inequality("x+a", "x", "gt", {"a"}) 得 1 个分支：
    case(interval_union(interval(-a, infinity(1), 0, 0)), real(a))
--]]

------------------------------------------------------------------------------
-- 依赖与常量
local E = require("cas.expr")
local Nd = require("cas.node")
local N = require("cas.numbers")
local R = N.R
local P = require("cas.poly")
local S = require("cas.solve")
local numeric = require("cas.numeric")

local M = {}

local ZERO = E.num(0)
local ONE = E.num(1)
local TWO = E.num(2)
local FOUR = E.num(4)
local INF_NEG = E.inf(-1)
local INF_POS = E.inf(1)

local ZERO_R = R.rat(0, 1)

-- 常量符号不当作参数
local CONST_SYMS = { pi = true, phi = true, I = true, ["e"] = true }

------------------------------------------------------------------------------
-- 小工具
------------------------------------------------------------------------------

-- 从字符串或符号节点取变量名（v -> 名字字符串或 nil）
local function varname_of(v)
    if type(v) == "string" then return v end
    if type(v) == "table" and v.k == "sym" then return v.name end
    return nil
end

-- 有理数符号（r -> 1 / -1 / 0）
local function rat_sign(r)
    local c = R.cmp(r, ZERO_R)
    if c > 0 then return 1 elseif c < 0 then return -1 else return 0 end
end

-- 有理数转数值节点（r -> num 节点）
local function rat_node(r)
    return E.num(R.tostring(r))
end

-- 判断节点是否为零（n，nil 视为零 -> 布尔）
local function is_zero_node(n)
    if n == nil then return true end
    if n.k == "num" then return R.is_zero(n.r) end
    if n.k == "float" then return n.v == 0 end
    return false
end

-- 判断节点是否为数值 1（n -> 布尔）
local function is_one_node(n)
    return n ~= nil and n.k == "num" and R.is_one(n.r)
end

-- 判断符号是否满足比较方向（sign: -1/0/1，closed: 是否含等号 -> 布尔）
local function accepts(sign, closed)
    if closed then return sign >= 0 else return sign > 0 end
end

-- 端点/根表达式化简：先化简，再展开（清掉 1/2*(-2*a+2) 这类未分配系数），再化简
-- @param node 待化简的表达式节点
-- @return 化简后的表达式节点
local function simplify_root(node)
    local ok, expanded = pcall(E.expand, node)
    if ok and expanded then
        return E.simplify(expanded)
    end
    return E.simplify(node)
end

-- 对和式逐项取负（避免 core 留下 -(-a - 1) 形式）
-- @param node 表达式节点
-- @return 取负并化简后的表达式节点
local function neg_simplify(node)
    if node.k == "add" then
        local args = {}
        for i, a in ipairs(node.args) do
            args[i] = E.neg(a)
        end
        return E.add(args)
    end
    return E.simplify(E.neg(node))
end

local REL_TO_KEY = {
    gt = "gt", [">"] = "gt", greater = "gt",
    ge = "ge", [">="] = "ge", gte = "ge", geq = "ge", greater_equal = "ge",
    lt = "lt", ["<"] = "lt", less = "lt",
    le = "le", ["<="] = "le", lte = "le", leq = "le", less_equal = "le",
}
local KEY_TO_OP = { gt = ">", ge = ">=", lt = "<", le = "<=" }

------------------------------------------------------------------------------
-- 条件节点
------------------------------------------------------------------------------

local SIGN_MASKS = {
    positive = 1,       -- +1
    zero = 2,           -- 0
    negative = 4,       -- -1
    nonnegative = 3,    -- +1, 0
    nonpositive = 6,    -- -1, 0
    nonzero = 5,        -- +1, -1
}

-- 构造 positive(e) 条件节点（e -> call 节点）
local function g_positive(e) return E.call("positive", e) end
-- 构造 negative(e) 条件节点（e -> call 节点）
local function g_negative(e) return E.call("negative", e) end
-- 构造 zero(e) 条件节点（e -> call 节点）
local function g_zero(e) return E.call("zero", e) end
-- 构造 nonzero(e) 条件节点（e -> call 节点）
local function g_nonzero(e) return E.call("nonzero", e) end
-- 构造 nonnegative(e) 条件节点（e -> call 节点）
local function g_nonnegative(e) return E.call("nonnegative", e) end

-- 若 g 是 NAME(SUBJECT) 形式的符号条件，返回 name, subject；否则 nil
-- @param g 候选条件节点
-- @return prop 名与 subject 节点；不是符号条件时返回 nil
local function guard_sign(g)
    if type(g) == "table" and g.k == "call" and g.name and SIGN_MASKS[g.name]
        and g.args and #g.args == 1 then
        return g.name, g.args[1]
    end
    return nil
end

------------------------------------------------------------------------------
-- 自由符号记忆化
------------------------------------------------------------------------------

-- 取节点的自由符号集合，按 ctx.free_memo 缓存（ctx, node -> 名字集合表）
local function free_set(ctx, node)
    local memo = ctx.free_memo
    local s = memo[node]
    if s == nil then
        s = Nd.free_symbols(node)
        memo[node] = s
    end
    return s
end

-- 判断节点是否含指定自由符号（ctx, node, name -> 布尔）
local function dep(ctx, node, name)
    return free_set(ctx, node)[name] == true
end

-- 判断节点是否含任一参数符号（ctx, node -> 布尔）
local function dep_param(ctx, node)
    for name in pairs(free_set(ctx, node)) do
        if ctx.pset[name] then return true end
    end
    return false
end

------------------------------------------------------------------------------
-- 区间集合构造（统一返回 interval_union 节点）
------------------------------------------------------------------------------

-- 空集（无参 -> interval_union() 节点）
local function set_empty()
    return E.interval_union({})
end

-- 整条实轴（无参 -> interval_union 节点）
local function set_full()
    return E.interval_union({ E.interval(INF_NEG, INF_POS, false, false) })
end

-- 单点集 {r}（r: 表达式节点 -> interval_union 节点）
local function set_point(r)
    return E.interval_union({ E.interval(r, r, true, true) })
end

-- 左射线 (-inf, r] 或 (-inf, r)（r: 端点节点，closed: 是否闭 -> 节点）
local function set_ray_left(r, closed)
    return E.interval_union({ E.interval(INF_NEG, r, false, closed) })
end

-- 右射线 [r, +inf) 或 (r, +inf)（r: 端点节点，closed: 是否闭 -> 节点）
local function set_ray_right(r, closed)
    return E.interval_union({ E.interval(r, INF_POS, closed, false) })
end

-- 有限区间（lo, hi: 端点节点，lc, hc: 两端是否闭 -> 节点）
local function set_between(lo, hi, lc, hc)
    return E.interval_union({ E.interval(lo, hi, lc, hc) })
end

-- 区间外侧 (-inf, lo] U [hi, +inf)（lo, hi: 端点节点，closed: 是否闭 -> 节点）
local function set_outside(lo, hi, closed)
    return E.interval_union({
        E.interval(INF_NEG, lo, false, closed),
        E.interval(hi, INF_POS, closed, false),
    })
end

------------------------------------------------------------------------------
-- 条件化简：同一主体的符号条件取交集
------------------------------------------------------------------------------

-- 同一主体的符号条件按位掩码取交集，剔除被蕴含的冗余项
-- @param guards 条件节点列表
-- @return 化简后的条件列表；交集为空（矛盾）时返回 nil
local function mask_prune(guards)
    local groups = {}
    local keep = {}
    for i = 1, #guards do keep[i] = true end
    for i, g in ipairs(guards) do
        local prop, subj = guard_sign(g)
        if prop then
            local key = E.key(subj)
            local grp = groups[key]
            if not grp then
                grp = {}
                groups[key] = grp
            end
            grp[#grp + 1] = { idx = i, mask = SIGN_MASKS[prop] }
        end
    end
    for _, grp in pairs(groups) do
        if #grp > 1 then
            local inter = grp[1].mask
            for k = 2, #grp do
                inter = inter & grp[k].mask
            end
            if inter == 0 then return nil end
        -- 交集为空说明同组条件互相矛盾，整个分支不可达
            -- 交集恰好等于组内某一项时保留该项，其余同组条件都被它蕴含
            local chosen = nil
            for _, it in ipairs(grp) do
                if it.mask == inter and chosen == nil then
                    chosen = it.idx
                end
            end
            if chosen then
                for _, it in ipairs(grp) do
                    if it.idx ~= chosen then keep[it.idx] = false end
                end
            end
        end
    end
    local out = {}
    for i, g in ipairs(guards) do
        if keep[i] then out[#out + 1] = g end
    end
    return out
end

-- 若 subj 是单个参数的线性多项式（有理系数），返回 {var=p, c=Rat, d=Rat}；否则 nil。
-- @param subj 条件主体表达式节点
-- @return { var = 参数名, c = 一次项系数 Rat, d = 常数项 Rat }；不适用时返回 nil
local function linear_form(subj)
    local poly = P.from_node(subj)
    if not poly then return nil end
    local vs = P.vars(poly)
    if #vs > 1 then return nil end
    if #vs == 0 then
        local cv = P.constant_value(poly)
        if not cv then return nil end
        return { var = "", c = ZERO_R, d = cv }
    end
    local p = vs[1]
    if P.degree(poly, p) > 1 then return nil end
    local c = P.coeff(poly, { [p] = 1 })
    local d = P.coeff(poly, {})
    return { var = p, c = c, d = d }
end

-- 判断有理数 r 是否满足符号条件 prop（prop: 条件名，r: Rat -> 布尔；未知条件返回 nil）
local function prop_holds_rat(prop, r)
    local c = R.cmp(r, ZERO_R)
    if prop == "positive" then return c > 0 end
    if prop == "nonnegative" then return c >= 0 end
    if prop == "negative" then return c < 0 end
    if prop == "nonpositive" then return c <= 0 end
    if prop == "zero" then return c == 0 end
    if prop == "nonzero" then return c ~= 0 end
    return nil
end

-- 单参数线性界合并；就地修改 drop；返回 false 表示矛盾
-- @param items 同一参数的分组项 { prop, c, d, idx }
-- @param drop 待剔除下标的标记表（就地写入 true）
-- @return 布尔，false 表示条件互相矛盾
local function process_linear_group(items, drop)
    local lower, upper, eqs, neqs = nil, nil, {}, {}
    for _, it in ipairs(items) do
        local prop, c, d = it.prop, it.c, it.d
        if R.is_zero(c) then
            if not prop_holds_rat(prop, d) then return false end
            drop[it.idx] = true
        else
            local t = R.neg(R.div(d, c))
            if prop == "zero" then
                eqs[#eqs + 1] = { val = t, idx = it.idx }
            elseif prop == "nonzero" then
                neqs[#neqs + 1] = { val = t, idx = it.idx }
            else
                -- c 与条件方向同向时给出下界，反向时给出上界
                local pos = (prop == "positive" or prop == "nonnegative")
                -- 严格条件（> / <）把端点收紧为开，非严格条件含端点
                local strict = (prop == "positive" or prop == "negative")
                local lowerdir = (R.cmp(c, ZERO_R) > 0) == pos
                if lowerdir then
                    local tighter = false
                    if not lower then
                        tighter = true
                    else
                        local cmp = R.cmp(t, lower.val)
                        if cmp > 0 or (cmp == 0 and strict and not lower.strict) then
                            tighter = true
                        end
                    end
                    if tighter then
                        if lower then drop[lower.idx] = true end
                        lower = { val = t, strict = strict, idx = it.idx }
                    else
                        drop[it.idx] = true
                    end
                else
                    local tighter = false
                    if not upper then
                        tighter = true
                    else
                        local cmp = R.cmp(t, upper.val)
                        if cmp < 0 or (cmp == 0 and strict and not upper.strict) then
                            tighter = true
                        end
                    end
                    if tighter then
                        if upper then drop[upper.idx] = true end
                        upper = { val = t, strict = strict, idx = it.idx }
                    else
                        drop[it.idx] = true
                    end
                end
            end
        end
    end

    if #eqs > 0 then
        local e = eqs[1]
        for k = 2, #eqs do
            if R.cmp(eqs[k].val, e.val) ~= 0 then return false end
            drop[eqs[k].idx] = true
        end
        if lower then
            local cmp = R.cmp(e.val, lower.val)
            if cmp < 0 or (cmp == 0 and lower.strict) then return false end
            drop[lower.idx] = true
        end
        if upper then
            local cmp = R.cmp(e.val, upper.val)
            if cmp > 0 or (cmp == 0 and upper.strict) then return false end
            drop[upper.idx] = true
        end
        for _, nq in ipairs(neqs) do
            if R.cmp(nq.val, e.val) == 0 then return false end
            drop[nq.idx] = true
        end
    else
        if lower and upper then
            local cmp = R.cmp(lower.val, upper.val)
            if cmp > 0 or (cmp == 0 and (lower.strict or upper.strict)) then
                return false
            end
        end
        for _, nq in ipairs(neqs) do
            local implied = false
            if lower then
                local cmp = R.cmp(nq.val, lower.val)
                if cmp < 0 or (cmp == 0 and lower.strict) then implied = true end
            end
            if upper then
                local cmp = R.cmp(nq.val, upper.val)
                if cmp > 0 or (cmp == 0 and upper.strict) then implied = true end
            end
            if implied then drop[nq.idx] = true end
        end
    end
    return true
end

-- 按参数对单参数线性条件分组收紧，剔除冗余条件
-- @param guards 条件节点列表
-- @return 化简后的条件列表；矛盾时返回 nil
local function linear_prune(guards)
    local groups = {}
    for i, g in ipairs(guards) do
        local prop, subj = guard_sign(g)
        if prop then
            local lf = linear_form(subj)
            if lf then
                lf.prop = prop
                lf.idx = i
                local grp = groups[lf.var]
                if not grp then
                    grp = {}
                    groups[lf.var] = grp
                end
                grp[#grp + 1] = lf
            end
        end
    end
    local drop = {}
    for _, grp in pairs(groups) do
        if not process_linear_group(grp, drop) then return nil end
    end
    local out = {}
    for i, g in ipairs(guards) do
        if not drop[i] then out[#out + 1] = g end
    end
    return out
end

-- 按 E.key 去重条件节点（guards -> 新列表）
local function dedupe_guards(guards)
    local seen, out = {}, {}
    for _, g in ipairs(guards) do
        local k = E.key(g)
        if not seen[k] then
            seen[k] = true
            out[#out + 1] = g
        end
    end
    return out
end

-- 返回化简后的条件列表（保持原顺序），矛盾时返回 nil
-- @param guards 条件节点列表
-- @return 化简后的条件列表；矛盾时返回 nil
local function prune_guards(guards)
    local g0 = dedupe_guards(guards)
    local g1 = mask_prune(g0)
    if not g1 then return nil end
    local g2 = linear_prune(g1)
    if not g2 then return nil end
    return g2
end

-- 拼接两个条件列表（a, b -> 新列表）
local function merge_guards(a, b)
    local out = {}
    for _, g in ipairs(a) do out[#out + 1] = g end
    for _, g in ipairs(b) do out[#out + 1] = g end
    return out
end

------------------------------------------------------------------------------
-- 常数表达式符号判定
------------------------------------------------------------------------------

-- 判定不含参数的常数表达式符号
-- @param expr 表达式节点
-- @return 1 / -1 / 0；无法判定时返回 nil
local function constant_sign(expr)
    if expr.k == "num" then return rat_sign(expr.r) end
    if expr.k == "float" then
        if expr.v > 0 then return 1 elseif expr.v < 0 then return -1 else return 0 end
    end
    local ok, v = pcall(numeric.evaluate_number, expr)
    if ok and type(v) == "number" and v == v then
        if v > 0 then return 1 elseif v < 0 then return -1 else return 0 end
    end
    -- 用 solve.truth 判定 expr 与 0 的关系（relop: 关系运算符 -> true / false / nil）
    local function truth_of(relop)
        local ok2, res = pcall(S.truth, E.rel(relop, expr, ZERO))
        if ok2 and res and res.k == "bool" then return res.v end
        return nil
    end
    local gt = truth_of(">")
    if gt == true then return 1 end
    local lt = truth_of("<")
    if lt == true then return -1 end
    if (gt == false and lt == false) or truth_of("=") == true then return 0 end
    return nil
end

------------------------------------------------------------------------------
-- 关于 x 的系数提取（系数可为参数表达式）
------------------------------------------------------------------------------

-- 提取关于主变量 x 的多项式系数（系数可为参数表达式）
-- @param ctx 求解上下文
-- @param F 表达式节点
-- @return 系数节点数组（下标 i 对应 x^(i-1)）；含非多项式项时返回 nil
local function extract_coeffs(ctx, F)
    local memo = ctx.coeff_memo
    local X = ctx.vname
    -- memo 用 false 作“无法提取”的哨兵：nil 只表示尚未缓存
    local cache_zero = false
    local cache_one = false

    local arr_add, arr_mul, arr_pow

    -- 递归提取子节点的系数数组（node -> 系数数组或 nil）
    local function extract(node)
        local hit = memo[node]
        if hit ~= nil then
            if hit == cache_zero then return nil end
            return hit
        end
        local res
        local k = node.k
        if k == "num" or k == "float" then
            res = { node }
        elseif not dep(ctx, node, X) then
            res = { node }
        elseif k == "sym" then
            res = { ZERO, ONE }
        elseif k == "add" then
            local acc = { ZERO }
            for _, a in ipairs(node.args) do
                local sub = extract(a)
                if not sub then memo[node] = cache_zero; return nil end
                acc = arr_add(acc, sub)
            end
            res = acc
        elseif k == "mul" then
            local acc = { ONE }
            for _, a in ipairs(node.args) do
                local sub = extract(a)
                if not sub then memo[node] = cache_zero; return nil end
                acc = arr_mul(acc, sub)
            end
            res = acc
        elseif k == "pow" then
            local b = node.b
            local e = node.e
            if e.k ~= "num" or not R.is_int(e.r) then
                memo[node] = cache_zero; return nil
            end
            local n = N.I.to_int(R.num(e.r))
            if not n or n < 0 or n > 48 then
                memo[node] = cache_zero; return nil
            end
            local base = extract(b)
            if not base then memo[node] = cache_zero; return nil end
            res = arr_pow(base, n)
        else
            memo[node] = cache_zero; return nil
        end
        memo[node] = res
        return res
    end

    -- 系数数组逐项相加（a, b -> 新数组）
    arr_add = function(a, b)
        local n = math.max(#a, #b)
        local r = {}
        for i = 1, n do
            local ai = a[i] or ZERO
            local bi = b[i] or ZERO
            if is_zero_node(ai) then r[i] = bi
            elseif is_zero_node(bi) then r[i] = ai
            else r[i] = E.add(ai, bi) end
        end
        return r
    end

    -- 系数数组卷积相乘（a, b -> 新数组）
    arr_mul = function(a, b)
        local r = {}
        for i = 1, #a do
            local ai = a[i]
            if not is_zero_node(ai) then
                for j = 1, #b do
                    local bj = b[j]
                    if not is_zero_node(bj) then
                        local t = E.mul(ai, bj)
                        if r[i + j - 1] == nil then
                            r[i + j - 1] = t
                        else
                            r[i + j - 1] = E.add(r[i + j - 1], t)
                        end
                    end
                end
            end
        end
        if next(r) == nil then return { ZERO } end
        local n = #a + #b - 1
        for i = 1, n do
            if r[i] == nil then r[i] = ZERO end
        end
        return r
    end

    -- 系数数组快速幂（a, n: 非负整数 -> 新数组）
    arr_pow = function(a, n)
        if n == 0 then return { ONE } end
        local result = { ONE }
        local base = a
        local k = n
        -- 二进制快速幂：按 n 的二进制位反复平方累乘
        while k > 0 do
            if k % 2 == 1 then result = arr_mul(result, base) end
            k = k // 2
            if k > 0 then base = arr_mul(base, base) end
        end
        return result
    end

    local res = extract(F)
    if res == nil then return nil end
    local d = #res
    while d > 1 and is_zero_node(res[d]) do
        res[d] = nil
        d = d - 1
    end
    return res
end

------------------------------------------------------------------------------
-- 定义域条件收集（参数分母、非整数幂）
------------------------------------------------------------------------------

-- 收集定义域条件（参数分母、非整数幂），追加到 out
-- @param ctx 求解上下文
-- @param node 待扫描的表达式节点
-- @param out 输出条件列表（就地追加）
-- @param seen 按 E.key 去重的已见表（就地更新）
-- @return 无
local function collect_domain_guards(ctx, node, out, seen)
    if type(node) ~= "table" or type(node.k) ~= "string" then return end
    local X = ctx.vname
    if node.k == "pow" then
        local e = node.e
        local b = node.b
        if e.k == "num" then
            if R.is_int(e.r) then
                local n = N.I.to_int(R.num(e.r))
                if n and n < 0 and dep_param(ctx, b) and not dep(ctx, b, X) then
                    local guard = g_nonzero(E.simplify(b))
                    local key = E.key(guard)
                    if not seen[key] then
                        seen[key] = true
                        out[#out + 1] = guard
                    end
                end
            else
                -- 非整数有理指数：偶分母（或一般情形）要求底数非负；负指数还要求非零
                local bdep = dep_param(ctx, b) and not dep(ctx, b, X)
                if bdep then
                    local neg = R.cmp(e.r, ZERO_R) < 0
                    local guard
                    if neg then
                        guard = g_positive(E.simplify(b))
                    else
                        guard = g_nonnegative(E.simplify(b))
                    end
                    local key = E.key(guard)
                    if not seen[key] then
                        seen[key] = true
                        out[#out + 1] = guard
                    end
                end
            end
        end
    end
    local kids = node.args
    if node.k == "pow" then
        collect_domain_guards(ctx, node.b, out, seen)
        collect_domain_guards(ctx, node.e, out, seen)
    elseif node.k == "rel" then
        collect_domain_guards(ctx, node.lhs, out, seen)
        collect_domain_guards(ctx, node.rhs, out, seen)
    elseif kids then
        for _, c in ipairs(kids) do
            collect_domain_guards(ctx, c, out, seen)
        end
    end
end

------------------------------------------------------------------------------
-- 符号分类
------------------------------------------------------------------------------

local sign_cases, discriminant_branches

-- 直接按 positive / zero / negative 三分支给出符号分类（expr -> 分支列表）
local function direct_sign_cases(expr)
    return {
        { sign = 1, guards = { g_positive(expr) } },
        { sign = 0, guards = { g_zero(expr) } },
        { sign = -1, guards = { g_negative(expr) } },
    }
end

-- 单参数二次多项式恒正/恒负判定（无理根情形）：返回 1/-1 或 nil
-- @param expr 表达式节点
-- @return 1 或 -1 表示恒正/恒负；无法判定时返回 nil
local function definite_sign(expr)
    local poly = P.from_node(expr)
    if not poly then return nil end
    local vs = P.vars(poly)
    if #vs ~= 1 then return nil end
    local p = vs[1]
    if P.degree(poly, p) ~= 2 then return nil end
    local a = P.coeff(poly, { [p] = 2 })
    local b = P.coeff(poly, { [p] = 1 })
    local c = P.coeff(poly, {})
    local disc = R.sub(R.mul(b, b), R.mul(R.mul(R.rat(4, 1), a), c))
    -- 判别式为负时二次式与首项系数同号
    if R.cmp(disc, ZERO_R) < 0 then
        return rat_sign(a)
    end
    return nil
end

-- 尝试把 Q 上的参数多项式分解为不可约因式，返回 {unit_sign, atoms}；
-- 单原子且单位元为负时返回 nil（避免把守卫底数变成相反数，保持可读性）。
-- @param expr 表达式节点
-- @return { unit_sign = 单位元符号, atoms = { { kind = "even"|"odd", expr = 因式节点 } } }；失败时返回 nil
-- 单原子且单位元为负时返回 nil（避免把守卫底数变成相反数，保持可读性）。
local function poly_atomize(expr)
    local poly = P.from_node(expr)
    if not poly then return nil end
    if P.total_degree(poly) > 8 then return nil end
    local ok, fl = pcall(P.factor_list, poly)
    if not ok or not fl or not fl.factors then return nil end
    if R.is_zero(fl.unit) then return { unit_sign = 0, atoms = {} } end
    local unit_sign = rat_sign(fl.unit)
    local atoms = {}
    for _, f in ipairs(fl.factors) do
        local fn = E.simplify(P.to_node(f.poly))
        if f.mult % 2 == 0 then
            atoms[#atoms + 1] = { kind = "even", expr = fn }
        else
            atoms[#atoms + 1] = { kind = "odd", expr = fn }
        end
    end
    if unit_sign < 0 and #atoms == 1 then return nil end
    return { unit_sign = unit_sign, atoms = atoms }
end

-- 非多项式（含根式/函数调用等）的乘性分解
-- @param expr 表达式节点
-- @return { unit_sign = 单位元符号, atoms = { { kind = "even"|"odd", expr = 因子节点 } } }
local function structural_atomize(expr)
    local factors
    if expr.k == "mul" then
        factors = expr.args
    else
        factors = { expr }
    end
    local unit_sign = 1
    local atoms = {}
    for _, f in ipairs(factors) do
        if f.k == "num" then
            local s = rat_sign(f.r)
            if s == 0 then return { unit_sign = 0, atoms = {} } end
            unit_sign = unit_sign * s
        elseif f.k == "pow" and f.e.k == "num" and R.is_int(f.e.r) then
            local n = N.I.to_int(R.num(f.e.r))
            if n and n % 2 == 0 then
                atoms[#atoms + 1] = { kind = "even", expr = f.b }
            elseif n and n % 2 ~= 0 then
                atoms[#atoms + 1] = { kind = "odd", expr = f.b }
            else
                atoms[#atoms + 1] = { kind = "odd", expr = f }
            end
        elseif f.k == "call" and f.name == "abs" and f.args and #f.args == 1 then
            atoms[#atoms + 1] = { kind = "even", expr = f.args[1] }
        elseif f.k == "call" and f.name == "exp" then
            -- exp(实数) > 0，恒正因子，不产生原子
        elseif f.k == "mul" then
            local sub = structural_atomize(f)
            if sub.unit_sign == 0 then return { unit_sign = 0, atoms = {} } end
            if sub.unit_sign < 0 then unit_sign = -unit_sign end
            for _, at in ipairs(sub.atoms) do atoms[#atoms + 1] = at end
        else
            atoms[#atoms + 1] = { kind = "odd", expr = f }
        end
    end
    return { unit_sign = unit_sign, atoms = atoms }
end

-- 对含参数表达式做符号分类，给出互斥完备的分支
-- @param ctx 求解上下文
-- @param expr 表达式节点
-- @param depth 递归深度（可省略，默认 0）
-- @return 分支列表 { { sign = 1|0|-1, guards = 条件列表 }, ... }
sign_cases = function(ctx, expr, depth)
    depth = depth or 0
    expr = E.simplify(expr)
    if expr.k == "num" then
        return { { sign = rat_sign(expr.r), guards = {} } }
    end
    if expr.k == "float" then
        local s = expr.v > 0 and 1 or (expr.v < 0 and -1 or 0)
        return { { sign = s, guards = {} } }
    end
    if not dep_param(ctx, expr) then
        local s = constant_sign(expr)
        if s ~= nil then return { { sign = s, guards = {} } } end
        return direct_sign_cases(expr)
    end
    if depth >= ctx.max_depth then
        return direct_sign_cases(expr)
    end
    -- sqrt(base) = base^(1/2)：在实数域上非负，符号为 0（base=0）或 +1
    if expr.k == "pow" and expr.e.k == "num"
        and R.cmp(expr.e.r, R.rat(1, 2)) == 0 and dep_param(ctx, expr.b) then
        return {
            { sign = 0, guards = { g_zero(expr.b) } },
            { sign = 1, guards = { g_nonzero(expr.b) } },
        }
    end

    local info = poly_atomize(expr)
    if not info then
        if expr.k == "mul" then
            info = structural_atomize(expr)
        elseif expr.k == "pow" then
            info = structural_atomize(expr)
        elseif expr.k == "call" and expr.name == "abs" then
            info = { unit_sign = 1, atoms = { { kind = "even", expr = expr.args[1] } } }
        elseif expr.k == "call" and expr.name == "exp" then
            info = { unit_sign = 1, atoms = {} }
        else
            info = { unit_sign = 1, atoms = { { kind = "odd", expr = expr } } }
        end
    end

    -- 提取常数原子
    local atoms = {}
    local unit_sign = info.unit_sign
    for _, at in ipairs(info.atoms) do
        local e = at.expr
        if e.k == "num" or not dep_param(ctx, e) then
            local s = constant_sign(e)
            if s == nil then
                atoms[#atoms + 1] = at
            elseif at.kind == "even" then
                if s == 0 then unit_sign = 0 end
            else
                unit_sign = unit_sign * s
            end
        else
            atoms[#atoms + 1] = at
        end
    end
    if unit_sign == 0 then
        return { { sign = 0, guards = {} } }
    end

    local natoms = #atoms
    if natoms == 0 then
        return { { sign = unit_sign, guards = {} } }
    end
    if natoms == 1 then
        local at = atoms[1]
        -- 偶次因子恒非负，只需区分零与非零两种符号
        if at.kind == "even" then
            return {
                { sign = 0, guards = { g_zero(at.expr) } },
                { sign = unit_sign, guards = { g_nonzero(at.expr) } },
            }
        end
        local def = definite_sign(at.expr)
        if def then
            return { { sign = unit_sign * def, guards = {} } }
        end
        local basis = direct_sign_cases(at.expr)
        local out = {}
        for _, b in ipairs(basis) do
            out[#out + 1] = { sign = unit_sign * b.sign, guards = b.guards }
        end
        return out
    end

    -- 多个原子：组合符号
    local combos = { { sign = unit_sign, guards = {} } }
    for _, at in ipairs(atoms) do
        local sub
        if at.kind == "even" then
            sub = {
                { sign = 0, guards = { g_zero(at.expr) } },
                { sign = 1, guards = { g_nonzero(at.expr) } },
            }
        else
            sub = sign_cases(ctx, at.expr, depth + 1)
        end
        local next_combos = {}
        for _, c in ipairs(combos) do
            for _, s in ipairs(sub) do
                local merged = merge_guards(c.guards, s.guards)
                local pruned = prune_guards(merged)
                if pruned then
                    next_combos[#next_combos + 1] = {
                        sign = c.sign * s.sign,
                        guards = pruned,
                    }
                    -- 组合爆炸保护：分支数超过上限时退回直接三分支
                    if #next_combos > ctx.max_cells then
                        return direct_sign_cases(expr)
                    end
                end
            end
        end
        if #next_combos == 0 then
            return direct_sign_cases(expr)
        end
        combos = next_combos
    end
    return combos
end

-- 判别式符号分支的通用实现：按 sign_cases 分类，D>0 时附带 sqrt(D)
-- @param ctx 求解上下文
-- @param D 判别式节点
-- @param depth 递归深度
-- @return 分支列表 { { sign, guards, sqrt = 表达式节点或 nil }, ... }
local function generic_disc_branches(ctx, D, depth)
    local out = {}
    for _, sc in ipairs(sign_cases(ctx, D, depth)) do
        local sq = nil
        if sc.sign > 0 then
            sq = E.simplify(E.sqrt(D))
        end
        out[#out + 1] = { sign = sc.sign, guards = sc.guards, sqrt = sq }
    end
    return out
end

-- 判别式 D 的符号分支；D>0 时给出正的 sqrt(D) 表达式（可先提取平方因子并化简端点）
-- @param ctx 求解上下文
-- @param D 判别式节点
-- @param depth 递归深度（可省略，默认 0）
-- @return 分支列表 { { sign, guards, sqrt }, ... }
discriminant_branches = function(ctx, D, depth)
    depth = depth or 0
    D = E.simplify(D)
    if depth < ctx.max_depth then
        local poly = P.from_node(D)
        if poly and P.total_degree(poly) <= 12 then
            local ok, fl = pcall(P.factor_list, poly)
            if ok and fl and fl.factors and #fl.factors > 0 then
                local S = nil
                local S_one = true
                local residual = {}
                for _, f in ipairs(fl.factors) do
                    local half = f.mult // 2
                    local fn = E.simplify(P.to_node(f.poly))
                    if half > 0 then
                        local term = (half == 1) and fn or E.pow(fn, E.num(half))
                        S = S and E.mul(S, term) or term
                        S_one = false
                    end
                    if f.mult % 2 == 1 then
                        residual[#residual + 1] = fn
                    end
                end
                if not S_one then
                    local Rnode = rat_node(fl.unit)
                    for _, fn in ipairs(residual) do
                        Rnode = E.mul(Rnode, fn)
                    end
                    Rnode = E.simplify(Rnode)
                    -- D = S^2 * Rnode
                    local out = {}
                    for _, sc in ipairs(sign_cases(ctx, S, depth + 1)) do
                        if sc.sign == 0 then
                            out[#out + 1] = { sign = 0, guards = sc.guards, sqrt = nil }
                        else
                            local absS = (sc.sign > 0) and S or E.neg(S)
                            for _, rc in ipairs(sign_cases(ctx, Rnode, depth + 1)) do
                                local merged = merge_guards(sc.guards, rc.guards)
                                local pruned = prune_guards(merged)
                                if pruned then
                                    local sq = nil
                                    if rc.sign > 0 then
                                        sq = E.simplify(E.mul(absS, E.sqrt(Rnode)))
                                    end
                                    out[#out + 1] = {
                                        sign = rc.sign,
                                        guards = pruned,
                                        sqrt = sq,
                                    }
                                end
                            end
                        end
                    end
                    if #out > 0 then return out end
                end
            end
        end
    end
    return generic_disc_branches(ctx, D, depth)
end

------------------------------------------------------------------------------
-- 分支发出与一元求解
------------------------------------------------------------------------------

-- 合并基础条件与分支条件，化简后向 out 追加一个分支
-- @param ctx 求解上下文
-- @param out 输出分支列表（就地追加 { set = 集合节点, guards = 条件列表 }）
-- @param setnode 解集节点
-- @param guards 本分支条件列表
-- @param extra_guards 额外条件列表（可省略）
-- @return 无；条件矛盾时丢弃该分支
local function emit(ctx, out, setnode, guards, extra_guards)
    local merged = {}
    for _, g in ipairs(ctx.base_guards) do merged[#merged + 1] = g end
    if extra_guards then
        for _, g in ipairs(extra_guards) do merged[#merged + 1] = g end
    end
    for _, g in ipairs(guards) do merged[#merged + 1] = g end
    local pruned = prune_guards(merged)
    if not pruned then return end
    local final = {}
    for _, g in ipairs(ctx.real_guards) do final[#final + 1] = g end
    for _, g in ipairs(pruned) do final[#final + 1] = g end
    out[#out + 1] = { set = setnode, guards = dedupe_guards(final) }
end

-- 解一次不等式 c1*x + c0 (rel) 0：按 c1 符号分支，c1=0 时退化为常数
-- @param ctx 求解上下文
-- @param c1 一次项系数节点
-- @param c0 常数项节点
-- @param closed 是否含等号（>= / <=）
-- @param guards 上层已带条件列表
-- @param out 输出分支列表（就地追加）
-- @return 无
local function solve_linear(ctx, c1, c0, closed, guards, out)
    local cases = sign_cases(ctx, c1, 0)
    for _, sc in ipairs(cases) do
        local g = merge_guards(guards, sc.guards)
        if sc.sign == 0 then
            for _, s0 in ipairs(sign_cases(ctx, c0, 0)) do
                local g2 = merge_guards(g, s0.guards)
                if accepts(s0.sign, closed) then
                    emit(ctx, out, set_full(), g2)
                else
                    emit(ctx, out, set_empty(), g2)
                end
            end
        else
            local r = simplify_root(E.div(neg_simplify(c0), c1))
            if sc.sign > 0 then
                emit(ctx, out, set_ray_right(r, closed), g)
            else
                emit(ctx, out, set_ray_left(r, closed), g)
            end
        end
    end
end

-- 解二次不等式 c2*x^2 + c1*x + c0 (rel) 0：按 c2 符号与判别式符号分类
-- @param ctx 求解上下文
-- @param c2 二次项系数节点
-- @param c1 一次项系数节点
-- @param c0 常数项节点
-- @param closed 是否含等号
-- @param guards 上层已带条件列表
-- @param out 输出分支列表（就地追加）
-- @return 无
local function solve_quadratic(ctx, c2, c1, c0, closed, guards, out)
    local cases2 = sign_cases(ctx, c2, 0)
    for _, s2b in ipairs(cases2) do
        local g2 = merge_guards(guards, s2b.guards)
        local s2 = s2b.sign
        if s2 == 0 then
            solve_linear(ctx, c1, c0, closed, g2, out)
        else
            local D = E.simplify(E.sub(E.mul(c1, c1), E.mul(FOUR, E.mul(c2, c0))))
            local dbranches = discriminant_branches(ctx, D, 0)
            for _, db in ipairs(dbranches) do
                local gD = merge_guards(g2, db.guards)
                local sD = db.sign
                -- 判别式为负：二次式恒与 c2 同号，解集只能是整轴或空集
                if sD < 0 then
                    if accepts(s2, closed) then
                        emit(ctx, out, set_full(), gD)
                    else
                        emit(ctx, out, set_empty(), gD)
                    end
                elseif sD == 0 then
                    local r0 = simplify_root(E.div(neg_simplify(c1), E.mul(TWO, c2)))
                    if s2 > 0 then
                        if closed then
                            emit(ctx, out, set_full(), gD)
                        else
                            emit(ctx, out, set_outside(r0, r0, false), gD)
                        end
                    else
                        if closed then
                            emit(ctx, out, set_point(r0), gD)
                        else
                            emit(ctx, out, set_empty(), gD)
                        end
                    end
                else
                    local sq = db.sqrt
                    local two_c2 = E.mul(TWO, c2)
                    local negc1 = neg_simplify(c1)
                    local rA = simplify_root(E.div(E.sub(negc1, sq), two_c2))
                    local rB = simplify_root(E.div(E.add(negc1, sq), two_c2))
                    local lo, hi
                    if s2 > 0 then
                        lo, hi = rA, rB
                    else
                        lo, hi = rB, rA
                    end
                    if s2 > 0 then
                        emit(ctx, out, set_outside(lo, hi, closed), gD)
                    else
                        emit(ctx, out, set_between(lo, hi, closed, closed), gD)
                    end
                end
            end
        end
    end
end

-- 解二项式 F = c*x^n + d（c,d 为参数表达式）与 0 的比较
-- @param ctx 求解上下文
-- @param n 次数（>= 1）
-- @param c 首项系数节点
-- @param d 常数项节点
-- @param closed 是否含等号
-- @param guards 上层已带条件列表
-- @param out 输出分支列表（就地追加）
-- @return 无
local function solve_binomial(ctx, n, c, d, closed, guards, out)
    local odd = (n % 2 == 1)
    -- 奇次幂在实数上单调，偶次幂需按 |x| 的奇偶性分情况
    -- 构造正的 n 次根（pos_expr -> 化简后的幂节点）
    local function nroot(pos_expr)
        return E.simplify(E.pow(pos_expr, E.rat(1, n)))
    end
    local c_cases = sign_cases(ctx, c, 0)
    for _, sc in ipairs(c_cases) do
        local gs = merge_guards(guards, sc.guards)
        local sign_c = sc.sign
        local d_cases = sign_cases(ctx, d, 0)
        for _, sd in ipairs(d_cases) do
            local g = merge_guards(gs, sd.guards)
            local sign_d = sd.sign
            if sign_c == 0 then
                if accepts(sign_d, closed) then
                    emit(ctx, out, set_full(), g)
                else
                    emit(ctx, out, set_empty(), g)
                end
            elseif sign_c > 0 then
                if sign_d == 0 then
                    if odd then
                        emit(ctx, out, set_ray_right(ZERO, closed), g)
                    else
                        if closed then
                            emit(ctx, out, set_full(), g)
                        else
                            emit(ctx, out, set_outside(ZERO, ZERO, false), g)
                        end
                    end
                elseif sign_d > 0 then
                    if odd then
                        local r = E.simplify(E.neg(nroot(E.div(d, c))))
                        emit(ctx, out, set_ray_right(r, closed), g)
                    else
                        emit(ctx, out, set_full(), g)
                    end
                else
                    local r = nroot(E.div(E.neg(d), c))
                    if odd then
                        emit(ctx, out, set_ray_right(r, closed), g)
                    else
                        emit(ctx, out, set_outside(E.neg(r), r, closed), g)
                    end
                end
            else
                local cpos = E.neg(c)
                if sign_d == 0 then
                    if odd then
                        emit(ctx, out, set_ray_left(ZERO, closed), g)
                    else
                        if closed then
                            emit(ctx, out, set_point(ZERO), g)
                        else
                            emit(ctx, out, set_empty(), g)
                        end
                    end
                elseif sign_d > 0 then
                    local r = nroot(E.div(d, cpos))
                    if odd then
                        emit(ctx, out, set_ray_left(r, closed), g)
                    else
                        emit(ctx, out, set_between(E.neg(r), r, closed, closed), g)
                    end
                else
                    if odd then
                        local r = E.simplify(E.neg(nroot(E.div(E.neg(d), cpos))))
                        emit(ctx, out, set_ray_left(r, closed), g)
                    else
                        emit(ctx, out, set_empty(), g)
                    end
                end
            end
        end
    end
end

------------------------------------------------------------------------------
-- 纯无参数时委托 solve.inequality
------------------------------------------------------------------------------

-- 不含参数时委托 solve.inequality 求解
-- @param ctx 求解上下文
-- @param F 表达式节点
-- @param op 关系运算符字符串（">" 等）
-- @param out 输出分支列表（就地追加）
-- @return 布尔，true 表示委托成功
local function solve_plain(ctx, F, op, out)
    local ok, res = pcall(S.inequality, F, ctx.vname, op)
    if ok and res and res.k == "interval_union" then
        emit(ctx, out, res, {})
        return true
    end
    return false
end

------------------------------------------------------------------------------
-- 输出组装
------------------------------------------------------------------------------

-- 构造未求值节点 parametric_inequality_unevaluated(EXPR, sym(VAR), sym(RELKEY), parameters(...))
-- @param expr_node 原始表达式节点
-- @param vname 主变量名
-- @param relkey 规范化关系键（gt|ge|lt|le）
-- @param param_names 参数名数组
-- @return call 节点
local function build_unevaluated(expr_node, vname, relkey, param_names)
    local syms = {}
    for _, p in ipairs(param_names) do
        syms[#syms + 1] = E.sym(p)
    end
    local params_call = E.call("parameters", table.unpack(syms))
    return E.call("parametric_inequality_unevaluated", expr_node, E.sym(vname),
        E.sym(relkey), params_call)
end

------------------------------------------------------------------------------
-- 扩展: 区间集合规范化 / 有理分式 / 绝对值
------------------------------------------------------------------------------

-- 规范化 interval_union: 去掉空区间与重复项, 合并可拼接区间 (保持顺序)
-- @param setnode 集合节点
-- @return 规范化后的集合节点
local function normalize_union(setnode)
    if setnode.k ~= "interval_union" then return setnode end
    local items = {}
    for _, iv in ipairs(setnode.items) do
        if iv.k == "interval" then
            local empty = false
            if E.equals(iv.lo, iv.hi) and not (iv.lo_c and iv.hi_c) then empty = true end
            -- 端点相等但不同时闭合，或数值端点左大右小时，该区间为空
            if iv.lo.k == "num" and iv.hi.k == "num" and not (iv.lo_c and iv.hi_c) then
                if R.cmp(iv.lo.r, iv.hi.r) >= 0 then empty = true end
            end
            if not empty then items[#items + 1] = iv end
        end
    end
    -- 去重
    local seen, uniq = {}, {}
    for _, iv in ipairs(items) do
        local k = E.key(iv)
        if not seen[k] then seen[k] = true; uniq[#uniq + 1] = iv end
    end
    -- 合并可拼接 (hi_i == lo_j 且共享端点闭合)
    local changed = true
    while changed do
        changed = false
        for i = 1, #uniq do
            for j = 1, #uniq do
                if i ~= j then
                    local a, b = uniq[i], uniq[j]
                    if E.equals(a.hi, b.lo) and (a.hi_c or b.lo_c) then
                        local merged = E.interval(a.lo, b.hi, a.lo_c, b.hi_c)
                        uniq[i] = merged
                        table.remove(uniq, j)
                        changed = true
                        break
                    end
                end
            end
            if changed then break end
        end
    end
    return E.interval_union(uniq)
end

-- 关于 x 的有理函数提取: 返回分子/分母多项式系数数组 (系数为参数表达式) 或 nil
-- @param ctx 求解上下文
-- @param F 表达式节点
-- @return 分子系数数组, 分母系数数组；无法处理时返回 nil
local function extract_rat(ctx, F)
    local X = ctx.vname
    local ONE_N = E.num(1)
    local ZERO_N = E.num(0)
    -- 系数数组逐项相加（a, b -> 新数组）
    local function arr_add(a, b)
        local n = math.max(#a, #b)
        local r = {}
        for i = 1, n do
            local x = a[i] or ZERO_N
            local y = b[i] or ZERO_N
            r[i] = E.add(x, y)
        end
        return r
    end
    -- 系数数组卷积相乘（a, b -> 新数组；结果超过 16 项返回 nil）
    local function arr_mul(a, b)
        local r = {}
        for i = 1, #a do
            if not is_zero_node(a[i]) then
                for j = 1, #b do
                    if not is_zero_node(b[j]) then
                        local t = E.mul(a[i], b[j])
                        local idx = i + j - 1
                        r[idx] = r[idx] and E.add(r[idx], t) or t
                    end
                end
            end
        end
        if next(r) == nil then return { ZERO_N } end
        for i = 1, #a + #b - 1 do
            if r[i] == nil then r[i] = ZERO_N end
        end
        if #r > 16 then return nil end
        return r
    end
    -- 系数数组快速幂（a, n -> 新数组；溢出返回 nil）
    local function arr_pow(a, n)
        local res = { E.num(1) }
        local base = a
        local k = n
        while k > 0 do
            if k % 2 == 1 then res = arr_mul(res, base); if not res then return nil end end
            k = k // 2
            if k > 0 then base = arr_mul(base, base); if not base then return nil end end
        end
        return res
    end
    -- 递归把节点写成 P/Q 形式（node -> 分子系数数组, 分母系数数组 或 nil）
    local function go(node)
        local k = node.k
        if not dep(ctx, node, X) then
            if k == "num" or k == "float" or k == "sym" or k == "call" or k == "mul" or k == "pow" or k == "add" then
                return { node }, { E.num(1) }
            end
            return { node }, { E.num(1) }
        end
        if k == "sym" then
            return { E.num(0), E.num(1) }, { E.num(1) }
        elseif k == "add" then
            -- 通分求和：P1/Q1 + P2/Q2 = (P1*Q2 + P2*Q1) / (Q1*Q2)
            local Pn, Qd = { E.num(0) }, { E.num(1) }
            for _, t in ipairs(node.args) do
                local tp, tq = go(t)
                if not tp then return nil end
                Pn = arr_mul(Pn, tq)
                if not Pn then return nil end
                local tpq = arr_mul(tp, Qd)
                if not tpq then return nil end
                Pn = arr_add(Pn, tpq)
                Qd = arr_mul(Qd, tq)
                if not Qd then return nil end
            end
            return Pn, Qd
        elseif k == "mul" then
            -- 乘积直接分子乘分子、分母乘分母
            local Pn, Qd = { E.num(1) }, { E.num(1) }
            for _, f in ipairs(node.args) do
                local fp, fq = go(f)
                if not fp then return nil end
                Pn = arr_mul(Pn, fp); Qd = arr_mul(Qd, fq)
                if not Pn or not Qd then return nil end
            end
            return Pn, Qd
        elseif k == "pow" then
            local ex = node.e
            if ex.k == "num" and R.is_int(ex.r) then
                local n = N.I.to_int(R.num(ex.r))
                if not n or n > 8 or n < -8 then return nil end
                local bp, bq = go(node.b)
                if not bp then return nil end
                if n >= 0 then
                    local rp = arr_pow(bp, n); local rq = arr_pow(bq, n)
                    if not rp or not rq then return nil end
                    return rp, rq
                else
                    local rp = arr_pow(bq, -n); local rq = arr_pow(bp, -n)
                -- 负指数取倒数：分子分母互换
                    if not rp or not rq then return nil end
                    return rp, rq
                end
            end
            return nil
        end
        return nil
    end
    local Pn, Qd = go(F)
    if not Pn or not Qd then return nil end
    -- 去掉系数数组末尾的零项（arr -> 裁剪后的数组）
    local function trim(arr)
        local d = #arr
        while d > 1 and is_zero_node(arr[d]) do arr[d] = nil; d = d - 1 end
        return arr
    end
    return trim(Pn), trim(Qd)
end

-- 由系数数组重建多项式节点（cs: 系数数组，X: 变量节点 -> 表达式节点）
local function poly_node_from_coeffs(cs, X)
    local terms = {}
    for i = 1, #cs do
        local c = cs[i]
        if not is_zero_node(c) then
            local p = (i == 1) and E.num(1) or E.pow(X, E.num(i - 1))
            terms[#terms + 1] = E.mul(c, p)
        end
    end
    if #terms == 0 then return E.num(0) end
    return E.simplify(E.add(terms))
end

-- 分支集合加入额外条件 (并化简)
-- @param cases_res interval_cases 节点
-- @param extra 额外条件列表（可为 nil）
-- @return 新的 interval_cases 节点；全部分支矛盾时返回 nil
local function add_guards_cases(cases_res, extra)
    if not extra or #extra == 0 then return cases_res end
    local out = {}
    for _, b in ipairs(cases_res.args) do
        local setnode = b.args[1]
        local guards = {}
        for i = 2, #b.args do guards[#guards + 1] = b.args[i] end
        local merged = merge_guards(guards, extra)
        local pr = prune_guards(merged)
        if pr then
            local args = { setnode }
            for _, g in ipairs(pr) do args[#args + 1] = g end
            out[#out + 1] = E.call("case", table.unpack(args))
        end
    end
    if #out == 0 then return nil end
    return E.call("interval_cases", table.unpack(out))
end

-- 闭区间端点剔除分母零点 (仅 Q 为 x 的一次式时可用)
-- @param cases_res interval_cases 节点
-- @param Qc 分母系数数组
-- @param X 主变量节点
-- @return 处理后的 interval_cases 节点
local function exclude_den_roots(cases_res, Qc, X)
    local q1 = Qc[2] or E.num(0)
    local q0 = Qc[1] or E.num(0)
    if is_zero_node(q1) then return cases_res end
    local r = E.simplify(E.div(E.neg(q0), q1))
    local Qnode = poly_node_from_coeffs(Qc, X)
    -- 判断端点 ep 是否为分母零点（ep -> 布尔）
    local function is_root(ep)
        if ep.k == "inf" then return false end
        if E.equals(ep, r) then return true end
        local ok, sub = pcall(E.subs, Qnode, X, ep)
        if ok then
            local v = E.simplify(sub)
            if v.k == "num" and R.is_zero(v.r) then return true end
        end
        return false
    end
    -- 从单个解集中挖去分母零点（setnode -> 新集合节点）
    local function fix_set(setnode)
        if setnode.k ~= "interval_union" then return setnode end
        local items = {}
        for _, iv in ipairs(setnode.items) do
            local lo_c, hi_c = iv.lo_c, iv.hi_c
            local lo, hi = iv.lo, iv.hi
            local lo_inf = (lo.k == "inf")
            local hi_inf = (hi.k == "inf")
            if is_root(lo) then lo_c = false end
            if is_root(hi) then hi_c = false end
            if (not lo_inf) and (not hi_inf) and lo_inf == false and hi_inf == false
                and lo.k ~= "inf" and hi.k ~= "inf" and lo_inf == hi_inf then
                -- 若根 r 落在整个实轴上 (整轴 -> 挖去 r 分成两支)
            end
            if (lo.k == "inf" and lo.s < 0) and (hi.k == "inf" and hi.s > 0) then
                -- 整轴: 挖去 r
                items[#items + 1] = E.interval(lo, r, false, false)
                items[#items + 1] = E.interval(r, hi, false, false)
            else
                local empty = false
                if E.equals(lo, hi) and not (lo_c and hi_c) then empty = true end
                if lo.k == "num" and hi.k == "num" and not (lo_c and hi_c) then
                    if R.cmp(lo.r, hi.r) >= 0 then empty = true end
                end
                if not empty then
                    items[#items + 1] = E.interval(lo, hi, lo_c, hi_c)
                end
            end
        end
        return E.interval_union(items)
    end
    local out = {}
    for _, b in ipairs(cases_res.args) do
        local args = { fix_set(b.args[1]) }
        for i = 2, #b.args do args[#args + 1] = b.args[i] end
        out[#out + 1] = E.call("case", table.unpack(args))
    end
    return E.call("interval_cases", table.unpack(out))
end

-- 分解唯一的 |g| 项 (系数 c 与 x 无关, 可为数值或参数表达式; g 关于 x 线性); 返回 cnode, g, Rnode, gc 或 nil
-- @param ctx 求解上下文
-- @param F 表达式节点
-- @return 系数节点 c、绝对值内部表达式 g、余项 Rnode、g 的系数数组 gc；不匹配时返回 nil
local function abs_decompose(ctx, F)
    local X = ctx.vname
    local terms = (F.k == "add") and F.args or { F }
    local absitem = nil
    local Rparts = {}
    for _, t in ipairs(terms) do
        local cnode, g = nil, nil
        if t.k == "call" and t.name == "abs" and #t.args == 1 and dep(ctx, t.args[1], X) then
            cnode = E.num(1); g = t.args[1]
        elseif t.k == "mul" then
            local cc = {}
            local gg = nil
            local ok = true
            for _, f in ipairs(t.args) do
                if f.k == "call" and f.name == "abs" and #f.args == 1 and dep(ctx, f.args[1], X) then
                    if gg then ok = false; break end
                    gg = f.args[1]
                elseif dep(ctx, f, X) then
                    ok = false; break
                else
                    cc[#cc + 1] = f
                end
            end
            if ok and gg then cnode = E.mul(cc); g = gg end
        end
        if cnode and g then
            if absitem then return nil end
            absitem = { c = cnode, g = g }
        else
            if dep(ctx, t, X) then return nil end
            Rparts[#Rparts + 1] = t
        end
    end
    if not absitem then return nil end
    -- g 必须关于 x 一次 (系数可为参数)
    local gc = extract_coeffs(ctx, absitem.g)
    if not gc or #gc ~= 2 then return nil end
    return absitem.c, absitem.g, E.add(Rparts), gc
end

------------------------------------------------------------------------------
-- 扩展: 多重/嵌套绝对值、根式、简单超越不等式
------------------------------------------------------------------------------

local PI_NODE = E.sym("pi")

-- 数值节点直接取符号（n -> 1 / -1 / 0；非数值返回 nil）
local function node_simple_sign(n)
    if n.k == "num" then return rat_sign(n.r) end
    if n.k == "float" then
        if n.v > 0 then return 1 elseif n.v < 0 then return -1 else return 0 end
    end
    return nil
end

-- 深度优先查找满足 pred 的节点
-- @param node 根节点
-- @param pred 节点谓词函数
-- @return 布尔
local function has_call_or_pow(node, pred)
    local found = false
    -- 递归扫描子节点，命中 pred 时置 found（n -> 无）
    local function scan(n)
        if found then return end
        if type(n) ~= "table" or n.k == nil then return end
        if pred(n) then found = true; return end
        if n.k == "pow" then
            scan(n.b); scan(n.e)
        elseif n.k == "rel" then
            scan(n.lhs); scan(n.rhs)
        else
            for _, c in ipairs(Nd.children(n)) do scan(c) end
        end
    end
    scan(node)
    return found
end

-- 识别根式节点：sqrt(u) 或 u^(1/2)（n -> 被开方节点；否则 nil）
local function is_sqrt_node(n)
    if n.k == "call" and n.name == "sqrt" and n.args and #n.args == 1 then
        return n.args[1]
    end
    if n.k == "pow" and n.e and n.e.k == "num" and R.cmp(n.e.r, R.rat(1, 2)) == 0 then
        return n.b
    end
    return nil
end

-- 判断表达式是否含根式节点（node -> 布尔）
local function has_sqrt_node(node)
    return has_call_or_pow(node, function(n) return is_sqrt_node(n) ~= nil end)
end

-- 生成条件列表的缓存键（guards -> 用 "|" 拼接的字符串）
local function branch_key(guards)
    local parts = {}
    for i = 1, #guards do parts[i] = E.key(guards[i]) end
    return table.concat(parts, "|")
end

-- 规范化集合节点（s -> 规范化后的节点）
local function norm_set(s)
    if s.k == "interval_union" then return normalize_union(s) end
    return s
end

-- 合并 guards 相同的分支 (集合取并)
-- @param branches 分支列表 { { set = 集合节点, guards = 条件列表 } }
-- @return 合并后的分支列表
local function group_branches(branches)
    local order, map = {}, {}
    for _, b in ipairs(branches) do
        local key = branch_key(b.guards)
        local e = map[key]
        if e == nil then
            e = { guards = b.guards, items = {}, special = nil, has_set = false }
            map[key] = e
            order[#order + 1] = e
        end
        -- interval_union 的区间汇总后统一规范化；其余集合类型（如 periodic_union）原样保留
        if b.set.k == "interval_union" then
            e.has_set = true
            for _, iv in ipairs(b.set.items) do e.items[#e.items + 1] = iv end
        else
            if e.special == nil then e.special = {} end
            e.special[#e.special + 1] = b.set
        end
    end
    local out = {}
    for _, e in ipairs(order) do
        if e.has_set then
            out[#out + 1] = { set = normalize_union(E.interval_union(e.items)), guards = e.guards }
        end
        if e.special then
            for _, sp in ipairs(e.special) do
                out[#out + 1] = { set = sp, guards = e.guards }
            end
        end
    end
    return out
end

-- 化简并去重条件（guards -> 条件列表；矛盾返回 nil）
local function prune_dedupe(guards)
    if guards == nil then return nil end
    return prune_guards(guards)
end

-- 对表达式做符号分支，逐个调用 fn 回调
-- @param ctx 求解上下文
-- @param expr 表达式节点
-- @param guards 已有条件列表
-- @param fn 回调 fn(sign, guards)
-- @return 无
local function branch_sign_cases(ctx, expr, guards, fn)
    expr = E.simplify(expr)
    local s0 = node_simple_sign(expr)
    if s0 ~= nil then
        local gs = prune_dedupe(guards)
        if gs then fn(s0, gs) end
        return
    end
    local sc = sign_cases(ctx, expr, 0)
    for _, c in ipairs(sc) do
        local gs = prune_dedupe(merge_guards(guards, c.guards))
        if gs then fn(c.sign, gs) end
    end
end

local INF_NODE = nil
-- 判断节点是否为无穷（n -> 布尔）
local function is_inf_node(n)
    return type(n) == "table" and n.k == "inf"
end

-- 按参数条件比较两个端点 a、b 的大小，逐个调用 fn 回调
-- @param ctx 求解上下文
-- @param a 端点节点
-- @param b 端点节点
-- @param guards 已有条件列表
-- @param fn 回调 fn(a-b 的符号, guards)
-- @return 无
local function branch_endpoint_cmp(ctx, a, b, guards, fn)
    -- fn(sign of a-b)
    if E.equals(a, b) then
        local gs = prune_dedupe(guards)
        if gs then fn(0, gs) end
        return
    end
    if is_inf_node(a) or is_inf_node(b) then
        local sgn
        if is_inf_node(a) and is_inf_node(b) then
            if a.s == b.s then sgn = 0 elseif a.s < b.s then sgn = -1 else sgn = 1 end
        elseif is_inf_node(a) then
            sgn = (a.s > 0) and 1 or -1
        else
            sgn = (b.s > 0) and -1 or 1
        end
        local gs = prune_dedupe(guards)
        if gs then fn(sgn, gs) end
        return
    end
    branch_sign_cases(ctx, E.sub(a, b), guards, fn)
end

-- 两个 interval_union 分支的交集 (端点比较按参数符号分支)
-- @param ctx 求解上下文
-- @param setA 集合节点 A
-- @param setB 集合节点 B
-- @param base_guards 公共条件列表
-- @return 分支列表；入参不是 interval_union 时返回 nil
local function intersect_sets(ctx, setA, setB, base_guards)
    if setA.k ~= "interval_union" or setB.k ~= "interval_union" then
        return nil
    end
    if #setA.items == 0 or #setB.items == 0 then
        return { { set = set_empty(), guards = base_guards } }
    end
    local res = {}
    for _, iv1 in ipairs(setA.items) do
        for _, iv2 in ipairs(setB.items) do
            -- 交集下界取两区间下界的较大者，相等时闭性取与
            branch_endpoint_cmp(ctx, iv1.lo, iv2.lo, base_guards, function(slo, g1)
                local lo, lc
                if slo > 0 then lo, lc = iv1.lo, iv1.lo_c
                elseif slo < 0 then lo, lc = iv2.lo, iv2.lo_c
                else lo, lc = iv1.lo, (iv1.lo_c and iv2.lo_c) end
                -- 交集上界取两区间上界的较小者，相等时闭性取与
                branch_endpoint_cmp(ctx, iv1.hi, iv2.hi, g1, function(shi, g2)
                    local hi, hc
                    if shi < 0 then hi, hc = iv1.hi, iv1.hi_c
                    elseif shi > 0 then hi, hc = iv2.hi, iv2.hi_c
                    else hi, hc = iv1.hi, (iv1.hi_c and iv2.hi_c) end
                    -- 下界大于上界（或端点重合但不同时闭合）时交集为空
                    branch_endpoint_cmp(ctx, lo, hi, g2, function(sc, g3)
                        if sc < 0 then
                            res[#res + 1] = { set = E.interval_union({ E.interval(lo, hi, lc, hc) }), guards = g3 }
                        elseif sc == 0 and lc and hc then
                            res[#res + 1] = { set = E.interval_union({ E.interval(lo, hi, true, true) }), guards = g3 }
                        else
                            res[#res + 1] = { set = E.interval_union({}), guards = g3 }
                        end
                    end)
                end)
            end)
        end
    end
    return group_branches(res)
end

-- 两个分支列表的交集（条件合并、解集求交）
-- @param ctx 求解上下文
-- @param A 分支列表 A
-- @param B 分支列表 B
-- @return 分支列表
local function intersect_lists(ctx, A, B)
    local res = {}
    for _, a in ipairs(A) do
        for _, b in ipairs(B) do
            local gs = prune_dedupe(merge_guards(a.guards, b.guards))
            if gs then
                local sub = intersect_sets(ctx, a.set, b.set, gs)
                if sub then
                    for _, s in ipairs(sub) do res[#res + 1] = s end
                end
            end
        end
    end
    return group_branches(res)
end

-- 两个分支列表的并集（按 guards 分组归并）
-- @param A 分支列表 A
-- @param B 分支列表 B
-- @return 分支列表
local function union_lists(A, B)
    local res = {}
    for _, b in ipairs(A) do res[#res + 1] = b end
    for _, b in ipairs(B) do res[#res + 1] = b end
    return group_branches(res)
end

-- 给分支列表中每个分支追加条件并化简
-- @param L 分支列表
-- @param extra 额外条件列表
-- @return 分支列表（矛盾分支被丢弃）
local function add_guards_lists(L, extra)
    local res = {}
    for _, b in ipairs(L) do
        local gs = prune_dedupe(merge_guards(b.guards, extra))
        if gs then res[#res + 1] = { set = b.set, guards = gs } end
    end
    return group_branches(res)
end

-- 构造整轴单分支（guards -> 分支列表）
local function full_branch_list(guards)
    return { { set = set_full(), guards = guards } }
end
-- 构造空集单分支（guards -> 分支列表）
local function empty_branch_list(guards)
    return { { set = set_empty(), guards = guards } }
end

-- 把 interval_cases 节点拆成分支列表（res -> 分支列表；结构不符返回 nil）
local function res_to_branches(res)
    if not (res and res.k == "call" and res.name == "interval_cases") then return nil end
    local out = {}
    for _, b in ipairs(res.args) do
        local gs = {}
        for i = 2, #b.args do gs[#gs + 1] = b.args[i] end
        out[#out + 1] = { set = b.args[1], guards = gs }
    end
    return out
end

-- 递归求解子表达式：调用 M.parametric_inequality 并拆成分支列表
-- @param ctx 求解上下文
-- @param Fnode 子表达式节点
-- @param relkey 关系键
-- @return 分支列表；递归失败返回 nil
local function run_sub(ctx, Fnode, relkey)
    local ok, rr = pcall(M.parametric_inequality, Fnode, ctx.vname, relkey, ctx.params)
    if not ok then return nil end
    return res_to_branches(rr)
end

-- 把分支列表逐个经 emit 写入 out（ctx, out, branches -> 无）
local function push_branches_to_out(ctx, out, branches)
    for _, b in ipairs(branches) do
        emit(ctx, out, b.set, b.guards)
    end
end

-- 判断符号: 返回 1/-1/0 由 node_simple_sign 或 sign_cases(无参数分支时)
-- @param ctx 求解上下文
-- @param expr 表达式节点
-- @param guards 已有条件列表
-- @param fn 回调 fn(sign, guards)
-- @return 无
local function branch_sign_only(ctx, expr, guards, fn)
    branch_sign_cases(ctx, expr, guards, fn)
end

------------------------------------------------------------------------------
-- 多重/嵌套绝对值
------------------------------------------------------------------------------

-- 分解顶层 |g| 项: 返回 item 列表 {c=, g=} 与余项 Rparts (不含 abs)，失败返回 nil
-- @param ctx 求解上下文
-- @param F 表达式节点
-- @param require_linear 为真时拒绝 g 内部再含 abs
-- @return item 列表、余项节点；不匹配时返回 nil
local function decompose_abs_terms(ctx, F, require_linear)
    local X = ctx.vname
    local terms = (F.k == "add") and F.args or { F }
    local items, Rparts = {}, {}
    for _, t in ipairs(terms) do
        local cnode, g = nil, nil
        if t.k == "call" and t.name == "abs" and #t.args == 1 then
            cnode = E.num(1); g = t.args[1]
        elseif t.k == "mul" then
            local cc, gg, ok = {}, nil, true
            for _, f in ipairs(t.args) do
                if f.k == "call" and f.name == "abs" and #f.args == 1 then
                    if gg then ok = false; break end
                    gg = f.args[1]
                elseif f.k == "call" and f.name == "abs" then
                    ok = false; break
                elseif not dep(ctx, f, X) then
                    cc[#cc + 1] = f
                else
                    -- 可能内部还含 abs，后面统一拒绝
                    if has_call_or_pow(f, function(n) return n.k == "call" and n.name == "abs" end) then
                        ok = false; break
                    end
                    ok = false; break
                end
            end
            if ok and gg then cnode = E.mul(cc); g = gg end
        end
        if cnode and g then
            if has_call_or_pow(g, function(n)
                return n.k == "call" and n.name == "abs"
            end) and require_linear then
                return nil
            end
            items[#items + 1] = { c = cnode, g = g }
        else
            if has_call_or_pow(t, function(n) return n.k == "call" and n.name == "abs" end) then
                return nil
            end
            Rparts[#Rparts + 1] = t
        end
    end
    if #items == 0 then return nil end
    local Rnode = (#Rparts == 0) and E.num(0) or E.add(Rparts)
    return items, Rnode
end

-- 多绝对值线性分段求解: F = Σ c_i |a_i x + b_i| + R(x) 与 0 比较
-- @param ctx 求解上下文
-- @param F 表达式节点
-- @param relkey 关系键（gt|ge|lt|le）
-- @return 分支列表；不适用或无法求解时返回 nil
local function solve_abs_piecewise(ctx, F, relkey)
    local X = ctx.vname
    local items, Rnode = decompose_abs_terms(ctx, F, true)
    if not items then return nil end
    if #items > 6 then return nil end
    for _, it in ipairs(items) do
        if dep(ctx, it.c, X) then return nil end
        -- g 必须为 x 的线性式 (系数可为参数)
        local gc = extract_coeffs(ctx, it.g)
        if not gc or #gc > 2 then return nil end
    end
    if dep(ctx, Rnode, X) then
        -- 余项允许依赖 x，但须能被递归求解(多项式)；这里仅拒绝含未知特殊函数
        if extract_coeffs(ctx, Rnode) == nil then return nil end
    end
    -- 状态: { guards, Rnode, modes = { {s=±1, c=, g=, a=, b=} } }
    local states = { { guards = {}, R = Rnode, modes = {}, ok = true } }
    for _, it in ipairs(items) do
        local gc = extract_coeffs(ctx, it.g)
        local newstates = {}
        if #gc == 1 then
            -- 常数 g: 按 g 的符号吸收 |g| = ±g
            for _, st in ipairs(states) do
                branch_sign_only(ctx, it.g, st.guards, function(sg, gs)
                    local Rnew = st.R
                    if sg > 0 then Rnew = E.add(Rnew, E.mul(it.c, it.g))
                    elseif sg < 0 then Rnew = E.add(Rnew, E.neg(E.mul(it.c, it.g))) end
                    local modes = {}
                    for i = 1, #st.modes do modes[i] = st.modes[i] end
                    newstates[#newstates + 1] = { guards = gs, R = Rnew, modes = modes }
                end)
            end
        else
            -- 线性 g = a*x + b
            local a, b = gc[2], gc[1]
            for _, st in ipairs(states) do
                branch_sign_only(ctx, a, st.guards, function(sa, gs)
                    if sa == 0 then
                        branch_sign_only(ctx, b, gs, function(sb, gs2)
                            local Rnew = st.R
                            if sb > 0 then Rnew = E.add(Rnew, E.mul(it.c, it.g))
                            elseif sb < 0 then Rnew = E.add(Rnew, E.neg(E.mul(it.c, it.g))) end
                            local modes = {}
                            for i = 1, #st.modes do modes[i] = st.modes[i] end
                            newstates[#newstates + 1] = { guards = gs2, R = Rnew, modes = modes }
                        end)
                    else
                        local modes = {}
                        for i = 1, #st.modes do modes[i] = st.modes[i] end
                        modes[#modes + 1] = {
                            c = it.c, g = it.g, a = a, b = b, sa = sa,
                            rroot = simplify_root(E.div(E.neg(b), a)),
                        }
                        newstates[#newstates + 1] = { guards = gs, R = st.R, modes = modes }
                    end
                end)
            end
        end
        states = newstates
        if #states == 0 then return nil end
        if #states > ctx.max_cells then return nil end
    end

    local all = {}
    for _, st in ipairs(states) do
        local k = #st.modes
        if k == 0 then
            local sub = run_sub(ctx, st.R, relkey)
            if not sub then return nil end
            local withg = add_guards_lists(sub, st.guards)
            for _, b in ipairs(withg) do all[#all + 1] = b end
        else
            local total = 1 << k
            for mask = 0, total - 1 do
                -- 枚举每个绝对值取正/取负的组合，并在对应的半轴上与解集求交
                -- H = R + Σ s_i c_i g_i
                local terms = { st.R }
                for i = 1, k do
                    local md = st.modes[i]
                    local s = ((mask >> (i - 1)) & 1 == 0) and 1 or -1
                    local term = E.mul(md.c, md.g)
                    if s < 0 then term = E.neg(term) end
                    terms[#terms + 1] = term
                end
                local H = E.simplify(E.add(terms))
                local sub = run_sub(ctx, H, relkey)
                if not sub then return nil end
                local withg = add_guards_lists(sub, st.guards)
                -- 与各区域射线取交
                for _, b in ipairs(withg) do
                    local cur = { b }
                    local okall = true
                    for i = 1, k do
                        local md = st.modes[i]
                        local s = ((mask >> (i - 1)) & 1 == 0) and 1 or -1
                        local sa = (s > 0) and md.sa or -md.sa
                        local iv
                        if sa > 0 then
                            iv = E.interval(md.rroot, INF_POS, true, false)
                        else
                            iv = E.interval(INF_NEG, md.rroot, false, true)
                        end
                        local ray = E.interval_union({ iv })
                        local nextl = intersect_lists(ctx, cur, { { set = ray, guards = {} } })
                        if #nextl == 0 then okall = false; break end
                        cur = nextl
                    end
                    if okall then
                        for _, c in ipairs(cur) do all[#all + 1] = c end
                    end
                end
            end
        end
    end
    if #all == 0 then return {} end
    return group_branches(all)
end

-- 一般单绝对值改写: c*|g| + R (R 与 x 无关, g 任意含 abs 的表达式)
-- @param ctx 求解上下文
-- @param F 表达式节点
-- @param relkey 关系键（gt|ge|lt|le）
-- @return 分支列表；不适用或无法求解时返回 nil
local function solve_single_abs_general(ctx, F, relkey)
    local X = ctx.vname
    local items, Rnode = decompose_abs_terms(ctx, F, false)
    if not items or #items ~= 1 then return nil end
    local c, g = items[1].c, items[1].g
    if dep(ctx, c, X) or dep(ctx, Rnode, X) then return nil end
    -- 仅处理非线性 g 或含 abs 的 g；线性 g 由旧路径处理
    local gc = extract_coeffs(ctx, g)
    if gc ~= nil and #gc <= 2 and not has_call_or_pow(g, function(n)
        return n.k == "call" and n.name == "abs"
    end) then
        return nil
    end
    local all = {}
    branch_sign_only(ctx, c, {}, function(sc, gs_c)
        if sc == 0 then
            local sub = run_sub(ctx, Rnode, relkey)
            if not sub then return end
            local l = add_guards_lists(sub, gs_c)
            for _, b in ipairs(l) do all[#all + 1] = b end
            return
        end
        local op = relkey
        local cpos = c
        if sc < 0 then
            op = (relkey == "gt") and "lt" or "le"
            -- c 为负时同除 c 需翻转不等号方向
            cpos = E.neg(c)
        end
        -- |g| op h, h = -R/cpos (x-independent)
        local h = E.simplify(E.div(E.neg(Rnode), c))
        branch_sign_only(ctx, h, gs_c, function(sh, gs_h)
            -- 把子分支追加到 all（list -> 无）
            local function add(list)
                for _, b in ipairs(list) do all[#all + 1] = b end
            end
            if sh > 0 then
                if op == "gt" or op == "ge" then
                    local rel = (op == "gt") and "gt" or "ge"
                    local A = run_sub(ctx, E.sub(g, h), rel)
                    if not A then return end
                    add(add_guards_lists(A, gs_h))
                    local B = run_sub(ctx, E.sub(E.neg(g), h), rel)
                    if not B then return end
                    add(add_guards_lists(B, gs_h))
                else
                    local rel = (op == "lt") and "gt" or "ge"
                    -- g < h => h - g > 0 ; g > -h => g + h > 0
                    local A = run_sub(ctx, E.sub(h, g), rel)
                    if not A then return end
                    local B = run_sub(ctx, E.add(g, h), rel)
                    if not B then return end
                    local inter = intersect_lists(ctx, add_guards_lists(A, gs_h), add_guards_lists(B, gs_h))
                    for _, b in ipairs(inter) do all[#all + 1] = b end
                end
            elseif sh < 0 then
                if op == "gt" or op == "ge" then
                    add(full_branch_list(gs_h))
                else
                    add(empty_branch_list(gs_h))
                end
            else
                if op == "gt" then
                    local A = run_sub(ctx, g, "gt")
                    if not A then return end
                    add(add_guards_lists(A, gs_h))
                    local B = run_sub(ctx, E.neg(g), "gt")
                    if not B then return end
                    add(add_guards_lists(B, gs_h))
                elseif op == "ge" then
                    add(full_branch_list(gs_h))
                elseif op == "lt" then
                    add(empty_branch_list(gs_h))
                else
                    -- g = 0 <=> -g^2 >= 0
                    local E2 = run_sub(ctx, E.neg(E.pow(g, E.num(2))), "ge")
                    if not E2 then return end
                    add(add_guards_lists(E2, gs_h))
                end
            end
        end)
    end)
    if #all == 0 then return {} end
    return group_branches(all)
end

------------------------------------------------------------------------------
-- 根式不等式
------------------------------------------------------------------------------

-- 提取单个根式项 c*sqrt(g) + R；失败返回 nil
-- @param ctx 求解上下文
-- @param F 表达式节点
-- @return 系数 c、被开方节点 g、余项 Rnode；不匹配时返回 nil
local function decompose_sqrt_terms(ctx, F)
    local X = ctx.vname
    local terms = (F.k == "add") and F.args or { F }
    local found = nil
    local Rparts = {}
    -- 统计子树中根式节点的个数（n -> 个数）
    local function count_sqrt(n)
        local cnt = 0
        -- 递归扫描，遇到根式节点计数后不再深入（m -> 无）
        local function scan(m)
            if type(m) ~= "table" or m.k == nil then return end
            if is_sqrt_node(m) then cnt = cnt + 1; return end
            if m.k == "pow" then scan(m.b); scan(m.e)
            else for _, c in ipairs(Nd.children(m)) do scan(c) end end
        end
        scan(n)
        return cnt
    end
    for _, t in ipairs(terms) do
        local cnt = count_sqrt(t)
        if cnt > 0 then
            if cnt ~= 1 or found then return nil end
            local cnode, g = nil, nil
            local base = is_sqrt_node(t)
            if base then
                cnode = E.num(1); g = base
            elseif t.k == "mul" then
                local cc = {}
                local ok = true
                for _, f in ipairs(t.args) do
                    local b = is_sqrt_node(f)
                    if b then g = b
                    elseif not dep(ctx, f, X) and count_sqrt(f) == 0 then cc[#cc + 1] = f
                    else ok = false; break end
                end
                if not ok or not g then return nil end
                cnode = E.mul(cc)
            else
                return nil
            end
            if dep(ctx, cnode, X) then return nil end
            found = { c = cnode, g = g }
        else
            Rparts[#Rparts + 1] = t
        end
    end
    if not found then return nil end
    local Rnode = (#Rparts == 0) and E.num(0) or E.add(Rparts)
    return found.c, found.g, Rnode
end

-- 求解 sqrt(g) op H（op: gt|ge|lt|le）
-- @param ctx 求解上下文
-- @param g 被开方节点
-- @param H 右端表达式节点
-- @param op 关系键（gt|ge|lt|le）
-- @param base_guards 上层已带条件列表
-- @return 分支列表；递归失败返回 nil
local function solve_sqrt_op(ctx, g, H, op, base_guards)
    -- 返回分支列表 (可能含额外参数条件)；op: gt|ge|lt|le, sqrt(g) op H
    local X = ctx.vname
    if not dep(ctx, g, X) then
        -- g 为参数: 定义域 g>=0 作为参数条件
        local gs = prune_dedupe(merge_guards(base_guards, { g_nonnegative(E.simplify(g)) }))
        if not gs then return {} end
        local sqrtg = E.simplify(E.sqrt(g))
        local Fnode, rel
        if op == "gt" then Fnode, rel = E.sub(sqrtg, H), "gt"
        elseif op == "ge" then Fnode, rel = E.sub(sqrtg, H), "ge"
        elseif op == "lt" then Fnode, rel = E.sub(H, sqrtg), "gt"
        else Fnode, rel = E.sub(H, sqrtg), "ge" end
        local sub = run_sub(ctx, Fnode, rel)
        if not sub then return nil end
        return add_guards_lists(sub, gs)
    end

    local D = run_sub(ctx, g, "ge") -- 定义域 g>=0
    if not D then return nil end
    D = add_guards_lists(D, base_guards)
    if #D == 0 then return {} end

    local Hdep = dep(ctx, H, X)
    if not Hdep then
        local all = {}
        -- H 与 x 无关：按 H 的符号把 sqrt(g) op H 归约到 g 与 H^2 的比较
        branch_sign_only(ctx, H, {}, function(sh, gsH)
            -- 把子分支叠加基础条件后追加到 all（list -> 无）
            local function add(list)
                if not list then return end
                local l = add_guards_lists(add_guards_lists(list, base_guards), gsH)
                for _, b in ipairs(l) do all[#all + 1] = b end
            end
            if op == "gt" or op == "ge" then
                if sh < 0 then
                    add(D)
                elseif sh == 0 then
                    if op == "gt" then
                        add(run_sub(ctx, g, "gt"))
                    else
                        add(D)
                    end
                else
                    local H2 = E.pow(H, E.num(2))
                    add(run_sub(ctx, E.sub(g, H2), (op == "gt") and "gt" or "ge"))
                end
            else
                if sh > 0 then
                    local H2 = E.pow(H, E.num(2))
                    local strict = (op == "lt")
                    local S = run_sub(ctx, E.sub(H2, g), strict and "gt" or "ge")
                    if S then
                        local SA = add_guards_lists(add_guards_lists(S, base_guards), gsH)
                        local inter = intersect_lists(ctx, D, SA)
                        for _, b in ipairs(inter) do all[#all + 1] = b end
                    end
                elseif sh == 0 then
                    if op == "le" then
                        add(run_sub(ctx, E.neg(E.pow(g, E.num(2))), "ge"))
                    else
                        add(empty_branch_list({}))
                    end
                else
                    add(empty_branch_list({}))
                end
            end
        end)
        return group_branches(all)
    end

    -- H 依赖 x: 划分 H>0, H=0, H<0 三个区域分别处理
    local S_gt = run_sub(ctx, H, "gt")       -- H>0
    local S_lt = run_sub(ctx, E.neg(H), "gt") -- H<0
    local S_eq = run_sub(ctx, E.neg(E.pow(H, E.num(2))), "ge") -- H=0
    if not S_gt or not S_lt or not S_eq then return nil end
    local all = {}
    -- 求两个分支列表的交集并追加到 all（A, B -> 无）
    local function add_inter(A, B)
        local AA = add_guards_lists(A, base_guards)
        local BB = add_guards_lists(B, base_guards)
        local inter = intersect_lists(ctx, AA, BB)
        for _, b in ipairs(inter) do all[#all + 1] = b end
    end
    if op == "gt" or op == "ge" then
        add_inter(D, S_lt)
        if op == "gt" then
            local Sg0 = run_sub(ctx, g, "gt")
            if Sg0 then add_inter(Sg0, S_eq) end
        else
            add_inter(D, S_eq)
        end
        local H2 = E.pow(H, E.num(2))
        local S1 = run_sub(ctx, E.sub(g, H2), (op == "gt") and "gt" or "ge")
        if S1 then add_inter(S1, S_gt) end
    else
        if op == "le" then
            local S0 = run_sub(ctx, E.neg(E.pow(g, E.num(2))), "ge")
            if S0 then add_inter(S0, S_eq) end
        end
        local H2 = E.pow(H, E.num(2))
        local S1 = run_sub(ctx, E.sub(H2, g), (op == "lt") and "gt" or "ge")
        if S1 then add_inter(S1, S_gt) end
    end
    return group_branches(all)
end

-- 求解含单个根式项 c*sqrt(g) + R 的不等式
-- @param ctx 求解上下文
-- @param F 表达式节点
-- @param relkey 关系键（gt|ge|lt|le）
-- @return 分支列表；不适用或无法求解时返回 nil
local function solve_sqrt_ineq(ctx, F, relkey)
    -- F 含根式; 仅处理单一根式项 c*sqrt(g)+R
    local c, g, Rnode = decompose_sqrt_terms(ctx, F)
    if not c then return nil end
    local all = {}
    branch_sign_only(ctx, c, {}, function(sc, gs_c)
        if sc == 0 then
            local sub = run_sub(ctx, Rnode, relkey)
            if not sub then return end
            local l = add_guards_lists(sub, gs_c)
            for _, b in ipairs(l) do all[#all + 1] = b end
            return
        end
        local op = relkey
        local cpos = c
        if sc < 0 then
            op = (relkey == "gt") and "lt" or "le"
            -- c 为负时同除 c 需翻转不等号方向
            cpos = E.neg(c)
        end
        -- sqrt(g) op H, H = -R/cpos
        local H = E.simplify(E.div(E.neg(Rnode), c))
        local res = solve_sqrt_op(ctx, g, H, op, gs_c)
        if res then
            for _, b in ipairs(res) do all[#all + 1] = b end
        end
    end)
    if #all == 0 then return {} end
    return group_branches(all)
end

------------------------------------------------------------------------------
-- 指数 / 对数不等式
------------------------------------------------------------------------------

-- 提取单个函数项 c*f(u) + R（R 与 x 无关）
-- @param ctx 求解上下文
-- @param F 表达式节点
-- @param fname 函数名（"exp" 或 "ln"）
-- @return 系数 c、函数自变量 u、余项 Rnode；不匹配时返回 nil
local function find_single_call_term(ctx, F, fname)
    local X = ctx.vname
    local terms = (F.k == "add") and F.args or { F }
    local found, Rparts = nil, {}
    -- 统计子树中名为 fname 的调用个数（n -> 个数）
    local function count_fn(n)
        local cnt = 0
        -- 递归扫描，遇到目标函数调用计数后不再深入（m -> 无）
        local function scan(m)
            if type(m) ~= "table" or m.k == nil then return end
            if m.k == "call" and m.name == fname then cnt = cnt + 1; return end
            if m.k == "pow" then scan(m.b); scan(m.e)
            else for _, c in ipairs(Nd.children(m)) do scan(c) end end
        end
        scan(n)
        return cnt
    end
    for _, t in ipairs(terms) do
        local cnt = count_fn(t)
        if cnt > 0 then
            if cnt ~= 1 or found then return nil end
            local cnode, u = nil, nil
            if t.k == "call" and t.name == fname and #t.args == 1 then
                cnode = E.num(1); u = t.args[1]
            elseif t.k == "mul" then
                local cc, ok = {}, true
                for _, f in ipairs(t.args) do
                    if f.k == "call" and f.name == fname and #f.args == 1 and u == nil then
                        u = f.args[1]
                    elseif not dep(ctx, f, X) and count_fn(f) == 0 then
                        cc[#cc + 1] = f
                    else
                        ok = false; break
                    end
                end
                if not ok or not u then return nil end
                cnode = E.mul(cc)
            else
                return nil
            end
            if dep(ctx, cnode, X) then return nil end
            found = { c = cnode, u = u }
        else
            Rparts[#Rparts + 1] = t
        end
    end
    if not found then return nil end
    -- 余项必须与 x 无关
    for _, t in ipairs(Rparts) do
        if dep(ctx, t, X) then return nil end
    end
    local Rnode = (#Rparts == 0) and E.num(0) or E.add(Rparts)
    return found.c, found.u, Rnode
end

-- 求解含单个 exp / ln 项的不等式
-- @param ctx 求解上下文
-- @param F 表达式节点
-- @param relkey 关系键（gt|ge|lt|le）
-- @return 分支列表；不适用或无法求解时返回 nil
local function solve_exp_ln(ctx, F, relkey)
    local X = ctx.vname
    local has_exp = has_call_or_pow(F, function(n) return n.k == "call" and n.name == "exp" end)
    local has_ln = has_call_or_pow(F, function(n) return n.k == "call" and n.name == "ln" end)
    if not (has_exp or has_ln) then return nil end
    if has_exp and has_ln then return nil end
    local fname = has_exp and "exp" or "ln"
    local c, u, Rnode = find_single_call_term(ctx, F, fname)
    if not c then return nil end
    -- u 需为 x 的线性式或常数
    local uc = extract_coeffs(ctx, u)
    if not uc or #uc > 2 then return nil end
    local all = {}
    branch_sign_only(ctx, c, {}, function(sc, gs_c)
        if sc == 0 then
            local sub = run_sub(ctx, Rnode, relkey)
            if not sub then return end
            local l = add_guards_lists(sub, gs_c)
            for _, b in ipairs(l) do all[#all + 1] = b end
            return
        end
        local op = relkey
        local cpos = c
        if sc < 0 then
            op = (relkey == "gt") and "lt" or "le"
            -- c 为负时同除 c 需翻转不等号方向
            cpos = E.neg(c)
        end
        local T = E.simplify(E.div(E.neg(Rnode), c))
        -- exp(u) op T：T<=0 时恒成立或恒不成立，T>0 时两边取 ln
        if fname == "exp" then
            branch_sign_only(ctx, T, gs_c, function(st, gs)
                -- 把子分支追加到 all（list -> 无）
                local function add(list)
                    for _, b in ipairs(list) do all[#all + 1] = b end
                end
                if op == "gt" or op == "ge" then
                    if st <= 0 then
                        add(full_branch_list(gs))
                    else
                        local lnT = E.simplify(E.call("ln", T))
                        local rel = (op == "gt") and "gt" or "ge"
                        local sub = run_sub(ctx, E.sub(u, lnT), rel)
                        if sub then add(add_guards_lists(sub, gs)) end
                    end
                else
                    if st <= 0 then
                        add(empty_branch_list(gs))
                    else
                        local lnT = E.simplify(E.call("ln", T))
                        local rel = (op == "lt") and "le" or "le"
                        -- exp(u) < T => u < lnT: use -(u-lnT) >0 / >=0
                        local strict = (op == "lt")
                        local sub = run_sub(ctx, E.sub(lnT, u), strict and "gt" or "ge")
                        if sub then add(add_guards_lists(sub, gs)) end
                    end
                end
            end)
        else
            -- ln(u) op T：按 ln 单调性化为 u 与 exp(T) 的比较，并补上定义域 u>0
            local expT = E.simplify(E.call("exp", T))
            -- 把子分支追加到 all（list -> 无）
            local function add(list)
                for _, b in ipairs(list) do all[#all + 1] = b end
            end
            if op == "gt" or op == "ge" then
                local rel = (op == "gt") and "gt" or "ge"
                local sub = run_sub(ctx, E.sub(u, expT), rel)
                if sub then add(add_guards_lists(sub, gs_c)) end
            else
                -- 0 < u <(=) expT
                local D = run_sub(ctx, u, "gt")
                local strict = (op == "lt")
                local S = run_sub(ctx, E.sub(expT, u), strict and "gt" or "ge")
                if D and S then
                    local inter = intersect_lists(ctx, add_guards_lists(D, gs_c), add_guards_lists(S, gs_c))
                    for _, b in ipairs(inter) do all[#all + 1] = b end
                end
            end
        end
    end)
    if #all == 0 then return {} end
    return group_branches(all)
end

------------------------------------------------------------------------------
-- 三角不等式 (周期族)
------------------------------------------------------------------------------

-- 构造周期解集节点 periodic_union（base_set, period -> call 节点）
local function periodic_union(base_set, period)
    return E.call("periodic_union", base_set, period)
end

-- 求解 A*sin(x) + B*cos(x) + C 与 0 比较的三角不等式，输出周期解集
-- @param ctx 求解上下文
-- @param F 表达式节点
-- @param relkey 关系键（gt|ge|lt|le）
-- @return 分支列表；不适用或无法求解时返回 nil
local function solve_trig(ctx, F, relkey)
    local X = ctx.vname
    local has_trig = has_call_or_pow(F, function(n)
        return n.k == "call" and (n.name == "sin" or n.name == "cos"
            or n.name == "tan" or n.name == "cot" or n.name == "sec" or n.name == "csc")
    end)
    if not has_trig then return nil end
    -- 拒绝含 tan 等以及角度非 x 的情形
    if has_call_or_pow(F, function(n)
        return n.k == "call" and (n.name == "tan" or n.name == "cot" or n.name == "sec" or n.name == "csc")
    end) then return nil end
    local terms = (F.k == "add") and F.args or { F }
    local A, B = ZERO, ZERO
    local Cparts = {}
    for _, t in ipairs(terms) do
        local is_sin, is_cos = false, false
        local coef = nil
        local a1 = nil
        if t.k == "call" and t.name == "sin" and #t.args == 1 then
            is_sin = true; coef = ONE; a1 = t.args[1]
        elseif t.k == "call" and t.name == "cos" and #t.args == 1 then
            is_cos = true; coef = ONE; a1 = t.args[1]
        elseif t.k == "mul" then
            local cc, ok, kind, aa = {}, true, nil, nil
            for _, f in ipairs(t.args) do
                if f.k == "call" and (f.name == "sin" or f.name == "cos") and #f.args == 1 then
                    if kind then ok = false; break end
                    kind = f.name; aa = f.args[1]
                elseif not dep(ctx, f, X) then
                    cc[#cc + 1] = f
                else
                    ok = false; break
                end
            end
            if ok and kind then
                a1 = aa; coef = E.mul(cc)
                is_sin = (kind == "sin"); is_cos = (kind == "cos")
            end
        end
        if (is_sin or is_cos) then
            local arg = E.simplify(a1)
            if not E.equals(arg, E.sym(X)) then return nil end
            if is_sin then A = E.add(A, coef) else B = E.add(B, coef) end
        else
            local cnt = has_call_or_pow(t, function(n)
                return n.k == "call" and (n.name == "sin" or n.name == "cos")
            end)
            if cnt then return nil end
            if dep(ctx, t, X) then return nil end
            Cparts[#Cparts + 1] = t
        end
    end
    A = E.simplify(A); B = E.simplify(B)
    local C = (#Cparts == 0) and ZERO or E.simplify(E.add(Cparts))
    local all = {}
    -- 按 A/B 的符号分支，仅用于确定 δ 退化情形与 A=B=0
    branch_sign_only(ctx, A, {}, function(sa, gs_a)
        branch_sign_only(ctx, B, gs_a, function(sb, gs_ab)
            if sa == 0 and sb == 0 then
                -- 退化为常数 C 与 0 比较
                branch_sign_only(ctx, C, gs_ab, function(sc, gs)
                    if accepts(sc, relkey == "ge") then
                        all[#all + 1] = { set = set_full(), guards = gs }
                    else
                        all[#all + 1] = { set = set_empty(), guards = gs }
                    end
                end)
                return
            end
            -- 合并为 Rmag*sin(x + delta)，delta 由 A、B 的符号与 atan2 决定
            local delta
            if sb == 0 then
                if sa > 0 then delta = ZERO else delta = PI_NODE end
            elseif sa == 0 then
                if sb > 0 then delta = E.div(PI_NODE, TWO) else delta = E.neg(E.div(PI_NODE, TWO)) end
            else
                delta = E.call("atan2", B, A)
            end
            local Rmag = E.simplify(E.sqrt(E.add(E.mul(A, A), E.mul(B, B))))
            local T = E.simplify(E.div(E.neg(C), Rmag))
            -- T = -C/Rmag；|T| 与 1 的大小关系决定解集为空、整轴、单点还是周期区间
            -- 判断 T 相对 ±1
            branch_sign_only(ctx, E.add(T, ONE), gs_ab, function(sp, gs_p)
                branch_sign_only(ctx, E.sub(ONE, T), gs_p, function(sm, gs_pm)
                    -- 把相位区间的端点左移 delta（node -> 化简后的节点）
                    local function shift(node)
                        if E.equals(delta, ZERO) then return E.simplify(node) end
                        return E.simplify(E.sub(node, delta))
                    end
                    -- 按分支情形追加周期解集分支（lo, hi: 端点，lc, hc: 闭性，full_flag / empty_flag: 整轴或空集）
                    local function add_periodic(lo, hi, lc, hc, full_flag, empty_flag)
                        if empty_flag then
                            all[#all + 1] = { set = set_empty(), guards = gs_pm }
                        elseif full_flag then
                            all[#all + 1] = { set = set_full(), guards = gs_pm }
                        else
                            local iv = E.interval(shift(lo), shift(hi), lc, hc)
                            local base = E.interval_union({ iv })
                            all[#all + 1] = { set = periodic_union(base, E.mul(TWO, PI_NODE)), guards = gs_pm }
                        end
                    end
                    if sm < 0 then
                        -- T > 1
                        add_periodic(nil, nil, false, false, false, true)
                    elseif sp < 0 then
                        -- T < -1
                        add_periodic(nil, nil, false, false, true, false)
                    elseif sp == 0 then
                        -- T = -1
                        if relkey == "gt" then
                            local lo = E.neg(E.div(PI_NODE, TWO))
                            local hi = E.div(E.mul(E.num(3), PI_NODE), TWO)
                            add_periodic(lo, hi, false, false, false, false)
                        else
                            add_periodic(nil, nil, false, false, true, false)
                        end
                    elseif sm == 0 then
                        -- T = 1
                        if relkey == "gt" then
                            add_periodic(nil, nil, false, false, false, true)
                        else
                            local pt = E.div(PI_NODE, TWO)
                            add_periodic(pt, pt, true, true, false, false)
                        end
                    else
                        -- |T| < 1
                        local alpha = E.simplify(E.call("asin", T))
                        local pb = E.sub(PI_NODE, alpha)
                        local lc = (relkey == "ge")
                        add_periodic(alpha, pb, lc, lc, false, false)
                    end
                end)
            end)
        end)
    end)
    if #all == 0 then return {} end
    return group_branches(all)
end

-- 求解含参数一元不等式：expr relation 0，关于 var 给出分参数的解集分支
-- @param expr 表达式字符串或节点；也接受关系节点（此时取 lhs - rhs）
-- @param var 主变量（字符串或 sym 节点）
-- @param relation 关系（"gt"|"ge"|"lt"|"le" 及别名）；expr 为关系节点时可省略
-- @param params 参数名列表（可省略；未列出的自由符号自动补入）
-- @return interval_cases 节点；无法处理时返回 parametric_inequality_unevaluated 节点
function M.parametric_inequality(expr, var, relation, params)
    -- 1. 输入规范化
    local expr_node = expr
    if type(expr) == "string" then
        expr_node = E.parse(expr)
    end
    if type(expr_node) ~= "table" or type(expr_node.k) ~= "string" then
        error("parametric_inequality: expr must be an expression string or node")
    end
    local vname = varname_of(var)
    if not vname then
        error("parametric_inequality: var must be a variable name or symbol node")
    end
    local relkey = nil
    if relation ~= nil then
        relkey = REL_TO_KEY[tostring(relation)]
        if not relkey then
            error("parametric_inequality: invalid relation '" .. tostring(relation) .. "'")
        end
    end
    if expr_node.k == "rel" then
        if expr_node.op ~= "<" and expr_node.op ~= "<=" and expr_node.op ~= ">"
            and expr_node.op ~= ">=" then
            return build_unevaluated(expr_node, vname, relkey or "gt", {})
        end
        relkey = relkey or REL_TO_KEY[expr_node.op]
    end
    if relkey == nil then
        error("parametric_inequality: relation is required (gt|ge|lt|le)")
    end
    local op = KEY_TO_OP[relkey]

    local F
    if expr_node.k == "rel" then
        F = E.sub(expr_node.lhs, expr_node.rhs)
    elseif expr_node.k == "logic" or expr_node.k == "bool" or expr_node.k == "vector"
        or expr_node.k == "matrix" or expr_node.k == "interval"
        or expr_node.k == "interval_union" or expr_node.k == "finite_set" then
        return build_unevaluated(expr_node, vname, relkey, {})
    else
        F = expr_node
    end

    -- 2. 参数表
    local param_names = {}
    local pseen = {}
    -- 登记参数名，过滤主变量与重复项（name -> 无）
    local function add_param(name)
        if type(name) ~= "string" or name == vname or pseen[name] then return end
        pseen[name] = true
        param_names[#param_names + 1] = name
    end
    if params ~= nil then
        if type(params) == "string" then
            add_param(params)
        elseif type(params) == "table" and params.k == "sym" then
            add_param(params.name)
        elseif type(params) == "table" then
            for _, item in ipairs(params) do
                if type(item) == "string" then
                    add_param(item)
                elseif type(item) == "table" and item.k == "sym" then
                    add_param(item.name)
                end
            end
        end
    end
    -- 自动补入表达式中未声明的自由符号
    local extra = {}
    for name in pairs(Nd.free_symbols(F)) do
        if name ~= vname and not pseen[name] and not CONST_SYMS[name] then
            extra[#extra + 1] = name
        end
    end
    table.sort(extra)
    for _, name in ipairs(extra) do add_param(name) end

    local pset = {}
    for _, name in ipairs(param_names) do pset[name] = true end

    local ctx = {
        vname = vname,
        params = param_names,
        pset = pset,
        free_memo = {},
        coeff_memo = {},
        max_depth = 6,
        max_cells = 48,
        base_guards = {},
        real_guards = {},
    }
    for _, name in ipairs(param_names) do
        ctx.real_guards[#ctx.real_guards + 1] = E.call("real", E.sym(name))
    end

    -- 3. 规范化：F < 0 / <= 0 转为 -F > 0 / >= 0
    F = E.simplify(F)
    if relkey == "lt" or relkey == "le" then
        F = E.simplify(E.neg(F))
        relkey = (relkey == "lt") and "gt" or "ge"
        op = KEY_TO_OP[relkey]
    end
    local closed = (relkey == "ge")

    -- 4. 定义域条件
    local seen_domain = {}
    collect_domain_guards(ctx, F, ctx.base_guards, seen_domain)

    local out = {}
    -- 把 out 组装为 interval_cases 节点（无参 -> interval_cases 节点）
    local function finish()
        local case_nodes = {}
        for _, b in ipairs(out) do
            local args = { normalize_union(b.set) }
            for _, g in ipairs(b.guards) do args[#args + 1] = g end
            case_nodes[#case_nodes + 1] = E.call("case", table.unpack(args))
        end
        return E.call("interval_cases", table.unpack(case_nodes))
    end
    -- 构造当前输入的未求值节点（无参 -> call 节点）
    local function unevaluated()
        return build_unevaluated(expr_node, vname, relkey, param_names)
    end

    -- 4.5 绝对值不等式: c*|g| + R 与 0 比较 (c 数值, g 线性, R 与 x 无关)
    do
        local has_abs = false
        -- 扫描表达式是否含 abs 调用（n -> 无）
        local function scan(n)
            if type(n) ~= "table" or n.k == nil then return end
            if n.k == "call" and n.name == "abs" then has_abs = true; return end
            for _, c in ipairs(Nd.children(n)) do scan(c) end
        end
        scan(F)
        if has_abs then
            local cabs, g, Rnode, gc_abs = abs_decompose(ctx, F)
            if cabs and not is_zero_node(cabs) then
                local solved_any = false
                local all_ok = true
                local allbranches = {}
                -- 追加单个 case 分支（setnode, guards -> 恒返回 true）
                local function mk(setnode, guards)
                    local merged = {}
                    for _, gd in ipairs(ctx.real_guards) do merged[#merged + 1] = gd end
                    for _, gd in ipairs(guards or {}) do merged[#merged + 1] = gd end
                    local pr = prune_guards(merged)
                    if not pr then return true end
                    local args = { setnode }
                    for _, gd in ipairs(pr) do args[#args + 1] = gd end
                    allbranches[#allbranches + 1] = E.call("case", table.unpack(args))
                    return true
                end
                -- 把子求解结果叠加条件后追加到 allbranches（rr, gs -> 布尔，失败为 false）
                local function addsub(rr, gs)
                    local rr2 = add_guards_cases(rr, gs)
                    if not rr2 then return false end
                    for _, bb in ipairs(rr2.args) do allbranches[#allbranches + 1] = bb end
                    return true
                end
                for _, cs in ipairs(sign_cases(ctx, cabs, 0)) do
                    local cgs = cs.guards
                    if cs.sign == 0 then
                        -- c = 0: 退化为 Rnode 与 0 比较 (与 x 无关)
                        local okr, rr = pcall(M.parametric_inequality, Rnode, vname, relkey, param_names)
                        if okr and rr and rr.name == "interval_cases" and addsub(rr, cgs) then
                            solved_any = true
                        else
                            all_ok = false
                        end
                    else
                        local mode = (cs.sign > 0) and "gt" or "lt"
                        local T = E.simplify(E.div(E.neg(Rnode), cabs))
                        for _, sc in ipairs(sign_cases(ctx, T, 0)) do
                            local gs = merge_guards(cgs, sc.guards)
                            local ok1 = true
                            if prune_guards(gs) == nil then
                                -- 与系数分支条件矛盾: 此 T 分支不存在, 直接跳过
                                ok1 = true
                            elseif mode == "gt" then
                                if sc.sign < 0 then
                                    -- |g| > T (T<0): 恒成立
                                    ok1 = mk(set_full(), gs)
                                elseif sc.sign == 0 then
                                    if closed then
                                        ok1 = mk(set_full(), gs)
                                    else
                                        local H = E.simplify(E.pow(g, E.num(2)))
                                        local okr, rr = pcall(M.parametric_inequality, H, vname, "gt", param_names)
                                        ok1 = okr and rr and rr.name == "interval_cases" and addsub(rr, gs) or false
                                    end
                                else
                                    local H = E.simplify(E.sub(E.pow(g, E.num(2)), E.pow(T, E.num(2))))
                                    local rel = closed and "ge" or "gt"
                                    local okr, rr = pcall(M.parametric_inequality, H, vname, rel, param_names)
                                    ok1 = okr and rr and rr.name == "interval_cases" and addsub(rr, gs) or false
                                end
                            else
                                -- |g| < T (closed 时为 <=)
                                if sc.sign < 0 then
                                    ok1 = mk(set_empty(), gs)
                                elseif sc.sign == 0 then
                                    if closed then
                                        -- g = 0 (线性)
                                        local gc = extract_coeffs(ctx, g)
                                        local c1, c0 = gc[2], gc[1]
                                        for _, s1 in ipairs(sign_cases(ctx, c1, 0)) do
                                            local gg = merge_guards(gs, s1.guards)
                                            local pr = prune_guards(gg)
                                            if pr then
                                                if s1.sign == 0 then
                                                    -- c1=0: g=c0 常数
                                                    for _, s0 in ipairs(sign_cases(ctx, c0, 0)) do
                                                        local g2 = merge_guards(pr, s0.guards)
                                                        local pr2 = prune_guards(g2)
                                                        if pr2 then
                                                            mk((s0.sign == 0) and set_full() or set_empty(), pr2)
                                                        end
                                                    end
                                                else
                                                    local root = simplify_root(E.div(neg_simplify(c0), c1))
                                                    mk(set_point(root), pr)
                                                end
                                            end
                                        end
                                    else
                                        ok1 = mk(set_empty(), gs)
                                    end
                                else
                                    local H = E.simplify(E.sub(E.pow(g, E.num(2)), E.pow(T, E.num(2))))
                                    local rel = closed and "le" or "lt"
                                    local okr, rr = pcall(M.parametric_inequality, H, vname, rel, param_names)
                                    ok1 = okr and rr and rr.name == "interval_cases" and addsub(rr, gs) or false
                                end
                            end
                            if ok1 then solved_any = true else all_ok = false end
                        end
                    end
                end
                if all_ok and solved_any and #allbranches > 0 then
                    local cases = E.call("interval_cases", table.unpack(allbranches))
                    -- 经 finish 规范化输出
                    for _, b in ipairs(cases.args) do
                        local setnode = b.args[1]
                        local guards = {}
                        for i = 2, #b.args do guards[#guards + 1] = b.args[i] end
                        out[#out + 1] = { set = setnode, guards = guards }
                    end
                    return finish()
                end
            end
            -- 含绝对值但未匹配: 继续尝试多项式 (会在 extract_coeffs 失败)
        end
    end

    -- 4.7 多重 / 嵌套绝对值、根式、简单超越函数
    do
        local has_abs = has_call_or_pow(F, function(n)
            return n.k == "call" and n.name == "abs"
        end)
        if has_abs then
            local br = solve_abs_piecewise(ctx, F, relkey)
            if br then
                push_branches_to_out(ctx, out, br)
                return finish()
            end
            br = solve_single_abs_general(ctx, F, relkey)
            if br then
                push_branches_to_out(ctx, out, br)
                return finish()
            end
        end
    end
    do
        if has_sqrt_node(F) then
            local br = solve_sqrt_ineq(ctx, F, relkey)
            if br then
                push_branches_to_out(ctx, out, br)
                return finish()
            end
        end
    end
    do
        local br = solve_exp_ln(ctx, F, relkey)
        if br then
            push_branches_to_out(ctx, out, br)
            return finish()
        end
    end
    do
        local br = solve_trig(ctx, F, relkey)
        if br then
            push_branches_to_out(ctx, out, br)
            return finish()
        end
    end

    -- 5. 提取关于 x 的多项式系数
    local coeffs = extract_coeffs(ctx, F)
    if not coeffs then
        -- 4.6 有理分式 (分母含 x): P/Q 与 0 比较 <=> P*Q 同号 (Q≠0)
        local Pr, Qr = extract_rat(ctx, F)
        if Pr and Qr and #Qr >= 2 then
            local closedQ = closed
            if (not closedQ) or #Qr == 2 then
                local Hc = {}
                for i = 1, #Pr + #Qr - 1 do Hc[i] = E.num(0) end
                for i = 1, #Pr do
                    if not is_zero_node(Pr[i]) then
                        for j = 1, #Qr do
                            if not is_zero_node(Qr[j]) then
                                local t = E.mul(Pr[i], Qr[j])
                                Hc[i + j - 1] = is_zero_node(Hc[i + j - 1]) and t or E.add(Hc[i + j - 1], t)
                            end
                        end
                    end
                end
                local Hnode = poly_node_from_coeffs(Hc, E.sym(vname))
                local okr, rr = pcall(M.parametric_inequality, Hnode, vname, relkey, param_names)
                if okr and rr and rr.name == "interval_cases" then
                    if closedQ then
                        rr = exclude_den_roots(rr, Qr, E.sym(vname))
                    end
                    for _, b in ipairs(rr.args) do
                        local setnode = b.args[1]
                        local guards = {}
                        for i = 2, #b.args do guards[#guards + 1] = b.args[i] end
                        out[#out + 1] = { set = setnode, guards = guards }
                    end
                    return finish()
                end
            end
        end
        if not dep_param(ctx, F) and solve_plain(ctx, F, op, out) then
            return finish()
        end
        return unevaluated()
    end

    -- 6. 按次数分派
    local deg = #coeffs - 1
    if deg == 0 then
        local c0 = coeffs[1]
        for _, s0 in ipairs(sign_cases(ctx, c0, 0)) do
            if accepts(s0.sign, closed) then
                emit(ctx, out, set_full(), s0.guards)
            else
                emit(ctx, out, set_empty(), s0.guards)
            end
        end
    elseif deg == 1 then
        solve_linear(ctx, coeffs[2], coeffs[1], closed, {}, out)
    elseif deg == 2 then
        solve_quadratic(ctx, coeffs[3], coeffs[2], coeffs[1], closed, {}, out)
    else
        local nz = {}
        for i = 1, deg + 1 do
            if not is_zero_node(coeffs[i]) then
                nz[#nz + 1] = i
            end
        end
        if #nz == 1 and nz[1] == deg + 1 then
            solve_binomial(ctx, deg, coeffs[deg + 1], ZERO, closed, {}, out)
        elseif #nz == 2 and nz[1] == 1 and nz[2] == deg + 1 then
            solve_binomial(ctx, deg, coeffs[deg + 1], coeffs[1], closed, {}, out)
        elseif not dep_param(ctx, F) and solve_plain(ctx, F, op, out) then
            -- 已委托
        else
            return unevaluated()
        end
    end

    return finish()
end

-- 暴露给测试的内部函数
M._internal = {
    sign_cases = sign_cases,
    prune_guards = prune_guards,
}

return M
