-- cas.polysys: 多项式系统、超越因式分解、代换多项式、交点重数
-- 主要导出：M.polynomial_system / M.groebner_basis / M.rur / M.parametric_system /
--           M.substitution_polynomial / M.factor_transcendental / M.intersection_multiplicity
--
-- ============================ 导出签名与返回形式 ============================
-- 所有输入/输出均为 AST 节点（除注明外）；变量参数可为字符串或符号节点。
-- 变量列表 vars 可为 Lua 数组 {"x","y"} / {E.sym("x"), E.sym("y")} 或 vector(...) 节点。
--
-- polynomial_system(eqs, vars, opts) -> 节点
--   eqs : vector(EQ1,EQ2,...) 节点、单个方程节点，或 Lua 数组；每个 EQ 为表达式节点（视为 EQ=0）、
--         rel("=",lhs,rhs) 节点，或可被 E.parse 解析的字符串（如 "x^2+y^2-1"、"x+y=1"）
--   vars: 变量名/符号列表，顺序即字典序消元顺序（先列出的变量更大）
--   opts: { domain = "real"|"complex" }（默认 "real"；也可直接传字符串），另支持：
--     method = "buchberger"|"f4"（或 gb_method 单独指定；简化 F4 批处理）,
--     selection = "sugar"|"normal"（pair 选择策略，默认 "sugar"）,
--     batch_size（F4 批大小，默认 16）,
--     max_pairs / pair_limit（默认 20000；S-对归约预算）,
--     max_basis / basis_limit（默认 400）, max_degree / degree_limit（默认 128）,
--     max_steps / nf_limit（默认 200000，约化步数）, stats（可选 Lua 表，写入统计）,
--     split = true 时先按因子拆解分支求解（默认仅在 GB 溢出/求解失败时自动回退尝试；false 禁用）,
--     representation = "rur" / method = "rur" 时对任意零维理想返回 call("rur", ...)（见下）；
--     representation = "parametric" / method = "parametric" / parametric = true 时正维返回
--       call("parametric_solution", { parameters(...), components(...), conditions(...) })（见下）；
--       非 shape 零维 RUR 仍可用（本原元线性型），正维无参数化时回退普通输出
--   返回（与参考 CLI 文本一致）：
--     有限非空解集: call("finite_solutions", { vector(v1,...), ... })
--     无解:         sym("no_solutions")
--     正维分支/含自由参数: call("solution_components", { [call("finite_solutions",{...}),] vector(...), ... })
--     不支持/未完成: sym("unsupported") 或 call("solution_components",{call("component_unresolved", vector(vars...))})
--   real 域先做“同号非负项之和”分裂（如 x^2+y^2=0 -> x=0,y=0）；complex 域不分裂。
--   有限解通过精确 Gröbner 基（Q 上 lex 序约化 GB：乘积/链准则 + sugar 优先级 + 无分数约化 + interreduce）
--   + shape 快速回代 / 消元回代求得；一元求根用 cas.solve，失败时回退 Durand-Kerner+Newton 数值求根。
--
-- groebner_basis(eqs, vars, opts) -> call("groebner_basis", {g1,...,gk}) 或 sym("unsupported")
--   同上输入；返回 lex 序约化 GB（整系数本原、字典序首项系数为正；升序按首项字典序）。
--   opts 支持上述 Gröbner 选项与 stats（pairs_generated / pairs_skipped_product /
--   pairs_skipped_chain / s_polys / basis_size / limit_hit / error / method）。
--
-- rur(eqs, vars, opts) -> 节点（有理单变量表示，RUR）
--   对任意零维理想返回
--     call("rur", { sym(t), vector(p1(t),...,pn(t)), P(t) })
--   其中 t 为参数（opts.parameter 可指定名称，默认 "t"；与变量冲突时自动取 t_1...），
--   P(t) 为首一消去多项式，xi = pi(t)，P 的每个根 t0 给出解 (p1(t0),...,pn(t0))，
--   且代数闭包上的所有解都由此得到（P 可含重因子表示非根理想重数）。
--   shape 理想直接用 x_n=t；非 shape 零维理想用本原线性型 t=Σu_i x_i 与商代数
--   Krylov 线性代数求极小多项式及 xi=pi(t)（pi 为 Q 上多项式；非本原/超限返回 unsupported）。
--   opts 的 Gröbner 选项同上；domain 不影响 RUR（RUR 描述代数闭包上的解集）。
--   单位理想（无解）返回 sym("no_solutions")；正维或非本原返回 sym("unsupported")。
--
-- parametric_system(eqs, vars, opts) -> 节点
--   正维系统（可多维）的有理参数化：返回
--     call("parametric_solution", { call("parameters",{t,...}),
--       call("components", x1=..., x2=...), call("conditions", cond...) })
--   参数表达式为参数的有理函数，conditions 为分母/系数非零等参数域条件；
--   支持线性/三角可消元系统（如 x*y-1 -> x=t,y=1/t,conditions(t!=0)；x^2-y -> x=t,y=t^2）
--   与平面不可约二次曲线（如圆 x^2+y^2-1 -> ((1-t^2)/(1+t^2), -2t/(1+t^2))，条件 t^2+1!=0）。
--   零维系统返回 finite_solutions/no_solutions；无法参数化的正维/多分支系统返回 sym("unsupported")。

-- substitution_polynomial(expr, x) -> 节点
--   expr: 表达式；x: 自变量名/符号
--   若 expr 是某个“原子” A（与 x 有关的函数调用、或 x 自身；指数相位会先按同相位合并，
--   如 exp(2x)+exp(x)+1 的原子为 exp(x)）的多项式且系数不含 x，返回
--     call("substitution", { sym(fresh), atom_node, polynomial_node })
--   其中 fresh 是未出现在 expr 中的新符号（优先 "u"），polynomial_node 为关于 fresh 的多项式，
--   把 fresh 换成 atom_node 即还原 expr。
--   不满足条件返回 sym("unsupported")。
--
-- factor_transcendental(expr, x) -> 节点
--   expr: 表达式；x: 自变量名/符号
--   把 expr 视为 Q 上以“原子”（函数调用、x、其它符号；指数相位先合并）为变量的多项式，
--   用 cas.poly 因式分解后还原，返回 call("factors", { f1, f2, ... })。
--   常数表达式返回 call("factors", { expr })；不支持的输入（float/除法/负幂/非整数幂等）
--   返回 sym("unsupported")。
--   会先把同频的 sin(u)^2 与 cos(u)^2 项合并为常数（如 sin(x)^2+cos(x)^2 -> 1），再做原子多项式分解。
--
-- intersection_multiplicity(fg_vector, x, y, point_vector) -> 节点
--   fg_vector: vector(F,G) 或 {F,G}；x,y: 两个坐标变量；point_vector: vector(x0,y0) 或 {x0,y0}
--   在有理点 (x0,y0) 处两平面曲线的局部交点重数：
--     两曲线在点处均非零常数 -> num(0)；
--     任一曲线为零多项式，或存在过该点的公共分支（非孤立交） -> inf(+1) 节点；
--     否则返回精确正整数 num(n)（局部代数 Q[[x,y]]/(F,G) 的维数）。
--   非多项式/非有理点输入返回 sym("unsupported")。
--
-- 已知限制：
--   * Gröbner 基为增强 Buchberger（乘积准则 + 链准则、sugar/次数选择、无分数本原约化、
--     minimal + interreduce），另有简化 F4 批处理（method="f4"，同批 S-多项式批内预处理）。
--     超过 max_pairs/max_basis/max_degree/nf 步数，或 64 位整数系数溢出时返回 unsupported，
--     不崩溃；此时若允许会先用因子拆解回退尝试。很大或系数极高的系统仍可能无法求解。
--   * RUR 覆盖 shape 理想以及可由单个本原线性型生成的零维理想（非 shape 但商代数
--     单生成，如 (x^2,y)、{x^2-y,y^2-1}、循环理想）；商代数非单生成（如 (x,y)^2）返回 unsupported。
--   * polynomial_system 默认保留旧正维 solution_components 输出；opts.representation="parametric"
--     （或 method="parametric"/parametric=true）以及旧消元失败时自动返回 parametric_solution；
--     正维参数化目前覆盖三角线性消元与平面不可约二次曲线，复杂高亏格/多分支正维仍返回 unresolved/unsupported。
--   * 有限解优先给出精确根式；高次不可约方程在 cas.solve 失败时用 Durand-Kerner+Newton
--     数值回退（可能给出浮点/复近似根，甚至在重根情形丢精度）；>64 次或数值不收敛返回 unsupported。
--   * factor_transcendental 仅做同参数 sin(u)^2+cos(u)^2 的系数归并；其它三角恒等式
--     （如 sin(2x) 与 sin(x)cos(x) 的互化、和差化积）不处理；幂指数超过 100000 视为不支持。
--   * factor_transcendental 不返回附加条件（如 sin(x)/x 之类除法/约分条件直接 unsupported）。
--   * intersection_multiplicity 的局部代数算法使用商代数上的泛型线性形式幂零核；
--     商代数维数上限 400，超出返回 unsupported。

------------------------------------------------------------------------------
-- 依赖导入与模块状态
------------------------------------------------------------------------------

local N = require("cas.numbers")
local R = N.R
local BI = N.I
local E = require("cas.expr")
local Nd = require("cas.node")
local P = require("cas.poly")

local M = {}

local RZERO, RONE = R.zero, R.one

------------------------------------------------------------------------------
-- 输入变量解析（内部工具）
------------------------------------------------------------------------------

-- 把变量参数（名称字符串或 sym 节点）归一化为名称字符串
-- @param v string|table 变量名或 sym 节点
-- @return string 变量名
local function varname(v)
    if type(v) == "string" then return v end
    if type(v) == "table" and v.k == "sym" then return v.name end
    error("polysys: expected variable name or symbol node")
end

-- 变量名 -> sym 节点（名称 -> sym 节点）
local function var_node(name) return E.sym(name) end

-- 把多种形式的变量列表（vector 节点、Lua 数组、sym 节点或字符串）规范化为名称数组，保持原有顺序
-- @param vars table|string vector 节点、符号节点、名称数组或单个变量名
-- @return table 变量名数组
local function list_from_vars(vars)
    local out = {}
    if type(vars) == "table" and vars.k == "vector" then
        for i = 1, #vars.items do out[#out + 1] = varname(vars.items[i]) end
    elseif type(vars) == "table" and (vars.k == "sym" or vars.k == nil) then
        if vars.k == "sym" then out[1] = vars.name
        else for i = 1, #vars do out[i] = varname(vars[i]) end end
    elseif type(vars) == "string" then
        out[1] = vars
    elseif type(vars) == "table" then
        for i = 1, #vars do out[i] = varname(vars[i]) end
    else
        error("polysys: invalid variable list")
    end
    return out
end

-- 判断变量名是否在列表中（v, list -> boolean）
local function var_in_list(v, list)
    for i = 1, #list do if list[i] == v then return true end end
    return false
end

------------------------------------------------------------------------------
-- 多项式环 / 字典序辅助
------------------------------------------------------------------------------

-- 构造环描述表：vars 的顺序即字典序消元顺序（vars -> ring）
local function make_ring(vars)
    return { vars = vars }
end

-- 按 ring.vars 顺序比较两个单项式指数表（先列出的变量视为更大）
-- @param e1 table 指数表 变量名 -> 次数
-- @param e2 table 指数表 变量名 -> 次数
-- @param vars table 变量名数组
-- @return number 1 / -1 / 0 表示 e1 大于 / 小于 / 等于 e2
local function cmp_mono(e1, e2, vars)
    for i = 1, #vars do
        local v = vars[i]
        local a = e1[v] or 0
        local b = e2[v] or 0
        if a ~= b then return a < b and -1 or 1 end
    end
    return 0
end

-- 取多项式的字典序首项
-- @param p table 多项式
-- @param ring table 环描述（提供 vars）
-- @return table|nil, string|nil 首项 {c=...,e=...} 与其单项式键
local function lt_term(p, ring)
    local bestt, bestk
    for k, t in pairs(p.terms) do
        if bestt == nil or cmp_mono(t.e, bestt.e, ring.vars) > 0 then
            bestt, bestk = t, k
        end
    end
    return bestt, bestk
end

-- 判断单项式 a 能否被 b 整除，能则返回商指数表 a - b
-- @param a table 被除单项式的指数表
-- @param b table 除式的指数表
-- @return table|nil 商指数表；不能整除时为 nil
local function mono_divisible(a, b)
    local diff = {}
    for v, e in pairs(b) do
        if e and e > 0 then
            local ae = a[v] or 0
            if ae < e then return nil end
            if ae - e > 0 then diff[v] = ae - e end
        end
    end
    for v, e in pairs(a) do
        if e and e > 0 and b[v] == nil then diff[v] = e end
    end
    return diff
end

-- 判断两个单项式是否互素（没有公共正次幂变量）（a, b -> boolean）
local function mono_coprime(a, b)
    for v, e in pairs(a) do
        if e and e > 0 and (b[v] or 0) > 0 then return false end
    end
    return true
end

-- 将多项式化为整系数本原、且字典序首项系数为正的规范形（零多项式原样返回）
-- @param p table 多项式
-- @param ring table 环描述
-- @return table 规范化后的多项式
local function normalize_poly(p, ring)
    if P.is_zero(p) then return p end
    local q = P.content(p)
    if P.is_zero(q) then return q end
    local lt = lt_term(q, ring)
    if lt and R.cmp(lt.c, RZERO) < 0 then q = P.neg(q) end
    return q
end

-- 单项式键：按变量名排序拼接成 x^2*y 形式的字符串（与 cas.poly 内部 mono_key 格式一致，便于与 P 模块互操作）
-- @param e table 指数表 变量名 -> 次数
-- @return string 单项式键（常数项为空串）
local function mono_key(e)
    local names = {}
    for n, v in pairs(e) do if v and v > 0 then names[#names + 1] = n end end
    local cnt = #names
    if cnt == 0 then return "" end
    if cnt > 1 then table.sort(names) end
    local parts = {}
    for i = 1, cnt do
        local n = names[i]
        local v = e[n]
        if v == 1 then parts[i] = n else parts[i] = n .. "^" .. v end
    end
    return table.concat(parts, "*")
end

-- 单项式最小公倍式（a, b -> 指数表）
local function mono_lcm(a, b)
    local l = {}
    for v, e in pairs(a) do if e and e > 0 then l[v] = e end end
    for v, e in pairs(b) do
        if e and e > 0 then
            local cur = l[v] or 0
            if e > cur then l[v] = e end
        end
    end
    return l
end

-- 单项式总次数（e -> number）
local function mono_deg(e)
    local d = 0
    for _, v in pairs(e) do if v and v > 0 then d = d + v end end
    return d
end

-- 新建零多项式（无参数 -> { terms = {} }）
local function new_poly() return { terms = {} } end

-- 浅拷贝多项式：系数记录新建，指数表只读共享（内部算法从不原地修改指数表）
-- @param p table 多项式
-- @return table 新多项式
local function copy_poly(p)
    local q = { terms = {} }
    for k, t in pairs(p.terms) do q.terms[k] = { c = t.c, e = t.e } end
    return q
end

------------------------------------------------------------------------------
-- 稀疏多项式运算与正常形约化
------------------------------------------------------------------------------

-- 原地累加：r := r + coef * x^shift * g（零系数直接跳过）
-- @param r table 被修改的多项式
-- @param g table 加数多项式
-- @param shift table 单项式平移指数表（可为空表）
-- @param coef number|table 系数（有理数）
-- @return nil 无返回值，结果写入 r
local function add_shifted_scaled(r, g, shift, coef)
    if R.is_zero(coef) then return end
    local has_shift = next(shift) ~= nil
    for k, t in pairs(g.terms) do
        local e, key
        if has_shift then
            e = {}
            for v, ex in pairs(t.e) do if ex and ex > 0 then e[v] = ex end end
            for v, ex in pairs(shift) do
                if ex and ex > 0 then e[v] = (e[v] or 0) + ex end
            end
            key = mono_key(e)
        -- 无平移时复用原指数表与键，避免额外分配
        else
            e = t.e
            key = k
        end
        local c = R.mul(t.c, coef)
        local cur = r.terms[key]
        if cur then
            local nc = R.add(cur.c, c)
            if R.is_zero(nc) then r.terms[key] = nil else cur.c = nc end
        elseif not R.is_zero(c) then
            r.terms[key] = { c = c, e = e }
        end
    end
end

-- 多项式正常形：按 basis 依次约化，首项不可约的项移入余式
-- @param p table 待约化多项式
-- @param basis table 约化基多项式数组
-- @param ring table 环描述
-- @param number|nil max_steps 约化步数上限（默认 200000）
-- @return table|nil 余式多项式；超过步数上限时为 nil
local function nf(p, basis, ring, max_steps)
    if P.is_zero(p) then return new_poly() end
    local r = copy_poly(p)
    local rem = new_poly()
    local steps = 0
    local lim = max_steps or 200000
    while next(r.terms) ~= nil do
        steps = steps + 1
        if steps > lim then return nil end
        local lt, ltk = lt_term(r, ring)
        local reduced = false
        for i = 1, #basis do
            local g = basis[i]
            if not P.is_zero(g) then
                local gt = lt_term(g, ring)
                local diff = mono_divisible(lt.e, gt.e)
                if diff then
                    local c = R.div(lt.c, gt.c)
                    add_shifted_scaled(r, g, diff, R.neg(c))
                    reduced = true
                    break
                end
            end
        end
        if not reduced then
            -- 首项不可约：移入余式，继续约化尾部
            rem.terms[ltk] = { c = lt.c, e = lt.e }
            r.terms[ltk] = nil
        end
    end
    return rem
end

-- 无分数（整数系数）正常形：每步先做内容本原化，抑制系数膨胀
-- 因每步可能把 r 与余式同乘非零整数，返回的是真正余式的某个非零有理数倍；
-- 适用于 Gröbner 基/理想成员判定，不适用于需要精确余式系数的商代数乘法矩阵（那里用 nf）
-- @param p table 待约化多项式
-- @param basis table 约化基多项式数组
-- @param ring table 环描述
-- @param number|nil max_steps 约化步数上限（默认 200000）
-- @return table|nil 余式的非零有理数倍；超过步数上限时为 nil
local function nf_scaled(p, basis, ring, max_steps)
    if P.is_zero(p) then return new_poly() end
    local r = copy_poly(p)
    local rem = new_poly()
    local steps = 0
    local lim = max_steps or 200000
    while next(r.terms) ~= nil do
        steps = steps + 1
        if steps > lim then return nil end
        local lt, ltk = lt_term(r, ring)
        local reduced = false
        for i = 1, #basis do
            local g = basis[i]
            if not P.is_zero(g) then
                local gt = lt_term(g, ring)
                local diff = mono_divisible(lt.e, gt.e)
                if diff then
                    -- 求 r 与 rem 全部系数的整数内容，先本原化
                    local gc_all = 0
                    for _, t in pairs(r.terms) do
                        local n = R.num(t.c); if n < 0 then n = -n end
                        gc_all = (gc_all == 0) and n or BI.gcd(gc_all, n)
                        if gc_all == 1 then break end
                    end
                    if gc_all ~= 1 then
                        for _, t in pairs(rem.terms) do
                            local n = R.num(t.c); if n < 0 then n = -n end
                            gc_all = (gc_all == 0) and n or BI.gcd(gc_all, n)
                            if gc_all == 1 then break end
                        end
                    end
                    if gc_all > 1 then
                        for _, t in pairs(r.terms) do
                            t.c = R.rat(BI.div(R.num(t.c), gc_all), 1)
                        end
                        for _, t in pairs(rem.terms) do
                            t.c = R.rat(BI.div(R.num(t.c), gc_all), 1)
                        end
                    end
                    local c_num = R.num(lt.c)
                    local g_num = R.num(gt.c)
                    local abs_c = c_num < 0 and -c_num or c_num
                    local gd = BI.gcd(abs_c, g_num)
                    local f = BI.div(g_num, gd)
                    local q = BI.div(c_num, gd)
                    if f ~= 1 then
                        for _, t in pairs(r.terms) do
                            t.c = R.rat(BI.mul(R.num(t.c), f), 1)
                        end
                        for _, t in pairs(rem.terms) do
                            t.c = R.rat(BI.mul(R.num(t.c), f), 1)
                        end
                    end
                    add_shifted_scaled(r, g, diff, R.rat(BI.neg(q), 1))
                    reduced = true
                    break
                end
            end
        end
        if not reduced then
            rem.terms[ltk] = { c = lt.c, e = lt.e }
            r.terms[ltk] = nil
        end
    end
    return rem
end

-- 构造 S-多项式：在 lcm(LM(f),LM(g)) 下交叉相减（也可传入已算好的 lcm_e 省去重算）
-- @param f table 多项式
-- @param g table 多项式
-- @param ring table 环描述
-- @param table|nil lcm_e 预先算好的首项最小公倍指数表
-- @return table S-多项式
local function s_poly(f, g, ring, lcm_e)
    local lf = lt_term(f, ring)
    local lg = lt_term(g, ring)
    local lcm = lcm_e or mono_lcm(lf.e, lg.e)
    local df = mono_divisible(lcm, lf.e)
    local dg = mono_divisible(lcm, lg.e)
    local r = new_poly()
    add_shifted_scaled(r, f, df, lg.c)
    add_shifted_scaled(r, g, dg, R.neg(lf.c))
    return r
end

-- 去零、去重并按字典序首项升序排列（保证后续结果确定）
-- @param list table 多项式数组
-- @param ring table 环描述
-- @return table 去重排序后的多项式数组
local function dedupe_polys(list, ring)
    local seen = {}
    local out = {}
    for i = 1, #list do
        local p = list[i]
        if not P.is_zero(p) then
            local k = P.key(p)
            if not seen[k] then seen[k] = true; out[#out + 1] = p end
        end
    end
    table.sort(out, function(a, b)
        local la, lb = lt_term(a, ring), lt_term(b, ring)
        local c = cmp_mono(la.e, lb.e, ring.vars)
        if c ~= 0 then return c < 0 end
        return P.key(a) < P.key(b)
    end)
    return out
end

------------------------------------------------------------------------------
-- Gröbner 基：预算常量、约化基整理与 Buchberger/F4 核心
------------------------------------------------------------------------------

-- 默认上限较旧版显著提高，但仍防止爆炸；达到上限时返回 nil（上层转 unsupported）。
local GROEBNER_MAX_PAIRS_DEFAULT = 20000
local GROEBNER_MAX_BASIS_DEFAULT = 400
local GROEBNER_MAX_DEGREE_DEFAULT = 128
local GROEBNER_MAX_STEPS_DEFAULT = 200000
local GROEBNER_NF_LIMIT_DEFAULT = 200000

-- 求约化 Gröbner 基：先极小化（首项被更小首项整除者删除），再让每个基元相对其余基元取正常形
-- @param basis table 多项式数组
-- @param ring table 环描述
-- @param number|nil max_steps 正常形步数上限
-- @return table|nil 约化基（按首项字典序升序）；约化超限时为 nil
local function interreduce(basis, ring, max_steps)
    -- 去重并按字典序首项升序排列（确定性）
    basis = dedupe_polys(basis, ring)
    if #basis == 0 then return {} end
    -- 极小化：若某首项被更小首项整除则删去该多项式
    local minimal, min_lm_exps = {}, {}
    for i = 1, #basis do
        local p = basis[i]
        local lp = lt_term(p, ring)
        local redundant = false
        for j = 1, #minimal do
            if mono_divisible(lp.e, min_lm_exps[j]) ~= nil then
                redundant = true; break
            end
        end
        if not redundant then
            minimal[#minimal + 1] = p
            min_lm_exps[#min_lm_exps + 1] = lp.e
        end
    end
    -- 尾部约化（每个多项式对其它极小元取正常形）
    local reduced = {}
    for i = 1, #minimal do
        local others = {}
        for j = 1, #minimal do
            if j ~= i then others[#others + 1] = minimal[j] end
        end
        local r = nf_scaled(minimal[i], others, ring, max_steps)
        if r == nil then return nil end
        if not P.is_zero(r) then
            r = normalize_poly(r, ring)
            if P.is_const(r) then return { r } end
            reduced[#reduced + 1] = r
        end
    end
    return dedupe_polys(reduced, ring)
end

-- Buchberger / 简化 F4 核心：初始生成元逐个约化入基，再按 pair 优先级反复取 S-多项式约化入基
-- @param gens table 生成元多项式数组
-- @param ring table 环描述
-- @param cfg table 已归一化的配置（max_pairs/max_basis/max_degree/max_steps/selection/f4/batch_size）
-- @param stats table 统计表，原地累加计数
-- @return table|nil 约化基数组；超限或内部溢出时为 nil
local function groebner_core(gens, ring, cfg, stats)
    local max_pairs = cfg.max_pairs
    local max_basis = cfg.max_basis
    local max_degree = cfg.max_degree
    local max_steps = cfg.max_steps
    local gen_cap = max_pairs * 4 + 64
    local primary = cfg.selection
    local f4 = cfg.f4
    local batch_size = cfg.batch_size

    local basis, basis_sugar, basis_lm = {}, {}, {}
    local pair_state = {}
    local heap, heap_n = {}, 0
    local serial = 0
    local unit = nil

    -- 读取 pair 状态（固定 i <= j；q 待处理 / p 处理中 / d 已筛除或已完成）（i, j -> string|nil）
    local function get_state(i, j)
        if i > j then i, j = j, i end
        local row = pair_state[i]
        return row and row[j] or nil
    end
    -- 写入 pair 状态（状态按上三角位置存放）（i, j, s -> nil）
    local function set_state(i, j, s)
        if i > j then i, j = j, i end
        local row = pair_state[i]
        if not row then row = {}; pair_state[i] = row end
        row[j] = s
    end
    -- pair 排序：默认 sugar 优先，selection 为 normal 时总次数优先，最后按插入序号稳定排序
    -- @param a table pair 记录
    -- @param b table pair 记录
    -- @return boolean a 是否应排在 b 之前
    local function pair_less(a, b)
        if primary == "normal" then
            if a.lcm_deg ~= b.lcm_deg then return a.lcm_deg < b.lcm_deg end
            if a.sugar ~= b.sugar then return a.sugar < b.sugar end
        else
            if a.sugar ~= b.sugar then return a.sugar < b.sugar end
            if a.lcm_deg ~= b.lcm_deg then return a.lcm_deg < b.lcm_deg end
        end
        return a.serial < b.serial
    end
    -- 小顶堆上浮插入（x -> nil）
    local function heap_push(x)
        heap_n = heap_n + 1
        local i = heap_n
        heap[i] = x
        while i > 1 do
            local p = i // 2
            if pair_less(heap[i], heap[p]) then
                heap[i], heap[p] = heap[p], heap[i]
                i = p
            else
                break
            end
        end
    end
    -- 小顶堆弹出堆顶并下沉修复（无参数 -> pair|nil）
    local function heap_pop()
        if heap_n == 0 then return nil end
        local top = heap[1]
        heap[1] = heap[heap_n]
        heap[heap_n] = nil
        heap_n = heap_n - 1
        local i = 1
        while true do
            local l, r = i * 2, i * 2 + 1
            local m = i
            if l <= heap_n and pair_less(heap[l], heap[m]) then m = l end
            if r <= heap_n and pair_less(heap[r], heap[m]) then m = r end
            if m == i then break end
            heap[i], heap[m] = heap[m], heap[i]
            i = m
        end
        return top
    end

    -- 尝试把新多项式加入基，并为它与已有基元生成或筛除 S-对
    -- @param p table 多项式（已规范形）
    -- @param number|nil sugar 该多项式的 sugar 次数（默认取首项次数）
    -- @return boolean|nil 成功为 true；超过基大小/次数上限或生对超限时为 nil
    local function add_basis(p, sugar)
        if unit then return true end
        if P.is_const(p) then
            unit = p
            stats.unit_ideal = true
            return true
        end
        local k = #basis + 1
        if k > max_basis then stats.limit_hit = "max_basis"; return nil end
        if P.total_degree(p) > max_degree then stats.limit_hit = "max_degree"; return nil end
        basis[k] = p
        local lmk = lt_term(p, ring)
        basis_lm[k] = lmk
        local dk = mono_deg(lmk.e)
        local sk = sugar or dk
        if sk < dk then sk = dk end
        basis_sugar[k] = sk
        for i = 1, k - 1 do
            local lmi = basis_lm[i].e
            if mono_coprime(lmi, lmk.e) then
                -- 乘积准则：首项互素 => S-多项式必约化为 0
                set_state(i, k, "d")
                stats.pairs_skipped_product = stats.pairs_skipped_product + 1
            else
                stats.pairs_generated = stats.pairs_generated + 1
                if stats.pairs_generated > gen_cap then
                    stats.limit_hit = "max_pairs"; return nil
                end
                local lcm_e = mono_lcm(lmi, lmk.e)
                local ldeg = mono_deg(lcm_e)
                local di = mono_deg(lmi)
                local s_i = basis_sugar[i] + (ldeg - di)
                local s_k = sk + (ldeg - dk)
                local ps = s_i > s_k and s_i or s_k
                serial = serial + 1
                set_state(i, k, "q")
                heap_push({ i = i, j = k, lcm = lcm_e, lcm_deg = ldeg, sugar = ps, serial = serial })
            end
        end
        return true
    end

    -- 取出下一个未被准则筛掉的 pair；链准则要求 (i,k),(j,k) 均已处理完
    -- @return table|nil pair 记录（i,j,lcm,lcm_deg,sugar,serial）
    local function select_pair()
        while heap_n > 0 do
            local pair = heap_pop()
            local i, j = pair.i, pair.j
            if get_state(i, j) == "q" then
                local lcm_e = pair.lcm
                local skip = false
                for k = 1, #basis do
                    if k ~= i and k ~= j then
                        if mono_divisible(lcm_e, basis_lm[k].e) ~= nil then
                            if get_state(i, k) == "d" and get_state(j, k) == "d" then
                                skip = true; break
                            end
                        end
                    end
                end
                if skip then
                    set_state(i, j, "d")
                    stats.pairs_skipped_chain = stats.pairs_skipped_chain + 1
                else
                    set_state(i, j, "p")
                    return pair
                end
            end
        end
        return nil
    end

    -- 初始生成元逐一约化加入
    for idx = 1, #gens do
        local g = normalize_poly(gens[idx], ring)
        if not P.is_zero(g) then
            if P.is_const(g) then return { g } end
            stats.nf_calls = stats.nf_calls + 1
            local r = nf_scaled(g, basis, ring, max_steps)
            if r == nil then stats.limit_hit = "nf_steps"; return nil end
            if not P.is_zero(r) then
                r = normalize_poly(r, ring)
                local ok = add_basis(r, P.total_degree(g))
                if ok == nil then return nil end
                if unit then break end
            end
        end
    end
    if unit then return { normalize_poly(unit, ring) } end

    if not f4 then
        while not unit do
            local pair = select_pair()
            if not pair then break end
            local i, j = pair.i, pair.j
            stats.s_polys = stats.s_polys + 1
            if stats.s_polys > max_pairs then stats.limit_hit = "max_pairs"; return nil end
            local s = s_poly(basis[i], basis[j], ring, pair.lcm)
            stats.nf_calls = stats.nf_calls + 1
            local r = nf_scaled(s, basis, ring, max_steps)
            if r == nil then stats.limit_hit = "nf_steps"; return nil end
            set_state(i, j, "d")
            if not P.is_zero(r) then
                r = normalize_poly(r, ring)
                local ok = add_basis(r, pair.sugar)
                if ok == nil then return nil end
            end
        end
    else
        -- 简化 F4 批处理：一批 S-多项式先各自约化，再在批内做符号预处理合并，最后统一入基
        while not unit do
            local pair = select_pair()
            if not pair then break end
            local batch = { pair }
            while #batch < batch_size do
                local nxt = select_pair()
                if not nxt then break end
                batch[#batch + 1] = nxt
            end
            local newpolys, new_sugar, new_sigs = {}, {}, {}
            for bi = 1, #batch do
                local pr = batch[bi]
                local i, j = pr.i, pr.j
                stats.s_polys = stats.s_polys + 1
                if stats.s_polys > max_pairs then stats.limit_hit = "max_pairs"; return nil end
                local s = s_poly(basis[i], basis[j], ring, pr.lcm)
                stats.nf_calls = stats.nf_calls + 1
                local r = nf_scaled(s, basis, ring, max_steps)
                if r == nil then stats.limit_hit = "nf_steps"; return nil end
                set_state(i, j, "d")
                if not P.is_zero(r) then
                    if #newpolys > 0 then
                        stats.nf_calls = stats.nf_calls + 1
                        r = nf_scaled(r, newpolys, ring, max_steps)
                        if r == nil then stats.limit_hit = "nf_steps"; return nil end
                    end
                    if not P.is_zero(r) then
                        r = normalize_poly(r, ring)
                        local sig = P.key(r)
                        if not new_sigs[sig] then
                            new_sigs[sig] = true
                            newpolys[#newpolys + 1] = r
                            new_sugar[#new_sugar + 1] = pr.sugar
                        end
                    end
                end
            end
            for t = 1, #newpolys do
                if unit then break end
                local ok = add_basis(newpolys[t], new_sugar[t])
                if ok == nil then return nil end
            end
        end
    end
    if unit then return { normalize_poly(unit, ring) } end
    if #basis == 0 then return {} end
    local final = interreduce(basis, ring, max_steps)
    if final == nil then
        stats.limit_hit = stats.limit_hit or "nf_steps"
        return nil
    end
    stats.basis_size = #final
    return final
end

-- 计算约化 Gröbner 基（捕获核心内部异常，统一转为 nil 并写入 stats）
-- @param gens table 生成元多项式数组
-- @param ring table 环描述
-- @param table|nil opts 选项：max_pairs/pair_limit、max_basis/basis_limit、max_degree/degree_limit、
--        max_steps/nf_limit、method（buchberger 或 f4）、selection（sugar 或 normal）、batch_size、stats
-- @return table|nil 约化基数组；超限/失败时为 nil（原因见 stats.limit_hit）
local function groebner(gens, ring, opts)
    opts = opts or {}
    local stats = opts.stats
    if type(stats) ~= "table" then stats = {} end
    stats.pairs_generated = 0
    stats.pairs_skipped_product = 0
    stats.pairs_skipped_chain = 0
    stats.s_polys = 0
    stats.nf_calls = 0
    stats.basis_size = 0
    stats.unit_ideal = false
    stats.limit_hit = nil
    stats.error = nil
    local method = opts.method
    if type(method) ~= "string" then method = "buchberger" end
    method = method:lower()
    if method == "rur" or method == "rational_univariate_representation" then method = "buchberger" end
    local cfg = {}
    -- 读取数值型选项：优先新名 name，其次兼容旧名 legacy，缺省或类型不符时取 default
    -- @param string name 首选选项名
    -- @param string legacy 旧版选项名
    -- @param number default 默认值
    -- @return number 选项值
    local function pick(name, legacy, default)
        local v = opts[name]
        if v == nil then v = opts[legacy] end
        if type(v) ~= "number" then return default end
        return v
    end
    cfg.max_pairs = pick("max_pairs", "pair_limit", GROEBNER_MAX_PAIRS_DEFAULT)
    cfg.max_basis = pick("max_basis", "basis_limit", GROEBNER_MAX_BASIS_DEFAULT)
    cfg.max_degree = pick("max_degree", "degree_limit", GROEBNER_MAX_DEGREE_DEFAULT)
    cfg.max_steps = pick("max_steps", "nf_limit", GROEBNER_MAX_STEPS_DEFAULT)
    if cfg.max_pairs < 0 then cfg.max_pairs = 0 end
    if cfg.max_basis < 1 then cfg.max_basis = 1 end
    if cfg.max_degree < 1 then cfg.max_degree = 1 end
    if cfg.max_steps < 1 then cfg.max_steps = GROEBNER_MAX_STEPS_DEFAULT end
    cfg.selection = (opts.selection == "normal") and "normal" or "sugar"
    cfg.f4 = false
    if method == "f4" or method == "f4_lite" then
        cfg.f4 = true
        cfg.method_name = "f4"
    elseif method == "buchberger" or method == "auto" or method == "default" then
        cfg.method_name = "buchberger"
    else
        stats.limit_hit = "unknown_method"
        return nil
    end
    local bs = opts.batch_size
    if type(bs) ~= "number" or bs < 1 then bs = 16 end
    cfg.batch_size = math.floor(bs)
    stats.method = cfg.method_name
    local ok, res = pcall(groebner_core, gens, ring, cfg, stats)
    if not ok then
        stats.error = tostring(res)
        stats.limit_hit = stats.limit_hit or "error"
        return nil
    end
    return res
end

------------------------------------------------------------------------------
-- 零维判定、首一化与 shape 形式识别
------------------------------------------------------------------------------

-- 判断基中是否含非零常数（等价于单位理想，即无解）
-- @param basis table 多项式数组
-- @return boolean 是否含非零常数
local function has_nonzero_const(basis)
    for i = 1, #basis do
        if P.is_const(basis[i]) and not P.is_zero(basis[i]) then return true end
    end
    return false
end

-- 判断字典序 GB 是否为零维理想：每个变量都必须有首项为纯幂的基元
-- @param GB table 约化基数组
-- @param ring table 环描述
-- @return boolean 是否零维
local function is_zero_dim(GB, ring)
    for _, v in ipairs(ring.vars) do
        local found = false
        for _, g in ipairs(GB) do
            local lt = lt_term(g, ring)
            if lt then
                local pure = true
                for var, e in pairs(lt.e) do
                    if e > 0 and var ~= v then pure = false; break end
                end
                if pure and (lt.e[v] or 0) > 0 then
                    found = true; break
                end
            end
        end
        if not found then return false end
    end
    return true
end

-- 首项系数归一为首一多项式（系数在 Q 上）
-- @param p table 多项式
-- @param ring table 环描述
-- @return table|nil 首一多项式；零多项式时为 nil
local function monic_poly(p, ring)
    local lt = lt_term(p, ring)
    if not lt then return nil end
    local lc = lt.c
    if R.is_one(lc) then return P.copy(p) end
    local q = { terms = {} }
    for k, t in pairs(p.terms) do
        local c = R.div(t.c, lc)
        if not R.is_zero(c) then q.terms[k] = { c = c, e = t.e } end
    end
    return q
end

-- 识别字典序约化 GB 的 shape 形式：elim(t) 为首一单变量多项式，x_i = h_i(t)（i<n），t = vars[n]，
-- 并验证所有 GB 元素对 shape 生成集约化为 0（保证生成理想与 GB 相同）
-- @param GB table 约化基数组
-- @param ring table 环描述
-- @return table|nil { elim=消元多项式, rels={{var,poly},...}, tname=末变量名, vars=变量数组 }；非 shape 时为 nil
local function shape_of_GB(GB, ring)
    local vars = ring.vars
    local n = #vars
    if n == 0 then return nil end
    if has_nonzero_const(GB) then return nil end
    local tname = vars[n]
    local elim_poly, elim_deg = nil, nil
    for _, p in ipairs(GB) do
        local lt = lt_term(p, ring)
        if lt then
            local pure = true
            for v, e in pairs(lt.e) do
                if e > 0 and v ~= tname then pure = false; break end
            end
            if pure and (lt.e[tname] or 0) > 0 then
                local only_t = true
                for _, t in pairs(p.terms) do
                    for v, e in pairs(t.e) do
                        if e > 0 and v ~= tname then only_t = false; break end
                    end
                    if not only_t then break end
                end
                if only_t then
                    local d = P.total_degree(p)
                    -- 取次数最低的纯 t 多项式作为消元多项式
                    if elim_poly == nil or d < elim_deg then
                        elim_poly, elim_deg = p, d
                    end
                end
            end
        end
    end
    if not elim_poly then return nil end
    local elim = monic_poly(elim_poly, ring)
    local rels = {}
    local shape_gens = { elim }
    for i = 1, n - 1 do
        local vname = vars[i]
        local found = nil
        for _, p in ipairs(GB) do
            local lt = lt_term(p, ring)
            if lt and (lt.e[vname] or 0) == 1 then
                local pure = true
                for v, e in pairs(lt.e) do
                    if e > 0 and v ~= vname then pure = false; break end
                end
                if pure then
                    local ok = true
                    for _, t in pairs(p.terms) do
                        if t ~= lt then
                            for v, e in pairs(t.e) do
                                if e > 0 and v ~= tname then ok = false; break end
                            end
                        end
                        if not ok then break end
                    end
                    if ok then found = p; break end
                end
            end
        end
        if not found then return nil end
        local lt = lt_term(found, ring)
        local lcval = lt.c
        if R.is_zero(lcval) then return nil end
        -- h(t) = -rest/lc，满足 x_i = h(t)
        local h = { terms = {} }
        for k, t in pairs(found.terms) do
            if t ~= lt then
                local te = t.e[tname] or 0
                local c = R.neg(R.div(t.c, lcval))
                if not R.is_zero(c) then
                    local e = {}
                    if te > 0 then e[tname] = te end
                    h.terms[mono_key(e)] = { c = c, e = e }
                end
            end
        end
        rels[i] = { var = vname, poly = h }
        local relp = { terms = {} }
        for k, t in pairs(h.terms) do
            relp.terms[k] = { c = R.neg(t.c), e = t.e }
        end
        local e = { [vname] = 1 }
        relp.terms[mono_key(e)] = { c = RONE, e = e }
        shape_gens[#shape_gens + 1] = relp
    end
    for _, p in ipairs(GB) do
        local r = nf(p, shape_gens, ring, GROEBNER_NF_LIMIT_DEFAULT)
        if r == nil or not P.is_zero(r) then return nil end
    end
    return { elim = elim, rels = rels, tname = tname, vars = vars }
end

------------------------------------------------------------------------------
-- 数值/符号小工具
------------------------------------------------------------------------------

-- 数值求值表达式并取实部、虚部（内部 pcall 包裹，失败或非有限时返回 nil）
-- @param e table 表达式节点
-- @return number|nil, number|nil 实部与虚部
local function numeric_eval_complex(e)
    local ok, re, im = pcall(function()
        local num = require("cas.numeric")
        if num.evaluate_complex then
            local z = num.evaluate_complex(e)
            return z[1], z[2]
        end
        return num.evaluate_number(e), 0
    end)
    if ok and type(re) == "number" and type(im) == "number" and re == re and im == im then
        return re, im
    end
    return nil, nil
end

-- 判断表达式数值上是否为 0（相对容差 tol）
-- @param e table 表达式节点
-- @param number|nil tol 相对容差（默认 1e-8）
-- @return boolean 数值上是否为零
local function is_numeric_zero(e, tol)
    tol = tol or 1e-8
    local re, im = numeric_eval_complex(e)
    if re then
        local mag = math.sqrt(re * re + im * im)
        return mag <= tol * math.max(1, math.abs(re), math.abs(im))
    end
    if E.is_zero(e) then return true end
    return false
end

-- 判断表达式子树中是否出现指定变量名（e, vname -> boolean）
local function contains_var(e, vname_)
    if type(e) ~= "table" then return false end
    if e.k == "sym" then return e.name == vname_ end
    if e.k == "num" or e.k == "float" or e.k == "inf" or e.k == "bool" then return false end
    if e.k == "add" or e.k == "mul" or e.k == "logic" then
        for i = 1, #e.args do if contains_var(e.args[i], vname_) then return true end end
        return false
    elseif e.k == "pow" then
        return contains_var(e.b, vname_) or contains_var(e.e, vname_)
    elseif e.k == "call" then
        for i = 1, #e.args do if contains_var(e.args[i], vname_) then return true end end
        return false
    elseif e.k == "rel" then
        return contains_var(e.lhs, vname_) or contains_var(e.rhs, vname_)
    elseif e.k == "vector" or e.k == "finite_set" or e.k == "interval_union" or e.k == "matrix" then
        for i = 1, #e.items do if contains_var(e.items[i], vname_) then return true end end
        return false
    elseif e.k == "interval" then
        return contains_var(e.lo, vname_) or contains_var(e.hi, vname_)
    elseif e.k == "integral" then
        return contains_var(e.body, vname_) or (e.lower and contains_var(e.lower, vname_))
            or (e.upper and contains_var(e.upper, vname_))
    elseif e.k == "limit" then
        return contains_var(e.body, vname_) or contains_var(e.point, vname_)
    elseif e.k == "sum" or e.k == "product" then
        return contains_var(e.body, vname_) or contains_var(e.lower, vname_) or contains_var(e.upper, vname_)
    end
    return false
end

-- 把表达式按变量 v 分解为 a*v + b，其中 a、b 不含 v（用于线性方程求解）
-- @param e table 表达式节点
-- @param string vname_ 变量名
-- @return table|nil, table|nil, boolean 线性部分 a、常数部分 b、是否分解成功
local function linear_decompose(e, vname_)
    if not contains_var(e, vname_) then return E.num(0), e, true end
    local k = e.k
    if k == "sym" then
        if e.name == vname_ then return E.num(1), E.num(0), true end
        return E.num(0), e, true
    elseif k == "add" then
        local A, B = E.num(0), E.num(0)
        for i = 1, #e.args do
            local a, b, ok = linear_decompose(e.args[i], vname_)
            if not ok then return nil, nil, false end
            A = E.add(A, a)
            B = E.add(B, b)
        end
        return A, B, true
    elseif k == "mul" then
        local A, B = E.num(0), E.num(1)
        for i = 1, #e.args do
            local a, b, ok = linear_decompose(e.args[i], vname_)
            if not ok then return nil, nil, false end
            if not E.is_zero(A) and not E.is_zero(a) then
                -- v^2 项
                return nil, nil, false
            end
            local newA = E.add(E.mul(A, b), E.mul(B, a))
            local newB = E.mul(B, b)
            A, B = newA, newB
        end
        return A, B, true
    elseif k == "pow" then
        if e.e.k == "num" and R.is_int(e.e.r) then
            local n = BI.to_int(R.num(e.e.r))
            if n == 1 then return linear_decompose(e.b, vname_) end
            if not contains_var(e.b, vname_) then return E.num(0), e, true end
            return nil, nil, false
        end
        if not contains_var(e.b, vname_) and not contains_var(e.e, vname_) then
            return E.num(0), e, true
        end
        return nil, nil, false
    elseif k == "call" then
        if contains_var(e, vname_) then return nil, nil, false end
        return E.num(0), e, true
    elseif not contains_var(e, vname_) then
        return E.num(0), e, true
    end
    return nil, nil, false
end

-- 列出表达式中出现、且属于未知量集合的自由符号（保持 unknowns 的原有顺序）
-- @param e table 表达式节点
-- @param unknowns table 未知量名称数组
-- @return table 命中的名称数组
local function free_unknowns(e, unknowns)
    local fs = Nd.free_symbols(e)
    local out = {}
    for i = 1, #unknowns do
        if fs[unknowns[i]] then out[#out + 1] = unknowns[i] end
    end
    return out
end

-- 判断化简后的表达式是否可视为 0（先精确化简，再做数值兜底）
-- @param e table 表达式节点
-- @return boolean 是否为零
local function residual_zero(e)
    local s = E.simplify(e)
    if E.is_zero(s) then return true end
    local re, im = numeric_eval_complex(s)
    if re then
        local mag = math.sqrt(re * re + im * im)
        return mag <= 1e-7 * math.max(1, math.abs(re), math.abs(im))
    end
    return false
end

-- 有理数转浮点数（失败返回 nil）（有理数 -> number|nil）
local function rat_to_float(r)
    local x = R.to_number and R.to_number(r) or tonumber(R.tostring(r))
    if type(x) ~= "number" or x ~= x then return nil end
    return x
end

------------------------------------------------------------------------------
-- 一元多项式数值求根（Durand-Kerner + Newton 抛光）
------------------------------------------------------------------------------

-- 数值求根回退：Durand-Kerner 同时迭代求全部复根，再做若干步 Newton 抛光
-- 仅在 cas.solve 无法给出结果（高次不可约/实现限制）时使用
-- @param p table 一元多项式（只含 vname 一个变量）
-- @param string vname 变量名
-- @param string domain real 只保留实根并升序去重；其它返回复数/实数节点
-- @return table|nil 根节点数组；失败（非一元、次数超过 64、不收敛等）时为 nil
local function numeric_roots_of_poly(p, vname, domain)
    if P.is_zero(p) then return nil end
    for _, vv in ipairs(P.vars(p)) do
        if vv ~= vname then return nil end
    end
    local d = P.degree(p, vname)
    if d == nil or d < 1 then return {} end
    if d > 64 then return nil end
    local arr = {}
    for k = 0, d do arr[k] = RZERO end
    for _, t in pairs(p.terms) do
        local k = t.e[vname] or 0
        if k > d then d = k end
        arr[k] = R.add(arr[k] or RZERO, t.c)
    end
    d = P.degree(p, vname)
    local lead = rat_to_float(arr[d])
    if not lead or lead == 0 then return nil end
    local b = {}
    for k = 0, d do
        local x = rat_to_float(arr[k] or RZERO)
        if not x then return nil end
        b[k] = x / lead
    end
    -- Horner 法求多项式在复数 z 处的值（zr, zi, coeffs, deg -> 实部, 虚部）
    local function eval_poly(zr, zi, coeffs, deg)
        local re, im = coeffs[deg], 0.0
        for k = deg - 1, 0, -1 do
            local nr = re * zr - im * zi + coeffs[k]
            local ni = re * zi + im * zr
            re, im = nr, ni
        end
        return re, im
    end
    local maxc = 1.0
    for k = 0, d - 1 do
        local a = math.abs(b[k])
        if a > maxc then maxc = a end
    end
    -- 根模上界取 Cauchy 界 +1，作为初始圆半径
    local radius = 1.0 + maxc
    local roots = {}
    for k = 0, d - 1 do
        -- 初始根等角分布并错开固定小角度，避免对称初值让迭代停滞
        local ang = 2 * math.pi * (k + 0.5) / d + 0.123
        roots[k + 1] = { radius * math.cos(ang), radius * math.sin(ang) }
    end
    local converged = false
    for _ = 1, 2000 do
        local newroots = {}
        local maxdelta = 0.0
        for i = 1, d do
            local zi = roots[i]
            local pr, pi = eval_poly(zi[1], zi[2], b, d)
            local dr, di = 1.0, 0.0
            for j = 1, d do
                if j ~= i then
                    local zj = roots[j]
                    local xr, xi = zi[1] - zj[1], zi[2] - zj[2]
                    dr, di = dr * xr - di * xi, dr * xi + di * xr
                end
            end
            local den = dr * dr + di * di
            if den < 1e-300 then den = 1e-300 end
            local qr = (pr * dr + pi * di) / den
            local qi = (pi * dr - pr * di) / den
            newroots[i] = { zi[1] - qr, zi[2] - qi }
            local mag = math.sqrt(qr * qr + qi * qi)
            if mag > maxdelta then maxdelta = mag end
        end
        roots = newroots
        if maxdelta <= 1e-13 * (1 + radius) then
            converged = true
            break
        end
    end
    if not converged then
        -- 检查残差是否已足够小（重根情形收敛可能很慢）
        local maxres = 0.0
        for i = 1, d do
            local pr, pi = eval_poly(roots[i][1], roots[i][2], b, d)
            local mag = math.sqrt(pr * pr + pi * pi)
            if mag > maxres then maxres = mag end
        end
        if maxres > 1e-5 * (1 + radius) then return nil end
    end
    -- Newton 抛光（用导数系数）
    local db = {}
    for k = 0, d - 1 do db[k] = b[k + 1] * (k + 1) end
    for i = 1, d do
        local zr, zi = roots[i][1], roots[i][2]
        for _ = 1, 6 do
            local pr, pi = eval_poly(zr, zi, b, d)
            local qr, qi = eval_poly(zr, zi, db, d - 1)
            local den = qr * qr + qi * qi
            if den < 1e-300 then break end
            local sr = (pr * qr + pi * qi) / den
            local si = (pi * qr - pr * qi) / den
            zr, zi = zr - sr, zi - si
        end
        roots[i] = { zr, zi }
    end
    if domain == "real" then
        local reals = {}
        for i = 1, d do
            local z = roots[i]
            if math.abs(z[2]) <= 1e-6 * (1 + math.abs(z[1])) then
                reals[#reals + 1] = z[1]
            end
        end
        table.sort(reals)
        local out = {}
        local last = nil
        for _, r in ipairs(reals) do
            if last == nil or math.abs(r - last) > 1e-6 * math.max(1, math.abs(r)) then
                out[#out + 1] = E.float(r)
                last = r
            end
        end
        return out
    end
    -- complex 域：按实部、虚部排序并去重
    local cs = {}
    for i = 1, d do cs[#cs + 1] = roots[i] end
    table.sort(cs, function(a, b2)
        if math.abs(a[1] - b2[1]) > 1e-9 then return a[1] < b2[1] end
        return a[2] < b2[2]
    end)
    local out = {}
    local uniq = {}
    for _, z in ipairs(cs) do
        local dup = false
        for _, u in ipairs(uniq) do
            local dist = math.sqrt((z[1] - u[1]) ^ 2 + (z[2] - u[2]) ^ 2)
            if dist <= 1e-6 * math.max(1, math.abs(z[1]), math.abs(z[2])) then dup = true; break end
        end
        if not dup then
            uniq[#uniq + 1] = z
            if math.abs(z[2]) <= 1e-10 * (1 + math.abs(z[1])) then
                out[#out + 1] = E.float(z[1])
            else
                out[#out + 1] = E.call("complex", E.float(z[1]), E.float(z[2]))
            end
        end
    end
    return out
end

-- 解一元多项式方程：优先用 cas.solve 的符号解，失败时回退数值求根
-- @param p table 一元多项式
-- @param string v 变量名
-- @param string domain real 或 complex
-- @return table|nil 根节点数组；无法求解时为 nil
local function solve_univariate_poly(p, v, domain)
    local S = require("cas.solve")
    local node = P.to_node(p)
    local ok, res = pcall(S.solve, node, v, { domain = domain })
    if ok then
        if res.k == "vector" then
            if #res.items > 0 or domain ~= "complex" then return res.items end
            -- complex 域非零多项式返回空集视为求解器未覆盖，尝试数值回退
        elseif res.k == "bool" and not res.v then
            return {}
        end
    end
    local nr = numeric_roots_of_poly(p, v, domain)
    if nr ~= nil then return nr end
    return nil
end

------------------------------------------------------------------------------
-- 有限（零维）系统回代求解
------------------------------------------------------------------------------

-- 把多项式中的变量代入值并化简为表达式节点
-- @param p table 多项式
-- @param string var 变量名
-- @param table val 代入值（表达式节点）
-- @param table ring 环描述（保留参数，未参与计算）
-- @return table 化简后的表达式节点
local function substitute_node_poly(p, var, val, ring)
    local node = P.to_node(p)
    local s = E.simplify(E.subs(node, var, val))
    return s
end

-- 对仅含少量未知量的方程做线性消元并逐棵回代，得到各分支解
-- @param eqs table 方程表达式数组
-- @param unknowns table 待解未知量名称数组
-- @param known table 已解出的 变量名 -> 节点 映射
-- @param string domain real 或 complex
-- @param number depth 递归深度（超过 10 层放弃）
-- @return table|nil 分支数组（每项为 变量名 -> 节点 映射）；失败返回 nil
local function solve_linear_state(eqs, unknowns, known, domain, depth)
    if depth > 10 then return nil end
    local eqs2 = {}
    for i = 1, #eqs do
        local s = E.simplify(eqs[i])
        if not E.is_zero(s) then eqs2[#eqs2 + 1] = s end
    end
    local unk = {}
    for i = 1, #unknowns do unk[i] = unknowns[i] end

    -- 线性消元循环
    local changed = true
    while changed do
        changed = false
        for idx = 1, #unk do
            local v = unk[idx]
            local done = false
            for ei = 1, #eqs2 do
                local e = eqs2[ei]
                local fs = free_unknowns(e, unk)
                if #fs == 1 and fs[1] == v then
                    local a, b, ok = linear_decompose(e, v)
                    if ok and a and not E.is_zero(a) then
                        -- a 可能仍含其他未知量？fs 已限定只有一个未知量 v，a 不含 v => a 是常数（关于未知量）
                        local val = E.simplify(E.neg(E.div(b, a)))
                        known[v] = val
                        table.remove(unk, idx)
                        -- 代入已求出的值，消去该变量对应的方程并去掉零方程
                        local neweq = {}
                        for j = 1, #eqs2 do
                            local ss = E.simplify(E.subs(eqs2[j], v, val))
                            if not E.is_zero(ss) then neweq[#neweq + 1] = ss end
                        end
                        eqs2 = neweq
                        changed = true
                        done = true
                        break
                    end
                end
            end
            if done then break end
        end
    end

    if #unk == 0 then
        for _, e in ipairs(eqs2) do
            if not residual_zero(e) then return {} end
        end
        return { known }
    end

    -- 尝试解只含一个未知量的方程（一次/二次/可因式分解）
    local S = require("cas.solve")
    for _, e in ipairs(eqs2) do
        local fs = free_unknowns(e, unk)
        if #fs == 1 then
            local v = fs[1]
            local ok, res = pcall(S.solve, e, v, { domain = domain })
            if ok and res.k == "vector" then
                local out = {}
                local unk2 = {}
                for i = 1, #unk do if unk[i] ~= v then unk2[#unk2 + 1] = unk[i] end end
                for _, root in ipairs(res.items) do
                    local k2 = {}
                    for kk, x in pairs(known) do k2[kk] = x end
                    k2[v] = root
                    local eqs3 = {}
                    for _, ee in ipairs(eqs2) do
                        local ss = E.simplify(E.subs(ee, v, root))
                        if not E.is_zero(ss) then eqs3[#eqs3 + 1] = ss end
                    end
                    local sub = solve_linear_state(eqs3, unk2, k2, domain, depth + 1)
                    if sub then
                        for _, m in ipairs(sub) do out[#out + 1] = m end
                    end
                end
                if #out > 0 then return out end
            end
        end
    end
    return nil
end

-- 求解零维系统的全部解：优先 shape 快速路径，否则消元回代递归降维
-- @param GB table 零维理想的约化基
-- @param ring table 环描述
-- @param string domain real 或 complex
-- @param number|nil depth 递归深度（超过 12 层放弃）
-- @return table|nil 解的数组（每项为按 vars 顺序的节点数组）；失败返回 nil
local function solve_zero_dim(GB, ring, domain, depth)
    depth = depth or 0
    if depth > 12 then return nil end
    local vars = ring.vars
    local n = #vars
    if n == 0 then return { {} } end
    if has_nonzero_const(GB) then return {} end
    if n == 1 then
        local g = nil
        for _, p in ipairs(GB) do
            if not P.is_zero(p) then
                if g == nil or P.total_degree(p) < P.total_degree(g) then g = p end
            end
        end
        if not g then return nil end
        local roots = solve_univariate_poly(g, vars[1], domain)
        if not roots then return nil end
        local pts = {}
        for _, r in ipairs(roots) do pts[#pts + 1] = { r } end
        return pts
    end
    -- 快速路径：shape 形式（字典序 GB 中 x_i - h_i(t)，末变量消元多项式）
    local shape = shape_of_GB(GB, ring)
    if shape then
        local roots = solve_univariate_poly(shape.elim, shape.tname, domain)
        if roots then
            local rel_nodes = {}
            for i = 1, #shape.rels do rel_nodes[i] = P.to_node(shape.rels[i].poly) end
            local pts = {}
            for _, r in ipairs(roots) do
                local pt = {}
                for i = 1, n - 1 do
                    pt[i] = E.simplify(E.subs(rel_nodes[i], shape.tname, r))
                end
                pt[n] = r
                pts[#pts + 1] = pt
            end
            return pts
        end
    end
    -- 最后一个变量的消元多项式
    local vn = vars[n]
    local g = nil
    for _, p in ipairs(GB) do
        local lt = lt_term(p, ring)
        local pure = true
        for var, e in pairs(lt.e) do
            if e > 0 and var ~= vn then pure = false; break end
        end
        if pure and (lt.e[vn] or 0) > 0 then
            if g == nil or P.total_degree(p) < P.total_degree(g) then g = p end
        end
    end
    if not g then return nil end
    local roots = solve_univariate_poly(g, vn, domain)
    if not roots then return nil end
    local subvars = {}
    for i = 1, n - 1 do subvars[i] = vars[i] end
    local results = {}
    for _, r in ipairs(roots) do
        local subnodes = {}
        local any_nonzero = false
        for _, p in ipairs(GB) do
            local s = substitute_node_poly(p, vn, r, ring)
            if not E.is_zero(s) then
                any_nonzero = true
                subnodes[#subnodes + 1] = s
            end
        end
        local branch_pts = nil
        if not any_nonzero then
            branch_pts = {}
        else
            -- 尝试转成剩余变量的有理系数多项式
            local subpolys = {}
            local convertible = true
            for _, s in ipairs(subnodes) do
                local pp = P.from_node(s)
                if not pp then convertible = false; break end
                local vars_ok = true
                for _, pv in ipairs(P.vars(pp)) do
                    if not var_in_list(pv, subvars) then vars_ok = false; break end
                end
                if not vars_ok then convertible = false; break end
                if not P.is_zero(pp) then subpolys[#subpolys + 1] = pp end
            end
            if convertible then
                if #subpolys == 0 then
                    branch_pts = nil
                else
                    local subring = make_ring(subvars)
                    local subGB = groebner(subpolys, subring)
                    if subGB then
                        if has_nonzero_const(subGB) then
                            branch_pts = {}
                        else
                            branch_pts = solve_zero_dim(subGB, subring, domain, depth + 1)
                        end
                    end
                end
            end
            -- 数值/分式系数导致无法转成多项式时，退回线性消元逐分支求解
            if branch_pts == nil then
                local maps = solve_linear_state(subnodes, subvars, { [vn] = r }, domain, 0)
                if maps then
                    branch_pts = {}
                    for _, m in ipairs(maps) do
                        local pt = {}
                        for i = 1, n - 1 do pt[i] = m[subvars[i]] or var_node(subvars[i]) end
                        pt[n] = r
                        branch_pts[#branch_pts + 1] = pt
                    end
                end
            end
        end
        if branch_pts then
            for _, pt in ipairs(branch_pts) do
                local full = {}
                for i = 1, n - 1 do full[i] = pt[i] end
                full[n] = r
                results[#results + 1] = full
            end
        end
    end
    return results
end

------------------------------------------------------------------------------
-- 实域非负项分裂
------------------------------------------------------------------------------

-- 判断表达式在实变量取值下的定号性
-- @param e table 表达式节点
-- @return number|nil 1 恒正 / -1 恒负 / 0 恒零 / nil 无法判定
local function sign_definite(e)
    local k = e.k
    if k == "num" then
        local c = R.cmp(e.r, RZERO)
        if c > 0 then return 1 elseif c < 0 then return -1 else return 0 end
    elseif k == "float" then
        if e.v > 0 then return 1 elseif e.v < 0 then return -1 else return 0 end
    elseif k == "mul" then
        local sign = 1
        for i = 1, #e.args do
            local s = sign_definite(e.args[i])
            if s == nil then return nil end
            if s == 0 then return 0 end
            if s < 0 then sign = -sign end
        end
        return sign
    elseif k == "pow" then
        if e.e.k == "num" and R.is_int(e.e.r) then
            local n = BI.to_int(R.num(e.e.r))
            if n and n > 0 then
                if n % 2 == 0 then
                    -- 偶次幂非负（实变量）
                    local s = sign_definite(e.b)
                    if s == 1 or s == -1 or s == 0 or s == nil then return 1 end
                else
                    local s = sign_definite(e.b)
                    if s == nil then return nil end
                    if s == 0 then return 0 end
                    return s
                end
            end
        end
        return nil
    elseif k == "call" and e.name == "abs" and #e.args == 1 then
        return 1
    elseif k == "add" then
        local sign = nil
        for i = 1, #e.args do
            local s = sign_definite(e.args[i])
            if s == nil then return nil end
            if s ~= 0 then
                if sign == nil then sign = s
                elseif sign ~= s then return nil end
            end
        end
        return sign or 0
    end
    return nil
end

-- 拆分同号项之和：若表达式是若干恒非负项（或恒非正项）之和，返回各项列表
-- @param expr table 表达式节点
-- @return table|nil 各项节点数组；不是同号和时为 nil
local function split_real_nonneg(expr)
    local e = expr
    if e.k == "mul" then
        -- 非零常数 * 单因子：递归到该因子
        local nonconst = {}
        local const_sign = 1
        for i = 1, #e.args do
            local a = e.args[i]
            if a.k == "num" then
                local c = R.cmp(a.r, RZERO)
                if c == 0 then return nil end
                if c < 0 then const_sign = -const_sign end
            elseif a.k == "float" then
                if a.v == 0 then return nil end
                if a.v < 0 then const_sign = -const_sign end
            else
                nonconst[#nonconst + 1] = a
            end
        end
        if #nonconst == 1 then
            local sub = split_real_nonneg(nonconst[1])
            if sub then
                if const_sign > 0 then return sub end
                return sub -- 乘负号后各项同号性仍保持
            end
        end
        return nil
    end
    if e.k == "add" and #e.args >= 2 then
        local all_pos, all_neg = true, true
        for i = 1, #e.args do
            local s = sign_definite(e.args[i])
            if s == nil or s == 0 then return nil end
            if s < 0 then all_pos = false else all_neg = false end
        end
        if all_pos or all_neg then return e.args end
    end
    return nil
end

------------------------------------------------------------------------------
-- 正维分支（自由参数表示）
------------------------------------------------------------------------------

-- 多项式转表达式节点（p -> node）
local function poly_to_expr(p)
    return P.to_node(p)
end

-- 把 free_list 视为自由参数，按 deps 逆序逐个用线性方程解出依赖变量（分支最多保留 32 条）
-- @param GB table 约化基
-- @param ring table 环描述
-- @param free_list table 自由变量名数组
-- @param deps table 依赖变量名数组
-- @param string domain real 或 complex
-- @return table|nil rows 数组（每行按 ring.vars 顺序的节点）；失败返回 nil
local function try_params(GB, ring, free_list, deps, domain)
    local branches = { {} } -- map var->expr
    local GBnodes = {}
    for i = 1, #GB do GBnodes[i] = poly_to_expr(GB[i]) end
    local solved = {}
    local dep_set = {}
    for _, v in ipairs(deps) do dep_set[v] = true end
    for di = #deps, 1, -1 do
        local v = deps[di]
        local new_branches = {}
        for _, map in ipairs(branches) do
            -- 代入已知
            local eqs = {}
            for _, node in ipairs(GBnodes) do
                local s = node
                local has_known = false
                for kk, val in pairs(map) do
                    if contains_var(s, kk) then has_known = true; break end
                end
                if has_known then s = E.simplify(E.subs(s, map)) end
                if not E.is_zero(s) then eqs[#eqs + 1] = s end
            end
            local solved_branch = nil
            -- 寻找只含未知依赖变量 v 的方程
            for _, e in ipairs(eqs) do
                local unsolved_vars = {}
                for _, u in ipairs(deps) do
                    if not map[u] and contains_var(e, u) then unsolved_vars[#unsolved_vars + 1] = u end
                end
                if #unsolved_vars == 1 and unsolved_vars[1] == v then
                    local a, b, ok = linear_decompose(e, v)
                    if ok and a and not E.is_zero(a) then
                        local val = E.simplify(E.neg(E.div(b, a)))
                        -- 系数或表达式不应再含未解依赖变量
                        local val_ok = true
                        for _, u in ipairs(deps) do
                            if not map[u] and u ~= v and contains_var(val, u) then val_ok = false; break end
                        end
                        if val_ok then
                            local map2 = {}
                            for kk, x in pairs(map) do map2[kk] = x end
                            map2[v] = val
                            new_branches[#new_branches + 1] = map2
                            solved_branch = true
                            break
                        end
                    elseif ok and a and E.is_zero(a) then
                        -- 方程不含 v（0=0 之类），继续
                    else
                        -- 尝试用 solve 处理一元（参数可作符号）
                        local S = require("cas.solve")
                        local ok2, res = pcall(S.solve, e, v, { domain = domain })
                        if ok2 and res.k == "vector" and #res.items > 0 then
                            local good = true
                            for _, root in ipairs(res.items) do
                                local val_ok = true
                                for _, u in ipairs(deps) do
                                    if not map[u] and u ~= v and contains_var(root, u) then val_ok = false; break end
                                end
                                if val_ok then
                                    local map2 = {}
                                    for kk, x in pairs(map) do map2[kk] = x end
                                    map2[v] = root
                                    new_branches[#new_branches + 1] = map2
                                else good = false end
                            end
                            if good then solved_branch = true; break end
                        end
                    end
                end
            end
            if not solved_branch then
                -- 该分支失败
            end
        end
        if #new_branches == 0 then return nil end
        branches = new_branches
        -- 分支数上限，防止重根或多分支导致组合爆炸
        if #branches > 32 then
            local trimmed = {}
            for i = 1, 32 do trimmed[i] = branches[i] end
            branches = trimmed
        end
    end
    -- 组装行
    local rows = {}
    for _, map in ipairs(branches) do
        local row = {}
        local ok = true
        for _, v in ipairs(ring.vars) do
            if map[v] ~= nil then row[#row + 1] = E.simplify(map[v])
            elseif var_in_list(v, free_list) then row[#row + 1] = var_node(v)
            else ok = false; break end
        end
        if ok then rows[#rows + 1] = row end
    end
    if #rows == 0 then return nil end
    return rows
end

-- 枚举 1..n 中所有 k 元组合
-- @param number n 集合大小
-- @param number k 选取个数
-- @return table 组合数组（每项为升序下标数组）
local function combinations(n, k)
    local res = {}
    -- 递归枚举组合：cur 保存当前已选下标
    local function rec(start, cur)
        if #cur == k then
            local c = {}
            for i = 1, k do c[i] = cur[i] end
            res[#res + 1] = c
            return
        end
        for i = start, n do
            cur[#cur + 1] = i
            rec(i + 1, cur)
            cur[#cur] = nil
        end
    end
    rec(1, {})
    return res
end

-- 尝试把正维 GB 写成自由参数表示：按自由集从大到小尝试各候选划分
-- @param GB table 约化基
-- @param ring table 环描述
-- @param string domain real 或 complex
-- @return table|nil rows 数组；无法参数化时为 nil
local function extract_components(GB, ring, domain)
    local vars = ring.vars
    local n = #vars
    if n == 0 then return {} end
    -- 先尝试各非空真子集作为自由参数（优先大自由集）
    local candidates = {}
    if n <= 4 then
        for free_count = n - 1, 1, -1 do
            local combos = combinations(n, free_count)
            for _, comb in ipairs(combos) do
                local free_set = {}
                for _, idx in ipairs(comb) do free_set[vars[idx]] = true end
                local free_list, deps = {}, {}
                for i = 1, n do
                    if free_set[vars[i]] then free_list[#free_list + 1] = vars[i]
                    else deps[#deps + 1] = vars[i] end
                end
                -- 只考虑前缀作为依赖（deps 顺序按 vars 顺序；通常 suffix 参数）
                candidates[#candidates + 1] = { free = free_list, deps = deps }
            end
        end
    else
        for k = n - 1, 1, -1 do
            local free_list, deps = {}, {}
            for i = 1, n do
                if i > k then free_list[#free_list + 1] = vars[i]
                else deps[#deps + 1] = vars[i] end
            end
            candidates[#candidates + 1] = { free = free_list, deps = deps }
        end
    end
    for _, cand in ipairs(candidates) do
        local rows = try_params(GB, ring, cand.free, cand.deps, domain)
        if rows then return rows end
    end
    return nil
end

------------------------------------------------------------------------------
-- polynomial_system
------------------------------------------------------------------------------

-- 把方程组输入统一为数组：vector 节点取 items，单个方程节点包成单元素数组，Lua 数组原样返回
-- @param eqs table vector 节点、单个方程节点或 Lua 数组
-- @return table 方程数组
local function eqs_list(eqs)
    if type(eqs) == "table" and eqs.k == "vector" then
        return eqs.items
    elseif type(eqs) == "table" then
        -- 单个方程节点（非 vector）视为只含一个方程的列表
        if type(eqs.k) == "string" then return { eqs } end
        return eqs
    end
    error("polynomial_system: equations must be a vector node or Lua array")
end

-- 把单个方程转成等于 0 的表达式：字符串先解析，rel(=) 取 lhs-rhs，其它节点原样使用
-- @param eq string|table 方程字符串或节点
-- @return table|nil 表达式节点；非法输入返回 nil
local function eq_expression(eq)
    if type(eq) == "string" then eq = E.parse(eq) end
    if type(eq) ~= "table" or type(eq.k) ~= "string" then return nil end
    if eq.k == "rel" then
        if eq.op ~= "=" then return nil end
        return E.sub(eq.lhs, eq.rhs)
    end
    return eq
end

-- 解点的去重键：各坐标化简后按顺序拼接（pt -> string）
local function point_key(pt)
    local parts = {}
    for i = 1, #pt do parts[i] = E.tostring(E.simplify(pt[i])) end
    return table.concat(parts, "\1")
end

-- 数值排序键：可数值求值时返回 (1, 实部, 虚部)，否则 (0, 0, 0)（x -> number, number, number）
local function numeric_sort_key_node(x)
    local re, im = numeric_eval_complex(x)
    if re then return 1, re, im end
    return 0, 0, 0
end

-- 验证解点是否满足全部原方程，并在 real 域检查坐标是否为实数
-- @param orig_eqs table 原方程表达式数组
-- @param vars table 变量名数组
-- @param pt table 解点（按 vars 顺序的节点数组）
-- @param string domain real 或 complex
-- @return boolean 是否通过验证
local function verify_point(orig_eqs, vars, pt, domain)
    local map = {}
    for i = 1, #vars do map[vars[i]] = pt[i] end
    -- 实数域检查坐标
    if domain == "real" then
        for i = 1, #pt do
            local re, im = numeric_eval_complex(pt[i])
            if re then
                if math.abs(im) > 1e-7 * math.max(1, math.abs(re)) then return false end
            end
        end
    end
    for _, eq in ipairs(orig_eqs) do
        local s = E.simplify(E.subs(eq, map))
        if not residual_zero(s) then return false end
    end
    return true
end

-- 对解点按各坐标的数值（实部、虚部）再按字符串做确定性排序
-- @param points table 解点数组
-- @return table 排序后的解点数组
local function sort_points(points)
    local dec = {}
    for _, pt in ipairs(points) do
        local nums = {}
        for i = 1, #pt do
            local re, im = numeric_eval_complex(pt[i])
            nums[i] = { re or 0, im or 0, E.tostring(E.simplify(pt[i])) }
        end
        dec[#dec + 1] = { pt = pt, nums = nums }
    end
    table.sort(dec, function(a, b)
        local na, nb = a.nums, b.nums
        for i = 1, math.min(#na, #nb) do
            if na[i][1] ~= nb[i][1] then return na[i][1] < nb[i][1] end
            if na[i][2] ~= nb[i][2] then return na[i][2] < nb[i][2] end
            if na[i][3] ~= nb[i][3] then return na[i][3] < nb[i][3] end
        end
        return #na < #nb
    end)
    local out = {}
    for i = 1, #dec do out[i] = dec[i].pt end
    return out
end

-- 把节点行数组转换成 vector 节点数组（每行元素先化简）
-- @param rows table 节点行数组
-- @return table vector 节点数组
local function rows_to_nodes(rows)
    local out = {}
    for i = 1, #rows do
        local items = {}
        for j = 1, #rows[i] do items[j] = E.simplify(rows[i][j]) end
        out[i] = E.vector(items)
    end
    return out
end

-- 从对外 opts 中抽取 Gröbner 相关选项（兼容旧字段名 pair_limit/basis_limit/degree_limit/nf_limit）
-- @param opts table|nil 对外选项表
-- @return table 传给 groebner 的选项表
local function gb_options_from(opts)
    local o = {}
    if type(opts) ~= "table" then return o end
    o.max_pairs = opts.max_pairs
    o.pair_limit = opts.pair_limit
    o.max_basis = opts.max_basis
    o.basis_limit = opts.basis_limit
    o.max_degree = opts.max_degree
    o.degree_limit = opts.degree_limit
    o.max_steps = opts.max_steps
    o.nf_limit = opts.nf_limit
    local gm = opts.gb_method or opts.method
    if gm == "parametric" or gm == "parametrization" or gm == "rational_parametrization" then
        gm = opts.gb_method or "buchberger"
    end
    o.method = gm
    o.selection = opts.selection
    o.batch_size = opts.batch_size
    o.stats = opts.stats
    return o
end

------------------------------------------------------------------------------
-- 方程组预处理与 polynomial_system 内部辅助
------------------------------------------------------------------------------

-- 解析方程组为表达式数组；split_real 为真时做实数域同号非负项分裂
-- @param eqs_in table|string 方程组输入
-- @param boolean split_real 是否做实域分裂
-- @return table|nil, table|nil 原始表达式数组、分裂后的方程片段数组；解析失败时均为 nil
local function build_expressions(eqs_in, split_real)
    local eq_input = eqs_list(eqs_in)
    local orig_exprs, pieces = {}, {}
    for i = 1, #eq_input do
        local ex = eq_expression(eq_input[i])
        if not ex then return nil, nil end
        orig_exprs[#orig_exprs + 1] = ex
        if split_real then
            local split = split_real_nonneg(ex)
            if split then
                for _, tt in ipairs(split) do pieces[#pieces + 1] = tt end
            else
                pieces[#pieces + 1] = ex
            end
        else
            pieces[#pieces + 1] = ex
        end
    end
    return orig_exprs, pieces
end

-- 表达式列表转多项式列表：出现 vseen 之外的变量或非多项式即失败
-- @param pieces table 表达式数组
-- @param table vseen 变量名集合（名称 -> true）
-- @return table|nil, boolean|nil 非零多项式数组、是否全为零方程；转换失败时均为 nil
local function exprs_to_polys(pieces, vseen)
    local polys = {}
    local all_zero = true
    for _, ex in ipairs(pieces) do
        local ok, p = pcall(P.from_node, ex)
        if not ok or not p then return nil end
        for _, pv in ipairs(P.vars(p)) do
            if not vseen[pv] then return nil end
        end
        if not P.is_zero(p) then
            all_zero = false
            polys[#polys + 1] = p
        end
    end
    return polys, all_zero
end

------------------------------------------------------------------------------
-- RUR 参数名与 shape 形式节点构造
------------------------------------------------------------------------------

-- 选择 RUR 参数名：默认 t，与已有符号冲突时依次尝试 t_1, t_2, ...
-- @param table|nil opts 选项表（opts.parameter 可指定名称）
-- @param table used 已占用符号集合（名称 -> true）
-- @param string|nil tname 末变量名（同名时允许复用）
-- @return string 参数名
local function pick_rur_param(opts, used, tname)
    local param = opts and opts.parameter
    if type(param) == "table" and param.k == "sym" then param = param.name end
    if type(param) == "string" and param ~= "" then
        if param ~= tname and used[param] then
            error("rur: parameter name '" .. param .. "' collides with another variable")
        end
        return param
    end
    if not used["t"] or tname == "t" then return "t" end
    local i = 1
    while used["t_" .. i] do i = i + 1 end
    return "t_" .. i
end

-- 由 shape 信息构造 call(rur, { t, vector(p1,...,pn), P(t) }) 节点
-- @param table shape shape_of_GB 的结果
-- @param string param 参数名
-- @return table rur 节点
local function make_shape_rur_node(shape, param)
    local tname = shape.tname
    local pnode = E.sym(param)
    -- 把末变量 t 重命名为外部参数名（同名时无需替换）（node -> node）
    local function rename(node)
        if tname == param then return node end
        return E.simplify(E.subs(node, tname, pnode))
    end
    local elim_node = rename(P.to_node(shape.elim))
    local items = {}
    for i = 1, #shape.rels do
        items[i] = rename(P.to_node(shape.rels[i].poly))
    end
    items[#items + 1] = pnode
    return Nd.call_raw("rur", { pnode, E.vector(items), elim_node })
end

-- 收集变量名与原始方程中出现的全部符号名，用于避免参数重名
-- @param table|nil orig_exprs 原始表达式数组
-- @param table vars 变量名数组
-- @return table 名称集合（名称 -> true）
local function used_symbols(orig_exprs, vars)
    local used = {}
    for _, v in ipairs(vars) do used[v] = true end
    if orig_exprs then
        for _, ex in ipairs(orig_exprs) do
            for nm in pairs(Nd.free_symbols(ex)) do used[nm] = true end
        end
    end
    return used
end

-- 若 GB 为零维 shape 形式，直接构造 rur 节点
-- @param table GB 约化基
-- @param table ring 环描述
-- @param table orig_exprs 原始表达式数组
-- @param table opts 选项表
-- @param table vars 变量名数组
-- @return table|nil rur 节点；非零维/非 shape 时为 nil
local function try_shape_rur(GB, ring, orig_exprs, opts, vars)
    if not is_zero_dim(GB, ring) then return nil end
    local shape = shape_of_GB(GB, ring)
    if not shape then return nil end
    local used = used_symbols(orig_exprs, vars or ring.vars)
    local param = pick_rur_param(opts, used, shape.tname)
    return make_shape_rur_node(shape, param)
end

------------------------------------------------------------------------------
-- 任意零维理想的 RUR（本原元/线性型 + 商代数 Krylov 线性代数）
------------------------------------------------------------------------------

-- 商代数标准单项式基（键与 cas.poly 的 mono_key 一致，按字典序变量排序）
-- 每个变量的次数上界取其纯幂首项指数的最小值，并剔除被任一基元首项整除的单项式
-- @param table GB 约化基
-- @param table ring 环描述
-- @param number cap 单项式个数上限
-- @return table|nil, table|nil 单项式数组（{e=指数表, key=键}）与变量数组；超限/非零维时为 nil
local function qr_standard_monomials(GB, ring, cap)
    local vars = ring.vars
    local lms = {}
    for _, g in ipairs(GB) do
        local lt = lt_term(g, ring)
        if lt then lms[#lms + 1] = lt.e end
    end
    -- 每个变量的上界取其纯幂首项指数的最小值（零维性保证存在）
    local limits = {}
    for _, v in ipairs(vars) do
        local lim = nil
        for _, e in ipairs(lms) do
            local pure = true
            for u, eu in pairs(e) do if eu > 0 and u ~= v then pure = false; break end end
            if pure and (e[v] or 0) > 0 then
                local k = e[v]
                if lim == nil or k < lim then lim = k end
            end
        end
        if not lim then return nil end
        limits[v] = lim
    end
    local monos = {}
    -- 判断单项式是否被任一基元首项整除（e -> boolean）
    local function divisible(e)
        for _, lm in ipairs(lms) do
            if mono_divisible(e, lm) ~= nil then return true end
        end
        return false
    end
    local exps = {}
    -- 按变量顺序递归枚举指数向量，剪掉被首项整除的单项式（i -> nil）
    local function rec(i)
        if #monos > cap then return end
        if i > #vars then
            local e = {}
            for j = 1, #vars do if exps[j] > 0 then e[vars[j]] = exps[j] end end
            if not divisible(e) then
                monos[#monos + 1] = { e = e, key = mono_key(e) }
            end
            return
        end
        local v = vars[i]
        for a = 0, limits[v] - 1 do
            exps[i] = a
            rec(i + 1)
            if #monos > cap then return end
        end
        exps[i] = 0
    end
    rec(1)
    if #monos > cap or #monos == 0 then return nil end
    return monos, vars
end

-- 商代数中乘以 gen_poly 的乘法矩阵列：cols[j] = gen_poly * monos[j] 的坐标
-- @param table monos 标准单项式数组
-- @param table index 键 -> 下标 映射
-- @param table GB 约化基
-- @param table ring 环描述
-- @param table gen_poly 乘子多项式
-- @param number max_steps 正常形步数上限
-- @return table|nil 列数组（每列长度 D 的坐标数组）；失败返回 nil
local function qr_mul_cols(monos, index, GB, ring, gen_poly, max_steps)
    local D = #monos
    local cols = {}
    for j = 1, D do
        local shifted = P.mul_term(gen_poly, monos[j].e, RONE)
        local r = nf(shifted, GB, ring, max_steps)
        if r == nil then return nil end
        local col = {}
        for i = 1, D do col[i] = RZERO end
        for mk, t in pairs(r.terms) do
            local idx = index[mk]
            if not idx then return nil end
            col[idx] = R.add(col[idx], t.c)
        end
        cols[j] = col
    end
    return cols
end

-- 解线性组合 Σ a_j*vecs[j] = target（列向量，分量长度 D）；无解或列相关返回 nil
-- @param table vecs 列向量数组
-- @param table target 目标列向量
-- @param number D 向量分量个数
-- @return table|nil 系数数组；无解时返回 nil
local function qr_solve_comb(vecs, target, D)
    local m = #vecs
    if m == 0 then
        for i = 1, D do
            if not R.is_zero(target[i]) then return nil end
        end
        return {}
    end
    local A = {}
    for i = 1, D do
        local row = {}
        for j = 1, m do row[j] = vecs[j][i] end
        row[m + 1] = target[i]
        A[i] = row
    end
    -- 对增广矩阵 [vecs | target] 做带主元选取的消元，要求每列都能找到主元（否则列相关）
    local row = 1
    local pivrow = {}
    for col = 1, m do
        local piv = nil
        for r = row, D do
            if not R.is_zero(A[r][col]) then piv = r; break end
        end
        if not piv then return nil end
        A[row], A[piv] = A[piv], A[row]
        local pv = A[row][col]
        for k = col, m + 1 do A[row][k] = R.div(A[row][k], pv) end
        for r = 1, D do
            if r ~= row and not R.is_zero(A[r][col]) then
                local f = A[r][col]
                for k = col, m + 1 do
                    A[r][k] = R.sub(A[r][k], R.mul(f, A[row][k]))
                end
            end
        end
        pivrow[col] = row
        row = row + 1
    end
    for r = row, D do
        if not R.is_zero(A[r][m + 1]) then return nil end
    end
    local sol = {}
    for j = 1, m do sol[j] = A[pivrow[j]][m + 1] end
    return sol
end

-- 生成少量小整数权重候选：优先全 1 与几何权重，其余枚举 {-1,0,1}^n（按支撑集大小与字典序）
-- @param number n 变量个数
-- @return table 权重数组的数组
local function qr_weight_candidates(n)
    local out, seen = {}, {}
    -- 按键去重并追加权重（w -> nil）
    local function add(w)
        local parts = {}
        for i = 1, n do parts[i] = tostring(w[i]) end
        local key = table.concat(parts, ",")
        if not seen[key] then
            seen[key] = true
            out[#out + 1] = w
        end
    end
    if n == 1 then add({ 1 }); return out end
    local ones = {}
    for i = 1, n do ones[i] = 1 end
    add(ones)
    local geo, p = {}, 1
    for i = 1, n do geo[i] = p; p = p * 2 end
    add(geo)
    local all = {}
    -- 枚举 {-1,0,1}^n 全部权重，只保留支撑集大小至少为 2 的（i, cur, supp -> nil）
    local function rec(i, cur, supp)
        if i > n then
            if supp >= 2 then
                local w = {}
                for j = 1, n do w[j] = cur[j] end
                all[#all + 1] = { supp = supp, w = w }
            end
            return
        end
        for _, val in ipairs({ 1, -1, 0 }) do
            cur[i] = val
            rec(i + 1, cur, supp + (val ~= 0 and 1 or 0))
        end
    end
    rec(1, {}, 0)
    table.sort(all, function(a, b)
        if a.supp ~= b.supp then return a.supp > b.supp end
        for i = 1, n do
            if a.w[i] ~= b.w[i] then return a.w[i] > b.w[i] end
        end
        return false
    end)
    local cap = (n <= 4) and 40 or 24
    for _, c in ipairs(all) do
        if #out >= cap then break end
        add(c.w)
    end
    return out
end

-- 由 次数 -> 系数 映射构造单变量多项式（零系数项自动丢弃）
-- @param string varname 变量名
-- @param table coef_by_power 次数 -> 有理系数
-- @return table 多项式
local function qr_make_unipoly(varname, coef_by_power)
    local p = new_poly()
    for power, c in pairs(coef_by_power) do
        if not R.is_zero(c) then
            local e = {}
            if power > 0 then e[varname] = power end
            local key = mono_key(e)
            local cur = p.terms[key]
            if cur then
                cur.c = R.add(cur.c, c)
                if R.is_zero(cur.c) then p.terms[key] = nil end
            else
                p.terms[key] = { c = c, e = e }
            end
        end
    end
    return p
end

-- 非 shape 的零维理想：在商代数中选本原线性型 t = Σ u_i x_i，求极小多项式 P(t) 及 x_i = p_i(t)
-- 做法：Krylov 序列 1,t,t^2,... 首次线性相关给出 P，再用同一组向量解出各 x_i 的坐标表示
-- @param table GB 约化基
-- @param table ring 环描述
-- @param table orig_exprs 原始表达式数组
-- @param table opts 选项表
-- @param table vars 变量名数组
-- @return table|nil rur 节点；非本原/超限/溢出时为 nil
local function try_non_shape_rur_from_GB(GB, ring, orig_exprs, opts, vars)
    if not GB or #GB == 0 then return nil end
    if not is_zero_dim(GB, ring) then return nil end
    local used = used_symbols(orig_exprs, vars or ring.vars)
    local param = pick_rur_param(opts, used, nil)
    -- pcall 包裹全部计算，任何异常都按无法表示处理
    local ok, node = pcall(function()
        local cap = 256
        local monos = qr_standard_monomials(GB, ring, cap)
        if not monos then return nil end
        local D = #monos
        if D <= 0 then return nil end
        local index = {}
        local c0 = nil
        for i = 1, D do
            index[monos[i].key] = i
            if monos[i].key == "" then c0 = i end
        end
        if not c0 then return nil end
        local n = #ring.vars
        local Mi = {}
        for i = 1, n do
            local vp = P.from_var(ring.vars[i])
            local cols = qr_mul_cols(monos, index, GB, ring, vp, GROEBNER_NF_LIMIT_DEFAULT)
            if not cols then return nil end
            Mi[i] = cols
        end
        local vecs_final = nil
        local coeffs_final = nil
        for _, weights in ipairs(qr_weight_candidates(n)) do
            -- 单个权重候选的 Krylov 计算（可能溢出，单独 pcall 隔离）
            local ok_w, res_w = pcall(function()
                local Mt = {}
                for c = 1, D do
                    local col = {}
                    for r = 1, D do col[r] = RZERO end
                    for i = 1, n do
                        local u = weights[i]
                        if u ~= 0 then
                            local ur = R.rat(u, 1)
                            local Mic = Mi[i][c]
                            for r = 1, D do
                                local v = Mic[r]
                                if not R.is_zero(v) then
                                    col[r] = R.add(col[r], R.mul(ur, v))
                                end
                            end
                        end
                    end
                    Mt[c] = col
                end
                -- 矩阵乘向量：w = Mt * v（列向量）
                local function matvec(v)
                    local w = {}
                    for r = 1, D do w[r] = RZERO end
                    for c = 1, D do
                        local vc = v[c]
                        if not R.is_zero(vc) then
                            local col = Mt[c]
                            for r = 1, D do
                                if not R.is_zero(col[r]) then
                                    w[r] = R.add(w[r], R.mul(vc, col[r]))
                                end
                            end
                        end
                    end
                    return w
                end
                local v0 = {}
                for i = 1, D do v0[i] = (i == c0) and RONE or RZERO end
                local vecs = { v0 }
                local cur = v0
                local d, coeffs = nil, nil
                -- Krylov 序列首次线性相关于前向量的步数即极小多项式次数；必须达到 D 才说明该线性型是本原元
                for k = 1, D do
                    cur = matvec(cur)
                    local sol = qr_solve_comb(vecs, cur, D)
                    if sol ~= nil then
                        d, coeffs = k, sol
                        break
                    end
                    vecs[k + 1] = cur
                end
                if d ~= D then return nil end
                return { d = d, coeffs = coeffs, vecs = vecs }
            end)
            if ok_w and res_w and res_w.d == D then
                vecs_final = res_w.vecs
                coeffs_final = res_w.coeffs
                break
            end
        end
        if not vecs_final then return nil end
        -- P(t) = t^D - Σ coeffs[j] t^{j-1}
        local Pcoef = {}
        Pcoef[D] = RONE
        for j = 1, D do
            local c = coeffs_final[j]
            if not R.is_zero(c) then Pcoef[j - 1] = R.neg(c) end
        end
        local Ppoly = qr_make_unipoly(param, Pcoef)
        -- x_i 坐标在基 {1,t,...,t^{D-1}} 下的系数
        local items = {}
        local vars_ = ring.vars
        for i = 1, #vars_ do
            local target = Mi[i][c0]
            local acoef = qr_solve_comb(vecs_final, target, D)
            if not acoef then return nil end
            local coef_map = {}
            for j = 1, D do
                if not R.is_zero(acoef[j]) then coef_map[j - 1] = acoef[j] end
            end
            local pi = qr_make_unipoly(param, coef_map)
            items[i] = P.to_node(pi)
        end
        return Nd.call_raw("rur", { E.sym(param), E.vector(items), P.to_node(Ppoly) })
    end)
    if ok and node then return node end
    return nil
end

-- 直接在原始方程（不做实域分裂）上尝试 RUR
-- @param table orig_exprs 原始表达式数组
-- @param table vars 变量名数组
-- @param table opts 选项表
-- @return table|nil rur 或 no_solutions 节点；非零维/非本原时为 nil
local function try_rur_from_exprs(orig_exprs, vars, opts)
    local vseen = {}
    for _, v in ipairs(vars) do vseen[v] = true end
    local polys, all_zero = exprs_to_polys(orig_exprs, vseen)
    if not polys or all_zero then return nil end
    local cleaned = {}
    for _, p in ipairs(polys) do
        if P.is_const(p) then
            if not P.is_zero(p) then return E.sym("no_solutions") end
        else
            cleaned[#cleaned + 1] = p
        end
    end
    if #cleaned == 0 then return nil end
    local ring = make_ring(vars)
    local GB = groebner(cleaned, ring, gb_options_from(opts))
    if not GB then return nil end
    if has_nonzero_const(GB) then return E.sym("no_solutions") end
    local r = try_shape_rur(GB, ring, orig_exprs, opts, vars)
    if r ~= nil then return r end
    return try_non_shape_rur_from_GB(GB, ring, orig_exprs, opts, vars)
end

------------------------------------------------------------------------------
-- 正维参数化：(parameters, components, conditions) 语义的 parametric_solution
------------------------------------------------------------------------------

-- 表达式转有理多项式 N/D（只支持 +,-,*,/ 与整数幂，指数绝对值不超过 64）
-- @param table e 表达式节点
-- @return table|nil, table|nil 分子多项式 N、分母多项式 D；不支持的输入为 nil
local function expr_to_rat_poly(e)
    -- 递归把子表达式化为 N/D 对（x -> Np, Dp）
    local function conv(x)
        local k = x.k
        if k == "num" then return P.const(x.r), P.const(1) end
        if k == "sym" then return P.from_var(x.name), P.const(1) end
        if k == "add" then
            local Np, Dp = P.const(0), P.const(1)
            for i = 1, #x.args do
                local n2, d2 = conv(x.args[i])
                if not n2 then return nil end
                Np = P.add(P.mul(Np, d2), P.mul(n2, Dp))
                Dp = P.mul(Dp, d2)
            end
            return Np, Dp
        elseif k == "mul" then
            local Np, Dp = P.const(1), P.const(1)
            for i = 1, #x.args do
                local n2, d2 = conv(x.args[i])
                if not n2 then return nil end
                Np = P.mul(Np, n2)
                Dp = P.mul(Dp, d2)
            end
            return Np, Dp
        elseif k == "pow" then
            if x.e.k ~= "num" or not R.is_int(x.e.r) then return nil end
            local exp = BI.to_int(R.num(x.e.r))
            if exp == nil then return nil end
            local m = math.abs(exp)
            if m > 64 then return nil end
            local bn, bd = conv(x.b)
            if not bn then return nil end
            -- 负指数取倒数：N/D 的 -m 次方为 D^m / N^m
            if exp >= 0 then return P.pow(bn, m), P.pow(bd, m) end
            return P.pow(bd, m), P.pow(bn, m)
        end
        return nil
    end
    local ok, Np, Dp = pcall(conv, e)
    if not ok or not Np then return nil end
    return Np, Dp
end

-- 判断有理表达式是否恒为零：先尝试转有理多项式精确判零，再化简，最后数值兜底
-- @param table|nil e 表达式节点
-- @return boolean 是否为零
local function rational_expr_zero(e)
    if e == nil then return false end
    local ok, Np = pcall(expr_to_rat_poly, e)
    if ok and Np then return P.is_zero(Np) end
    local s = E.simplify(e)
    if E.is_zero(s) then return true end
    local re, im = numeric_eval_complex(s)
    if re then
        return math.sqrt(re * re + im * im) <= 1e-7 * math.max(1, math.abs(re), math.abs(im))
    end
    return false
end

-- 为 k 个参数分配互不冲突的新符号名（优先 t, s, u, ...；opts.parameter 可指定首个）
-- @param number k 需要的参数个数
-- @param table|nil used 已占用符号集合
-- @param table|nil opts 选项表
-- @return table 参数名数组
local function pick_parametric_names(k, used, opts)
    local taken = {}
    for nm in pairs(used or {}) do taken[nm] = true end
    local names = {}
    local preferred = opts and opts.parameter
    if type(preferred) == "table" and preferred.k == "sym" then preferred = preferred.name end
    if k >= 1 and type(preferred) == "string" and preferred ~= "" and not taken[preferred] then
        names[1] = preferred
        taken[preferred] = true
    end
    local bases = { "t", "s", "u", "v", "w", "p", "q" }
    -- 分配并登记一个未占用的名称（base -> base 或 base_1, base_2, ...）
    local function alloc(base)
        if not taken[base] then
            taken[base] = true
            return base
        end
        local idx = 1
        while true do
            local cand = base .. "_" .. idx
            if not taken[cand] then
                taken[cand] = true
                return cand
            end
            idx = idx + 1
        end
    end
    for i = 1, k do
        if not names[i] then
            local base = bases[i] or "t"
            if i > #bases and taken[base] then base = "t" end
            names[i] = alloc(base)
        end
    end
    return names
end

-- 枚举所有自由参数候选（{free=..., deps=...}），顺序与 extract_components 保持一致
-- @param table vars 变量名数组
-- @return table 候选数组
local function param_free_candidates(vars)
    local n = #vars
    local candidates = {}
    if n <= 4 then
        for free_count = n - 1, 1, -1 do
            local combos = combinations(n, free_count)
            for _, comb in ipairs(combos) do
                local free_set = {}
                for _, idx in ipairs(comb) do free_set[vars[idx]] = true end
                local free_list, deps = {}, {}
                for i = 1, n do
                    if free_set[vars[i]] then free_list[#free_list + 1] = vars[i]
                    else deps[#deps + 1] = vars[i] end
                end
                candidates[#candidates + 1] = { free = free_list, deps = deps }
            end
        end
    else
        for k = n - 1, 1, -1 do
            local free_list, deps = {}, {}
            for i = 1, n do
                if i > k then free_list[#free_list + 1] = vars[i]
                else deps[#deps + 1] = vars[i] end
            end
            candidates[#candidates + 1] = { free = free_list, deps = deps }
        end
    end
    return candidates
end

-- 检查系数 a（关于自由参数）非零条件是否会漏掉某个正维分支：
-- 若 ideal + (a=0) 仍有解（非单位理想），说明 a=0 上存在未被参数化的点/分支，应拒绝
-- @param table a_node 系数表达式节点
-- @param table cleaned 非零多项式数组
-- @param table ring 环描述
-- @return boolean 该非零条件是否安全
local function param_denom_safe(a_node, cleaned, ring)
    local Np = expr_to_rat_poly(a_node)
    if not Np then return false end
    if P.is_zero(Np) then return false end
    if P.is_const(Np) then return true end
    local gens = {}
    for i = 1, #cleaned do gens[i] = cleaned[i] end
    gens[#gens + 1] = Np
    local GB = groebner(gens, ring, {})
    if not GB then return false end
    return has_nonzero_const(GB)
end

-- 尝试对一个自由变量集做三角多项式消元，收集各分支的取值与分母非零条件
-- @param table GBnodes 约化基的表达式节点数组
-- @param table ring 环描述
-- @param table free_list 自由变量名数组
-- @param table deps 依赖变量名数组
-- @param table cleaned 非零多项式数组
-- @return table|nil 分支数组（{values=..., conds=...}）；失败返回 nil
local function param_try_candidate(GBnodes, ring, free_list, deps, cleaned)
    local branches = { { map = {}, conds = {} } }
    for di = #deps, 1, -1 do
        local v = deps[di]
        local new_branches = {}
        for _, br in ipairs(branches) do
            local map = br.map
            local eqs = {}
            for _, node in ipairs(GBnodes) do
                local s = node
                local has_known = false
                for kk in pairs(map) do
                    if contains_var(s, kk) then has_known = true; break end
                end
                if has_known then s = E.simplify(E.subs(s, map)) end
                if not E.is_zero(s) then eqs[#eqs + 1] = s end
            end
            local solved = false
            for _, e in ipairs(eqs) do
                local unsolved = {}
                for _, u in ipairs(deps) do
                    if not map[u] and contains_var(e, u) then unsolved[#unsolved + 1] = u end
                end
                if #unsolved == 1 and unsolved[1] == v then
                    local a, b, ok = linear_decompose(e, v)
                    if ok and a and not E.is_zero(a) then
                        local asimp = E.simplify(a)
                        if not E.is_zero(asimp) then
                            local val = E.simplify(E.neg(E.div(b, asimp)))
                            local val_ok = true
                            for _, u in ipairs(deps) do
                                if not map[u] and u ~= v and contains_var(val, u) then val_ok = false; break end
                            end
                            if val_ok then
                                local denom_ok = true
                                if not (asimp.k == "num" and not R.is_zero(asimp.r)) then
                                    denom_ok = param_denom_safe(asimp, cleaned, ring)
                                end
                                if denom_ok then
                                    local map2 = {}
                                    for kk, x in pairs(map) do map2[kk] = x end
                                    map2[v] = val
                                    local conds2 = {}
                                    for i = 1, #br.conds do conds2[i] = br.conds[i] end
                                    if not (asimp.k == "num" and not R.is_zero(asimp.r)) then
                                        conds2[#conds2 + 1] = E.rel("!=", asimp, E.num(0))
                                    end
                                    new_branches[#new_branches + 1] = { map = map2, conds = conds2 }
                                    solved = true
                                    break
                                end
                            end
                        end
                    end
                end
            end
            -- 未解出该变量的分支丢弃
        end
        if #new_branches == 0 then return nil end
        branches = new_branches
        if #branches > 16 then
            local trimmed = {}
            for i = 1, 16 do trimmed[i] = branches[i] end
            branches = trimmed
        end
    end
    local good = {}
    for _, br in ipairs(branches) do
        local values = {}
        local ok = true
        for _, v in ipairs(ring.vars) do
            if br.map[v] ~= nil then values[#values + 1] = br.map[v]
            elseif var_in_list(v, free_list) then values[#values + 1] = E.sym(v)
            else ok = false; break end
        end
        if ok then
            local map_sub = {}
            for i, v in ipairs(ring.vars) do map_sub[v] = values[i] end
            local allok = true
            for _, pp in ipairs(cleaned) do
                local sub = E.simplify(E.subs(P.to_node(pp), map_sub))
                if not rational_expr_zero(sub) then allok = false; break end
            end
            if allok then good[#good + 1] = { values = values, conds = br.conds } end
        end
    end
    if #good == 0 then return nil end
    return good
end

-- 在 GB 上尝试三角消元参数化：遍历自由参数候选，替换成新参数名并去重条件
-- @param table GB 约化基
-- @param table ring 环描述
-- @param table orig_exprs 原始表达式数组
-- @param table cleaned 非零多项式数组
-- @param table opts 选项表
-- @return table|nil 分量 {params=..., values=..., conditions=...}；失败返回 nil
local function param_component_from_triangular(GB, ring, orig_exprs, cleaned, opts)
    local vars = ring.vars
    local GBnodes = {}
    for i = 1, #GB do GBnodes[i] = P.to_node(GB[i]) end
    local used = used_symbols(orig_exprs, vars)
    for _, cand in ipairs(param_free_candidates(vars)) do
        local good = param_try_candidate(GBnodes, ring, cand.free, cand.deps, cleaned)
        if good and #good > 0 then
            local comp = good[1]
            local pnames = pick_parametric_names(#cand.free, used, opts)
            local renaming = {}
            for i, v in ipairs(cand.free) do renaming[v] = E.sym(pnames[i]) end
            local values = {}
            for i = 1, #vars do
                values[i] = E.simplify(E.subs(comp.values[i], renaming))
            end
            local conds = {}
            local cseen = {}
            for _, c in ipairs(comp.conds) do
                local c2 = E.subs(c, renaming)
                local key = Nd.key(c2)
                if not cseen[key] then cseen[key] = true; conds[#conds + 1] = c2 end
            end
            return { params = pnames, values = values, conditions = conds }
        end
    end
    return nil
end

-- 在 Q 上搜索二次曲线上的有理点：先试常见小点，再试小整数与小分母有理数
-- @param table f 二元二次多项式
-- @param string xname 第一个变量名
-- @param string yname 第二个变量名
-- @return number|nil, number|nil 有理点坐标；找不到时为 nil
local function find_conic_rational_point(f, xname, yname)
    local seen = {}
    -- 去重后尝试把点代入求值，命中返回坐标（rx, ry -> 有理数|nil, 有理数|nil）
    local function try_point(rx, ry)
        local key = R.tostring(rx) .. "," .. R.tostring(ry)
        if seen[key] then return nil end
        seen[key] = true
        local ok, val = pcall(P.eval, f, { [xname] = rx, [yname] = ry })
        if ok and R.is_zero(val) then return rx, ry end
        return nil
    end
    local pref = {
        { 1, 0 }, { 0, 1 }, { -1, 0 }, { 0, -1 }, { 0, 0 },
        { 1, 1 }, { -1, 1 }, { 1, -1 }, { -1, -1 },
    }
    for _, p in ipairs(pref) do
        local rx, ry = try_point(R.rat(p[1], 1), R.rat(p[2], 1))
        if rx then return rx, ry end
    end
    for a = -6, 6 do
        for b = -6, 6 do
            local rx, ry = try_point(R.rat(a, 1), R.rat(b, 1))
            if rx then return rx, ry end
        end
    end
    for den = 2, 4 do
        for a = -6, 6 do
            for b = -6, 6 do
                local rx, ry = try_point(R.rat(a, den), R.rat(b, 1))
                if rx then return rx, ry end
                rx, ry = try_point(R.rat(a, 1), R.rat(b, den))
                if rx then return rx, ry end
            end
        end
    end
    return nil
end

-- 平面不可约二次曲线有理参数化：过有理点 P0 作斜率为 t 的直线 x = x0 + t*(y-y0)，与曲线的另一交点即参数化
-- @param table GB 约化基
-- @param table ring 环描述
-- @param table orig_exprs 原始表达式数组
-- @param table cleaned 非零多项式数组
-- @param table opts 选项表
-- @return table|nil 分量 {params=..., values=..., conditions=...}；失败返回 nil
local function param_component_from_conic(GB, ring, orig_exprs, cleaned, opts)
    local vars = ring.vars
    if #vars ~= 2 or #GB ~= 1 then return nil end
    local f = GB[1]
    if P.total_degree(f) ~= 2 then return nil end
    local xname, yname = vars[1], vars[2]
    for _, v in ipairs(P.vars(f)) do
        if v ~= xname and v ~= yname then return nil end
    end
    local fl = P.factor_list(f)
    local nfac = 0
    for _, fe in ipairs(fl.factors) do
        if not P.is_const(fe.poly) then nfac = nfac + 1 end
    end
    if nfac > 1 then return nil end
    local x0, y0 = find_conic_rational_point(f, xname, yname)
    if not x0 then return nil end
    -- 光滑性：P0 处两偏导不同时为零
    local fx = P.eval(P.diff(f, xname), { [xname] = x0, [yname] = y0 })
    local fy = P.eval(P.diff(f, yname), { [xname] = x0, [yname] = y0 })
    if R.is_zero(fx) and R.is_zero(fy) then return nil end
    local used = used_symbols(orig_exprs, vars)
    local pnames = pick_parametric_names(1, used, opts)
    local tname = pnames[1]
    local py = P.from_var(yname)
    local pt = P.from_var(tname)
    local xsub = P.add(P.const(x0), P.mul(pt, P.sub(py, P.const(y0))))
    local fsub_node = E.subs(P.to_node(f), xname, P.to_node(xsub))
    local fsub = P.from_node(fsub_node)
    if not fsub then return nil end
    -- 直线代入后 f 含因子 (y-y0)（P0 在曲线上），约去后得关于 y 的一次式 q = A(t)*y + B(t)
    local q = P.div_exact(fsub, P.sub(py, P.const(y0)))
    if not q or P.is_zero(q) then return nil end
    -- q = A(t)*y + B(t)
    local A, B = new_poly(), new_poly()
    for k, term in pairs(q.terms) do
        local ey = term.e[yname] or 0
        if ey > 1 then return nil end
        local e2 = {}
        for v, ex in pairs(term.e) do
            if ex > 0 and v ~= yname then e2[v] = ex end
        end
        local key = mono_key(e2)
        local dst = (ey == 1) and A or B
        local cur = dst.terms[key]
        if cur then
            cur.c = R.add(cur.c, term.c)
            if R.is_zero(cur.c) then dst.terms[key] = nil end
        else
            dst.terms[key] = { c = term.c, e = e2 }
        end
    end
    if P.is_zero(A) then return nil end
    local g = P.gcd(A, B)
    if not P.is_const(g) then
        local Aq = P.div_exact(A, g)
        local Bq = P.div_exact(B, g)
        if Aq and Bq then A, B = Aq, Bq end
    end
    local Anode = P.to_node(A)
    -- 由 A(t)*y + B(t) = 0 解出 y = -B/A
    local ynum = P.neg(B)
    local y_expr = P.is_zero(ynum) and E.num(0) or E.div(P.to_node(ynum), Anode)
    -- x = x0 + t*(y - y0) = (x0*A - t*(B + y0*A)) / A
    local xnum = P.sub(P.scale(A, x0), P.mul(pt, P.add(B, P.scale(A, y0))))
    local x_expr = P.is_zero(xnum) and E.num(0) or E.div(P.to_node(xnum), Anode)
    if not contains_var(x_expr, tname) and not contains_var(y_expr, tname) then return nil end
    local values = {}
    if xname == vars[1] then
        values[1], values[2] = x_expr, y_expr
    else
        values[1], values[2] = y_expr, x_expr
    end
    local map_sub = { [xname] = x_expr, [yname] = y_expr }
    for _, pp in ipairs(cleaned) do
        local sub = E.simplify(E.subs(P.to_node(pp), map_sub))
        if not rational_expr_zero(sub) then return nil end
    end
    local conds = {}
    if not P.is_const(A) then
        conds[1] = E.rel("!=", Anode, E.num(0))
    end
    return { params = pnames, values = values, conditions = conds }
end

-- 把参数化分量组装成 call(parametric_solution, { parameters, components, conditions }) 节点
-- @param table comp 分量 {params=名称数组, values=节点数组, conditions=条件节点数组}
-- @param table vars 变量名数组（与 values 顺序一致）
-- @return table parametric_solution 节点
local function make_parametric_node(comp, vars)
    local pnodes = {}
    for i = 1, #comp.params do pnodes[i] = E.sym(comp.params[i]) end
    local rels = {}
    for i = 1, #vars do
        rels[i] = E.rel("=", E.sym(vars[i]), E.simplify(comp.values[i]))
    end
    return Nd.call_raw("parametric_solution", {
        Nd.call_raw("parameters", pnodes),
        Nd.call_raw("components", rels),
        Nd.call_raw("conditions", comp.conditions or {}),
    })
end

-- 从正维 GB 尝试得到参数化节点（先三角消元，再二次曲线参数化）
-- @param table GB 约化基
-- @param table ring 环描述
-- @param table orig_exprs 原始表达式数组
-- @param table cleaned 非零多项式数组
-- @param table opts 选项表
-- @return table|nil parametric_solution 节点或 no_solutions；失败返回 nil
local function try_parametric_from_GB(GB, ring, orig_exprs, cleaned, opts)
    if not GB or #GB == 0 then return nil end
    if has_nonzero_const(GB) then return E.sym("no_solutions") end
    if is_zero_dim(GB, ring) then return nil end
    local ok, comp = pcall(function()
        local c = param_component_from_triangular(GB, ring, orig_exprs, cleaned, opts)
        if c then return c end
        return param_component_from_conic(GB, ring, orig_exprs, cleaned, opts)
    end)
    if ok and comp then return make_parametric_node(comp, ring.vars) end
    return nil
end

-- 有限解的统一后处理：验证、去重、排序后输出 finite_solutions 或 no_solutions
-- @param table pts 解的数组（每项为节点数组）
-- @param table orig_exprs 原始表达式数组
-- @param table vars 变量名数组
-- @param string domain real 或 complex
-- @return table 结果节点
local function finalize_points(pts, orig_exprs, vars, domain)
    local good, seen = {}, {}
    for _, pt in ipairs(pts) do
        if verify_point(orig_exprs, vars, pt, domain) then
            local k = point_key(pt)
            if not seen[k] then
                seen[k] = true
                good[#good + 1] = pt
            end
        end
    end
    if #good == 0 then return E.sym("no_solutions") end
    good = sort_points(good)
    return Nd.call_raw("finite_solutions", rows_to_nodes(good))
end

-- 叶层直接求解：GB + solve_zero_dim；非零维或超限返回 nil 由调用者回退
-- @param table polys 非零多项式数组
-- @param table ring 环描述
-- @param string domain real 或 complex
-- @param table opts 选项表
-- @return table|nil 解的数组；失败返回 nil
local function solve_polys_direct(polys, ring, domain, opts)
    local GB = groebner(polys, ring, gb_options_from(opts))
    if not GB then return nil end
    if has_nonzero_const(GB) then return {} end
    if not is_zero_dim(GB, ring) then return nil end
    return solve_zero_dim(GB, ring, domain, 0)
end

-- 因子拆解求解：把某个可因子分解的方程拆成各因子分支递归求解，再合并解集
-- @param table polys 非零多项式数组
-- @param table ring 环描述
-- @param string domain real 或 complex
-- @param number depth 递归深度（达到 3 层不再拆分）
-- @param table budget 访问预算表 { nodes = 已用节点数 }
-- @param table opts 选项表
-- @return table|nil 解的数组；任一分支失败或超预算时为 nil
local function solve_by_split(polys, ring, domain, depth, budget, opts)
    if budget.nodes > 32 then return nil end
    budget.nodes = budget.nodes + 1
    local split_idx, split_factors = nil, nil
    if depth < 3 then
        for i = 1, #polys do
            local ok, fl = pcall(P.factor_list, polys[i])
            if ok and fl and #fl.factors >= 2 then
                local fs = {}
                for _, fe in ipairs(fl.factors) do
                    if not P.is_const(fe.poly) and not P.is_zero(fe.poly) then
                        fs[#fs + 1] = fe.poly
                    end
                end
                if #fs >= 2 then
                    split_idx, split_factors = i, fs
                    break
                end
            end
        end
    end
    if not split_idx then
        return solve_polys_direct(polys, ring, domain, opts)
    end
    local allpts = {}
    for _, fac in ipairs(split_factors) do
        local branch = {}
        for i = 1, #polys do
            if i == split_idx then branch[#branch + 1] = fac else branch[#branch + 1] = polys[i] end
        end
        local pts = solve_by_split(branch, ring, domain, depth + 1, budget, opts)
        if not pts then return nil end
        for _, pt in ipairs(pts) do allpts[#allpts + 1] = pt end
    end
    return allpts
end

-- 求解多项式系统（模块主入口，返回 AST 结果节点）
-- @param table|string eqs_in 方程组：vector 节点、单个方程节点或 Lua 数组（元素可为字符串或 rel 节点）
-- @param table|string vars_in 变量列表（决定消元字典序，先列出的变量更大）
-- @param table|string|nil opts 选项（可直接传 domain 字符串），详见文件头
-- @return table 结果节点：finite_solutions / no_solutions / solution_components / rur / parametric_solution / unsupported
function M.polynomial_system(eqs_in, vars_in, opts)
    opts = opts or {}
    if type(opts) == "string" then opts = { domain = opts } end
    local domain = (opts.domain == "complex") and "complex" or "real"
    local vars = list_from_vars(vars_in)
    if #vars == 0 then error("polynomial_system: variable list must be non-empty") end
    -- 去重检查
    local vseen = {}
    for _, v in ipairs(vars) do
        if vseen[v] then error("polynomial_system: duplicate variable '" .. v .. "'") end
        vseen[v] = true
    end
    local want_rur = opts.representation == "rur"
        or opts.representation == "rational_univariate_representation"
        or opts.method == "rur"
        or opts.method == "rational_univariate_representation"
    local want_parametric = opts.representation == "parametric"
        or opts.representation == "parametrization"
        or opts.method == "parametric"
        or opts.parametric == true

    -- 预处理方程为表达式（实域先做同号非负项分裂）
    local orig_exprs, pieces = build_expressions(eqs_in, domain == "real")
    if not orig_exprs then return E.sym("unsupported") end

    -- RUR 输出分支：real 域先在未分裂的代数理想上尝试（RUR 表示代数闭包上的解集）
    if want_rur and domain == "real" then
        local rur_node = try_rur_from_exprs(orig_exprs, vars, opts)
        if rur_node ~= nil then return rur_node end
    end

    -- 转为多项式
    local polys, all_zero = exprs_to_polys(pieces, vseen)
    if not polys then return E.sym("unsupported") end
    if all_zero then
        if want_parametric then
            local used = used_symbols(orig_exprs, vars)
            local pnames = pick_parametric_names(#vars, used, opts)
            local values = {}
            for i = 1, #vars do values[i] = E.sym(pnames[i]) end
            return make_parametric_node({ params = pnames, values = values, conditions = {} }, vars)
        end
        -- 整个空间：一个自由分量
        local row = {}
        for i = 1, #vars do row[i] = var_node(vars[i]) end
        return Nd.call_raw("solution_components", { E.vector(row) })
    end
    local ring = make_ring(vars)
    -- 常数非零方程 -> 无解
    local cleaned = {}
    for _, p in ipairs(polys) do
        if P.is_const(p) then
            if not P.is_zero(p) then return E.sym("no_solutions") end
        else
            cleaned[#cleaned + 1] = p
        end
    end
    if #cleaned == 0 then return E.sym("no_solutions") end

    local stats = opts.stats
    if type(stats) ~= "table" then stats = {} end
    local gb_opts = gb_options_from(opts)
    gb_opts.stats = stats

    -- 显式要求因子拆解时先走分支求解
    if opts.split == true and not want_rur then
        local pts = solve_by_split(cleaned, ring, domain, 0, { nodes = 0 }, opts)
        if pts then
            stats.split_used = true
            return finalize_points(pts, orig_exprs, vars, domain)
        end
    end

    local GB = groebner(cleaned, ring, gb_opts)
    if not GB then
        -- 超限/溢出失败时，若允许则尝试因子拆解回退（用户显式上限导致的失败不绕过）
        local lh = stats.limit_hit
        local user_limit = lh == "max_pairs" or lh == "max_basis" or lh == "max_degree" or lh == "unknown_method"
        if opts.split ~= false and not user_limit then
            local pts = solve_by_split(cleaned, ring, domain, 0, { nodes = 0 }, opts)
            if pts then
                stats.limit_hit = nil
                stats.error = nil
                stats.split_used = true
                return finalize_points(pts, orig_exprs, vars, domain)
            end
        end
        return E.sym("unsupported")
    end
    if has_nonzero_const(GB) then return E.sym("no_solutions") end
    if want_rur then
        local rur_node = try_shape_rur(GB, ring, orig_exprs, opts, vars)
        if rur_node == nil then
            rur_node = try_non_shape_rur_from_GB(GB, ring, orig_exprs, opts, vars)
        end
        if rur_node ~= nil then return rur_node end
    end
    if is_zero_dim(GB, ring) then
        local pts = solve_zero_dim(GB, ring, domain, 0)
        if not pts and opts.split ~= false then
            pts = solve_by_split(cleaned, ring, domain, 0, { nodes = 0 }, opts)
            if pts then stats.split_used = true end
        end
        if not pts then return E.sym("unsupported") end
        -- 过滤/验证/去重/排序
        return finalize_points(pts, orig_exprs, vars, domain)
    end
    -- 正维分支
    if want_parametric then
        local pnode = try_parametric_from_GB(GB, ring, orig_exprs, cleaned, opts)
        if pnode ~= nil then return pnode end
        return E.sym("unsupported")
    end
    local rows = extract_components(GB, ring, domain)
    if rows then
        local row_nodes = rows_to_nodes(rows)
        local args = {}
        for i = 1, #row_nodes do args[i] = row_nodes[i] end
        return Nd.call_raw("solution_components", args)
    end
    -- 旧的正维消元失败时自动尝试有理参数化
    local pnode = try_parametric_from_GB(GB, ring, orig_exprs, cleaned, opts)
    if pnode ~= nil then return pnode end
    local row = {}
    for i = 1, #vars do row[i] = var_node(vars[i]) end
    return Nd.call_raw("solution_components", { E.call("component_unresolved", E.vector(row)) })
end

------------------------------------------------------------------------------
-- 导出扩展：groebner_basis / rur
------------------------------------------------------------------------------

-- 计算方程组的字典序约化 Gröbner 基，返回 call(groebner_basis, {g1,...,gk})
-- @param table|string eqs_in 方程组（同 polynomial_system）
-- @param table|string vars_in 变量列表
-- @param table|string|nil opts 选项（Gröbner 选项与 stats，见文件头）
-- @return table groebner_basis 节点或 sym(unsupported)
function M.groebner_basis(eqs_in, vars_in, opts)
    opts = opts or {}
    if type(opts) == "string" then opts = {} end
    local vars = list_from_vars(vars_in)
    if #vars == 0 then error("groebner_basis: variable list must be non-empty") end
    local vseen = {}
    for _, v in ipairs(vars) do
        if vseen[v] then error("groebner_basis: duplicate variable '" .. v .. "'") end
        vseen[v] = true
    end
    local orig_exprs, pieces = build_expressions(eqs_in, false)
    if not orig_exprs then return E.sym("unsupported") end
    local polys = exprs_to_polys(pieces, vseen)
    if not polys then return E.sym("unsupported") end
    local ring = make_ring(vars)
    local GB = groebner(polys, ring, gb_options_from(opts))
    if not GB then return E.sym("unsupported") end
    local items = {}
    for i = 1, #GB do items[i] = P.to_node(GB[i]) end
    return Nd.call_raw("groebner_basis", items)
end

-- 对零维理想给出有理单变量表示 call(rur, { t, vector(p1(t),...,pn(t)), P(t) })
-- shape 理想取 x_n=t、x_i=h_i(t)；非 shape 零维理想用本原线性型 + 商代数 Krylov 线性代数求 P(t) 及 xi=pi(t)
-- P(t) 为首一消去多项式，其每个根代入 pi 即得解，且代数闭包上的所有解均由这些根给出
-- @param table|string eqs_in 方程组（同 polynomial_system）
-- @param table|string vars_in 变量列表
-- @param table|string|nil opts 选项（opts.parameter 指定参数名，默认 t，冲突时自动取 t_1...；Gröbner 选项同上）
-- @return table rur 节点；单位理想返回 sym(no_solutions)；非零维/非本原返回 sym(unsupported)
function M.rur(eqs_in, vars_in, opts)
    opts = opts or {}
    if type(opts) == "string" then opts = {} end
    local vars = list_from_vars(vars_in)
    if #vars == 0 then error("rur: variable list must be non-empty") end
    local vseen = {}
    for _, v in ipairs(vars) do
        if vseen[v] then error("rur: duplicate variable '" .. v .. "'") end
        vseen[v] = true
    end
    local orig_exprs, pieces = build_expressions(eqs_in, false)
    if not orig_exprs then return E.sym("unsupported") end
    local polys, all_zero = exprs_to_polys(pieces, vseen)
    if not polys then return E.sym("unsupported") end
    if all_zero then return E.sym("unsupported") end
    local cleaned = {}
    for _, p in ipairs(polys) do
        if P.is_const(p) then
            if not P.is_zero(p) then return E.sym("no_solutions") end
        else
            cleaned[#cleaned + 1] = p
        end
    end
    if #cleaned == 0 then return E.sym("unsupported") end
    local ring = make_ring(vars)
    local GB = groebner(cleaned, ring, gb_options_from(opts))
    if not GB then return E.sym("unsupported") end
    if has_nonzero_const(GB) then return E.sym("no_solutions") end
    if not is_zero_dim(GB, ring) then return E.sym("unsupported") end
    local shape = shape_of_GB(GB, ring)
    if not shape then
        local node = try_non_shape_rur_from_GB(GB, ring, orig_exprs, opts, vars)
        if node ~= nil then return node end
        return E.sym("unsupported")
    end
    local used = used_symbols(orig_exprs, vars)
    local param = pick_rur_param(opts, used, shape.tname)
    return make_shape_rur_node(shape, param)
end

-- 对正维系统尝试有理参数化，返回 call(parametric_solution, { parameters, components, conditions })
-- 参数表达式为参数的有理函数，conditions 列出分母/系数非零等参数域条件
-- @param table|string eqs_in 方程组（同 polynomial_system）
-- @param table|string vars_in 变量列表
-- @param table|string|nil opts 选项（domain、parameter、gb_method 等）
-- @return table parametric_solution / finite_solutions / no_solutions / sym(unsupported)
function M.parametric_system(eqs_in, vars_in, opts)
    opts = opts or {}
    if type(opts) == "string" then opts = { domain = opts } end
    local domain = (opts.domain == "complex") and "complex" or "real"
    local vars = list_from_vars(vars_in)
    if #vars == 0 then error("parametric_system: variable list must be non-empty") end
    local vseen = {}
    for _, v in ipairs(vars) do
        if vseen[v] then error("parametric_system: duplicate variable '" .. v .. "'") end
        vseen[v] = true
    end
    local orig_exprs, pieces = build_expressions(eqs_in, false)
    if not orig_exprs then return E.sym("unsupported") end
    local polys, all_zero = exprs_to_polys(pieces, vseen)
    if not polys then return E.sym("unsupported") end
    if all_zero then
        local used = used_symbols(orig_exprs, vars)
        local pnames = pick_parametric_names(#vars, used, opts)
        local values = {}
        for i = 1, #vars do values[i] = E.sym(pnames[i]) end
        return make_parametric_node({ params = pnames, values = values, conditions = {} }, vars)
    end
    local cleaned = {}
    for _, p in ipairs(polys) do
        if P.is_const(p) then
            if not P.is_zero(p) then return E.sym("no_solutions") end
        else
            cleaned[#cleaned + 1] = p
        end
    end
    if #cleaned == 0 then return E.sym("no_solutions") end
    local ring = make_ring(vars)
    local gbopts = gb_options_from(opts)
    if gbopts.method == "parametric" or gbopts.method == "parametrization"
        or gbopts.method == "rational_parametrization" then
        gbopts.method = opts.gb_method or "buchberger"
    end
    local GB = groebner(cleaned, ring, gbopts)
    if not GB then return E.sym("unsupported") end
    if has_nonzero_const(GB) then return E.sym("no_solutions") end
    if is_zero_dim(GB, ring) then
        local pts = solve_zero_dim(GB, ring, domain, 0)
        if not pts then return E.sym("unsupported") end
        return finalize_points(pts, orig_exprs, vars, domain)
    end
    local pnode = try_parametric_from_GB(GB, ring, orig_exprs, cleaned, opts)
    if pnode ~= nil then return pnode end
    return E.sym("unsupported")
end

------------------------------------------------------------------------------
-- 超越式原子多项式转换（factor_transcendental / substitution_polynomial 共用）
------------------------------------------------------------------------------

-- 提取 exp(arg) 的相位：arg = k * body（k 为非零整数，body 为去掉数值系数的表达式）
-- @param table arg exp 的参数表达式节点
-- @return number, table 相位系数 k 与相位主体 body
local function exp_phase(arg)
    if arg.k == "mul" then
        local first = arg.args[1]
        if first and first.k == "num" and R.is_int(first.r) then
            local k = BI.to_int(R.num(first.r))
            if k and k ~= 0 then
                local rest = {}
                for i = 2, #arg.args do rest[#rest + 1] = arg.args[i] end
                local body
                if #rest == 1 then body = rest[1] else body = E.mul(rest) end
                return k, body
            end
        end
    end
    return 1, arg
end

-- 收集所有 exp 调用，按相位主体分组后用最大公因子提为共同底数原子，建立 exp 节点到幂次的映射
-- @param table expr 表达式节点
-- @return table map exp 节点键 -> { base_key=..., base_node=..., power=整数 }（不可合并的组不出现）
local function exp_phase_map(expr)
    local exp_nodes = {}
    -- 深度优先遍历，收集所有单参数 exp 调用（e -> nil）
    local function walk(e)
        if type(e) ~= "table" then return end
        if e.k == "call" and e.name == "exp" and #e.args == 1 then
            exp_nodes[#exp_nodes + 1] = e
        end
        local kids = Nd.children(e)
        if kids then
            for i = 1, #kids do walk(kids[i]) end
        end
    end
    walk(expr)
    local groups = {}
    local order = {}
    for _, en in ipairs(exp_nodes) do
        local arg = en.args[1]
        local k, body = exp_phase(arg)
        local bkey = Nd.key(body)
        if not groups[bkey] then
            groups[bkey] = { body = body, items = {} }
            order[#order + 1] = bkey
        end
        local g = groups[bkey]
        g.items[#g.items + 1] = { node = en, k = k }
    end
    local map = {}
    for _, bkey in ipairs(order) do
        local g = groups[bkey]
        local all_pos, all_neg = true, true
        local gcdv = 0
        for _, it in ipairs(g.items) do
            if it.k < 0 then all_pos = false else all_neg = false end
            local a = math.abs(it.k)
            if gcdv == 0 then gcdv = a else
                local x, y = gcdv, a
                while y ~= 0 do x, y = y, x % y end
                gcdv = x
            end
        end
        -- 只有同号相位才能提公因子作为公共底数（正相位取 gcd，负相位取 -gcd）
        if gcdv > 0 and (all_pos or all_neg) then
            local base_coeff = all_pos and gcdv or -gcdv
            local base_arg
            if base_coeff == 1 then base_arg = g.body
            elseif base_coeff == -1 then base_arg = E.neg(g.body)
            else base_arg = E.mul(E.num(base_coeff), g.body) end
            local base_node = E.call("exp", base_arg)
            local base_key = Nd.key(base_node)
            for _, it in ipairs(g.items) do
                local pw = math.abs(it.k) // gcdv
                map[Nd.key(it.node)] = { base_key = base_key, base_node = base_node, power = pw }
            end
        end
    end
    return map
end

-- 把表达式转成关于原子的多项式：每个函数调用/符号（及指数相位合并后的底数）映射为内部变量名
-- 选项 opts: phase_map（exp_phase_map 结果）、fixed_atom_key（只把该基础原子映射为 U）、xname（自变量名）
-- @param table expr 表达式节点
-- @param string xname 自变量名（系数原子不得含 x）
-- @param table opts 选项表
-- @return table|nil, table|nil 原子多项式、内部变量名 -> 原始节点 映射；不支持的输入为 nil
local function expr_to_atom_poly(expr, xname, opts)
    opts = opts or {}
    local atoms = {}       -- internal var name -> original node
    local atom_by_key = {} -- key -> internal var name
    local next_id = 0
    -- 复用或分配内部原子变量名（node -> 内部变量名）
    local function new_atom(node)
        local k = Nd.key(node)
        local existing = atom_by_key[k]
        if existing then return existing end
        next_id = next_id + 1
        local nm = "\1a" .. next_id
        atoms[nm] = node
        atom_by_key[k] = nm
        return nm
    end
    local phase_map = opts.phase_map
    local fixed_key = opts.fixed_atom_key
    -- 递归转换：num/sym/add/mul/pow/call 可作原子，其它节点类型一律不支持（e -> 多项式|nil）
    local function convert(e)
        local k = e.k
        if k == "num" then return P.const(e.r) end
        if k == "float" or k == "inf" or k == "bool" or k == "rel" or k == "logic"
            or k == "vector" or k == "matrix" or k == "finite_set" or k == "interval"
            or k == "interval_union" or k == "integral" or k == "limit" or k == "sum" or k == "product" then
            return nil
        end
        -- 指数相位：exp(arg) 可能被改写为某个基础原子的幂
        if k == "call" and e.name == "exp" and #e.args == 1 and phase_map then
            local info = phase_map[Nd.key(e)]
            if info then
                if fixed_key then
                    if info.base_key == fixed_key then
                        return P.pow(P.from_var("U"), info.power)
                    else
                        -- 若该 exp 节点本身不依赖 x，交由下方系数处理；否则失败
                        if contains_var(e, xname) then return nil end
                    end
                else
                    -- 通用：用 base_node 作为原子（可能等于自身）
                    local nm = new_atom(info.base_node)
                    return P.pow(P.from_var(nm), info.power)
                end
            end
        end
        if k == "sym" then
            if fixed_key and e.name == xname then
                return P.from_var("U")
            end
            if fixed_key then
                -- 其它符号：若依赖 x 不可能；作为系数原子（但不允许含 x，符号不是 x 则允许）
                return P.from_var(new_atom(e))
            end
            return P.from_var(new_atom(e))
        end
        if k == "add" then
            local acc = P.const(0)
            for i = 1, #e.args do
                local q = convert(e.args[i])
                if not q then return nil end
                acc = P.add(acc, q)
            end
            return acc
        end
        if k == "mul" then
            local acc = P.const(1)
            for i = 1, #e.args do
                local q = convert(e.args[i])
                if not q then return nil end
                acc = P.mul(acc, q)
            end
            return acc
        end
        if k == "pow" then
            local ex = e.e
            if ex.k == "num" and R.is_int(ex.r) then
                local n = BI.to_int(R.num(ex.r))
                if n and n >= 0 and n <= 100000 then
                    -- 检查底数
                    local base = convert(e.b)
                    if not base then return nil end
                    if n > 1024 and not P.is_const(base) and #P.vars(base) > 1 then return nil end
                    return P.pow(base, n)
                end
            end
            -- 非整数/负指数：若整个子表达式不依赖 x，可作为系数原子；否则失败
            if fixed_key and not contains_var(e, xname) then
                return P.from_var(new_atom(e))
            end
            return nil
        end
        -- call 或其它可作原子的表达式
        if k == "call" then
            if fixed_key then
                if not contains_var(e, xname) then
                    return P.from_var(new_atom(e))
                end
                -- 依赖 x 的其它 call：除非 fixed_key 是这个 call 对应的基础原子（由上面 exp 处理）
                return nil
            else
                return P.from_var(new_atom(e))
            end
        end
        if not contains_var(e, xname) and fixed_key then
            return P.from_var(new_atom(e))
        end
        return nil
    end
    local p = convert(expr)
    if not p then return nil end
    return p, atoms
end

-- 内部原子多项式转表达式节点：内部变量名还原为原子节点，U 按 principal_name 替换
-- @param table p 原子多项式
-- @param table atoms 内部变量名 -> 原子节点 映射
-- @param string|nil principal_name 主变量 U 对应的符号名（nil 时 U 保留为原子）
-- @return table 表达式节点
local function atom_poly_to_node(p, atoms, principal_name)
    -- principal_name: 若设置（如 "U" 或某个系数变量），用对应符号/原子替换
    if P.is_zero(p) then return E.num(0) end
    local keys = {}
    for k, t in pairs(p.terms) do keys[#keys + 1] = k end
    table.sort(keys)
    local terms = {}
    for _, mk in ipairs(keys) do
        local t = p.terms[mk]
        local factors = {}
        local c = t.c
        local names = {}
        for n, e in pairs(t.e) do if e > 0 then names[#names + 1] = n end end
        table.sort(names)
        if #names == 0 then
            terms[#terms + 1] = E.num(c)
        else
            if not R.is_one(c) then factors[#factors + 1] = E.num(c) end
            for _, n in ipairs(names) do
                local e = t.e[n]
                local base
                if n == "U" and principal_name then
                    base = E.sym(principal_name)
                elseif atoms[n] then
                    base = atoms[n]
                else
                    base = E.sym(n)
                end
                if e == 1 then factors[#factors + 1] = base
                else factors[#factors + 1] = E.pow(base, E.num(e)) end
            end
            if #factors == 1 then terms[#terms + 1] = factors[1]
            else terms[#terms + 1] = E.mul(factors) end
        end
    end
    if #terms == 1 then return E.simplify(terms[1]) end
    return E.simplify(E.add(terms))
end

-- 收集表达式中依赖 x 的函数调用候选原子（walk 先序登记，walk2 再按嵌套深度从深到浅补充）
-- @param table expr 表达式节点
-- @param string xname 自变量名
-- @return table 候选原子节点数组
local function collect_atoms(expr, xname)
    local out = {}
    local seen = {}
    -- 先序遍历登记依赖 x 的调用节点（e -> nil）
    local function walk(e)
        if type(e) ~= "table" then return end
        if e.k == "call" then
            if contains_var(e, xname) then
                local k = Nd.key(e)
                if not seen[k] then seen[k] = true; out[#out + 1] = e end
            end
            -- 先遍历参数（内层优先）
            for i = 1, #e.args do walk(e.args[i]) end
        elseif e.k == "pow" then
            walk(e.b); walk(e.e)
        elseif e.k == "add" or e.k == "mul" then
            for i = 1, #e.args do walk(e.args[i]) end
        elseif e.k == "rel" then
            walk(e.lhs); walk(e.rhs)
        elseif e.k == "logic" then
            for i = 1, #e.args do walk(e.args[i]) end
        elseif e.k == "vector" or e.k == "finite_set" or e.k == "interval_union" or e.k == "matrix" then
            for i = 1, #e.items do walk(e.items[i]) end
        elseif e.k == "interval" then walk(e.lo); walk(e.hi) end
    end
    -- 二级收集：复用同一个 seen，只登记 walk 未遇到的调用，并按嵌套深度从深到浅排序
    local list = {}
    -- 按嵌套深度登记候选（depth 从 0 递增，越大表示嵌套越深）（e, depth -> nil）
    local function walk2(e, depth)
        if type(e) ~= "table" then return end
        if e.k == "call" then
            if contains_var(e, xname) then
                local k = Nd.key(e)
                if not seen[k] then seen[k] = true; list[#list + 1] = { node = e, depth = depth } end
            end
            for i = 1, #e.args do walk2(e.args[i], depth + 1) end
        elseif e.k == "pow" then walk2(e.b, depth + 1); walk2(e.e, depth + 1)
        elseif e.k == "add" or e.k == "mul" then
            for i = 1, #e.args do walk2(e.args[i], depth + 1) end
        elseif e.k == "rel" then walk2(e.lhs, depth + 1); walk2(e.rhs, depth + 1)
        end
    end
    walk2(expr, 0)
    table.sort(list, function(a, b)
        if a.depth ~= b.depth then return a.depth > b.depth end
        return Nd.key(a.node) < Nd.key(b.node)
    end)
    for i = 1, #list do out[i] = list[i].node end
    return out
end

-- 选择未出现在 expr 中的新符号名（优先 preferred，默认 u，冲突时用 u_1, u_2, ...）
-- @param table expr 表达式节点
-- @param string|nil preferred 首选名称
-- @return string 可用的新名称
local function fresh_var_name(expr, preferred)
    local fs = Nd.free_symbols(expr)
    local base = preferred or "u"
    if not fs[base] then return base end
    local i = 1
    while true do
        local cand = base .. "_" .. i
        if not fs[cand] then return cand end
        i = i + 1
        if i > 10000 then error("polysys: cannot allocate fresh variable") end
    end
end

-- 把 expr 转成关于主变量 U（即 atom）的多项式，其余与 x 无关的子表达式作为系数原子
-- @param table expr 表达式节点
-- @param string xname 自变量名
-- @param table atom 指定的原子节点
-- @param table phase_map exp_phase_map 结果
-- @return table|nil, table|nil 原子多项式、系数原子映射；失败返回 nil
local function atom_poly_convert_for_atom(expr, xname, atom, phase_map)
    local atoms = {}
    local by_key = {}
    local next_id = 0
    local atom_key = Nd.key(atom)
    -- 复用或分配系数原子变量名（以内部前缀命名，避免与主变量 U 冲突）（node -> 内部名）
    local function new_coeff(node)
        local k = Nd.key(node)
        local ex = by_key[k]
        if ex then return ex end
        next_id = next_id + 1
        local nm = "\1c" .. next_id
        by_key[k] = nm
        atoms[nm] = node
        return nm
    end
    -- 递归转换：命中 atom 或 exp 相位底数时用 U，其余与 x 无关部分作系数原子（e -> 多项式|nil）
    local function conv(e)
        local k = e.k
        if k == "num" then return P.const(e.r) end
        if k == "sym" then
            if e.name == xname then
                -- 只有 atom 是 x 本身时才允许
                if atom.k == "sym" and atom.name == xname then return P.from_var("U") end
                return nil
            end
            return P.from_var(new_coeff(e))
        end
        if k == "add" then
            local acc = P.const(0)
            for i = 1, #e.args do
                local q = conv(e.args[i]); if not q then return nil end
                acc = P.add(acc, q)
            end
            return acc
        end
        if k == "mul" then
            local acc = P.const(1)
            for i = 1, #e.args do
                local q = conv(e.args[i]); if not q then return nil end
                acc = P.mul(acc, q)
            end
            return acc
        end
        if k == "pow" then
            local ex = e.e
            if ex.k == "num" and R.is_int(ex.r) then
                local n = BI.to_int(R.num(ex.r))
                if n and n >= 0 and n <= 100000 then
                    local base = conv(e.b); if not base then return nil end
                    return P.pow(base, n)
                end
            end
            if not contains_var(e, xname) then return P.from_var(new_coeff(e)) end
            return nil
        end
        if k == "call" and e.name == "exp" and #e.args == 1 and phase_map then
            local info = phase_map[Nd.key(e)]
            if info then
                if info.base_key == atom_key then
                    return P.pow(P.from_var("U"), info.power)
                end
                -- 可能是其它指数相位：若 depend x => 失败
                if contains_var(e, xname) then return nil end
            end
        end
        if Nd.key(e) == atom_key then
            return P.from_var("U")
        end
        if not contains_var(e, xname) then
            return P.from_var(new_coeff(e))
        end
        return nil
    end
    local p = conv(expr)
    if not p then return nil end
    return p, atoms
end

-- 寻找可整体替换的原子：优先指数相位底数，其次各函数调用，最后才考虑 x 自身
-- @param table expr 表达式节点
-- @param string xname 自变量名
-- @return table|nil, table|nil, table|nil 原子节点、关于 U 的多项式、系数原子映射；找不到时全为 nil
local function find_substitution(expr, xname)
    local phase_map = exp_phase_map(expr)
    local candidates = {}
    -- 指数相位基础原子优先
    local seen_base = {}
    for _, info in pairs(phase_map) do
        if not seen_base[info.base_key] and contains_var(info.base_node, xname) then
            seen_base[info.base_key] = true
            candidates[#candidates + 1] = info.base_node
        end
    end
    for _, a in ipairs(collect_atoms(expr, xname)) do
        local k = Nd.key(a)
        if not seen_base[k] then seen_base[k] = true; candidates[#candidates + 1] = a end
    end
    -- x 自身候选
    local xnode = E.sym(xname)
    local xk = Nd.key(xnode)
    if not seen_base[xk] then candidates[#candidates + 1] = xnode end
    for _, atom in ipairs(candidates) do
        -- 如果 atom 本身是 exp phase 基础原子，phase_map 按 key 匹配需要 base_key==key(atom)
        -- 若 atom 是 phase 基础原子但 base_key 与之相等即可
        local p, atoms = atom_poly_convert_for_atom(expr, xname, atom, phase_map)
        if p and not P.is_zero(p) then
            -- 验证系数原子不含 x（conv 已限制，但 phase 处理可能漏掉）
            local ok = true
            for _, node in pairs(atoms) do
                if contains_var(node, xname) then ok = false; break end
            end
            if ok then
                return atom, p, atoms
            end
        end
    end
    return nil
end

------------------------------------------------------------------------------
-- 核心导出：substitution_polynomial
------------------------------------------------------------------------------

-- 把表达式写成某个原子 A 的多项式，返回 call(substitution, { fresh, A, poly(fresh) })
-- @param table expr 表达式节点
-- @param string|table x 自变量名或符号节点
-- @return table substitution 节点；不满足条件返回 sym(unsupported)
function M.substitution_polynomial(expr, x)
    if type(expr) ~= "table" or type(expr.k) ~= "string" then error("substitution_polynomial: expected expression node") end
    local xname = varname(x)
    local atom, poly, atoms = find_substitution(expr, xname)
    if not atom then return E.sym("unsupported") end
    local fresh = fresh_var_name(expr, "u")
    -- 构造关于 fresh 的多项式节点：把 "U" 当作 fresh 符号
    local poly_node = atom_poly_to_node(poly, atoms, fresh)
    -- atom_poly_to_node 中 "U" 会用 principal_name; 但其它系数原子 atoms 中无 U
    if not poly_node then return E.sym("unsupported") end
    return E.call("substitution", E.sym(fresh), atom, poly_node)
end

------------------------------------------------------------------------------
-- 三角函数同频合并与核心导出 factor_transcendental
------------------------------------------------------------------------------

-- 识别 sin(u)^2 或 cos(u)^2 形式的项，抽出函数名、参数与数值系数
-- @param table a 项节点
-- @return string|nil, table|nil, table|nil sin 或 cos、参数 u、系数；不符合形式时为 nil
local function trig_term_info(a)
    local coeff = RONE
    local core = a
    if a.k == "mul" then
        local nonnum = {}
        for i = 1, #a.args do
            local f = a.args[i]
            if f.k == "num" and #nonnum == 0 then
                coeff = R.mul(coeff, f.r)
            elseif f.k == "num" then
                coeff = R.mul(coeff, f.r)
            else
                nonnum[#nonnum + 1] = f
            end
        end
        if #nonnum ~= 1 then return nil end
        core = nonnum[1]
    end
    if core.k ~= "pow" or core.e.k ~= "num" then return nil end
    if R.cmp(core.e.r, R.rat(2, 1)) ~= 0 then return nil end
    local b = core.b
    if b.k == "call" and #b.args == 1 and (b.name == "sin" or b.name == "cos") then
        return b.name, b.args[1], coeff
    end
    return nil
end

-- 化简加法中的同频三角平方项：同参数的 sin(u)^2 与 cos(u)^2 在系数相等时合并为常数
-- @param table e 表达式节点
-- @return table 化简后的表达式节点
local function trig_collapse(e)
    if type(e) ~= "table" or type(e.k) ~= "string" then return e end
    local k = e.k
    if k == "add" then
        local args = {}
        for i = 1, #e.args do args[i] = trig_collapse(e.args[i]) end
        -- 展平可能新产生的 add
        local flat = {}
        for i = 1, #args do
            if args[i].k == "add" then
                for j = 1, #args[i].args do flat[#flat + 1] = args[i].args[j] end
            else flat[#flat + 1] = args[i] end
        end
        local out = {}
        local groups = {}
        local order = {}
        for i = 1, #flat do
            local a = flat[i]
            local kind, arg, coeff = trig_term_info(a)
            if kind then
                local key = Nd.key(arg)
                local g = groups[key]
                if not g then
                    g = { sin_coeff = nil, cos_coeff = nil, sin_items = {}, cos_items = {}, arg = arg }
                    groups[key] = g
                    order[#order + 1] = key
                end
                if kind == "sin" then
                    g.sin_coeff = g.sin_coeff and R.add(g.sin_coeff, coeff) or coeff
                    g.sin_items[#g.sin_items + 1] = a
                else
                    g.cos_coeff = g.cos_coeff and R.add(g.cos_coeff, coeff) or coeff
                    g.cos_items[#g.cos_items + 1] = a
                end
            else
                out[#out + 1] = a
            end
        end
        for _, key in ipairs(order) do
            local g = groups[key]
            -- 系数相等时 sin^2+cos^2=1，整体替换为常数；否则原样保留各项
            if g.sin_coeff and g.cos_coeff and R.cmp(g.sin_coeff, g.cos_coeff) == 0 then
                if not R.is_zero(g.sin_coeff) then
                    out[#out + 1] = E.num(g.sin_coeff)
                end
            else
                for _, it in ipairs(g.sin_items) do out[#out + 1] = it end
                for _, it in ipairs(g.cos_items) do out[#out + 1] = it end
            end
        end
        if #out == 0 then return E.num(0) end
        if #out == 1 then return E.simplify(out[1]) end
        return E.add(out)
    elseif k == "mul" then
        local args = {}
        local changed = false
        for i = 1, #e.args do
            args[i] = trig_collapse(e.args[i])
            if args[i] ~= e.args[i] then changed = true end
        end
        if not changed then return e end
        return E.mul(args)
    elseif k == "pow" then
        local b = trig_collapse(e.b)
        if b == e.b then return e end
        return E.pow(b, e.e)
    elseif k == "call" then
        local args = {}
        local changed = false
        for i = 1, #e.args do
            args[i] = trig_collapse(e.args[i])
            if args[i] ~= e.args[i] then changed = true end
        end
        if not changed then return e end
        return E.call(e.name, args)
    end
    return e
end

-- 把表达式视为以原子为变量的多项式并因式分解，返回 call(factors, { f1, f2, ... })
-- @param table expr 表达式节点
-- @param string|table x 自变量名或符号节点
-- @return table factors 节点；不支持的输入返回 sym(unsupported)
function M.factor_transcendental(expr, x)
    if type(expr) ~= "table" or type(expr.k) ~= "string" then error("factor_transcendental: expected expression node") end
    local xname = varname(x)
    expr = trig_collapse(expr)
    if expr.k == "float" or expr.k == "inf" or expr.k == "bool" or expr.k == "vector"
        or expr.k == "matrix" or expr.k == "rel" or expr.k == "logic" then
        return E.sym("unsupported")
    end
    -- 常量表达式（不含 x 且为 num 或可简化常数）直接作为单因子（仍要求是代数常数/函数原子）
    if not contains_var(expr, xname) then
        -- 若为纯数值节点
        if expr.k == "num" then
            return Nd.call_raw("factors", { expr })
        end
        -- 常数表达式（如 2*sin(y)）按原子多项式处理；若含 float 则不支持
    end
    local phase_map = exp_phase_map(expr)
    local p, atoms = expr_to_atom_poly(expr, xname, { phase_map = phase_map })
    if not p then return E.sym("unsupported") end
    if P.is_zero(p) then
        return Nd.call_raw("factors", { E.num(0) })
    end
    if P.is_const(p) then
        return Nd.call_raw("factors", { E.num(P.constant_value(p)) })
    end
    local fl = P.factor_list(p)
    local unit = fl.unit
    local factors = {}
    -- 单元常数（若不为 1 或没有任何非常数因子）
    if not R.is_one(unit) or #fl.factors == 0 then
        factors[#factors + 1] = E.num(unit)
    end
    for _, fe in ipairs(fl.factors) do
        local base = atom_poly_to_node(fe.poly, atoms, nil)
        if fe.mult == 1 then factors[#factors + 1] = base
        else factors[#factors + 1] = E.pow(base, E.num(fe.mult)) end
    end
    if #factors == 0 then factors[1] = E.num(1) end
    -- 规范化因子（排序以稳定；参考按因子列表输出）
    return Nd.call_raw("factors", factors)
end

------------------------------------------------------------------------------
-- intersection_multiplicity
------------------------------------------------------------------------------

-- 把参数统一为数组：vector 节点取 items，其它表原样返回，非法输入报错
-- @param table v vector 节点或 Lua 数组
-- @param string what 报错信息中使用的名称
-- @return table 元素数组
local function list_from_vector_or_table(v, what)
    if type(v) == "table" and v.k == "vector" then return v.items end
    if type(v) == "table" then return v end
    error("intersection_multiplicity: expected " .. what .. " vector")
end

-- 平移多项式：对变量 var 作常数 s 的平移，p(x,y) -> p(x+s, y)
-- @param table p 多项式
-- @param string var 变量名
-- @param table s 有理数平移量
-- @return table 平移后的多项式
local function shift_poly(p, var, s)
    if R.is_zero(s) then return p end
    local node = P.to_node(p)
    local shifted = E.subs(node, var, E.add(E.sym(var), E.num(s)))
    local q = P.from_node(shifted)
    if not q then error("intersection_multiplicity: coordinate shift failed") end
    return q
end

-- 多项式在原点处的值（常数项）（p, x, y -> 有理数）
local function poly_pos_at_origin(p, x, y)
    return R.add(P.coeff(p, { [x] = 0, [y] = 0 }), RZERO)
end

-- 把坐标节点转成有理数：精确有理数直接返回，有限小数浮点尝试按十进制字符串还原
-- @param table node 坐标节点（num 或 float）
-- @return table|nil 有理数；无法转换时为 nil
local function rational_point_coords(node)
    if node.k == "num" then return node.r end
    if node.k == "float" then
        local s = string.format("%.17g", node.v)
        local ok, r = pcall(R.from_string, s)
        if ok then return r end
    end
    return nil
end

-- 计算零维理想商代数 Q[x,y]/I 的标准单项式基（对字典序 vars={x,y}）
-- @param table GB 约化基
-- @param table ring 环描述
-- @param number cap 单项式个数上限
-- @return table|nil 单项式数组（{e=指数表, key=键}）；超限或非零维时为 nil
local function standard_monomials(GB, ring, cap)
    local vars = ring.vars
    local lms = {}
    for _, g in ipairs(GB) do
        local lt = lt_term(g, ring)
        lms[#lms + 1] = lt.e
    end
    -- 每个变量的最小纯幂次上界
    local limits = {}
    for _, v in ipairs(vars) do
        local lim = nil
        for _, e in ipairs(lms) do
            local pure = true
            for u, eu in pairs(e) do if eu > 0 and u ~= v then pure = false; break end end
            if pure and (e[v] or 0) > 0 then
                local k = e[v]
                if lim == nil or k < lim then lim = k end
            end
        end
        if not lim then return nil end
        limits[v] = lim
    end
    local monos = {}
    -- 判断单项式是否被任一基元首项整除（e -> boolean）
    local function divisible(e)
        for _, lm in ipairs(lms) do
            if mono_divisible(e, lm) ~= nil then return true end
        end
        return false
    end
    local exps = {}
    -- 按变量顺序递归枚举候选指数向量（i -> nil）
    local function rec(i)
        if #monos > cap then return end
        if i > #vars then
            local e = {}
            for j = 1, #vars do if exps[j] > 0 then e[vars[j]] = exps[j] end end
            if not divisible(e) then
                monos[#monos + 1] = { e = e, key = (function()
                    local parts = {}
                    for j = 1, #vars do
                        local v = vars[j]; local a = exps[j]
                        if a > 0 then
                            if a == 1 then parts[#parts + 1] = v
                            else parts[#parts + 1] = v .. "^" .. a end
                        end
                    end
                    return table.concat(parts, "*")
                end)() }
            end
            return
        end
        local v = vars[i]
        for a = 0, limits[v] - 1 do
            exps[i] = a
            rec(i + 1)
            if #monos > cap then return end
        end
        exps[i] = 0
    end
    rec(1)
    if #monos > cap then return nil end
    return monos
end

-- 商代数中乘以 gen_poly 的坐标矩阵列：cols[j] = gen_poly * monos[j] 在标准基下的坐标
-- @param table monos 标准单项式数组
-- @param table GB 约化基
-- @param table ring 环描述
-- @param table gen_poly 乘子多项式
-- @param number cap 维数上限（保留参数，与标准单项式基的 cap 语义一致）
-- @return table|nil 列数组；失败返回 nil
local function quotient_mul_matrix(monos, GB, ring, gen_poly, cap)
    local index = {}
    for i = 1, #monos do index[monos[i].key] = i end
    local D = #monos
    local cols = {}
    for j = 1, D do
        local m = monos[j].e
        local shifted = P.mul_term(gen_poly, m, R.one)
        local r = nf(shifted, GB, ring, 200000)
        if r == nil then return nil end
        local col = {}
        for i = 1, D do col[i] = RZERO end
        for mk, t in pairs(r.terms) do
            local idx = index[mk]
            if not idx then return nil end -- 不应发生
            col[idx] = R.add(col[idx], t.c)
        end
        cols[j] = col
    end
    return cols
end

------------------------------------------------------------------------------
-- 商代数矩阵工具（乘法、幂、零度）
------------------------------------------------------------------------------

-- 有理数方阵乘法 C = A*B（跳过零元以加速）
-- @param table A D×D 矩阵（行优先）
-- @param table B D×D 矩阵
-- @param number D 阶数
-- @return table 乘积矩阵
local function mat_mul(A, B, D)
    local C = {}
    for i = 1, D do
        C[i] = {}
        for j = 1, D do C[i][j] = RZERO end
    end
    for i = 1, D do
        local Ai = A[i]
        for k = 1, D do
            local aik = Ai[k]
            if not R.is_zero(aik) then
                local Bk = B[k]
                for j = 1, D do
                    local b = Bk[j]
                    if not R.is_zero(b) then
                        C[i][j] = R.add(C[i][j], R.mul(aik, b))
                    end
                end
            end
        end
    end
    return C
end

-- 有理数方阵快速幂 A^n（二进制平方乘）
-- @param table A D×D 矩阵
-- @param number n 非负整数指数
-- @param number D 阶数
-- @return table A^n
local function mat_pow(A, n, D)
    local res = {}
    for i = 1, D do
        res[i] = {}
        for j = 1, D do res[i][j] = (i == j) and R.one or R.zero end
    end
    local base = A
    while n > 0 do
        if n % 2 == 1 then res = mat_mul(res, base, D) end
        n = n // 2
        if n > 0 then base = mat_mul(base, base, D) end
    end
    return res
end

-- 矩阵的零度：行化简求秩后返回 D - rank
-- @param table M D×D 矩阵
-- @param number D 阶数
-- @return number 零空间维数
local function mat_nullity(M, D)
    -- 行化简求秩
    local rows = {}
    for i = 1, D do
        local r = {}
        for j = 1, D do r[j] = M[i][j] end
        rows[i] = r
    end
    local rank = 0
    local col = 1
    for c = 1, D do
        local piv = nil
        for r = rank + 1, D do
            if not R.is_zero(rows[r][c]) then piv = r; break end
        end
        if piv then
            rank = rank + 1
            rows[rank], rows[piv] = rows[piv], rows[rank]
            local prv = rows[rank][c]
            for r = rank + 1, D do
                local f = rows[r][c]
                if not R.is_zero(f) then
                    local factor = R.div(f, prv)
                    for k = c, D do
                        rows[r][k] = R.sub(rows[r][k], R.mul(factor, rows[rank][k]))
                    end
                end
            end
        end
    end
    return D - rank
end

-- 计算两条平面曲线在有理点 (x0,y0) 处的局部交点重数
-- @param table fg_vector vector(F,G) 或 {F,G}，两条曲线方程
-- @param string|table x 第一个坐标变量
-- @param string|table y 第二个坐标变量
-- @param table point_vector vector(x0,y0) 或 {x0,y0}，有理坐标点
-- @return table num(0) 非交点 / inf(1) 共分支或零曲线 / num(n) 局部重数 / sym(unsupported) 输入不支持
function M.intersection_multiplicity(fg_vector, x, y, point_vector)
    local fg = list_from_vector_or_table(fg_vector, "curves")
    local pt = list_from_vector_or_table(point_vector, "point")
    if #fg ~= 2 or #pt ~= 2 then error("intersection_multiplicity: expected two curves and a coordinate pair") end
    local xname, yname = varname(x), varname(y)
    if xname == yname then error("intersection_multiplicity: distinct coordinates required") end
    local F = P.from_node(fg[1])
    local G = P.from_node(fg[2])
    if not F or not G then return E.sym("unsupported") end
    -- 只允许 x,y 变量
    for _, p in ipairs({ F, G }) do
        for _, v in ipairs(P.vars(p)) do
            if v ~= xname and v ~= yname then return E.sym("unsupported") end
        end
    end
    local x0 = rational_point_coords(pt[1])
    local y0 = rational_point_coords(pt[2])
    if not x0 or not y0 then return E.sym("unsupported") end
    -- 平移到原点
    local f = shift_poly(shift_poly(F, xname, x0), yname, y0)
    local g = shift_poly(shift_poly(G, xname, x0), yname, y0)
    if P.is_zero(f) or P.is_zero(g) then return E.inf(1) end
    local fc = P.coeff(f, {})
    local gc = P.coeff(g, {})
    if not R.is_zero(fc) or not R.is_zero(gc) then
        -- 至少一条曲线不经过该点
        return E.num(0)
    end
    -- 去除不经过原点的公共因子
    local h = P.gcd(f, g)
    if not P.is_const(h) and not P.is_zero(h) then
        local h0 = P.eval(h, { [xname] = RZERO, [yname] = RZERO })
        if R.is_zero(h0) then
            return E.inf(1)
        end
        local fq = P.div_exact(f, h)
        local gq = P.div_exact(g, h)
        if fq and gq then f, g = fq, gq end
        if P.is_const(f) or P.is_const(g) then return E.num(0) end
    end
    if P.is_zero(f) or P.is_zero(g) then return E.inf(1) end
    local ring = make_ring({ xname, yname })
    local vars = ring.vars
    local GB = groebner({ f, g }, ring)
    if not GB then return E.sym("unsupported") end
    if has_nonzero_const(GB) then return E.num(0) end
    if not is_zero_dim(GB, ring) then return E.inf(1) end
    local cap = 400
    local monos = standard_monomials(GB, ring, cap)
    if not monos then return E.sym("unsupported") end
    local D = #monos
    if D == 0 then return E.num(0) end
    local xp = P.from_var(xname)
    local yp = P.from_var(yname)
    local Mx = quotient_mul_matrix(monos, GB, ring, xp, cap)
    local My = quotient_mul_matrix(monos, GB, ring, yp, cap)
    if not Mx or not My then return E.sym("unsupported") end
    -- 选择泛型线性形式 ℓ = x + alpha*y，取最小幂零核维数
    -- （个别 alpha 使矩阵幂/消元系数爆炸时跳过，不影响泛型最小值）
    local best = nil
    for _, alpha in ipairs({ 1, 2, 3, 5, 7, 11 }) do
        local M = {}
        local ar = R.rat(alpha, 1)
        for i = 1, D do
            M[i] = {}
            for j = 1, D do
                M[i][j] = R.add(Mx[i][j], R.mul(ar, My[i][j]))
            end
        end
        -- 对每个候选 alpha 求 Mx + alpha*My 的 D 次幂的零度，用 pcall 隔开可能的系数膨胀
        local ok, nul = pcall(function()
            local Pw = mat_pow(M, D, D)
            return mat_nullity(Pw, D)
        end)
        if ok and type(nul) == "number" then
            if best == nil or nul < best then best = nul end
            if best == 0 then break end
        end
    end
    -- 该算法在 ℓ 避开其他交点时给出原点局部重数；若 D 较小且为唯一交点则即为 D
    return E.num(best or D)
end

return M
