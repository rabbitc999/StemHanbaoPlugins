-- cas.calculus: 单变量/多变量微分运算、几何微积分、极值与拐点
--
-- 参考语义: reference/LMCAS-main/src/calculus/{continuity,asymptotes,differentials,extrema,inverse}.cpp
--           reference/LMCAS-main/src/geometry/calculus.cpp, tools/cli_help.cpp, tools/cli.cpp
-- 约定: 除非注明, 参数/返回值均为 AST 节点; 变量参数可为字符串或 {k="sym"} 节点;
--       变量表可为 Lua 数组 {"x","y"}、{sym(x),sym(y)} 或 vector(...) 节点。
--       "unevaluated(...)" 表示参考实现的 unsupported 分支: 返回 call("unevaluated", call(原名, 原参数...)),
--       与参考 CLI 打印的 unevaluated(mode(...)) 文本一致; 数学上不可求值时不返回错误数值。
--
-- 导出 (签名 -> 返回):
--   continuity_at(expr, var, point)
--       连续性分类。返回符号节点 continuous | removable | jump | essential;
--       无法判定返回 unevaluated(continuity_at(expr,var,point))。
--   asymptotes(expr, var)
--       渐近线。返回 asymptotes(vertical(..),horizontal(..),oblique(line(m,b),..));
--       其中 vertical 的分量为 x 坐标(根), horizontal 为高度, oblique 为 line(slope,intercept)。
--       有理函数走精确多项式除法 + 分母约化; 其余用极限(分母零点候选 + ±inf 尾部)。
--       无法求解(如 tan(x) 的垂直渐近线)返回 unevaluated(asymptotes(expr,var))。
--   preimages(expr, target, var, opts?)
--       expr(x) = target 的实/复原像。opts 可为 "real"|"complex" 或 {domain="real"|"complex"} (默认 real)。
--       返回 finite_solutions(root(v1,m1),root(v2,m2),...), no_solutions, all_solutions(real|complex);
--       无法求解返回 unevaluated(preimages(expr,var,target,domain))。先走多项式(rational)求根(带重数),
--       非多项式回退 solve.solve(重数记 1)。
--   inverse_derivative(expr, var, target)
--       (f^{-1})'(target)。要求 target 有唯一实原像且该点 f' != 0。
--       返回 1/f'(x0); 无/不唯一原像或导数奇异返回 unevaluated(inverse_derivative(expr,var,target))。
--   implicit_differentiate(expr_or_eq, independent, dependent_or_dependents)
--       隐函数求导。参数顺序同参考 CLI: 第一个变量是自变量 X, 后续为因变量 Y。
--       expr 可为表达式、rel("=") 方程, 或 vector 方程组; dependent 可为单个名或名表。
--       单方程返回标量 dy/dx = -F_x/F_y; 方程组返回 vector(dy1/dx,...)。失败返回 unevaluated(...)。
--   total_differential(expr, vars)
--       全微分(参考实现返回偏导向量)。返回 vector(df/dx1, df/dx2, ...)。
--   jacobian(exprs, vars)
--       exprs: vector 节点或 Lua 数组(或单个表达式->1 行)。返回 matrix(rows,cols, ...) 行优先,
--       J[i][j] = d exprs[i] / d vars[j]。
--   hessian(expr, vars)
--       返回 matrix(n,n, ...), H[i][j] = d^2 expr / (d vi d vj)。
--   divergence(field, vars)
--       field: vector(dim=n)。返回 sum_i d field[i]/d vars[i]。
--   curl(field, vars)
--       2D 返回 vector(dQ/dx - dP/dy)(长度 1); 3D 返回 vector(dR/dy-dQ/dz, dP/dz-dR/dx, dQ/dx-dP/dy)。
--   laplacian(expr, vars)
--       返回 sum_i d^2 expr / d vars[i]^2。
--   directional_derivative(expr, vars, direction, opts?)
--       direction: vector 节点或 Lua 数组, 自动归一化为单位向量 u, 返回 (u·∇)^order expr。
--       opts: 数字即 order; 或 {order=N, point=向量}。order 默认 1 (必须为正整数)。
--       若给出 point, 结果在 vars=point 处代入。参数非法(维度不符/零方向/order<=0)抛错。
--   find_extrema(expr, vars, opts?)
--       驻点及分类。vars: 单变量名/名表/变量列表; 省略时从 expr 自由符号(排除 pi,I,phi)推断。
--       返回 extrema_candidates(critical_point(vector(...),real_parameters(),<classification>), ...),
--       分类为 local_minimum | local_maximum | saddle | degenerate | inconclusive 之一(符号节点)。
--       无驻点返回 extrema_candidates()。仅支持: 单变量(多项式/有理/可解) 与多变量梯度线性或 2 元多项式
--       (结果式消元); 其余返回 unevaluated(find_extrema(expr,vars...))。opts 预留未用。
--   lagrange_candidates(objective, constraints, vars)
--       constraints: 单个表达式、Lua 数组或 vector(...) (每项视为 =0)。返回
--       lagrange_candidates(vector(x...), vector(x...), ...) (只含原变量坐标, 已投影掉 lambda)。
--       当前完整支持 2 变量 + 1 约束(消去 lambda 后结果式求解)与 1 变量 + 1 约束; 其余返回 unevaluated(...)。
--   inflection_candidates(expr, var)
--       二阶导数 f''=0 的实根(要求 f,f',f'' 在该点有定义)。返回 inflection_candidates(r1,r2,...)。
--       无法求解返回 unevaluated(inflection_candidates(expr,var))。
--   inflection_points(expr, var)
--       拐点: 在 candidates 基础上要求 f'' 在该点变号(根的重数为奇数)。返回 inflection_points(r1,...)。
--   curvature(expr, var, point?)
--       曲率 kappa(x) = |f''| / (1 + f'^2)^(3/2); 给出 point 时返回 kappa(point)。
--   curvature_parametric(x_expr, y_expr, var, point?)
--       参数曲线曲率 = |x'y'' - y'x''| / (x'^2 + y'^2)^(3/2); 给出 point 时再代入。
--   arc_length(expr, var, lower, upper)
--       弧长 = integral_lower^upper sqrt(1 + f'^2) dx。积分求不出返回
--       unevaluated(arc_length(expr,vector(var,lower,upper))).
--   volume_of_revolution(expr, var, lower, upper, opts?)
--       绕自变量轴旋转体体积 = pi * integral_lower^upper f^2 dx (参考实现恒绕 independent 轴)。
--       opts 忽略(可传 nil/表)。求不出返回 unevaluated(volume_of_revolution(expr,vector(var,lower,upper))).
--   surface_area_of_revolution(expr, var, lower, upper, opts?)
--       旋转曲面面积 = 2*pi * integral radius * sqrt(1+f'^2) dx。
--       opts.axis = "independent"(默认, 绕 x 轴, radius=|f(x)|) 或 "dependent"(绕 y 轴, radius=|x|);
--       opts 也可直接为字符串 "independent"|"dependent"。
--       求不出返回 unevaluated(surface_area_of_revolution(expr,vector(var,lower,upper),axis)).
--
-- 已知限制(详见各函数): 多变量极值/拉格朗日仅覆盖线性梯度与 2 元多项式(结果式)情形;
--   非多项式拐点/驻点依赖 solve.roots/solve; surface_area 中 |f| 的符号由区间内部数值采样推断。

------------------------------------------------------------------------------
-- 依赖与常量
------------------------------------------------------------------------------
local E = require("cas.expr")
local Nd = require("cas.node")
local N = require("cas.numbers")
local R = N.R
local S = require("cas.simplify")
local numeric = require("cas.numeric")

local M = {}

local ZERO = E.num(0)
local ONE = E.num(1)
local TWO = E.num(2)
local THREE = E.num(3)
local HALF = E.rat(1, 2)
local THREE_HALF = E.rat(3, 2)
local PI = E.sym("pi")
local RZERO, RONE = R.zero, R.one

------------------------------------------------------------------------------
-- 延迟加载与调用辅助
------------------------------------------------------------------------------

-- 取 cas.limit 模块; 延迟 require, 首次用到时才加载
local function mod_limit() return require("cas.limit") end
-- 取 cas.diff 模块; 延迟 require, 首次用到时才加载
local function mod_diff() return require("cas.diff") end
-- 取 cas.solve 模块; 延迟 require, 首次用到时才加载
local function mod_solve() return require("cas.solve") end
-- 取 cas.integrate 模块; 延迟 require, 首次用到时才加载
local function mod_integrate() return require("cas.integrate") end
-- 取 cas.matrix 模块; 延迟 require, 仅解线性方程组时用到
local function mod_matrix() return require("cas.matrix") end
-- 取 cas.poly 模块; 可选依赖, 加载失败时返回 nil（poly -> table|nil）
local function mod_poly()
    local ok, p = pcall(require, "cas.poly")
    if ok and type(p) == "table" then return p end
    return nil
end

-- 用数组展开参数构造 call 节点: call_with(`f`, {a, b}) 得到 f(a, b)
-- @param name string 调用名
-- @param list table 参数节点数组
-- @return table call 节点
local function call_with(name, list)
    return E.call(name, table.unpack(list))
end

-- 推断自由变量时要排除的常数符号表
local CONST_SYM = { pi = true, I = true, phi = true, e = true }

------------------------------------------------------------------------------
-- 参数规范化 / 节点判定
------------------------------------------------------------------------------

-- 取变量名: 字符串原样返回, sym 节点取 name, 其余类型抛错
-- @param v string|table 变量名或 sym 节点
-- @return string 变量名
local function varname(v)
    if type(v) == "string" then return v end
    if type(v) == "table" and v.k == "sym" then return v.name end
    error("calculus: expected a variable name or symbol, got " .. type(v), 3)
end

-- 归一为 sym 节点, who 仅作报错前缀
-- @param v string|table 变量名或 sym 节点
-- @param who string|nil 报错前缀
-- @return table sym 节点
local function sym_of(v, who)
    if type(v) == "string" then return E.sym(v) end
    if type(v) == "table" and v.k == "sym" then return v end
    error((who or "calculus") .. ": expected a variable (string or symbol)", 3)
end

-- 把字符串 / 数字 / 节点统一成表达式节点
-- @param x string|number|table 表达式字符串、Lua 数字或节点
-- @param who string|nil 报错前缀
-- @return table 表达式节点
local function to_node(x, who)
    if type(x) == "string" then return E.parse(x) end
    if type(x) == "number" then return E.num(x) end
    if type(x) == "table" and x.k ~= nil then return x end
    error((who or "calculus") .. ": expected an expression node, got " .. type(x), 3)
end

-- 变量表归一为 sym 节点数组: 支持单个名字、sym 节点、vector 节点、Lua 数组
-- @param vars string|table 变量名、sym 节点、vector 节点或名字数组
-- @param who string|nil 报错前缀
-- @return table sym 节点数组
local function vars_list(vars, who)
    who = who or "calculus"
    local out = {}
    if type(vars) == "string" then return { E.sym(vars) } end
    if type(vars) == "table" and vars.k == "sym" then return { vars } end
    if type(vars) == "table" and vars.k == "vector" then
        for i = 1, #vars.items do out[i] = sym_of(vars.items[i], who) end
        return out
    end
    if type(vars) == "table" and vars.k == nil then
        for i = 1, #vars do out[i] = sym_of(vars[i], who) end
        return out
    end
    error(who .. ": variables must be a name, a symbol, or a list of them", 3)
end

-- 取向量分量: vector 节点取 items, Lua 数组逐项转节点
-- @param x table vector 节点或 Lua 数组
-- @param who string|nil 报错前缀
-- @return table 节点数组
local function items_of(x, who)
    who = who or "calculus"
    if type(x) == "table" and x.k == "vector" then return x.items end
    if type(x) == "table" and x.k == nil then
        local out = {}
        for i = 1, #x do out[i] = to_node(x[i], who) end
        return out
    end
    error(who .. ": expected a vector node or a Lua array", 3)
end

-- 节点是否字面为零（num 的有理零或 float 0.0）（e -> boolean）
local function is_zero_expr(e)
    if e == nil then return false end
    if e.k == "num" then return R.is_zero(e.r) end
    if e.k == "float" then return e.v == 0 end
    return false
end

-- 节点是否表示无穷: inf 节点或 infinity / complex_infinity / inf 调用（e -> boolean）
local function is_inf_node(e)
    if e == nil then return false end
    if e.k == "inf" then return true end
    if e.k == "call" and (e.name == "infinity" or e.name == "complex_infinity" or e.name == "inf") then
        return true
    end
    return false
end

-- 节点是否为 undefined 调用（e -> boolean）
local function is_undefined_node(e)
    return e ~= nil and e.k == "call" and e.name == "undefined"
end

-- 节点是否未求值: limit / integral / sum / product 节点, 或名字含 `unevaluated` 的调用（e -> boolean）
local function is_unknown_node(e)
    if e == nil then return true end
    if e.k == "limit" or e.k == "integral" or e.k == "sum" or e.k == "product" then return true end
    if e.k == "call" then
        if e.name:find("unevaluated") then return true end
        if e.name == "limit" or e.name == "integral" then return true end
    end
    return false
end

-- 取节点数值: 有理 / 浮点 / 无穷直接换算, 其余尝试数值求值; 失败给 nil（e -> number|nil）
local function numval(e)
    if e == nil then return nil end
    if e.k == "num" then return R.to_number(e.r) end
    if e.k == "float" then return e.v end
    if e.k == "inf" then return (e.s > 0) and math.huge or (-math.huge) end
    if e.k == "bool" then return nil end
    local ok, v = pcall(numeric.evaluate_number, e)
    if ok and type(v) == "number" then return v end
    return nil
end

-- 带 pcall 的代入, 代入抛错或结果为 nil 时返回 nil（e, map -> node|nil）
local function subs_node(e, map)
    if e == nil then return nil end
    local ok, r = pcall(function() return E.subs(e, map) end)
    if not ok then return nil end
    return r
end

-- 有限实数数值: 排除 NaN 与 ±inf（e -> number|nil）
local function finite_numval(e)
    local v = numval(e)
    if v == nil or v ~= v or v == math.huge or v == -math.huge then return nil end
    return v
end

-- 比较两个值: 0 相等, -1 / 1 不等(带序), nil 无法判定.
-- 先判结构相等, 再处理无穷 / undefined, 然后数值比较(带容差), 最后化简差值与 0 比.
-- @param a table|nil 左值节点
-- @param b table|nil 右值节点
-- @return number|nil 0 相等 / -1 左小右大 / 1 左大右小 / nil 无法判定
local function compare_values(a, b)
    if a == nil or b == nil then return nil end
    if E.equals(a, b) then return 0 end
    if is_inf_node(a) or is_inf_node(b) then
        if a.k == "inf" and b.k == "inf" and a.s == b.s then return 0 end
        if is_inf_node(a) and is_inf_node(b) then
            local na, nb = finite_numval(a), finite_numval(b)
            -- numval(inf) 会是 +-inf; 这里只处理同为 inf 节点不同号的情形
            if a.k == "inf" and b.k == "inf" then return (a.s < b.s) and -1 or 1 end
        end
        return nil
    end
    if is_undefined_node(a) or is_undefined_node(b) then return nil end
    local na, nb = numval(a), numval(b)
    if na ~= nil and nb ~= nil and na == na and nb == nb
        and math.abs(na) ~= math.huge and math.abs(nb) ~= math.huge then
        local scale = math.max(1.0, math.abs(na), math.abs(nb))
        local d = math.abs(na - nb)
        if d <= 1e-9 * scale then return 0 end
        if d >= 1e-7 * scale then return (na < nb) and -1 or 1 end
        return nil
    end
    local ok, diff = pcall(function() return E.simplify(E.sub(a, b)) end)
    if ok and diff ~= nil then
        if diff.k == "num" then
            if R.is_zero(diff.r) then return 0 end
            return R.cmp(diff.r, RZERO)
        end
        if diff.k == "float" then
            if diff.v == 0 then return 0 end
        end
    end
    return nil
end

-- 结构或数值上视为同一值（a, b -> boolean）
local function same_value(a, b)
    return compare_values(a, b) == 0
end

-- 按结构相等或数值容差去重, 保留首次出现的顺序
-- @param nodes table 节点数组
-- @param tol number|nil 相对容差, 默认 1e-9
-- @return table 去重后的节点数组
local function dedupe_nodes(nodes, tol)
    tol = tol or 1e-9
    local out = {}
    for _, n in ipairs(nodes) do
        local dup = false
        local vn = finite_numval(n)
        for _, q in ipairs(out) do
            if E.equals(n, q) then dup = true; break end
            local vq = finite_numval(q)
            if vn ~= nil and vq ~= nil then
                if math.abs(vn - vq) <= tol * math.max(1, math.abs(vn), math.abs(vq)) then
                    dup = true; break
                end
            end
        end
        if not dup then out[#out + 1] = n end
    end
    return out
end

-- 数值排序键: 无法数值化时为 nil（n -> number|nil）
local function num_key(n) return finite_numval(n) end

-- 按数值升序排序; 可数值化的排前面, 同值或都不可数值化时保持原相对顺序
-- @param nodes table 节点数组
-- @return table 新数组
local function sort_nodes(nodes)
    local keyed = {}
    for i, n in ipairs(nodes) do
        local v = num_key(n)
        keyed[i] = { n = n, v = v, i = i }
    end
    table.sort(keyed, function(a, b)
        if a.v ~= nil and b.v ~= nil and a.v ~= b.v then return a.v < b.v end
        if (a.v == nil) ~= (b.v == nil) then return a.v ~= nil end
        return a.i < b.i
    end)
    local out = {}
    for i, k in ipairs(keyed) do out[i] = k.n end
    return out
end

------------------------------------------------------------------------------
-- 求导 / 极限 / 求根 包装
------------------------------------------------------------------------------

-- 求 e 对 vn 的偏导, 并拦截未求值的 diff 结果
-- @param e table 表达式节点
-- @param vn string 变量名
-- @return table|nil 导数节点, 求导失败为 nil
local function diff_node(e, vn)
    local ok, r = pcall(function() return mod_diff().diff(e, vn) end)
    if not ok or r == nil then return nil end
    if r.k == "call" and (r.name == "diff" or r.name == "diff_unevaluated") then return nil end
    if is_undefined_node(r) then return nil end
    return r
end

-- 求单侧 / 双侧极限, 计算过程失败返回 nil（结果本身仍可能是未求值节点）
-- @param e table 表达式节点
-- @param vn string 变量名
-- @param point table 趋近点节点
-- @param dir string `left` | `right` | `both`
-- @return table|nil 极限节点
local function lim_raw(e, vn, point, dir)
    local ok, r = pcall(function() return mod_limit().limit(e, vn, point, { dir = dir }) end)
    if not ok or r == nil then return nil end
    return r
end

-- 极限结果归类为 inf / dne / finite / unknown（r -> string）
local function classify_limit(r)
    if r == nil then return "unknown" end
    if is_unknown_node(r) then return "unknown" end
    if is_inf_node(r) then return "inf" end
    if is_undefined_node(r) then return "dne" end
    return "finite"
end

-- 根列表是否全为有限显式值: 若根含求解器引入的周期参数 (k, k1, ...) 则是解族而非有限根
-- 根列表是否全为有限显式值: 若某根含求解器引入的周期参数 (k, k1, ...) 则是解族而非有限根
-- @param roots table 根节点数组
-- @param vn string 求解变量名
-- @return boolean 是否全为显式根
local function roots_are_explicit(roots, vn)
    for _, r in ipairs(roots) do
        local ok, syms = pcall(function() return E.symbols(r) end)
        if ok and type(syms) == "table" then
            for _, s in ipairs(syms) do
                local nm = type(s) == "table" and s.name or tostring(s)
                if nm ~= vn and type(nm) == "string" and nm:match("^k%d*$") then return false end
            end
        end
    end
    return true
end

-- 解 F = 0: 先按带重数求根, 失败再退回 solve; 只接受有限显式根
-- @param F table 方程左端节点
-- @param vn string 求解变量名
-- @param domain string|nil `real` | `complex`, 默认 real
-- @return table|string|nil 根节点数组 / `all`(恒为零) / nil(无法求解或解为含参族)
local function solve_roots_any(F, vn, domain)
    local Sl = mod_solve()
    domain = domain or "real"
    local ok, res = pcall(Sl.roots, F, vn, { domain = domain })
    if ok and type(res) == "table" then
        if res.k == "vector" then
            if roots_are_explicit(res.items, vn) then return res.items end
            return nil
        end
        if res.k == "call" and res.name == "all_values" then return "all" end
    end
    local ok2, res2 = pcall(Sl.solve, F, vn, { domain = domain })
    if ok2 and type(res2) == "table" then
        if res2.k == "vector" then
            if roots_are_explicit(res2.items, vn) then return res2.items end
            return nil
        end
        if res2.k == "call" and res2.name == "all_values" then return "all" end
    end
    return nil
end

-- 定积分包装, 计算失败返回 nil（e, vn, lo, hi -> node|nil）
local function integrate_node(e, vn, lo, hi)
    local ok, r = pcall(function() return mod_integrate().integrate_def(e, vn, lo, hi) end)
    if not ok or r == nil then return nil end
    return r
end

-- 结果是否仍未求值的积分 / 极限（r -> boolean）
local function is_integral_unevaluated(r)
    if r == nil then return true end
    if r.k == "integral" then return true end
    if r.k == "limit" then return true end
    if r.k == "call" then
        if r.name == "integral" or r.name:find("unevaluated") then return true end
    end
    return false
end

-- 构造未求值标记 unevaluated(name(args...))
-- @param name string 原函数名
-- @param list table 原参数节点数组
-- @return table call 节点
local function unevaluated(name, list)
    return E.call("unevaluated", call_with(name, list))
end

------------------------------------------------------------------------------
-- 单变量有理系数多项式工具 (系数数组, 升幂, 裁剪: #a == 次数+1, 零多项式 {})
------------------------------------------------------------------------------

-- 去掉尾部零系数并裁剪数组长度（a -> table）
local function pt_trim(a)
    local n = #a
    while n > 0 and R.is_zero(a[n]) do n = n - 1 end
    if n == #a then return a end
    local b = {}
    for i = 1, n do b[i] = a[i] end
    return b
end

-- 复制系数数组并裁剪（a -> table）
local function pt_from_node(a)
    local b = {}
    for i = 1, #a do b[i] = a[i] end
    return pt_trim(b)
end

-- 多项式加法（a, b -> table）
local function pt_add(a, b)
    local m = math.max(#a, #b)
    local out = {}
    for i = 1, m do
        local x = a[i] or RZERO
        local y = b[i] or RZERO
        out[i] = R.add(x, y)
    end
    return pt_trim(out)
end

-- 多项式取负（a -> table）
local function pt_neg(a)
    local out = {}
    for i = 1, #a do out[i] = R.neg(a[i]) end
    return out
end

-- 多项式减法（a, b -> table）
local function pt_sub(a, b) return pt_add(a, pt_neg(b)) end

-- 多项式乘有理数（a, r -> table）
local function pt_scale(a, r)
    if R.is_zero(r) then return {} end
    local out = {}
    for i = 1, #a do out[i] = R.mul(a[i], r) end
    return pt_trim(out)
end

-- 多项式乘法, 系数两两卷积（a, b -> table）
local function pt_mul(a, b)
    if #a == 0 or #b == 0 then return {} end
    local out = {}
    for i = 1, #a do
        for j = 1, #b do
            local idx = i + j - 1
            out[idx] = R.add(out[idx] or RZERO, R.mul(a[i], b[j]))
        end
    end
    return pt_trim(out)
end

-- 非负整数幂, 二进制幂次减少乘法次数（a, n -> table）
local function pt_pow(a, n)
    local out = { RONE }
    -- 二进制幂: 每轮指数折半, 仅在当前位为 1 时把底数乘进结果
    local base = a
    local k = n
    while k > 0 do
        if k % 2 == 1 then out = pt_mul(out, base) end
        k = k // 2
        if k > 0 then base = pt_mul(base, base) end
    end
    return out
end

-- 多项式长除法; 除式不能为零多项式, 循环带 10 万步保险丝防止异常输入死转
-- @param a table 被除式系数数组
-- @param b table 除式系数数组
-- @return table, table 商与余式系数数组
local function pt_divmod(a, b)
    if #b == 0 then error("calculus: polynomial division by zero") end
    local r = pt_from_node(a)
    local q = {}
    for i = 1, #a do q[i] = RZERO end
    local db = #b
    local lead = b[db]
    local guard = 0
    while #r >= db and #r > 0 do
        guard = guard + 1
        if guard > 100000 then break end
        local d = #r - db
        -- 用余式首项除以除式首项, 消去当前最高次项
        local factor = R.div(r[#r], lead)
        q[d + 1] = factor
        for i = 1, db do
            r[d + i] = R.sub(r[d + i], R.mul(factor, b[i]))
        end
        r = pt_trim(r)
    end
    return pt_trim(q), r
end

-- 辗转相除求最大公因式并首一化
-- @param a table 系数数组
-- @param b table 系数数组
-- @return table 首一化 gcd; 均为零时为 {}
local function pt_gcd(a, b)
    a = pt_from_node(a)
    b = pt_from_node(b)
    local guard = 0
    while #b > 0 do
        guard = guard + 1
        if guard > 100000 then break end
        -- 辗转相除: (a, b) 换成 (b, a mod b), 结束时 a 即 gcd
        local _, r = pt_divmod(a, b)
        a, b = b, r
    end
    if #a == 0 then return {} end
    return pt_scale(a, R.inv(a[#a]))
end

-- 多项式节点(关于 vn) 转升幂系数数组; 非有理系数多项式返回 nil
-- @param e table 表达式节点
-- @param vn string 变量名
-- @return table|nil 升幂系数数组
local function to_coeffs(e, vn)
    local k = e.k
    if k == "num" then
        if R.is_zero(e.r) then return {} end
        return { e.r }
    elseif k == "sym" then
        if e.name == vn then return { RZERO, RONE } end
        return nil
    elseif k == "add" then
        local out = {}
        for _, a in ipairs(e.args) do
            local c = to_coeffs(a, vn)
            if c == nil then return nil end
            out = pt_add(out, c)
        end
        return out
    elseif k == "mul" then
        local out = { RONE }
        for _, a in ipairs(e.args) do
            local c = to_coeffs(a, vn)
            if c == nil then return nil end
            out = pt_mul(out, c)
        end
        return out
    elseif k == "pow" then
        if e.e.k == "num" and R.is_int(e.e.r) then
            local n = N.I.to_int(R.num(e.e.r))
            if n and n >= 0 and n <= 10000 then
                local c = to_coeffs(e.b, vn)
                if c == nil then return nil end
                return pt_pow(c, n)
            end
        end
        return nil
    end
    return nil
end

-- 系数数组还原为关于 vn 的多项式节点
-- @param c table 升幂系数数组
-- @param vn string 变量名
-- @return table 表达式节点
local function from_coeffs(c, vn)
    if #c == 0 then return ZERO end
    local x = E.sym(vn)
    local terms = {}
    for i = 1, #c do
        if not R.is_zero(c[i]) then
            local coef = E.num(c[i])
            if i == 1 then
                terms[#terms + 1] = coef
            elseif i == 2 then
                terms[#terms + 1] = E.mul(coef, x)
            else
                terms[#terms + 1] = E.mul(coef, E.pow(x, E.num(i - 1)))
            end
        end
    end
    if #terms == 0 then return ZERO end
    if #terms == 1 then return terms[1] end
    return E.add(table.unpack(terms))
end

-- 将表达式拆成 (分子, 分母) 使 expr = num/den, 均为由 + * 整数幂组成的多项式形节点;
-- @param e table 表达式节点
-- @return table|nil, table|nil 分子与分母节点
-- 含非整数幂(除非整体关于变量为常数)或无法识别结构时返回 nil.
local function as_fraction_general(e)
    local k = e.k
    if k == "num" or k == "float" or k == "sym" then return e, ONE end
    if k == "add" then
        local n, d = ZERO, ONE
        for _, a in ipairs(e.args) do
            local an, ad = as_fraction_general(a)
            if an == nil then return nil, nil end
            n = E.add(E.mul(n, ad), E.mul(an, d))
            d = E.mul(d, ad)
        end
        return n, d
    elseif k == "mul" then
        local n, d = ONE, ONE
        for _, a in ipairs(e.args) do
            local an, ad = as_fraction_general(a)
            if an == nil then return nil, nil end
            n = E.mul(n, an)
            d = E.mul(d, ad)
        end
        return n, d
    elseif k == "pow" then
        local ex = e.e
        if ex.k == "num" and R.is_int(ex.r) then
            local n = N.I.to_int(R.num(ex.r))
            if n and math.abs(n) <= 10000 then
                local bn, bd = as_fraction_general(e.b)
                if bn == nil then return nil, nil end
                if n >= 0 then
                    return E.pow(bn, E.num(n)), E.pow(bd, E.num(n))
                else
                    return E.pow(bd, E.num(-n)), E.pow(bn, E.num(-n))
                end
            end
        end
        return nil, nil
    end
    return nil, nil
end

-- 若 e 不含 vn 直接当作常数分子, 否则走通用拆分（e, vn -> node, node）
local function as_fraction(e, vn)
    if vn ~= nil and not E.depends(e, vn) then return e, ONE end
    return as_fraction_general(e)
end

-- 多项式系数的绝对值和, 作为数值残差判定的尺度; 求值异常时取 1
-- @param p table poly 模块的多项式对象
-- @return number 不小于 1 的尺度
local function poly_scale(p)
    local s = 0
    local ok = pcall(function()
        for _, t in pairs(p.terms) do
            s = s + math.abs(R.to_number(t.c))
        end
    end)
    if not ok or s ~= s or s == math.huge then return 1 end
    return math.max(1, s)
end

-- 展开后转成 poly 模块的多项式对象, 并要求出现的变量都在 allowed 内
-- @param e table 表达式节点
-- @param allowed table 允许出现的变量名数组
-- @return table|nil 多项式对象; poly 模块不可用或非多项式时为 nil
local function poly_from_expr(e, allowed)
    local poly = mod_poly()
    if not poly then return nil end
    local ok, ex = pcall(function() return E.expand(e) end)
    if not ok or ex == nil then return nil end
    local ok2, p = pcall(poly.from_node, ex)
    if not ok2 or p == nil then return nil end
    local ok3, vs = pcall(poly.vars, p)
    if ok3 and type(vs) == "table" then
        for _, nm in ipairs(vs) do
            local okname = false
            for _, a in ipairs(allowed) do
                if a == nm then okname = true end
            end
            if not okname then return nil end
        end
    end
    return p
end

------------------------------------------------------------------------------
-- 连续性
------------------------------------------------------------------------------

-- 连续性无法判定时的未求值形式（e, vn, pt -> node）
local function uneval_continuity(e, vn, pt)
    return unevaluated("continuity_at", { e, E.sym(vn), pt })
end

-- 连续性分类: 比较左右极限, 再与点处取值比对
-- @param expr table|string 表达式节点或表达式字符串
-- @param var string|table 变量名或 sym 节点
-- @param point table|number|string 考察点
-- @return table continuous | removable | jump | essential, 或 unevaluated(continuity_at(...))
function M.continuity_at(expr, var, point)
    -- 字符串输入保留有理式分母 (不预先约分), 以便识别可去间断点
    local e = (type(expr) == "string") and E.parse_domain(expr) or to_node(expr, "continuity_at")
    local vn = varname(var)
    local pt = to_node(point, "continuity_at")
    local left = lim_raw(e, vn, pt, "left")
    local right = lim_raw(e, vn, pt, "right")
    local cl, cr = classify_limit(left), classify_limit(right)
    if cl == "unknown" or cr == "unknown" then return uneval_continuity(e, vn, pt) end
    if cl == "inf" or cr == "inf" or cl == "dne" or cr == "dne" then
        return E.sym("essential")
    end
    local cmp = compare_values(left, right)
    if cmp == nil then return uneval_continuity(e, vn, pt) end
    if cmp ~= 0 then return E.sym("jump") end
    -- 两侧极限相等为 L; 检查点值 (用原始代入以保持 exp(-1/x^2)@0 -> 0 的约定)
    local val = nil
    do
        local okv, rv = pcall(function() return E.simplify(Nd.subs_raw(e, { [vn] = pt })) end)
        if okv then val = rv end
    end
    if val == nil then return E.sym("removable") end
    if is_inf_node(val) or is_undefined_node(val) then return E.sym("removable") end
    local c2 = compare_values(left, val)
    if c2 == nil then
        -- 尝试值是否本身未定义(例如 0/0 被 core 化简吞掉的情形只可能得到数值)
        return uneval_continuity(e, vn, pt)
    end
    if c2 == 0 then return E.sym("continuous") end
    return E.sym("removable")
end

------------------------------------------------------------------------------
-- 渐近线
------------------------------------------------------------------------------

-- 按值相等去重后追加到 list, 已存在则返回 false（list, v -> boolean）
local function add_unique(list, v)
    for _, old in ipairs(list) do
        if same_value(old, v) then return false end
    end
    list[#list + 1] = v
    return true
end

-- 递归收集可能产生零点的分母: 负整数幂的底、tan/sec 对应的 cos、cot/csc 对应的 sin、ln/log 的零点
-- @param e table 表达式节点
-- @param vn string 变量名, 只收集依赖它的项
-- @param acc table 输出数组, 原地追加候选分母节点
-- @return nil 结果写入 acc
local function collect_denominators(e, vn, acc)
    local k = e.k
    if k == "pow" then
        if e.e.k == "num" and R.is_int(e.e.r) then
            local n = N.I.to_int(R.num(e.e.r))
            if n and n < 0 and E.depends(e.b, vn) then
                acc[#acc + 1] = e.b
            end
        end
        collect_denominators(e.b, vn, acc)
        collect_denominators(e.e, vn, acc)
    elseif k == "mul" or k == "add" then
        for _, a in ipairs(e.args) do collect_denominators(a, vn, acc) end
    elseif k == "call" then
        local nm = e.name
        local a1 = e.args[1]
        if (nm == "tan" or nm == "sec") and a1 then
            acc[#acc + 1] = E.call("cos", a1)
        elseif (nm == "cot" or nm == "csc") and a1 then
            acc[#acc + 1] = E.call("sin", a1)
        elseif (nm == "ln" or nm == "log10") and a1 then
            if E.depends(a1, vn) then acc[#acc + 1] = a1 end
        else
            for _, a in ipairs(e.args) do collect_denominators(a, vn, acc) end
        end
    end
end

-- 有理函数精确路径: 多项式除法得水平 / 斜渐近线, 约简后分母的实根得垂直渐近线
-- @param e table 表达式节点
-- @param vn string 变量名
-- @return table|nil { vertical=, horizontal=, oblique= }; 非有理结构返回 nil
local function rational_asymptotes(e, vn)
    local nf, df = as_fraction(e, vn)
    if nf == nil then return nil end
    local pn = to_coeffs(nf, vn)
    local qn = to_coeffs(df, vn)
    if pn == nil or qn == nil or #qn == 0 then return nil end
    local q, r = pt_divmod(pn, qn)
    local res = { vertical = {}, horizontal = {}, oblique = {} }
    -- 余式非零(真分式)时才可能有垂直渐近线; 约去公因式后仍留存的分母实根才是渐近线
    if #r > 0 and #qn > 1 then
        local g = pt_gcd(r, qn)
        local qred = pt_divmod(qn, g)
        if #qred > 1 then
            local den_node = from_coeffs(qred, vn)
            local roots = solve_roots_any(den_node, vn, "real")
            if type(roots) ~= "table" then return nil end
            for _, rt in ipairs(roots) do
                add_unique(res.vertical, rt)
            end
        end
    end
    if #q == 0 then
        res.horizontal[1] = ZERO
    elseif #q == 1 then
        res.horizontal[1] = E.num(q[1])
    elseif #q == 2 then
        res.oblique[1] = { E.num(q[2]), E.num(q[1]) }
    end
    -- 垂直渐近线按数值升序
    res.vertical = sort_nodes(res.vertical)
    return res
end

-- 有理分式(可含符号系数)的垂直渐近线: 分母实根中剔除使分子为 0 的可去点
-- @param e table 表达式节点
-- @param vn string 变量名
-- @return table|nil 根节点数组; 无法求根返回 nil
local function rational_vertical(e, vn)
    local nf, df = as_fraction(e, vn)
    if nf == nil then return nil end
    if not E.depends(df, vn) then return {} end
    local roots = solve_roots_any(df, vn, "real")
    if type(roots) ~= "table" then return nil end
    local out = {}
    for _, r0 in ipairs(dedupe_nodes(roots, 1e-9)) do
        local r = r0
        local okx, ex = pcall(function() return E.expand(r0) end)
        if okx and ex ~= nil and ex.k ~= nil then r = ex end
        local keep = true
        local nv = subs_node(nf, { [vn] = r })
        if nv ~= nil then
            local s = E.simplify(nv)
            if is_zero_expr(s) then
                keep = false
            else
                local fv = finite_numval(s)
                if fv ~= nil and math.abs(fv) < 1e-12 then keep = false end
            end
        end
        if keep then out[#out + 1] = r end
    end
    return sort_nodes(dedupe_nodes(out, 1e-9))
end

-- 一般表达式路径: 分母候选点的极限判垂直渐近线, ±inf 尾部极限判水平 / 斜渐近线
-- @param e table 表达式节点
-- @param vn string 变量名
-- @param preset_vertical table|nil 已求出的垂直渐近线候选(来自有理分式路径)
-- @return table|nil 渐近线集合; 极限无法判定时返回 nil 表示未求值
local function general_asymptotes(e, vn, preset_vertical)
    local res = { vertical = {}, horizontal = {}, oblique = {} }
    if preset_vertical ~= nil then
        for _, v in ipairs(preset_vertical) do add_unique(res.vertical, v) end
    else
        local dens = {}
        collect_denominators(e, vn, dens)
        local seen_den = {}
        for _, den in ipairs(dens) do
            local key = E.key and E.key(den) or tostring(den)
            -- 去重候选分母 (按结构)
            if not seen_den[key] then
                seen_den[key] = true
                local roots = solve_roots_any(den, vn, "real")
                if type(roots) ~= "table" then return nil end
                for _, rt in ipairs(roots) do
                    local l = lim_raw(e, vn, rt, "left")
                    local rr = lim_raw(e, vn, rt, "right")
                    local cl, cr = classify_limit(l), classify_limit(rr)
                    if cl == "unknown" or cr == "unknown" then return nil end
                    if cl == "inf" or cr == "inf" then
                        add_unique(res.vertical, rt)
                    end
                end
            end
        end
    end
    -- 尾部 (水平 / 斜)
    local xnode = E.sym(vn)
    for _, sign in ipairs({ 1, -1 }) do
        local point = E.inf(sign)
        local h = lim_raw(e, vn, point, "both")
        local cls = classify_limit(h)
        if cls == "unknown" then
            -- 尾部极限无法判定: 不能断言无水平/斜渐近线; 保守返回 nil 表示未求值
            return nil
        end
        if cls == "inf" then
            local mres = lim_raw(E.div(e, xnode), vn, point, "both")
            local mcls = classify_limit(mres)
            if mcls == "finite" then
                local m = mres
                local zc = compare_values(m, ZERO)
                if zc == nil then return nil end
                if zc ~= 0 then
                    local bres = lim_raw(E.sub(e, E.mul(m, xnode)), vn, point, "both")
                    local bcls = classify_limit(bres)
                    if bcls == "finite" then
                        local found = false
                        for _, ol in ipairs(res.oblique) do
                            if same_value(ol[1], m) and same_value(ol[2], bres) then found = true; break end
                        end
                        if not found then res.oblique[#res.oblique + 1] = { m, bres } end
                    elseif bcls == "unknown" then
                        return nil
                    end
                end
            elseif mcls == "unknown" then
                return nil
            end
        elseif cls == "finite" then
            add_unique(res.horizontal, h)
        end
        -- cls == "dne": 该尾部不存在极限(如振荡), 按参考忽略
    end
    res.vertical = sort_nodes(dedupe_nodes(res.vertical, 1e-9))
    res.horizontal = dedupe_nodes(res.horizontal, 1e-9)
    return res
end

-- 把渐近线集合组装为 asymptotes(vertical(...), horizontal(...), oblique(...))
-- @param res table { vertical=, horizontal=, oblique= }
-- @return table asymptotes 节点
local function asymptotes_result(res)
    local vparts, hparts, oparts = {}, {}, {}
    for i, v in ipairs(res.vertical) do vparts[i] = v end
    for i, h in ipairs(res.horizontal) do hparts[i] = h end
    for i, ol in ipairs(res.oblique) do oparts[i] = E.call("line", ol[1], ol[2]) end
    return E.call("asymptotes",
        call_with("vertical", vparts),
        call_with("horizontal", hparts),
        call_with("oblique", oparts))
end

-- 渐近线: 优先有理函数精确路径, 退回极限路径, 仍失败返回未求值形式
-- @param expr table|string 表达式节点或字符串
-- @param var string|table 变量名或 sym 节点
-- @return table asymptotes 节点或 unevaluated(asymptotes(...))
function M.asymptotes(expr, var)
    local e = to_node(expr, "asymptotes")
    local vn = varname(var)
    local res = rational_asymptotes(e, vn)
    if res == nil then
        res = general_asymptotes(e, vn, rational_vertical(e, vn))
    end
    if res == nil then return unevaluated("asymptotes", { e, E.sym(vn) }) end
    return asymptotes_result(res)
end

------------------------------------------------------------------------------
-- 原像 / 反函数导数
------------------------------------------------------------------------------

-- 取定义域选项: 字符串或 opts.domain, 默认 real（opts -> string）
local function domain_of(opts)
    if type(opts) == "string" then
        return (opts == "complex") and "complex" or "real"
    end
    if type(opts) == "table" and opts.domain == "complex" then return "complex" end
    return "real"
end

-- 原像的未求值形式（e, vn, t, domain -> node）
local function uneval_preimages(e, vn, t, domain)
    return unevaluated("preimages", { e, E.sym(vn), t, E.sym(domain) })
end

-- expr(x) = target 的原像: 解 expr - target = 0, 按重数归并成 root(值, 重数)
-- @param expr table|string 表达式或方程
-- @param target table|number|string 目标值
-- @param var string|table 变量名或 sym 节点
-- @param opts string|table|nil `real` | `complex`, 或 { domain = ... }
-- @return table finite_solutions(...) / no_solutions / all_solutions(域) / unevaluated(...)
function M.preimages(expr, target, var, opts)
    local e = to_node(expr, "preimages")
    local t = to_node(target, "preimages")
    local vn = varname(var)
    local domain = domain_of(opts)
    if e.k == "rel" and e.op == "=" then e = E.sub(e.lhs, e.rhs) end
    local F = E.sub(e, t)
    local roots = solve_roots_any(F, vn, domain)
    if roots == nil then return uneval_preimages(e, vn, t, domain) end
    if roots == "all" then
        return E.call("all_solutions", E.sym(domain))
    end
    if #roots == 0 then return E.call("no_solutions") end
    -- 统计重数 (保持升序首次出现顺序)
    local order = {}
    local count = {}
    local node_of = {}
    for _, r in ipairs(roots) do
        local key = E.key(r)
        if count[key] == nil then
            count[key] = 1
            node_of[key] = r
            order[#order + 1] = key
        else
            count[key] = count[key] + 1
        end
    end
    local parts = {}
    for i, key in ipairs(order) do
        parts[i] = E.call("root", node_of[key], E.num(count[key]))
    end
    return call_with("finite_solutions", parts)
end

-- 反函数导数的未求值形式（e, vn, t -> node）
local function uneval_inverse_derivative(e, vn, t)
    return unevaluated("inverse_derivative", { e, E.sym(vn), t })
end

-- 反函数导数 1 / f'(x0): 要求 target 有唯一实原像且该点 f' 有限非零
-- @param expr table|string 表达式或方程
-- @param var string|table 变量名或 sym 节点
-- @param target table|number|string 目标值
-- @return table 导数结果节点或 unevaluated(inverse_derivative(...))
function M.inverse_derivative(expr, var, target)
    local e = to_node(expr, "inverse_derivative")
    local t = to_node(target, "inverse_derivative")
    local vn = varname(var)
    if e.k == "rel" and e.op == "=" then e = E.sub(e.lhs, e.rhs) end
    local F = E.sub(e, t)
    local roots = solve_roots_any(F, vn, "real")
    if type(roots) ~= "table" then return uneval_inverse_derivative(e, vn, t) end
    local uniq = dedupe_nodes(roots, 1e-9)
    if #uniq ~= 1 then return uneval_inverse_derivative(e, vn, t) end
    local p = uniq[1]
    local d = diff_node(e, vn)
    if d == nil then return uneval_inverse_derivative(e, vn, t) end
    local slope = subs_node(d, { [vn] = p })
    if slope == nil then return uneval_inverse_derivative(e, vn, t) end
    if is_inf_node(slope) or is_undefined_node(slope) then
        return uneval_inverse_derivative(e, vn, t)
    end
    local sv = finite_numval(slope)
    if sv ~= nil and math.abs(sv) < 1e-12 then
        return uneval_inverse_derivative(e, vn, t) -- 导数奇异
    end
    local ok, res = pcall(function() return E.div(ONE, slope) end)
    if not ok or res == nil then return uneval_inverse_derivative(e, vn, t) end
    return res
end

------------------------------------------------------------------------------
-- 隐函数求导 / 全微分 / Jacobian / Hessian / 向量分析
------------------------------------------------------------------------------

-- 隐函数求导的未求值形式, 参数顺序还原为 (e, 自变量, 因变量...)（e, ind, deps -> node）
local function uneval_implicit(e, ind, deps)
    local parts = { e, E.sym(ind) }
    for i, d in ipairs(deps) do parts[2 + i] = d end
    return unevaluated("implicit_differentiate", parts)
end

-- 隐函数求导: 单方程 F(x, y) = 0 得 -F_x / F_y; 方程组解 J y' = -F_x
-- @param expr table|string 表达式、方程或方程组(vector)
-- @param independent string|table 自变量名或 sym 节点
-- @param dependent string|table 因变量名或名表
-- @return table 标量 dy/dx 或 vector(dy1/dx, ...); 失败为 unevaluated(...)
function M.implicit_differentiate(expr, independent, dependent)
    local e = to_node(expr, "implicit_differentiate")
    local ind = varname(independent)
    local deps = vars_list(dependent, "implicit_differentiate")
    if #deps == 0 then error("implicit_differentiate: missing dependent variable", 3) end
    local seen = { [ind] = true }
    for _, d in ipairs(deps) do
        if seen[d.name] then error("implicit_differentiate: requires distinct variables", 3) end
        seen[d.name] = true
    end
    local is_vector = (e.k == "vector")
    local eqs
    if is_vector then
        eqs = {}
        for i, it in ipairs(e.items) do eqs[i] = it end
    else
        eqs = { e }
    end
    for i, eq in ipairs(eqs) do
        if eq.k == "rel" and eq.op == "=" then eqs[i] = E.sub(eq.lhs, eq.rhs) end
    end
    if #eqs ~= #deps then
        return uneval_implicit(e, ind, deps)
    end
    if not is_vector and #deps == 1 then
        local F = eqs[1]
        local Fx = diff_node(F, ind)
        local Fy = diff_node(F, deps[1].name)
        if Fx == nil or Fy == nil then return uneval_implicit(e, ind, deps) end
        local ok, res = pcall(function() return E.div(E.neg(Fx), Fy) end)
        if not ok or res == nil then return uneval_implicit(e, ind, deps) end
        if is_inf_node(res) or is_undefined_node(res) then return uneval_implicit(e, ind, deps) end
        return res
    end
    -- 方程组: J * y' = -F_x, J_ij = dF_i/dy_j
    local k = #deps
    local items = {}
    for i = 1, k do
        for j = 1, k do
            local d = diff_node(eqs[i], deps[j].name)
            if d == nil then return uneval_implicit(e, ind, deps) end
            items[(i - 1) * k + j] = d
        end
    end
    local rhs = {}
    for i = 1, k do
        local d = diff_node(eqs[i], ind)
        if d == nil then return uneval_implicit(e, ind, deps) end
        rhs[i] = E.neg(d)
    end
    local ok, sol = pcall(function()
        return mod_matrix().solve_linear(E.matrix(k, k, table.unpack(items)), E.vector(rhs))
    end)
    if not ok or type(sol) ~= "table" or sol.k ~= "vector" then
        return uneval_implicit(e, ind, deps)
    end
    return sol
end

-- 全微分: 各偏导组成的向量
-- @param expr table|string 表达式
-- @param vars string|table 变量表
-- @return table vector(df/dx1, ...) 或 unevaluated(...)
function M.total_differential(expr, vars)
    local e = to_node(expr, "total_differential")
    local vlist = vars_list(vars, "total_differential")
    if #vlist == 0 then error("total_differential: variable list cannot be empty", 2) end
    local parts = {}
    for i, v in ipairs(vlist) do
        local d = diff_node(e, v.name)
        if d == nil then return unevaluated("total_differential", { e, table.unpack(vlist) }) end
        parts[i] = d
    end
    return E.vector(parts)
end

-- 表达式列表归一: vector 节点取 items, Lua 数组逐项转节点, 单个表达式包成单元素
-- @param exprs table|string|number vector 节点、数组或单个表达式
-- @param who string 报错前缀
-- @return table 表达式节点数组
local function normalize_exprs(exprs, who)
    if type(exprs) == "table" and exprs.k == "vector" then return exprs.items end
    if type(exprs) == "table" and exprs.k == nil then
        local out = {}
        for i = 1, #exprs do out[i] = to_node(exprs[i], who) end
        return out
    end
    return { to_node(exprs, who) }
end

-- Jacobian 矩阵: J[i][j] = d exprs[i] / d vars[j], 行优先存储
-- @param exprs table|string|number 表达式 vector / 数组 / 单个表达式
-- @param vars string|table 变量表
-- @return table matrix(rows, cols, ...) 或 unevaluated(...)
function M.jacobian(exprs, vars)
    local fns = normalize_exprs(exprs, "jacobian")
    local vlist = vars_list(vars, "jacobian")
    if #vlist == 0 then error("jacobian: variable list cannot be empty", 2) end
    local rows, cols = #fns, #vlist
    local items = {}
    for i = 1, rows do
        for j = 1, cols do
            local d = diff_node(fns[i], vlist[j].name)
            if d == nil then
                return unevaluated("jacobian", { E.vector(fns), table.unpack(vlist) })
            end
            items[(i - 1) * cols + j] = d
        end
    end
    return E.matrix(rows, cols, table.unpack(items))
end

-- Hessian 矩阵: H[i][j] = d^2 expr / (d vi d vj)
-- @param expr table|string 表达式
-- @param vars string|table 变量表
-- @return table matrix(n, n, ...) 或 unevaluated(...)
function M.hessian(expr, vars)
    local e = to_node(expr, "hessian")
    local vlist = vars_list(vars, "hessian")
    local n = #vlist
    if n == 0 then error("hessian: variable list cannot be empty", 2) end
    local first = {}
    for i = 1, n do
        local d = diff_node(e, vlist[i].name)
        if d == nil then return unevaluated("hessian", { e, table.unpack(vlist) }) end
        first[i] = d
    end
    local items = {}
    for i = 1, n do
        for j = 1, n do
            local d = diff_node(first[i], vlist[j].name)
            if d == nil then return unevaluated("hessian", { e, table.unpack(vlist) }) end
            items[(i - 1) * n + j] = d
        end
    end
    return E.matrix(n, n, table.unpack(items))
end

-- 取向量场分量并拒绝空向量（field, who -> table）
local function field_items(field, who)
    local items = items_of(field, who)
    if #items == 0 then error(who .. ": field vector cannot be empty", 3) end
    return items
end

-- 散度: sum_i d field[i] / d vars[i]
-- @param field table|string vector 节点或分量数组
-- @param vars string|table 变量表(维数须与场一致)
-- @return table 散度节点或 unevaluated(...)
function M.divergence(field, vars)
    local items = field_items(field, "divergence")
    local vlist = vars_list(vars, "divergence")
    if #items ~= #vlist then
        error("divergence: vector and variables must have the same dimension", 2)
    end
    local sum = nil
    for i = 1, #vlist do
        local d = diff_node(items[i], vlist[i].name)
        if d == nil then
            return unevaluated("divergence", { E.vector(items), table.unpack(vlist) })
        end
        sum = (sum == nil) and d or E.add(sum, d)
    end
    return sum
end

-- 旋度: 2D 退化为单分量 dQ/dx - dP/dy; 3D 按叉积行列式展开为三分量
-- @param field table|string vector 节点或分量数组
-- @param vars string|table 变量表(维数 2 或 3)
-- @return table vector(...) 或 unevaluated(...)
function M.curl(field, vars)
    local items = field_items(field, "curl")
    local vlist = vars_list(vars, "curl")
    if #items ~= #vlist then
        error("curl: vector and variables must have the same dimension", 2)
    end
    if #vlist ~= 2 and #vlist ~= 3 then
        error("curl: requires a 2D or 3D vector field", 2)
    end
    local out = {}
    local count = (#vlist == 2) and 1 or 3
    for i = 0, count - 1 do
        local j, k
        if count == 1 then j, k = 0, 1 else j, k = (i + 1) % 3, (i + 2) % 3 end
        -- 2D 只算 z 分量(dQ/dx - dP/dy); 3D 按 (j, k) 循环移位取余子项
        local pos = diff_node(items[k + 1], vlist[j + 1].name)
        local neg = diff_node(items[j + 1], vlist[k + 1].name)
        if pos == nil or neg == nil then
            return unevaluated("curl", { E.vector(items), table.unpack(vlist) })
        end
        out[i + 1] = E.sub(pos, neg)
    end
    return E.vector(out)
end

-- Laplace 算子: sum_i d^2 expr / d vars[i]^2
-- @param expr table|string 表达式
-- @param vars string|table 变量表
-- @return table 结果节点或 unevaluated(...)
function M.laplacian(expr, vars)
    local e = to_node(expr, "laplacian")
    local vlist = vars_list(vars, "laplacian")
    if #vlist == 0 then error("laplacian: variable list cannot be empty", 2) end
    local sum = nil
    for i = 1, #vlist do
        local d1 = diff_node(e, vlist[i].name)
        local d2 = d1 and diff_node(d1, vlist[i].name)
        if d2 == nil then return unevaluated("laplacian", { e, table.unpack(vlist) }) end
        sum = (sum == nil) and d2 or E.add(sum, d2)
    end
    return sum
end

-- 方向导数: 方向先归一为 u, 再算 (u·∇)^order expr, 可选在 point 处代入
-- @param expr table|string 表达式
-- @param vars string|table 变量表(维数须与方向一致)
-- @param direction table|string vector 节点或分量数组
-- @param opts number|table|nil 阶数, 或 { order = N, point = 向量 }
-- @return table 结果节点或 unevaluated(...)
function M.directional_derivative(expr, vars, direction, opts)
    local e = to_node(expr, "directional_derivative")
    local vlist = vars_list(vars, "directional_derivative")
    local n = #vlist
    if n == 0 then error("directional_derivative: variable list cannot be empty", 2) end
    local ditems = items_of(direction, "directional_derivative")
    if #ditems ~= n then
        error("directional_derivative: direction dimension must equal number of variables", 2)
    end
    local order = 1
    local point = nil
    if type(opts) == "number" then
        order = opts
    elseif type(opts) == "table" then
        if opts.order ~= nil then order = opts.order end
        point = opts.point
    elseif opts ~= nil then
        error("directional_derivative: opts must be a number or a table", 2)
    end
    if type(order) ~= "number" or order < 1 or order ~= math.floor(order) then
        error("directional_derivative: order must be a positive integer", 2)
    end
    -- 平方和 + 模长 + 单位向量
    local sq = nil
    for i = 1, n do
        local t = E.pow(ditems[i], TWO)
        sq = (sq == nil) and t or E.add(sq, t)
    end
    local sqv = finite_numval(sq)
    if sqv ~= nil and sqv <= 1e-24 then
        error("directional_derivative: direction must be nonzero", 2)
    end
    local mag = E.sqrt(sq)
    local unit = {}
    for i = 1, n do unit[i] = E.div(ditems[i], mag) end
    local val = e
    for _ = 1, order do
        local sum = nil
        for i = 1, n do
            local p = diff_node(val, vlist[i].name)
            if p == nil then
                return unevaluated("directional_derivative", { e, E.vector(ditems), table.unpack(vlist) })
            end
            local term = E.mul(p, unit[i])
            sum = (sum == nil) and term or E.add(sum, term)
        end
        local oks, sv = pcall(S.simplify, sum)
        val = (oks and sv ~= nil) and sv or sum
    end
    if point ~= nil then
        local pitems = items_of(point, "directional_derivative")
        if #pitems ~= n then
            error("directional_derivative: point dimension must equal number of variables", 2)
        end
        local map = {}
        for i = 1, n do map[vlist[i].name] = pitems[i] end
        local s = subs_node(val, map)
        if s == nil then
            return unevaluated("directional_derivative", { e, E.vector(ditems), table.unpack(vlist) })
        end
        val = s
    end
    return val
end

------------------------------------------------------------------------------
-- 曲率 / 弧长 / 旋转体
------------------------------------------------------------------------------

-- 平面曲线曲率 kappa(x) = |f''| / (1 + f'^2)^(3/2), 给出 point 时在该点求值
-- @param expr table|string 表达式
-- @param var string|table 自变量名或 sym 节点
-- @param point table|number|string|nil 求值点
-- @return table 曲率节点或 unevaluated(...)
function M.curvature(expr, var, point)
    local e = to_node(expr, "curvature")
    local vn = varname(var)
    local f1 = diff_node(e, vn)
    local f2 = f1 and diff_node(f1, vn)
    if f2 == nil then return unevaluated("curvature", { e, E.sym(vn) }) end
    local num = E.call("abs", f2)
    local den = E.pow(E.add(ONE, E.pow(f1, TWO)), THREE_HALF)
    local kappa = E.div(num, den)
    if point ~= nil then
        local pt = to_node(point, "curvature")
        local s = subs_node(kappa, { [vn] = pt })
        if s == nil then return unevaluated("curvature", { e, E.sym(vn) }) end
        kappa = s
    end
    return kappa
end

-- 参数曲线曲率 |x'y'' - y'x''| / (x'^2 + y'^2)^(3/2), 给出 point 时在该点求值
-- @param x_expr table|string x(t) 分量
-- @param y_expr table|string y(t) 分量
-- @param var string|table 参数名或 sym 节点
-- @param point table|number|string|nil 求值点
-- @return table 曲率节点或 unevaluated(...)
function M.curvature_parametric(x_expr, y_expr, var, point)
    local xe = to_node(x_expr, "curvature_parametric")
    local ye = to_node(y_expr, "curvature_parametric")
    local vn = varname(var)
    local dx = diff_node(xe, vn)
    local dy = diff_node(ye, vn)
    local ddx = dx and diff_node(dx, vn)
    local ddy = dy and diff_node(dy, vn)
    if not (dx and dy and ddx and ddy) then
        return unevaluated("curvature_parametric", { xe, ye, E.sym(vn) })
    end
    local cross = E.sub(E.mul(dx, ddy), E.mul(dy, ddx))
    local speed2 = E.add(E.pow(dx, TWO), E.pow(dy, TWO))
    local kappa = E.div(E.call("abs", cross), E.pow(speed2, THREE_HALF))
    if point ~= nil then
        local pt = to_node(point, "curvature_parametric")
        local s = subs_node(kappa, { [vn] = pt })
        if s == nil then return unevaluated("curvature_parametric", { xe, ye, E.sym(vn) }) end
        kappa = s
    end
    return kappa
end

-- 组装积分区间向量 vector(var, lo, hi)（vn, lo, hi -> node）
local function domain_vector(vn, lo, hi)
    return E.vector(E.sym(vn), lo, hi)
end

-- 弧长: integral_lo^hi sqrt(1 + f'^2) dvn
-- @param expr table|string 曲线 y = f(var)
-- @param var string|table 自变量名或 sym 节点
-- @param lower table|number|string 下限
-- @param upper table|number|string 上限
-- @return table 弧长节点或 unevaluated(...)
function M.arc_length(expr, var, lower, upper)
    local e = to_node(expr, "arc_length")
    local vn = varname(var)
    local lo = to_node(lower, "arc_length")
    local hi = to_node(upper, "arc_length")
    local f1 = diff_node(e, vn)
    local uneval = function()
        return unevaluated("arc_length", { e, domain_vector(vn, lo, hi) })
    end
    if f1 == nil then return uneval() end
    local integrand = E.sqrt(E.add(ONE, E.pow(f1, TWO)))
    local res = integrate_node(integrand, vn, lo, hi)
    if is_integral_unevaluated(res) then return uneval() end
    return res
end

-- 绕自变量轴旋转体体积: pi * integral_lo^hi f^2 dvn; opts 保留未用
-- @param expr table|string 母线表达式
-- @param var string|table 自变量名或 sym 节点
-- @param lower table|number|string 下限
-- @param upper table|number|string 上限
-- @param opts table|nil 忽略
-- @return table 体积节点或 unevaluated(...)
function M.volume_of_revolution(expr, var, lower, upper, opts)
    local e = to_node(expr, "volume_of_revolution")
    local vn = varname(var)
    local lo = to_node(lower, "volume_of_revolution")
    local hi = to_node(upper, "volume_of_revolution")
    local uneval = function()
        return unevaluated("volume_of_revolution", { e, domain_vector(vn, lo, hi) })
    end
    local integrand = E.mul(PI, E.pow(e, TWO))
    local res = integrate_node(integrand, vn, lo, hi)
    if is_integral_unevaluated(res) then return uneval() end
    return res
end

-- 推断 arg 在 [lo, hi] 上的符号并消去 |arg|; 仅在区间内多个采样点符号一致时生效
-- @param arg table 待定号表达式
-- @param vn string 变量名
-- @param lo table 下限
-- @param hi table 上限
-- @return table arg / -arg / abs(arg)
local function abs_on_interval(arg, vn, lo, hi)
    local lon, hin = finite_numval(lo), finite_numval(hi)
    local sgn = nil
    local ok = true
    if lon == nil or hin == nil or hin <= lon then return E.call("abs", arg) end
    -- 开区间内均匀取 33 个点, 跳过近零值; 出现符号不一致或求值失败就放弃消绝对值
    local samples = 33
    for i = 1, samples do
        local x = lon + (hin - lon) * i / (samples + 1)
        local s = subs_node(arg, { [vn] = E.num(x) })
        local v = s and numval(s)
        if v == nil or v ~= v then ok = false; break end
        if math.abs(v) > 1e-12 then
            local sg = (v > 0) and 1 or -1
            if sgn == nil then sgn = sg elseif sgn ~= sg then ok = false; break end
        end
    end
    if not ok then sgn = nil end
    if sgn == 1 then return arg end
    if sgn == -1 then return E.neg(arg) end
    return E.call("abs", arg)
end

-- 旋转曲面面积: 2*pi * integral r * sqrt(1 + f'^2) dvn
-- @param expr table|string 母线表达式
-- @param var string|table 自变量名或 sym 节点
-- @param lower table|number|string 下限
-- @param upper table|number|string 上限
-- @param opts string|table|nil `independent`(绕 x 轴, r = |f|) | `dependent`(绕 y 轴, r = |x|), 或 { axis = ... }
-- @return table 面积节点或 unevaluated(...)
function M.surface_area_of_revolution(expr, var, lower, upper, opts)
    local e = to_node(expr, "surface_area_of_revolution")
    local vn = varname(var)
    local lo = to_node(lower, "surface_area_of_revolution")
    local hi = to_node(upper, "surface_area_of_revolution")
    local axis = "independent"
    if type(opts) == "string" then
        axis = opts
    elseif type(opts) == "table" and opts.axis ~= nil then
        axis = opts.axis
    end
    if axis ~= "independent" and axis ~= "dependent" then
        error("surface_area_of_revolution: axis must be 'independent' or 'dependent'", 2)
    end
    local uneval = function()
        return unevaluated("surface_area_of_revolution",
            { e, domain_vector(vn, lo, hi), E.sym(axis) })
    end
    local f1 = diff_node(e, vn)
    if f1 == nil then return uneval() end
    local speed = E.sqrt(E.add(ONE, E.pow(f1, TWO)))
    local radius
    if axis == "independent" then
        radius = abs_on_interval(e, vn, lo, hi)
    else
        radius = abs_on_interval(E.sym(vn), vn, lo, hi)
    end
    local integrand = E.mul(TWO, PI, radius, speed)
    local res = integrate_node(integrand, vn, lo, hi)
    if is_integral_unevaluated(res) then return uneval() end
    return res
end

------------------------------------------------------------------------------
-- 拐点
------------------------------------------------------------------------------

-- 一组表达式在 r 处是否都有定义: 代入后不得为无穷 / undefined / NaN
-- @param exprs table 表达式节点数组
-- @param vn string 变量名
-- @param r table 考察点
-- @return boolean 是否全部有定义
local function defined_at(exprs, vn, r)
    for _, ex in ipairs(exprs) do
        local s = subs_node(ex, { [vn] = r })
        if s == nil then return false end
        if is_inf_node(s) or is_undefined_node(s) then return false end
        local v = numval(s)
        if v ~= nil then
            if v ~= v or v == math.huge or v == -math.huge then return false end
        end
    end
    return true
end

-- 拐点候选 / 拐点的公共实现: 解 f'' = 0, 按重数筛变号根并检查定义域
-- @param expr table|string 表达式
-- @param var string|table 变量名或 sym 节点
-- @param crossings_only boolean true 只保留 f'' 变号(奇重数)的根即拐点, false 返回全部候选
-- @return table inflection_candidates / inflection_points 节点或 unevaluated(...)
local function inflections(expr, var, crossings_only)
    local e = to_node(expr, "inflection_candidates")
    local vn = varname(var)
    local mode = crossings_only and "inflection_points" or "inflection_candidates"
    local uneval = function()
        return unevaluated(mode, { e, E.sym(vn) })
    end
    local f1 = diff_node(e, vn)
    local f2 = f1 and diff_node(f1, vn)
    if f2 == nil then return uneval() end
    local roots = solve_roots_any(f2, vn, "real")
    if type(roots) ~= "table" then return uneval() end
    -- 统计重数
    local count = {}
    for _, r in ipairs(roots) do
        local key = E.key(r)
        count[key] = (count[key] or 0) + 1
    end
    local candidates = {}
    for _, r in ipairs(dedupe_nodes(roots, 1e-9)) do
        local key = E.key(r)
        local mult = count[key] or 1
        if (not crossings_only) or (mult % 2 == 1) then
            if defined_at({ e, f1, f2 }, vn, r) then
                candidates[#candidates + 1] = r
            end
        end
    end
    candidates = sort_nodes(candidates)
    return call_with(mode, candidates)
end

-- 拐点候选: f'' = 0 的实根（expr, var -> node）
function M.inflection_candidates(expr, var)
    return inflections(expr, var, false)
end

-- 拐点: 拐点候选中 f'' 变号(奇重数)的根（expr, var -> node）
function M.inflection_points(expr, var)
    return inflections(expr, var, true)
end

------------------------------------------------------------------------------
-- 极值 / 拉格朗日乘子
------------------------------------------------------------------------------

-- 对称矩阵特征值的 Jacobi 旋转法: 反复消去非对角元, 直到非对角平方和足够小
-- @param A table 对称矩阵(二维 Lua 数组, 1-based)
-- @param n number 阶数
-- @return table 特征值数组
local function sym_eigenvalues(A, n)
    local a = {}
    for i = 1, n do
        a[i] = {}
        for j = 1, n do a[i][j] = A[i][j] end
    end
    for _ = 1, 100 do
        local off = 0
        for p = 1, n - 1 do
            for q = p + 1, n do off = off + a[p][q] * a[p][q] end
        end
        if off < 1e-30 then break end
        for p = 1, n - 1 do
            for q = p + 1, n do
                local apq = a[p][q]
                if math.abs(apq) > 1e-18 then
                    local app, aqq = a[p][p], a[q][q]
                    -- 取使旋转角较小的分支, 避免 tau 较大时相减相消
                    local tau = (aqq - app) / (2 * apq)
                    local t
                    if tau >= 0 then
                        t = 1 / (tau + math.sqrt(1 + tau * tau))
                    else
                        t = -1 / (-tau + math.sqrt(1 + tau * tau))
                    end
                    -- 旋转角满足 tan(theta) = t, 据此更新 p / q 行(列)
                    local c = 1 / math.sqrt(1 + t * t)
                    local s = t * c
                    a[p][p] = app - t * apq
                    a[q][q] = aqq + t * apq
                    a[p][q] = 0
                    a[q][p] = 0
                    for k = 1, n do
                        if k ~= p and k ~= q then
                            local akp, akq = a[k][p], a[k][q]
                            a[k][p] = c * akp - s * akq
                            a[k][q] = s * akp + c * akq
                            a[p][k] = a[k][p]
                            a[q][k] = a[k][q]
                        end
                    end
                end
            end
        end
    end
    local eigs = {}
    for i = 1, n do eigs[i] = a[i][i] end
    return eigs
end

-- 由 Hessian 特征值符号给驻点分类: 正定极小 / 负定极大 / 不定鞍点 / 含零退化
-- @param eigs table|nil 特征值数组
-- @param maxabs number|nil 矩阵元素最大绝对值, 用于定容差尺度
-- @return string local_minimum | local_maximum | saddle | degenerate | inconclusive
local function classify_hessian_eigs(eigs, maxabs)
    if eigs == nil then return "inconclusive" end
    local tol = 1e-7 * math.max(1, maxabs or 0)
    local pos, neg, zero = 0, 0, 0
    for _, ev in ipairs(eigs) do
        if ev ~= ev then return "inconclusive" end
        if ev > tol then pos = pos + 1
        elseif ev < -tol then neg = neg + 1
        else zero = zero + 1 end
    end
    if pos > 0 and neg > 0 then return "saddle" end
    if pos > 0 and zero == 0 then return "local_minimum" end
    if neg > 0 and zero == 0 then return "local_maximum" end
    if zero > 0 then return "degenerate" end
    return "inconclusive"
end

-- 在 map (变量名->值) 处对 f 的 Hessian 做数值分类
-- 在 map (变量名 -> 值) 处数值计算 Hessian 并分类; 任一步失败返回 inconclusive
-- @param f table 目标函数节点
-- @param vlist table 变量 sym 节点数组
-- @param map table 变量名到取值的映射
-- @return string 驻点分类
local function classify_point(f, vlist, map)
    local n = #vlist
    local first = {}
    for i = 1, n do
        local d = diff_node(f, vlist[i].name)
        if d == nil then return "inconclusive" end
        first[i] = d
    end
    local A = {}
    local maxabs = 0
    for i = 1, n do
        A[i] = {}
        for j = 1, n do
            local h = diff_node(first[j], vlist[i].name)
            if h == nil then return "inconclusive" end
            local s = subs_node(h, map)
            if s == nil then return "inconclusive" end
            local v = finite_numval(s)
            if v == nil then return "inconclusive" end
            A[i][j] = v
            maxabs = math.max(maxabs, math.abs(v))
        end
    end
    for i = 1, n do
        for j = i + 1, n do
            local m = (A[i][j] + A[j][i]) / 2
            A[i][j] = m
            A[j][i] = m
        end
    end
    return classify_hessian_eigs(sym_eigenvalues(A, n), maxabs)
end

-- 对方程组 eqs=0 做线性求解 (要求每个方程关于 vars 线性); 返回点列表 / {} / nil
-- 对线性方程组 eqs = 0 做线性求解 (每个方程须关于 vars 线性):
-- 逐变量求偏导得系数矩阵, 余项取负作右端; 返回点列表 / {} (无解) / nil (非线性或不可解)
-- @param eqs table 方程左端节点数组
-- @param vlist table 变量 sym 节点数组
-- @return table|nil { { 值1, 值2, ... }, ... } 形式的点列表
local function linear_solve_points(eqs, vlist)
    local n = #vlist
    if #eqs ~= n then return nil end
    local items = {}
    local b = {}
    for i = 1, n do
        local eq = eqs[i]
        local rem = eq
        for j = 1, n do
            local a = diff_node(eq, vlist[j].name)
            if a == nil then return nil end
            a = E.simplify(a)
            if a == nil then return nil end
            for _, v in ipairs(vlist) do
                if E.depends(a, v.name) then return nil end
            end
            items[(i - 1) * n + j] = a
            rem = E.sub(rem, E.mul(a, vlist[j]))
        end
        rem = E.simplify(rem)
        for _, v in ipairs(vlist) do
            if E.depends(rem, v.name) then return nil end
        end
        b[i] = E.neg(rem)
    end
    local ok, sol = pcall(function()
        return mod_matrix().solve_linear(E.matrix(n, n, table.unpack(items)), E.vector(b))
    end)
    if not ok or type(sol) ~= "table" then return nil end
    if sol.k == "vector" then
        local pt = {}
        for i = 1, n do pt[i] = sol.items[i] end
        return { pt }
    end
    if sol.k == "call" and sol.name == "no_solution" then return {} end
    return nil
end

-- 分母在 map 处是否为非零有限值; 无法数值化时按可用处理
-- @param den table|nil 分母节点
-- @param map table 变量名到取值的映射
-- @return boolean 分母是否可接受
local function den_ok(den, map)
    if den == nil then return true end
    if den.k == "num" then return not R.is_zero(den.r) end
    local ds = subs_node(den, map)
    if ds == nil then return false end
    local dv = numval(ds)
    if dv == nil then return true end
    return math.abs(dv) > 1e-9
end

-- 2 元多项式(可有理)方程组: 结果式消元 + 数值筛选
-- @param eqs table 方程左端节点数组
-- @param vlist table 两个变量 sym 节点数组
-- @return table|nil 点列表(每项 { x, y }); 无法求解返回 nil
local function solve_system_2(eqs, vlist)
    local poly = mod_poly()
    if not poly then return nil end
    local xname, yname = vlist[1].name, vlist[2].name
    local allowed = { xname, yname }
    local infos = {}
    for _, eq in ipairs(eqs) do
        local e = eq
        if e.k == "rel" and e.op == "=" then e = E.sub(e.lhs, e.rhs) end
        local numn, den = as_fraction_general(e)
        if numn == nil then return nil end
        local p = poly_from_expr(numn, allowed)
        if p == nil then return nil end
        local zero, const
        local okz = pcall(function() zero = poly.is_zero(p); const = poly.total_degree(p) <= 0 end)
        if not okz then return nil end
        if zero then
            -- 0 = 0: 忽略
        elseif const then
            return {} -- 非零常数方程: 无解
        else
            infos[#infos + 1] = { eq = e, p = p, den = den, scale = poly_scale(p) }
        end
    end
    if #infos < 2 then return nil end
    local p1, p2 = infos[1].p, infos[2].p
    local okR, Ry = pcall(function() return poly.resultant(p1, p2, yname) end)
    if not okR or Ry == nil then return nil end
    local okRz, rzero = pcall(function() return poly.is_zero(Ry) end)
    if not okRz or rzero then return nil end
    local okR2, Rx = pcall(function() return poly.resultant(p1, p2, xname) end)
    if not okR2 or Rx == nil then return nil end
    local okR2z, r2zero = pcall(function() return poly.is_zero(Rx) end)
    if not okR2z or r2zero then return nil end
    local okn1, Ry_node = pcall(function() return poly.to_node(Ry) end)
    local okn2, Rx_node = pcall(function() return poly.to_node(Rx) end)
    if not okn1 or not okn2 then return nil end
    local xs = solve_roots_any(Ry_node, xname, "real")
    if type(xs) ~= "table" then return nil end
    local ys = solve_roots_any(Rx_node, yname, "real")
    if type(ys) ~= "table" then return nil end
    if #xs == 0 or #ys == 0 then return {} end
    xs = dedupe_nodes(xs, 1e-9)
    ys = dedupe_nodes(ys, 1e-9)
    local pts = {}
    for _, xv in ipairs(xs) do
        local xn = finite_numval(xv)
        if xn ~= nil then
            for _, yv in ipairs(ys) do
                local yn = finite_numval(yv)
                if yn ~= nil then
                    local map = { [xname] = xv, [yname] = yv }
                    local ok = true
                    for _, info in ipairs(infos) do
                        local s = subs_node(info.eq, map)
                        local v = s and finite_numval(s)
                        -- 结果式消元会引入增根, 必须回代原方程按系数尺度过滤
                        if v == nil or math.abs(v) > 1e-7 * info.scale then ok = false; break end
                        if not den_ok(info.den, map) then ok = false; break end
                    end
                    if ok then pts[#pts + 1] = { xv, yv, xn, yn } end
                end
            end
        end
    end
    table.sort(pts, function(a, b)
        if a[3] ~= b[3] then return a[3] < b[3] end
        return a[4] < b[4]
    end)
    local out = {}
    for _, pt in ipairs(pts) do
        local dup = false
        for _, q in ipairs(out) do
            local qxn, qyn = finite_numval(q[1]), finite_numval(q[2])
            if qxn ~= nil and qyn ~= nil
                and math.abs(pt[3] - qxn) <= 1e-7 * math.max(1, math.abs(pt[3]))
                and math.abs(pt[4] - qyn) <= 1e-7 * math.max(1, math.abs(pt[4])) then
                dup = true; break
            end
        end
        if not dup then out[#out + 1] = { pt[1], pt[2] } end
    end
    return out
end

-- 从表达式的自由符号推断变量表, 排除 pi / I / phi / e（e -> table）
local function infer_vars(e)
    local names = E.symbols(e)
    local out = {}
    for _, nm in ipairs(names) do
        if not CONST_SYM[nm] then out[#out + 1] = E.sym(nm) end
    end
    return out
end

-- 把驻点组装为 extrema_candidates(critical_point(vector(...), real_parameters(), 分类), ...)
-- @param points table { coords = { 值... }, cls = 分类名 } 的数组
-- @return table call 节点
local function extrema_result(points)
    local parts = {}
    for i, p in ipairs(points) do
        local coords = {}
        for j = 1, #p.coords do coords[j] = p.coords[j] end
        parts[i] = E.call("critical_point", E.vector(coords), E.call("real_parameters"), E.sym(p.cls))
    end
    return call_with("extrema_candidates", parts)
end

-- 驻点求解与分类: 单变量走 f' = 0 + 二阶导判号; 多变量先线性梯度, 再 2 元结果式消元
-- @param expr table|string 表达式或方程
-- @param vars string|table|nil 变量表; nil 时从自由符号推断
-- @param opts table|nil 预留未用
-- @return table extrema_candidates(...) 或 unevaluated(...)
function M.find_extrema(expr, vars, opts)
    local e = to_node(expr, "find_extrema")
    local vlist
    if vars == nil then
        vlist = infer_vars(e)
    else
        vlist = vars_list(vars, "find_extrema")
    end
    local n = #vlist
    if n == 0 then error("find_extrema: variable list cannot be empty", 2) end
    local seen = {}
    for _, v in ipairs(vlist) do
        if seen[v.name] then error("find_extrema: variables must be distinct", 2) end
        seen[v.name] = true
    end
    local uneval = function()
        return unevaluated("find_extrema", { e, table.unpack(vlist) })
    end
    local grads = {}
    for i = 1, n do
        local g = diff_node(e, vlist[i].name)
        if g == nil then return uneval() end
        grads[i] = g
    end
    local points = {}
    if n == 1 then
        local vn = vlist[1].name
        local g = E.simplify(grads[1])
        if is_zero_expr(g) then return E.call("extrema_candidates") end
        local roots = solve_roots_any(grads[1], vn, "real")
        if type(roots) ~= "table" then return uneval() end
        local f2 = diff_node(grads[1], vn)
        for _, r in ipairs(dedupe_nodes(roots, 1e-9)) do
            if defined_at({ e, grads[1] }, vn, r) then
                local cls = "inconclusive"
                if f2 ~= nil then
                    local s2 = subs_node(f2, { [vn] = r })
                    local v2 = s2 and finite_numval(s2)
                    if v2 ~= nil then
                        if v2 > 1e-9 then cls = "local_minimum"
                        elseif v2 < -1e-9 then cls = "local_maximum"
                        else cls = "degenerate" end
                    end
                end
                points[#points + 1] = { coords = { r }, cls = cls }
            end
        end
        return extrema_result(points)
    end
    -- 多变量
    local allzero = true
    for i = 1, n do
        local g = E.simplify(grads[i])
        if not is_zero_expr(g) then allzero = false end
    end
    if allzero then return E.call("extrema_candidates") end
    -- 先试线性梯度(快), 非线性的 2 元情形再用结果式消元
    local pts = linear_solve_points(grads, vlist)
    if pts == nil and n == 2 then
        pts = solve_system_2(grads, vlist)
    end
    if pts == nil then return uneval() end
    for _, coords in ipairs(pts) do
        local map = {}
        for i = 1, n do
            map[vlist[i].name] = coords[i]
        end
        -- 过滤: 驻点处函数有定义(梯度残差已由求解阶段验证)
        local defined = true
        for i = 1, n do
            local s = subs_node(e, map)
        -- 代入出现无穷 / undefined 说明该点不在定义域, 不算驻点
            if s == nil or is_inf_node(s) or is_undefined_node(s) then defined = false; break end
        end
        if defined then
            local cls = classify_point(e, vlist, map)
            points[#points + 1] = { coords = coords, cls = cls }
        end
    end
    return extrema_result(points)
end

-- 约束归一为表示 g = 0 左端的表达式数组: vector 取 items, 数组逐项转节点, 单个表达式包成单元素; 方程取 lhs - rhs
-- @param constraints table|string|number 单个约束、数组或 vector 节点
-- @param who string 报错前缀
-- @return table 约束表达式数组
local function normalize_constraints(constraints, who)
    local out = {}
    if type(constraints) == "table" and constraints.k == "vector" then
        for i, it in ipairs(constraints.items) do out[i] = it end
    elseif type(constraints) == "table" and constraints.k == nil then
        for i = 1, #constraints do out[i] = to_node(constraints[i], who) end
    elseif constraints ~= nil then
        out[1] = to_node(constraints, who)
    end
    for i, g in ipairs(out) do
        if g.k == "rel" and g.op == "=" then out[i] = E.sub(g.lhs, g.rhs) end
    end
    return out
end

-- 把候选点组装为 lagrange_candidates(vector(...), ...)
-- @param points table 坐标数组的数组
-- @return table call 节点
local function lagrange_result(points)
    local parts = {}
    for i, coords in ipairs(points) do
        local items = {}
        for j = 1, #coords do items[j] = coords[j] end
        parts[i] = E.vector(items)
    end
    return call_with("lagrange_candidates", parts)
end

-- 拉格朗日乘子候选点: 2 变量 1 约束用 df ∧ dg = 0 消去 lambda 后与约束联立; 1 变量 1 约束取约束实根并筛非奇异点
-- @param objective table|string 目标函数
-- @param constraints table|string 约束(单个 / 数组 / vector, 每项视为 = 0)
-- @param vars string|table 变量表
-- @return table lagrange_candidates(vector(...), ...) 或 unevaluated(...)
function M.lagrange_candidates(objective, constraints, vars)
    local f = to_node(objective, "lagrange_candidates")
    local vlist = vars_list(vars, "lagrange_candidates")
    local n = #vlist
    local clist = normalize_constraints(constraints, "lagrange_candidates")
    if #clist == 0 then error("lagrange_candidates: constraint list cannot be empty", 2) end
    local uneval = function()
        local cparts = {}
        for i, g in ipairs(clist) do cparts[i] = g end
        local args = { f, E.vector(cparts) }
        for i = 1, n do args[2 + i] = vlist[i] end
        return unevaluated("lagrange_candidates", args)
    end
    if n == 0 then error("lagrange_candidates: variable list cannot be empty", 2) end
    if n == 2 and #clist == 1 then
        local g = clist[1]
        local xname, yname = vlist[1].name, vlist[2].name
        local fx = diff_node(f, xname)
        local fy = diff_node(f, yname)
        local gx = diff_node(g, xname)
        local gy = diff_node(g, yname)
        if not (fx and fy and gx and gy) then return uneval() end
        local eq1 = E.sub(E.mul(fx, gy), E.mul(fy, gx))
        local pts = linear_solve_points({ eq1, g }, vlist)
        if pts == nil then pts = solve_system_2({ eq1, g }, vlist) end
        if pts == nil then return uneval() end
        local out = {}
        for _, coords in ipairs(pts) do
            local map = { [xname] = coords[1], [yname] = coords[2] }
            local gv = subs_node(g, map)
            local gvn = gv and finite_numval(gv)
            local gxv = subs_node(gx, map)
            local gxv_n = gxv and finite_numval(gxv)
            local gyv = subs_node(gy, map)
            local gyv_n = gyv and finite_numval(gyv)
            local fxv = subs_node(fx, map)
            local fxv_n = fxv and finite_numval(fxv)
            local fyv = subs_node(fy, map)
            local fyv_n = fyv and finite_numval(fyv)
            -- 约束须真正满足(g ≈ 0); 约束梯度为零的奇异点上还要求目标梯度同时为零
            local admissible = true
            if gvn == nil or math.abs(gvn) > 1e-6 then admissible = false end
            if admissible then
                local gnorm_zero = (gxv_n ~= nil and gyv_n ~= nil and math.abs(gxv_n) < 1e-9 and math.abs(gyv_n) < 1e-9)
                if gnorm_zero then
                    if fxv_n == nil or fyv_n == nil or math.abs(fxv_n) > 1e-9 or math.abs(fyv_n) > 1e-9 then
                        admissible = false
                    end
                end
            end
            if admissible then
                local fv = subs_node(f, map)
                if fv == nil or is_inf_node(fv) or is_undefined_node(fv) then admissible = false end
            end
            if admissible then out[#out + 1] = coords end
        end
        return lagrange_result(out)
    end
    if n == 1 and #clist == 1 then
        local vn = vlist[1].name
        local g = clist[1]
        local roots = solve_roots_any(g, vn, "real")
        if type(roots) ~= "table" then return uneval() end
        local f1 = diff_node(f, vn)
        local g1 = diff_node(g, vn)
        local out = {}
        for _, r in ipairs(dedupe_nodes(roots, 1e-9)) do
            local map = { [vn] = r }
            local g1n = (g1 and finite_numval(subs_node(g1, map) or ZERO)) or nil
            local f1n = (f1 and finite_numval(subs_node(f1, map) or ZERO)) or nil
            local gv = subs_node(g, map)
            local gvn = gv and finite_numval(gv)
            local ok = false
            if gvn ~= nil and math.abs(gvn) <= 1e-6 then
                if g1n ~= nil and math.abs(g1n) > 1e-9 then ok = true
                elseif f1n ~= nil and math.abs(f1n) <= 1e-9 then ok = true end
            end
            if ok then out[#out + 1] = { r } end
        end
        return lagrange_result(out)
    end
    return uneval()
end

return M
