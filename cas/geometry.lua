-- cas.geometry: 向量代数、解析几何、微分几何与曲面
--
-- 约定
--   * 向量用 vector(...) 节点表示（也接受 Lua 数组作为输入）。
--   * 线/平面表示与参考 CLI 的 line_plane 约定对齐:
--       输入 LINE  = matrix(2,3, point_x,point_y,point_z, dir_x,dir_y,dir_z)
--                    （也接受 call("line", point_vector, direction_vector)）
--       输入 PLANE = vector(nx, ny, nz, constant)   （平面 n·x = constant）
--                    （也接受 call("plane", normal_vector, constant)）
--       输出: line_from_points  -> call("line", point_vector, direction_vector)
--             plane_from_points / tangent_plane -> call("plane", normal_vector, constant)
--   * 其余运算返回标量节点或 vector(...) 节点。
--
-- 导出（AST 节点；vars 为变量名/符号的数组或 vector 节点；order 为整数）:
--   dot(a, b)                         -> 标量    a·b（两向量同维）
--   cross(a, b)                       -> vector  三维叉积 a×b
--   project(a, b)                     -> vector  a 在 b 上的向量投影 (a·b)/(b·b) * b
--   scalar_project(a, b)              -> 标量    a 在 b 上的标量投影 (a·b)/|b|
--   mixed(a, b, c)                    -> 标量    混合积 a·(b×c)
--   angle(a, b)                       -> 标量    acos( (a·b)/(|a||b|) ) ∈ [0,pi]
--   line_from_points(p, q)            -> line    过 p、q 的直线
--   plane_from_points(p, q, r)        -> plane   过三点平面
--   line_plane_intersection(line, plane) -> vector 直线与平面交点（平行时报错）
--   point_plane_distance(point, plane) -> 标量   |n·p - c| / |n|
--   skew_lines_distance(l1, l2)       -> 标量    |(q-p)·(d1×d2)| / |d1×d2|（平行时报错）
--   dihedral_angle(plane1, plane2)    -> 标量    两平面锐二面角 acos(|n1·n2|/(|n1||n2|))
--   lie_derivative(expr, field, vars, order) -> 节点
--        沿向量场 field 的 Lie 导数 L_F^order(expr)，order 默认 1（0 返回 expr）
--   exterior_derivative(coeffs, vars, order) -> vector
--        order 次外微分的系数向量（order 默认 0）；按变量字典序的递增组合排列
--   surface_normal(expr, point, vars) -> vector  曲面 F=expr 在 point 处的单位法向 ∇F/|∇F|
--   tangent_plane(expr, point, vars)  -> plane    切平面: 法向 ∇F(point)，常数 = ∇F·point
--
-- 注: 参数校验失败统一抛出带 "geometry.<函数名>" 前缀的错误。

local E = require("cas.expr")
local Nd = require("cas.node")
local N = require("cas.numbers")
local R = N.R
local S = require("cas.simplify")
local D = require("cas.diff")

local M = {}

------------------------------------------------------------------------------
-- 常量
------------------------------------------------------------------------------
local ZERO = E.num(0)
local ONE = E.num(1)

------------------------------------------------------------------------------
-- 工具
------------------------------------------------------------------------------

-- 判断是否为 AST 节点（带字符串字段 k 的表）（任意 -> boolean）
local function is_node(x)
    return type(x) == "table" and type(x.k) == "string"
end

-- 把字符串/数字/节点统一转成 AST 节点，无法识别时报错（string|number|node, 调用方名 -> 节点）
local function coerce(e, who)
    if type(e) == "string" then return E.parse(e) end
    if type(e) == "number" then return E.num(e) end
    if is_node(e) then return e end
    error("geometry." .. (who or "?") .. ": expected an expression node/string/number", 3)
end

-- 节点是否字面上等于 0（只看 num/float，nil 视为非零）（节点|nil -> boolean）
local function is_zero(e)
    if e == nil then return false end
    if e.k == "num" then return R.is_zero(e.r) end
    if e.k == "float" then return e.v == 0 end
    return false
end

-- 取整数参数，nil 时返回默认值（integer|node|nil, 调用方名, 默认值 -> integer）
local function int_arg(n, who, default)
    if n == nil then return default end
    if type(n) == "number" then
        local iv = math.tointeger(n)
        if iv then return iv end
        error("geometry." .. who .. ": expected an integer", 3)
    end
    n = coerce(n, who)
    if n.k == "num" and R.is_int(n.r) then
        local iv = N.I.to_int(R.num(n.r))
        if iv then return iv end
    end
    error("geometry." .. who .. ": expected an integer", 3)
end

-- 取变量名：符号节点取其名字，字符串原样返回，其余报错（节点|字符串 -> string）
local function varname(v, who)
    if type(v) == "string" then return v end
    if is_node(v) and v.k == "sym" then return v.name end
    error("geometry." .. (who or "?") .. ": variable must be a symbol or string", 3)
end

-- 取向量分量（vector 节点或 Lua 数组）
-- @param x   节点|table 向量节点或 Lua 数组
-- @param who string 调用方名称，用于报错
-- @param dim integer|nil 要求的维数，nil 表示不限定
-- @return table 分量节点数组（1-based）
local function entries_of(x, who, dim)
    local list
    if is_node(x) then
        if x.k ~= "vector" then
            error("geometry." .. (who or "?") .. ": expected a vector", 3)
        end
        list = {}
        for i = 1, #x.items do list[i] = x.items[i] end
    elseif type(x) == "table" then
        list = {}
        for i = 1, #x do list[i] = coerce(x[i], who) end
    else
        error("geometry." .. (who or "?") .. ": expected a vector", 3)
    end
    if #list == 0 then
        error("geometry." .. (who or "?") .. ": vector must not be empty", 3)
    end
    if dim and #list ~= dim then
        error("geometry." .. (who or "?") .. ": expected a " .. dim .. "-component vector, got " .. #list, 3)
    end
    return list
end

-- 校验两个分量数组维数相同，否则报错（数组, 数组, 调用方名 -> 无）
local function same_dim(a, b, who)
    if #a ~= #b then
        error("geometry." .. who .. ": vector dimensions differ (" .. #a .. " vs " .. #b .. ")", 3)
    end
end

-- acos 常见精确角表：{ 余弦值, 圆周率倍数 r }，命中时 acos(x) = r*pi
local ACOS_SPECIAL = {
    { 1, 0 }, { 0.86602540378443864676, 1 / 6 }, { 0.70710678118654752440, 1 / 4 },
    { 0.5, 1 / 3 }, { 0, 1 / 2 }, { -0.5, 2 / 3 }, { -0.70710678118654752440, 3 / 4 },
    { -0.86602540378443864676, 5 / 6 }, { -1, 1 },
}

-- 构造 acos(x)：参数为常数且命中特殊角时返回 pi 的精确有理倍数，否则保留 acos 调用（节点 -> 节点）
local function acos_node(x)
    local syms = E.free_symbols(x)
    if syms == nil or next(syms) == nil then
        local ok, v = pcall(E.to_number, x)
        if ok then
            for i = 1, #ACOS_SPECIAL do
                if math.abs(v - ACOS_SPECIAL[i][1]) < 1e-13 then
                    local r = ACOS_SPECIAL[i][2]
                    if r == 0 then return ZERO end
                    if r == 1 then return E.sym("pi") end
                    return E.mul(E.num(N.R.rat(math.floor(r * 12), 12)), E.sym("pi"))
                end
            end
        end
    end
    return E.call("acos", x)
end

-- 分量数组点积 Σ a[i]*b[i]（两等长节点数组 -> 节点）
local function dot_entries(a, b)
    local terms = {}
    for i = 1, #a do
        terms[i] = E.mul(a[i], b[i])
    end
    return E.add(terms)
end

-- 三分量叉积 a×b（两长度为 3 的节点数组 -> 节点数组）
local function cross_entries(a, b)
    return {
        E.sub(E.mul(a[2], b[3]), E.mul(a[3], b[2])),
        E.sub(E.mul(a[3], b[1]), E.mul(a[1], b[3])),
        E.sub(E.mul(a[1], b[2]), E.mul(a[2], b[1])),
    }
end

-- 分量是否全为零（节点数组 -> boolean）
local function all_zero(list)
    for i = 1, #list do
        if not is_zero(list[i]) then return false end
    end
    return true
end

-- 解析直线表示：matrix(2,3, 点..., 方向...) / call("line", 点, 方向) / vector(6 项)
-- @param x   节点 直线表示
-- @param who string 调用方名称
-- @return table 点坐标数组（3 个节点）
-- @return table 方向数组（3 个节点）
local function as_line(x, who)
    if is_node(x) then
        if x.k == "matrix" then
            if x.rows == 2 and x.cols == 3 and #x.items == 6 then
                return { x.items[1], x.items[2], x.items[3] },
                       { x.items[4], x.items[5], x.items[6] }
            end
            error("geometry." .. who .. ": line matrix must be 2 by 3", 3)
        elseif x.k == "call" and x.name == "line" then
            if #x.args ~= 2 then
                error("geometry." .. who .. ": line(...) expects point and direction", 3)
            end
            local p = entries_of(x.args[1], who, 3)
            local d = entries_of(x.args[2], who, 3)
            return p, d
        elseif x.k == "vector" and #x.items == 6 then
            return { x.items[1], x.items[2], x.items[3] },
                   { x.items[4], x.items[5], x.items[6] }
        end
    end
    error("geometry." .. who .. ": expected line as matrix(2,3,point...,direction...) or line(point,direction)", 3)
end

-- 解析平面表示：vector(nx,ny,nz,常数) / call("plane", 法向, 常数) / call("plane", nx,ny,nz,常数)
-- @param x   节点 平面表示
-- @param who string 调用方名称
-- @return table 法向量分量数组（3 个节点）
-- @return 节点 常数项 c（平面方程 n·x = c）
local function as_plane(x, who)
    if is_node(x) then
        if x.k == "vector" and #x.items == 4 then
            local it = x.items
            return { it[1], it[2], it[3] }, it[4]
        elseif x.k == "call" and x.name == "plane" then
            if #x.args == 2 then
                local n = entries_of(x.args[1], who, 3)
                return n, coerce(x.args[2], who)
            elseif #x.args == 4 then
                return { coerce(x.args[1], who), coerce(x.args[2], who), coerce(x.args[3], who) },
                       coerce(x.args[4], who)
            end
        end
    end
    error("geometry." .. who .. ": expected plane as vector(nx,ny,nz,constant) or plane(normal,constant)", 3)
end

-- 由点与方向数组组装 call("line", vector(p), vector(d))（两节点数组 -> 节点）
local function make_line(p, d)
    return E.call("line", E.vector(p), E.vector(d))
end

-- 由法向数组与常数组装 call("plane", vector(n), c)（节点数组, 节点 -> 节点）
local function make_plane(n, c)
    return E.call("plane", E.vector(n), c)
end

-- 变量列表规范化：接受 vector 节点/符号/字符串/Lua 列表，检查非空、无重复、个数符合要求
-- @param vars 节点|table|string 变量列表或其表示
-- @param who  string 调用方名称
-- @param required_count integer|nil 要求的变量个数，nil 表示不限制
-- @return table 变量名字符串数组
local function normalize_vars(vars, who, required_count)
    local raw
    if is_node(vars) then
        if vars.k == "vector" then raw = vars.items
        elseif vars.k == "sym" then raw = { vars }
        else error("geometry." .. who .. ": variables must be a vector/list of symbols", 3) end
    elseif type(vars) == "string" then
        raw = { vars }
    elseif type(vars) == "table" then
        raw = vars
    else
        error("geometry." .. who .. ": variables must be a vector/list of symbols", 3)
    end
    local names = {}
    for i = 1, #raw do
        names[i] = varname(raw[i], who)
    end
    if #names == 0 then error("geometry." .. who .. ": variable list must not be empty", 3) end
    if required_count and #names ~= required_count then
        error("geometry." .. who .. ": expected " .. required_count .. " variables, got " .. #names, 3)
    end
    -- 变量重名会让偏导与排列组合的语义含混，直接拒绝
    local seen = {}
    for i = 1, #names do
        if seen[names[i]] then
            error("geometry." .. who .. ": duplicate variable '" .. names[i] .. "'", 3)
        end
        seen[names[i]] = true
    end
    return names
end

------------------------------------------------------------------------------
-- 向量代数
------------------------------------------------------------------------------

-- 向量点积 a·b
-- @param a,b 节点|table 同维向量
-- @return 节点 标量点积（已化简）；维数不同时报错
function M.dot(a, b)
    local va = entries_of(a, "dot")
    local vb = entries_of(b, "dot")
    same_dim(va, vb, "dot")
    return E.simplify(dot_entries(va, vb))
end

-- 三维叉积 a×b
-- @param a,b 节点|table 三维向量
-- @return vector 节点 叉积向量
function M.cross(a, b)
    local va = entries_of(a, "cross", 3)
    local vb = entries_of(b, "cross", 3)
    local c = cross_entries(va, vb)
    return E.vector({ E.simplify(c[1]), E.simplify(c[2]), E.simplify(c[3]) })
end

-- a 在 b 上的向量投影 (a·b)/(b·b) * b
-- @param a,b 节点|table 同维向量
-- @return vector 节点 投影向量；b 为零向量时返回零向量
function M.project(a, b)
    local va = entries_of(a, "project")
    local vb = entries_of(b, "project")
    same_dim(va, vb, "project")
    local bb = E.simplify(dot_entries(vb, vb))
    if is_zero(bb) or all_zero(vb) then
        -- 显式零向量直接给零投影；只是化简成 0 但结构非零（如参数）才报错
        if all_zero(vb) then
            local zeros = {}
            for i = 1, #va do zeros[i] = ZERO end
            return E.vector(zeros)
        end
        error("geometry.project: direction vector has zero length", 2)
    end
    local coeff = E.div(dot_entries(va, vb), bb)
    local res = {}
    for i = 1, #va do res[i] = E.mul(coeff, vb[i]) end
    return E.vector(res)
end

-- a 在 b 上的标量投影 (a·b)/|b|
-- @param a,b 节点|table 同维向量
-- @return 节点 标量投影；b 为零向量时报错
function M.scalar_project(a, b)
    local va = entries_of(a, "scalar_project")
    local vb = entries_of(b, "scalar_project")
    same_dim(va, vb, "scalar_project")
    local bb = E.simplify(dot_entries(vb, vb))
    if is_zero(bb) or all_zero(vb) then
        error("geometry.scalar_project: direction vector has zero length", 2)
    end
    return E.simplify(E.div(dot_entries(va, vb), E.sqrt(bb)))
end

-- 混合积 a·(b×c)
-- @param a,b,c 节点|table 三维向量
-- @return 节点 标量混合积
function M.mixed(a, b, c)
    local va = entries_of(a, "mixed", 3)
    local vb = entries_of(b, "mixed", 3)
    local vc = entries_of(c, "mixed", 3)
    local bc = cross_entries(vb, vc)
    return E.simplify(dot_entries(va, bc))
end

-- 两向量夹角 acos( (a·b)/(|a||b|) ) ∈ [0, pi]
-- @param a,b 节点|table 同维向量
-- @return 节点 夹角（特殊角给出 pi 的有理倍数）；含零向量时报错
function M.angle(a, b)
    local va = entries_of(a, "angle")
    local vb = entries_of(b, "angle")
    same_dim(va, vb, "angle")
    local aa = dot_entries(va, va)
    local bb = dot_entries(vb, vb)
    local den = E.sqrt(E.mul(aa, bb))
    if is_zero(den) or all_zero(va) or all_zero(vb) then
        error("geometry.angle: angle is undefined for a zero vector", 2)
    end
    local cosv = E.div(dot_entries(va, vb), den)
    return acos_node(cosv)
end

------------------------------------------------------------------------------
-- 解析几何
------------------------------------------------------------------------------

-- 过两点 p、q 的直线，方向取 q - p
-- @param p,q 节点|table 三维点
-- @return 节点 call("line", p, q - p)；两点重合时报错
function M.line_from_points(p, q)
    local a = entries_of(p, "line_from_points", 3)
    local b = entries_of(q, "line_from_points", 3)
    local d = {}
    for i = 1, 3 do d[i] = E.sub(b[i], a[i]) end
    if all_zero(d) then
        error("geometry.line_from_points: points must be distinct", 2)
    end
    return make_line(a, d)
end

-- 过三点 p、q、r 的平面，法向取 (q - p) × (r - p)，常数取 n·p
-- @param p,q,r 节点|table 三维点
-- @return 节点 call("plane", n, n·p)；三点共线时报错
function M.plane_from_points(p, q, r)
    local a = entries_of(p, "plane_from_points", 3)
    local b = entries_of(q, "plane_from_points", 3)
    local c = entries_of(r, "plane_from_points", 3)
    local u, v = {}, {}
    for i = 1, 3 do
        u[i] = E.sub(b[i], a[i])
        v[i] = E.sub(c[i], a[i])
    end
    local n = cross_entries(u, v)
    n = { E.simplify(n[1]), E.simplify(n[2]), E.simplify(n[3]) }
    if all_zero(n) then
        error("geometry.plane_from_points: points are collinear", 2)
    end
    local constant = E.simplify(dot_entries(n, a))
    return make_plane(n, constant)
end

-- 直线 p + t*d 与平面 n·x = c 的交点：由 n·(p + t d) = c 解出 t = (c - n·p)/(n·d)
-- @param line  节点 直线（见 as_line）
-- @param plane 节点 平面（见 as_plane）
-- @return vector 节点 交点；直线平行于平面或退化为零向量时报错
function M.line_plane_intersection(line, plane)
    local p, d = as_line(line, "line_plane_intersection")
    local n, c = as_plane(plane, "line_plane_intersection")
    local denom = E.simplify(dot_entries(n, d))
    if is_zero(denom) or all_zero(n) or all_zero(d) then
        error("geometry.line_plane_intersection: line is parallel to the plane (no unique intersection)", 2)
    end
    local t = E.div(E.sub(c, dot_entries(n, p)), denom)
    local res = {}
    for i = 1, 3 do res[i] = E.add(p[i], E.mul(t, d[i])) end
    return E.vector(res)
end

-- 点到平面的距离 |n·p - c| / |n|
-- @param point 节点|table 三维点
-- @param plane 节点 平面（见 as_plane）
-- @return 节点 距离；法向为零时报错
function M.point_plane_distance(point, plane)
    local p = entries_of(point, "point_plane_distance", 3)
    local n, c = as_plane(plane, "point_plane_distance")
    local sq = E.simplify(dot_entries(n, n))
    if is_zero(sq) or all_zero(n) then
        error("geometry.point_plane_distance: plane normal is zero", 2)
    end
    local num = E.call("abs", E.sub(dot_entries(n, p), c))
    return E.simplify(E.div(num, E.sqrt(sq)))
end

-- 两异面直线的公垂线距离 |(q - p)·(d1×d2)| / |d1×d2|
-- @param l1,l2 节点 两条直线（见 as_line）
-- @return 节点 距离；两直线平行（叉积为零）时报错
function M.skew_lines_distance(l1, l2)
    local p, d1 = as_line(l1, "skew_lines_distance")
    local q, d2 = as_line(l2, "skew_lines_distance")
    local n = cross_entries(d1, d2)
    n = { E.simplify(n[1]), E.simplify(n[2]), E.simplify(n[3]) }
    if all_zero(n) then
        error("geometry.skew_lines_distance: lines are parallel (distance is not defined by this formula)", 2)
    end
    local sq = E.simplify(dot_entries(n, n))
    local diff = {}
    for i = 1, 3 do diff[i] = E.sub(q[i], p[i]) end
    local num = E.call("abs", dot_entries(diff, n))
    return E.simplify(E.div(num, E.sqrt(sq)))
end

-- 两平面的锐二面角 acos(|n1·n2|/(|n1||n2|))，取绝对值保证结果为锐角
-- @param plane1,plane2 节点 两个平面（见 as_plane）
-- @return 节点 二面角；法向为零时报错
function M.dihedral_angle(plane1, plane2)
    local a = as_plane(plane1, "dihedral_angle")
    local b = as_plane(plane2, "dihedral_angle")
    local aa = E.simplify(dot_entries(a, a))
    local bb = E.simplify(dot_entries(b, b))
    if is_zero(aa) or is_zero(bb) or all_zero(a) or all_zero(b) then
        error("geometry.dihedral_angle: plane normal is zero", 2)
    end
    local num = E.call("abs", dot_entries(a, b))
    local den = E.sqrt(E.mul(aa, bb))
    return acos_node(E.div(num, den))
end

------------------------------------------------------------------------------
-- 微分几何
------------------------------------------------------------------------------

-- 节点是否为未求值的 diff 调用（节点 -> boolean）
local function is_diff_unevaluated(e)
    return is_node(e) and e.k == "call" and e.name == "diff"
end

-- 沿向量场 F 的 Lie 导数 L_F(expr) = Σ F_i * ∂expr/∂x_i；高阶时对结果迭代应用 L_F
-- @param expr  节点|字符串|数字 被作用的标量表达式
-- @param field 节点|table 向量场分量（须与变量个数一致）
-- @param vars  节点|table|string 坐标变量列表
-- @param order integer|节点|nil 求导阶数，默认 1（0 返回化简后的 expr，上限 10000）
-- @return 节点 Lie 导数；某步偏导无法求值时返回未求值的 lie_derivative 调用
function M.lie_derivative(expr, field, vars, order)
    expr = coerce(expr, "lie_derivative")
    local names = normalize_vars(vars, "lie_derivative")
    local f = entries_of(field, "lie_derivative")
    if #f ~= #names then
        error("geometry.lie_derivative: vector field dimension (" .. #f .. ") must match coordinate count (" .. #names .. ")", 2)
    end
    local ord = int_arg(order, "lie_derivative", 1)
    if ord < 0 then error("geometry.lie_derivative: order must be nonnegative", 2) end
    if ord > 10000 then error("geometry.lie_derivative: order too large", 2) end
    local value = E.simplify(expr)
    for _ = 1, ord do
        local sum = ZERO
        for i = 1, #names do
            local partial = D.diff(value, names[i])
            -- 偏导求值失败说明表达式含 diff 无法处理的函数，保留原调用交给上层
            if is_diff_unevaluated(partial) then
                return E.call("lie_derivative", expr, E.vector(f),
                    E.vector((function()
                        local vs = {}
                        for j = 1, #names do vs[j] = E.sym(names[j]) end
                        return vs
                    end)()), E.num(ord))
            end
            sum = E.add(sum, E.mul(f[i], partial))
        end
        value = E.simplify(sum)
    end
    return value
end

-- 生成 {1..n} 的全部 k 元组合（按字典序升序，每个组合是升序下标数组）（n, k -> 数组的数组）
local function combinations(n, k)
    local res = {}
    if k == 0 then return { {} } end
    if k > n or k < 0 then return res end
    local cur = {}
    -- 回溯：在 cur 的基础上从下标 start 起再选 left 个
    local function rec(start, left)
        if left == 0 then
            local c = {}
            for i = 1, #cur do c[i] = cur[i] end
            res[#res + 1] = c
            return
        end
        for i = start, n - left + 1 do
            cur[#cur + 1] = i
            rec(i + 1, left - 1)
            cur[#cur] = nil
        end
    end
    rec(1, k)
    return res
end

-- 把下标组合拼成哈希键 "i,j,k"（下标数组 -> string）
local function tuple_key(t)
    return table.concat(t, ",")
end

-- 对 k 次微分形式逐个基元求外微分：d(f_I dx_I) = Σ_i (∂f_I/∂x_i) dx_i ∧ dx_I，系数按字典序排列
-- @param coeffs 节点|table 按变量字典序递增组合排列的系数（长度须等于 C(n, k)）
-- @param vars   节点|table|string 坐标变量列表（n 个）
-- @param order  integer|节点|nil 形式次数 k，默认 0（返回梯度系数向量）
-- @return vector 节点 k+1 次外微分的系数向量；偏导无法求值时返回未求值的 exterior_derivative 调用
function M.exterior_derivative(coeffs, vars, order)
    local names = normalize_vars(vars, "exterior_derivative")
    local n = #names
    local raw
    if is_node(coeffs) and coeffs.k == "vector" then
        raw = coeffs.items
    elseif type(coeffs) == "table" and not is_node(coeffs) then
        raw = coeffs
    elseif is_node(coeffs) then
        raw = { coeffs }
    else
        error("geometry.exterior_derivative: coefficients must be a vector/list", 3)
    end
    local cs = {}
    for i = 1, #raw do cs[i] = coerce(raw[i], "exterior_derivative") end
    local degree = int_arg(order, "exterior_derivative", 0)
    if degree < 0 or degree > n then
        error("geometry.exterior_derivative: form degree " .. tostring(degree) ..
            " is outside [0," .. n .. "]", 3)
    end
    local combos_k = combinations(n, degree)
    if #cs ~= #combos_k then
        error("geometry.exterior_derivative: expected " .. #combos_k .. " coefficients for degree " ..
            degree .. " in " .. n .. " variables, got " .. #cs, 3)
    end
    -- 组合 -> 系数下标，便于由输出基元删一个指标反查源系数
    local index = {}
    for i = 1, #combos_k do index[tuple_key(combos_k[i])] = i end

    local combos_out = combinations(n, degree + 1)
    local out = {}
    for ci = 1, #combos_out do
        local tup = combos_out[ci]
        local acc = ZERO
        for pos = 1, #tup do
            -- 去掉第 pos 个指标得到源组合
            local src = {}
            for j = 1, #tup do
                if j ~= pos then src[#src + 1] = tup[j] end
            end
            local src_idx = index[tuple_key(src)]
            local coeff = cs[src_idx]
            local deriv = D.diff(coeff, names[tup[pos]])
            if is_diff_unevaluated(deriv) then
                -- 未求值: 保留外微分调用
                return E.call("exterior_derivative", E.vector(cs),
                    E.vector((function()
                        local vs = {}
                        for j = 1, n do vs[j] = E.sym(names[j]) end
                        return vs
                    end)()), E.num(degree))
            end
            -- 把 dx_{tup[pos]} 移到最前面需要冒泡 pos-1 次，奇数次换位带来负号
            if (pos - 1) % 2 == 0 then
                acc = E.add(acc, deriv)
            else
                acc = E.sub(acc, deriv)
            end
        end
        out[ci] = E.simplify(acc)
    end
    return E.vector(out)
end

------------------------------------------------------------------------------
-- 曲面
------------------------------------------------------------------------------

-- 计算 expr 对前 3 个变量在指定点的梯度
-- @param expr 节点 曲面表达式
-- @param point_entries table 点的 3 个坐标（节点数组）
-- @param names table 3 个变量名
-- @return table|nil 梯度分量数组；任一偏导无法求值时返回 nil
local function gradient_at(expr, point_entries, names)
    local map = {}
    for j = 1, 3 do map[names[j]] = point_entries[j] end
    local g = {}
    for i = 1, 3 do
        local partial = D.diff(expr, names[i])
        if is_diff_unevaluated(partial) then
            return nil
        end
        local val = E.simplify(E.subs(partial, map))
        g[i] = val
    end
    return g
end

-- 曲面 F = expr 在 point 处的单位法向 ∇F/|∇F|
-- @param expr  节点|字符串|数字 曲面表达式
-- @param point 节点|table 三维点
-- @param vars  节点|table|string 3 个变量名
-- @return vector 节点 单位法向；梯度为零时报错，偏导无法求值时返回未求值调用
function M.surface_normal(expr, point, vars)
    expr = coerce(expr, "surface_normal")
    local names = normalize_vars(vars, "surface_normal", 3)
    local p = entries_of(point, "surface_normal", 3)
    local g = gradient_at(expr, p, names)
    if g == nil then
        return E.call("surface_normal", expr, E.vector(p),
            E.vector({ E.sym(names[1]), E.sym(names[2]), E.sym(names[3]) }))
    end
    if all_zero(g) then
        error("geometry.surface_normal: gradient vanishes at the given point", 2)
    end
    local len2 = E.simplify(dot_entries(g, g))
    local len = E.sqrt(len2)
    local res = {}
    for i = 1, 3 do res[i] = E.simplify(E.div(g[i], len)) end
    return E.vector(res)
end

-- 曲面 F = expr 在 point 处的切平面：法向 ∇F(point)，常数 (∇F)点
-- @param expr  节点|字符串|数字 曲面表达式
-- @param point 节点|table 三维点
-- @param vars  节点|table|string 3 个变量名
-- @return 节点 call("plane", ∇F, ∇F·point)；梯度为零时报错，偏导无法求值时返回未求值调用
function M.tangent_plane(expr, point, vars)
    expr = coerce(expr, "tangent_plane")
    local names = normalize_vars(vars, "tangent_plane", 3)
    local p = entries_of(point, "tangent_plane", 3)
    local g = gradient_at(expr, p, names)
    if g == nil then
        return E.call("tangent_plane", expr, E.vector(p),
            E.vector({ E.sym(names[1]), E.sym(names[2]), E.sym(names[3]) }))
    end
    if all_zero(g) then
        error("geometry.tangent_plane: gradient vanishes at the given point", 2)
    end
    local constant = E.simplify(dot_entries(g, p))
    return make_plane(g, constant)
end

return M
