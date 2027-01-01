-- cas.interp: 一维 / 网格插值 (double 精度实现)
-- 用途: 提供一维与规则网格的数值插值，导出 interpolate (一维 linear/lagrange/spline/pchip/akima)
--       与 interpolate_grid (网格 bilinear/bicubic)；全部以 double 求值，输出 float 向量。
--
-- 参考语义: reference/LMCAS-main/src/numeric/interpolation.cpp, include/cas/interpolation.hpp,
--           tests/unit/test_interpolation.cpp, tools/cli_sampling.cpp, tools/cli_help.cpp
--
-- ============================ 导出函数 ============================
-- 1) interpolate(values, nodes, queries, opts) -> 节点 vector(float, float, ...)
--    values : 样本值; nodes : 节点 x; queries : 查询点 x。三者可为:
--             * AST vector 节点 (E.parse("vector(0,1,4)") / E.vector(...))
--             * Lua 数组 {0, 1, "4", E.num(1)/2, ...} (元素: number | 数值字符串 | 表达式节点)
--             * 字符串 "vector(...)" (可被 E.parse 解析为 vector)
--             每个元素必须是有限实数值 (非有限 / 非标量 / 空轴 -> error)。
--    opts.method (必填): "linear" | "lagrange" | "spline" | "pchip" | "akima"
--      * 最少节点数: linear 2, lagrange 1, spline 3, pchip 2, akima 5
--      * 节点顺序: 除 lagrange 外必须严格递增 (否则 error "invalid interpolation node order");
--        lagrange 会先按 x 升序排序 (重复节点 -> 同上 error), 且只有 lagrange 允许外推/任意位置查询。
--      * 非 lagrange 查询点落在 [x1, xn] 之外 -> error "interpolation query outside sampled interval"。
--      * 查询点恰为某节点 (double 精确相等) 时直接返回该节点样本值。
--      * 空查询数组 -> 返回空 vector()。
--    opts.boundary (spline 专用, 默认 "natural"): "natural" | "clamped" | "not_a_knot" | "periodic"
--      * clamped : 另需 opts.derivative_left, opts.derivative_right (有限实数, 端点一阶导数 S'(x1),S'(xn));
--                  缺任一 -> error; 仅用边界条件 (三对角/满秩方程), 不检查与数据一致性。
--      * not_a_knot : n==3 时为过三点的二次多项式; n>3 时 x2 与 x_{n-1} 处三阶导数连续。
--      * periodic : 另需 opts.periodic_tolerance (有限实数 >= 0); 缺省或 <0 -> error;
--                   要求 |values[1] - values[n]| <= periodic_tolerance, 否则 error;
--                   端点值/一阶/二阶导数周期拼接, 查询不环绕 (仍限 [x1, xn])。
--      * 其它 boundary 控件被忽略。
--      * 公式参考 natural: M'' 三对角; clamped 边界 2h1 M1 + h1 M2 = 6(Δ1 - dl);
--        not_a_knot 边界 h2 M1 - (h1+h2) M2 + h1 M3 = 0 (右端对称)。
--    opts.akima_tolerance (akima 专用, 必填, 有限实数 >= 0): 斜率差阈值;
--      当 |s_{i+1}-s_i| + |s_{i-1}-s_{i-2}| <= tol 时导数取相邻斜率均值 (均方斜率规则),
--      tol=0 时仅精确为 0 触发均值规则; 缺失或 <0 -> error。
--    opts.precision (可选, 整数, 默认 15): 1..15 时输出按该有效位数舍入; >15 时保留 double 全精度。
--    返回: 与 queries 等长的 vector 节点, 元素为 E.float(double)。
--    错误 (Lua error): 未知 method/boundary, 样本/查询个数不符, 节点数不足, 节点重复/非递增,
--      查询越界 (Domain), 周期端点值超差, 缺失/非法控件, 非有限输入。
--
-- 2) interpolate_grid(matrix, x_nodes, y_nodes, query_x, query_y, opts) -> 节点 vector(float, ...)
--    matrix : 样本矩阵, AST matrix 节点 (E.parse("matrix(nx,ny,...)")) 或字符串;
--             必须为 nx 行 × ny 列, 行主序 items[(i-1)*ny + j] 对应 (x_nodes[i], y_nodes[j]);
--             维度与 x_nodes/y_nodes 长度不符 -> error "grid sample dimensions differ"。
--    x_nodes, y_nodes : 轴节点 (vector 节点 / Lua 数组 / 字符串), 必须严格递增且 >= 2 个 (bilinear)
--                       或 >= 4 个 (bicubic), 否则 error。
--    query_x, query_y : 等长查询向量; 长度不同 -> error "grid query counts differ";
--                       查询点超出 [x1,xn] 或 [y1,yn] -> error "grid query outside sampled interval"。
--    opts.method (必填): "bilinear" | "bicubic"
--      * bilinear: 分段双线性 (每轴 2 节点); 节点格点处精确返回矩阵元素。
--      * bicubic : 张量积 4 点三次 Lagrange; 每轴取包含查询区间的连续 4 个节点:
--                  区间 [x_i, x_{i+1}] (0 基) 对应起始下标 start = clamp(i-1, 0, n-4);
--                  查询恰为节点时直接返回该 (i,j) 元素; 可精确重现双三次多项式。
--    opts.precision : 同 interpolate。
--    空查询数组 -> 返回空 vector()。
--
-- 已知限制: 全程 double (~15-16 位有效数字), 无任意精度 Decimal; precision>15 不会增加精度。
-- 临时数值: 各方法直接以 double 求值 (Lagrange 用重心公式, 样条解稠密线性方程)。

local E = require("cas.expr")
local R = require("cas.numbers").R
local numeric = require("cas.numeric")

local M = {}

------------------------------------------------------------------------------
-- 常量与输入解析 (内部辅助)
------------------------------------------------------------------------------

local HUGE = math.huge

-- 判断是否为 AST 节点表（以字符串字段 k 标识种类）（x -> boolean）
local function is_node(x)
    return type(x) == "table" and type(x.k) == "string"
end

-- 把单个标量条目转换为有限的 double；非法或非有限值直接报错
-- @param v 待转换的标量条目（number / 数值字符串 / AST 数值节点）
-- @param who 错误信息前缀，用于定位输入来源
-- @return number 有限的 double 值
local function scalar_value(v, who)
    local val
    local tp = type(v)
    if tp == "number" then
        val = v
    elseif tp == "string" then
        local ok, node = pcall(E.parse, v)
        if not ok then error(who .. ": invalid numeric entry '" .. v .. "'", 3) end
        return scalar_value(node, who)
    elseif tp == "table" and is_node(v) then
        if v.k == "num" then
            val = R.to_number(v.r)
        elseif v.k == "float" then
            val = v.v
        elseif v.k == "sym" and (v.name == "pi" or v.name == "e" or v.name == "phi") then
            local ok, z = pcall(numeric.evaluate_number, v)
            if ok and type(z) == "number" then val = z end
        else
            local ok, z = pcall(numeric.evaluate_number, v)
            if ok and type(z) == "number" then val = z end
        end
    end
    if type(val) ~= "number" then
        error(who .. ": entries must be finite real numeric scalars", 3)
    end
    if val ~= val or val == HUGE or val == -HUGE then
        error(who .. ": entries must be finite real numeric scalars", 3)
    end
    return val
end

-- 读取向量输入并逐个转成 double 数组；接受 vector 节点、Lua 数组或 vector 表达式字符串
-- @param vec vector 节点 / Lua 数组 / 表达式字符串
-- @param who 错误信息前缀
-- @param allow_empty 是否允许空向量（true 时返回空数组）
-- @return table double 数组（下标从 1 开始）
local function read_vector(vec, who, allow_empty)
    local items
    if type(vec) == "string" then
        local ok, node = pcall(E.parse, vec)
        if not ok then error(who .. ": expected a vector, got invalid expression string", 3) end
        vec = node
    end
    if type(vec) == "table" and vec.k == "vector" then
        items = vec.items
    elseif type(vec) == "table" and vec.k == "matrix" then
        error(who .. ": expected a vector, got matrix", 3)
    elseif type(vec) == "table" and vec.k == nil then
        items = vec
    else
        error(who .. ": expected a vector node, Lua array, or vector string", 3)
    end
    if not items or #items == 0 and not allow_empty then
        error(who .. ": empty interpolation axis", 3)
    end
    local out = {}
    for i = 1, #items do out[i] = scalar_value(items[i], who) end
    return out
end

-- 读取矩阵输入：校验 matrix 节点结构，并按行主序展开为 double 数组
-- @param m matrix 节点或 matrix 表达式字符串
-- @param who 错误信息前缀
-- @return number 行数 rows
-- @return number 列数 cols
-- @return table 行主序展开的 double 数组，长度 rows * cols
local function read_matrix(m, who)
    if type(m) == "string" then
        local ok, node = pcall(E.parse, m)
        if not ok then error(who .. ": expected a matrix, got invalid expression string", 3) end
        m = node
    end
    if type(m) ~= "table" or m.k ~= "matrix" then
        error(who .. ": expected a matrix node", 3)
    end
    local rows, cols = m.rows, m.cols
    local items = m.items
    if type(rows) ~= "number" or type(cols) ~= "number" or not items or #items ~= rows * cols then
        error(who .. ": malformed matrix", 3)
    end
    local flat = {}
    for i = 1, #items do flat[i] = scalar_value(items[i], who) end
    return rows, cols, flat
end

-- 读取可选的标量选项：缺省返回 nil，否则按标量规则转换
-- @param opts 选项表
-- @param name 选项键名
-- @param who 错误信息前缀
-- @return number|nil 选项值；未提供时为 nil
local function opt_scalar(opts, name, who)
    local v = opts[name]
    if v == nil then return nil end
    return scalar_value(v, who .. " " .. name)
end

-- 解析输出精度选项：默认 15，必须是大于等于 1 的整数
-- @param opts 选项表
-- @param who 错误信息前缀
-- @return number 有效位数（整数；大于 15 表示保留 double 全精度）
local function get_precision(opts, who)
    local p = opts.precision
    if p == nil then return 15 end
    if type(p) == "string" then p = tonumber(p) end
    if is_node(p) then p = scalar_value(p, who .. " precision") end
    if type(p) ~= "number" or p ~= math.floor(p) or p < 1 then
        error(who .. ": precision must be a positive integer", 3)
    end
    return p
end

-- 按有效位数舍入 double；prec 大于 15 或值为非有限数 / 0 时原样返回
-- @param v number 待舍入值
-- @param prec number 有效位数（1..15 时生效）
-- @return number 舍入后的值
local function round_sig(v, prec)
    -- 精度大于 15 表示不按有效位舍入，直接输出 double 全精度
    if prec > 15 then return v end
    if v ~= v or v == HUGE or v == -HUGE or v == 0 then return v end
    -- 借 string.format 的 %g 做十进制有效位舍入，再转回 number
    local r = tonumber(string.format("%." .. prec .. "g", v))
    if r == nil then return v end
    -- 把 -0.0 统一成 0.0，避免输出出现负零
    if r == 0 then return 0.0 end
    return r
end

-- 将 double 结果数组按精度舍入，并封装为 float 类型的 vector 节点
-- @param values table double 数组
-- @param prec number 有效位数
-- @return table E.vector 节点，元素为 E.float
local function make_output(values, prec)
    local out = {}
    for i = 1, #values do out[i] = E.float(round_sig(values[i], prec)) end
    return E.vector(out)
end

------------------------------------------------------------------------------
-- 一维辅助: 区间定位与 Hermite 求值
------------------------------------------------------------------------------

-- 在严格递增节点 x[1..n] 上二分定位查询区间
-- @param x table 节点数组（严格递增）
-- @param n number 节点个数
-- @param q number 查询点（假设落在 [x[1], x[n]] 内）
-- @return number 未命中时返回区间下标 i 满足 x[i] < q < x[i+1]；q 恰为某节点时返回 -i 表示精确命中
local function locate(x, n, q)
    local lo, hi = 1, n
    while lo <= hi do
        local mid = (lo + hi) // 2
        if q == x[mid] then return -mid end
        if q < x[mid] then hi = mid - 1 else lo = mid + 1 end
    end
    -- 未命中: lo = 第一个 > q 的下标, 区间为 lo-1 .. lo
    local i = lo - 1
    if i < 1 then i = 1 end
    if i > n - 1 then i = n - 1 end
    return i
end

-- 用三次 Hermite 基函数在区间内求值
-- @param y0 number 左端点函数值
-- @param y1 number 右端点函数值
-- @param m0 number 左端点一阶导数
-- @param m1 number 右端点一阶导数
-- @param h number 区间长度
-- @param t number 归一化位置，取值 (q - x0) / h
-- @return number 插值结果
local function hermite_eval(y0, y1, m0, m1, h, t)
    local t2 = t * t
    local t3 = t2 * t
    -- 四个三次 Hermite 基函数: h00、h10、h01、h11
    local h00 = 2 * t3 - 3 * t2 + 1
    local h10 = t3 - 2 * t2 + t
    local h01 = -2 * t3 + 3 * t2
    local h11 = t3 - t2
    return h00 * y0 + h10 * h * m0 + h01 * y1 + h11 * h * m1
end

------------------------------------------------------------------------------
-- 各方法: 准备 (返回一组导数/系数) 与求值
------------------------------------------------------------------------------

-- 分段线性插值求值：命中节点直接返回样本值，否则在所在区间线性插值
-- @param x table 节点数组（严格递增）
-- @param y table 样本值数组
-- @param n number 节点个数
-- @param q number 查询点
-- @return number 插值结果
local function eval_linear(x, y, n, q)
    local i = locate(x, n, q)
    if i < 0 then return y[-i] end
    local x0, x1 = x[i], x[i + 1]
    local t = (q - x0) / (x1 - x0)
    return y[i] + t * (y[i + 1] - y[i])
end

-- 计算 Lagrange 重心插值的权重 w_i = 1 / prod_{j ~= i} (x_i - x_j)
-- @param x table 节点数组（各节点互异）
-- @param n number 节点个数
-- @return table 重心权重数组，长度 n
local function lagrange_weights(x, n)
    local w = {}
    for i = 1, n do
        local p = 1.0
        for j = 1, n do
            if j ~= i then p = p * (x[i] - x[j]) end
        end
        -- 连乘为 0 说明存在重复节点，重心权重会发散，直接报错
        if p == 0 then
            error("interpolate: Lagrange nodes must be distinct", 3)
        end
        w[i] = 1.0 / p
    end
    return w
end

-- 用重心 Lagrange 公式求值，允许外推与任意位置查询
-- @param x table 节点数组（已排序且互异）
-- @param y table 样本值数组
-- @param w table 重心权重（lagrange_weights 的结果）
-- @param n number 节点个数
-- @param q number 查询点
-- @return number 插值结果
local function eval_lagrange(x, y, w, n, q)
    -- 查询点恰为节点时直接返回样本值，也避免下面 1/(q - x_i) 除零
    for i = 1, n do
        if q == x[i] then return y[i] end
    end
    -- 单节点时插值函数退化为常值函数
    if n == 1 then return y[1] end
    -- 重心形式：分子 sum w_i y_i/(q-x_i)，分母 sum w_i/(q-x_i)，公共因子已约去
    local num, den = 0.0, 0.0
    for i = 1, n do
        local c = w[i] / (q - x[i])
        num = num + c * y[i]
        den = den + c
    end
    return num / den
end

-- 用部分主元 Gaussian 消元解稠密线性方程 A x = b；会就地改写 A、b
-- @param A table n x n 系数矩阵（行数组），调用后被消元结果覆盖
-- @param b table 右端向量，长度 n，调用后被消元结果覆盖
-- @param n number 方程阶数
-- @param who 错误信息前缀
-- @return table 解向量，长度 n
local function solve_dense(A, b, n, who)
    for col = 1, n do
        local piv, pv = col, math.abs(A[col][col])
        -- 在当前列下方找绝对值最大的主元，部分主元可抑制消元误差放大
        for r = col + 1, n do
            local v = math.abs(A[r][col])
            if v > pv then piv, pv = r, v end
        end
        -- 主元为 0（或 NaN，用 pv ~= pv 判断）视为奇异
        if pv == 0 or pv ~= pv then
            error(who .. ": singular interpolation system", 3)
        end
        if piv ~= col then
            A[col], A[piv] = A[piv], A[col]
            b[col], b[piv] = b[piv], b[col]
        end
        -- 消元：用主元行消去下方各行当前列，右端项同步更新
        for r = col + 1, n do
            local f = A[r][col] / A[col][col]
            if f ~= 0 then
                for c = col, n do A[r][c] = A[r][c] - f * A[col][c] end
                b[r] = b[r] - f * b[col]
            end
        end
    end
    -- 回代：从最后一行往上依次解出 x[i]
    local xsol = {}
    for i = n, 1, -1 do
        local s = b[i]
        for c = i + 1, n do s = s - A[i][c] * xsol[c] end
        xsol[i] = s / A[i][i]
    end
    return xsol
end

-- 解三次样条的二阶导数 M[1..n]；boundary 支持 natural / clamped / not_a_knot / periodic
-- @param x table 节点数组（严格递增，n >= 3）
-- @param y table 样本值数组
-- @param n number 节点个数
-- @param boundary string 边界条件名称
-- @param dl number|nil clamped 左端点一阶导数（其它边界忽略）
-- @param dr number|nil clamped 右端点一阶导数（其它边界忽略）
-- @param who 错误信息前缀
-- @return table 二阶导数数组 M，长度 n；periodic 时 M[n] = M[1]
local function spline_second_derivs(x, y, n, boundary, dl, dr, who)
    local h, delta = {}, {}
    for i = 1, n - 1 do
        h[i] = x[i + 1] - x[i]
        delta[i] = (y[i + 1] - y[i]) / h[i]
    end
    -- n == 3 的 not_a_knot 退化为过三点的二次多项式: 二阶导数为常数，
    -- 取 M = 2 * (delta[2] - delta[1]) / (x[3] - x[1])，即二阶差商的两倍
    if boundary == "not_a_knot" and n == 3 then
        local d = (delta[2] - delta[1]) / (x[3] - x[1])
        local m = 2 * d
        return { m, m, m }
    end
    -- 其余边界条件统一组装 n 阶稠密方程 A M = b，再整体求解
    local A, b = {}, {}
    for i = 1, n do
        A[i] = {}
        for j = 1, n do A[i][j] = 0.0 end
        b[i] = 0.0
    end
    if boundary == "periodic" then
        -- 未知量只取 M[1..n-1] 共 k = n-1 个，并令 M[n] = M[1]
        local k = n - 1
        for i = 1, k do
            A[i] = {}
            for j = 1, k do A[i][j] = 0.0 end
        end
        for i = 2, n - 1 do
            A[i][i - 1] = h[i - 1]
            A[i][i] = 2 * (h[i - 1] + h[i])
            if i + 1 <= k then A[i][i + 1] = h[i] else A[i][1] = A[i][1] + h[i] end
            b[i] = 6 * (delta[i] - delta[i - 1])
        end
        -- 一阶导数端点连续: S'(x_n-) = S'(x_1+)
        -- delta[n-1] + h[n-1]*(M[n-1] + 2 M[n])/6 = delta[1] - h[1]*(2 M[1] + M[2])/6
        -- => h[1]*2 M1 + h[1] M2 + h[n-1] M[n-1] + 2 h[n-1] M1 = 6(delta[1]-delta[n-1])
        A[1][1] = 2 * h[1] + 2 * h[n - 1]
        if k >= 2 then A[1][2] = A[1][2] + h[1] end
        if n - 1 <= k then A[1][n - 1] = A[1][n - 1] + h[n - 1] end
        b[1] = 6 * (delta[1] - delta[n - 1])
        local sol = solve_dense(A, b, k, who)
        local Mv = {}
        for i = 1, k do Mv[i] = sol[i] end
        Mv[n] = sol[1]
        return Mv
    end
    -- 内部节点 i = 2..n-1 的连续性方程: h[i-1] M[i-1] + 2(h[i-1]+h[i]) M[i] + h[i] M[i+1] = 6(delta[i]-delta[i-1])
    for i = 2, n - 1 do
        A[i][i - 1] = h[i - 1]
        A[i][i] = 2 * (h[i - 1] + h[i])
        A[i][i + 1] = h[i]
        b[i] = 6 * (delta[i] - delta[i - 1])
    end
    -- 首尾两行按 boundary 填入端点关系式，内部行保持上面的三弯矩方程
    if boundary == "natural" then
        -- natural: 端点二阶导数为 0（弯矩为零）
        A[1][1] = 1.0; b[1] = 0.0
        A[n][n] = 1.0; b[n] = 0.0
    elseif boundary == "clamped" then
        -- clamped: 2 h1 M1 + h1 M2 = 6(delta1 - dl)，右端对称
        A[1][1] = 2 * h[1]; A[1][2] = h[1]; b[1] = 6 * (delta[1] - dl)
        A[n][n - 1] = h[n - 1]; A[n][n] = 2 * h[n - 1]; b[n] = 6 * (dr - delta[n - 1])
    elseif boundary == "not_a_knot" then
        -- h2 M1 - (h1+h2) M2 + h1 M3 = 0
        A[1][1] = h[2]; A[1][2] = -(h[1] + h[2]); A[1][3] = h[1]; b[1] = 0.0
        -- -h[n-1] M[n-2] + (h[n-2]+h[n-1]) M[n-1] - h[n-2] M[n] = 0
        A[n][n - 2] = -h[n - 1]; A[n][n - 1] = h[n - 2] + h[n - 1]; A[n][n] = -h[n - 2]; b[n] = 0.0
    else
        error(who .. ": unknown spline boundary '" .. tostring(boundary) .. "'", 3)
    end
    return solve_dense(A, b, n, who)
end

-- 按三次样条公式在区间内求值（使用预求的二阶导数 Mv）
-- @param x table 节点数组（严格递增）
-- @param y table 样本值数组
-- @param Mv table 二阶导数数组（spline_second_derivs 的结果）
-- @param n number 节点个数
-- @param q number 查询点
-- @return number 插值结果
local function eval_spline(x, y, Mv, n, q)
    local i = locate(x, n, q)
    if i < 0 then return y[-i] end
    local h = x[i + 1] - x[i]
    -- a、b 为查询点到右端、左端的归一化距离；t1、t2 为三次项的二阶导数修正
    local a = (x[i + 1] - q) / h
    local b = (q - x[i]) / h
    local t1 = (a * a * a - a) * Mv[i]
    local t2 = (b * b * b - b) * Mv[i + 1]
    return a * y[i] + b * y[i + 1] + (t1 + t2) * h * h / 6
end

-- 计算 PCHIP 保形分段三次 Hermite 的各节点导数
-- @param x table 节点数组（严格递增，n >= 2）
-- @param y table 样本值数组
-- @param n number 节点个数
-- @param who 错误信息前缀（本函数不报错，仅与其它导数构造函数保持签名一致）
-- @return table 节点导数数组 d，长度 n
local function pchip_slopes(x, y, n, who)
    local h, delta = {}, {}
    for i = 1, n - 1 do
        h[i] = x[i + 1] - x[i]
        delta[i] = (y[i + 1] - y[i]) / h[i]
    end
    local d = {}
    -- n == 2 只有一个区间，两端导数都取该区间斜率（函数退化为直线）
    if n == 2 then
        d[1] = delta[1]; d[2] = delta[1]
        return d
    end
    -- 内部节点: 相邻斜率同号才用加权调和平均，否则取 0，保证极值点处单调、不产生过冲
    for i = 2, n - 1 do
        if delta[i - 1] * delta[i] <= 0 then
            d[i] = 0.0
        else
            local w1 = 2 * h[i] + h[i - 1]
            local w2 = h[i] + 2 * h[i - 1]
            d[i] = (w1 + w2) / (w1 / delta[i - 1] + w2 / delta[i])
        end
    end
    -- 取符号 (-1 / 0 / 1)，供端点导数的保形修正使用（v -> number）
    local function sgn(v) return (v > 0 and 1) or (v < 0 and -1) or 0 end
    -- 端点先用三点公式估算导数，再按 Fritsch-Carlson 规则修正: 符号不符取 0，跨号时限制到 3 倍斜率
    -- 左端点
    d[1] = ((2 * h[1] + h[2]) * delta[1] - h[1] * delta[2]) / (h[1] + h[2])
    if sgn(d[1]) ~= sgn(delta[1]) then
        d[1] = 0.0
    elseif sgn(delta[1]) ~= sgn(delta[2]) and math.abs(d[1]) > 3 * math.abs(delta[1]) then
        d[1] = 3 * delta[1]
    end
    -- 右端点
    d[n] = ((2 * h[n - 1] + h[n - 2]) * delta[n - 1] - h[n - 1] * delta[n - 2]) / (h[n - 1] + h[n - 2])
    if sgn(d[n]) ~= sgn(delta[n - 1]) then
        d[n] = 0.0
    elseif sgn(delta[n - 1]) ~= sgn(delta[n - 2]) and math.abs(d[n]) > 3 * math.abs(delta[n - 1]) then
        d[n] = 3 * delta[n - 1]
    end
    return d
end

-- 用 PCHIP 导数做分段三次 Hermite 求值
-- @param x table 节点数组（严格递增）
-- @param y table 样本值数组
-- @param d table 节点导数数组（pchip_slopes 的结果）
-- @param n number 节点个数
-- @param q number 查询点
-- @return number 插值结果
local function eval_pchip(x, y, d, n, q)
    local i = locate(x, n, q)
    if i < 0 then return y[-i] end
    local h = x[i + 1] - x[i]
    local t = (q - x[i]) / h
    return hermite_eval(y[i], y[i + 1], d[i], d[i + 1], h, t)
end

-- 计算 Akima 分段三次 Hermite 的各节点导数；斜率差不超过阈值时按均值规则处理
-- @param x table 节点数组（严格递增，n >= 5）
-- @param y table 样本值数组
-- @param n number 节点个数
-- @param tol number 斜率差阈值（>= 0；|差值| <= tol 视为 0）
-- @param who 错误信息前缀（本函数不报错，仅与其它导数构造函数保持签名一致）
-- @return table 节点导数数组 d，长度 n
local function akima_slopes(x, y, n, tol, who)
    -- s[i] = 区间 [x_i, x_{i+1}] 斜率, i=1..n-1; 扩展 s[-1],s[0],s[n],s[n+1]
    local s = {}
    -- 区间斜率表访问器: 统一用闭包读写，以支持 0 与负的下标（i, v -> nil）
    local function set(i, v) s[i] = v end
    -- 读取区间斜率（i -> number|nil）
    local function get(i) return s[i] end
    for i = 1, n - 1 do
        s[i] = (y[i + 1] - y[i]) / (x[i + 1] - x[i])
    end
    -- 两端各虚拟延拓一个区间: s[0] = 2 s[1] - s[2]、s[-1] = 2 s[0] - s[1]（右端对称），使端点导数的权重也有定义
    s[0] = 2 * get(1) - get(2)
    s[-1] = 2 * get(0) - get(1)
    s[n] = 2 * get(n - 1) - get(n - 2)
    s[n + 1] = 2 * get(n) - get(n - 1)
    local d = {}
    -- 权重取两侧斜率差: w1 = |s[i+1] - s[i]|、w2 = |s[i-1] - s[i-2]|；不超过 tol 时置 0，两侧都为 0 则退化为均值规则
    for i = 1, n do
        local w1 = math.abs(get(i + 1) - get(i))
        local w2 = math.abs(get(i - 1) - get(i - 2))
        if w1 <= tol then w1 = 0.0 end
        if w2 <= tol then w2 = 0.0 end
        local den = w1 + w2
        if den <= 0 then
            d[i] = 0.5 * (get(i - 1) + get(i))
        else
            d[i] = (w1 * get(i - 1) + w2 * get(i)) / den
        end
    end
    return d
end

-- 用 Akima 导数做分段三次 Hermite 求值
-- @param x table 节点数组（严格递增）
-- @param y table 样本值数组
-- @param d table 节点导数数组（akima_slopes 的结果）
-- @param n number 节点个数
-- @param q number 查询点
-- @return number 插值结果
local function eval_akima(x, y, d, n, q)
    local i = locate(x, n, q)
    if i < 0 then return y[-i] end
    local h = x[i + 1] - x[i]
    local t = (q - x[i]) / h
    return hermite_eval(y[i], y[i + 1], d[i], d[i + 1], h, t)
end

------------------------------------------------------------------------------
-- 核心导出: interpolate
------------------------------------------------------------------------------

-- 允许的一维插值方法名，用于校验 opts.method
local METHODS = { linear = true, lagrange = true, spline = true, pchip = true, akima = true }
-- 允许的三次样条边界条件名，用于校验 opts.boundary
local BOUNDARIES = { natural = true, clamped = true, not_a_knot = true, periodic = true }

-- 一维插值导出：校验样本与选项，按 method 选择算法求值，最后按精度输出
-- @param values vector 节点 / Lua 数组 / 表达式字符串，样本值
-- @param nodes vector 节点 / Lua 数组 / 表达式字符串，节点 x（除 lagrange 外须严格递增）
-- @param queries vector 节点 / Lua 数组 / 表达式字符串，查询点 x（可为空）
-- @param opts table|nil 选项: method (必填)；spline 用 boundary、derivative_left、derivative_right、
--   periodic_tolerance；akima 用 akima_tolerance；precision 通用。语义见文件头
-- @return table 与 queries 等长的 float vector 节点
function M.interpolate(values, nodes, queries, opts)
    opts = opts or {}
    local who = "interpolate"
    local method = opts.method
    if method == nil then error(who .. ": missing opts.method", 2) end
    if not METHODS[method] then error(who .. ": unknown interpolation method '" .. tostring(method) .. "'", 2) end
    local prec = get_precision(opts, who)
    local y = read_vector(values, who .. " values", false)
    local x = read_vector(nodes, who .. " nodes", false)
    local qv = read_vector(queries, who .. " queries", true)
    local n = #x
    local m = #y
    if n ~= m then error(who .. ": interpolation sample counts differ", 2) end
    -- 空查询不涉及节点顺序与区间检查，直接返回空向量
    if #qv == 0 then return E.vector({}) end

    -- 各方法的最少节点数: linear / pchip 2、spline 3、akima 5（lagrange 只需至少 1 个样本）
    if method == "linear" or method == "pchip" then
        if n < 2 then error(who .. ": " .. method .. " requires at least 2 nodes", 2) end
    elseif method == "spline" then
        if n < 3 then error(who .. ": spline requires at least 3 nodes", 2) end
    elseif method == "akima" then
        if n < 5 then error(who .. ": akima requires at least 5 nodes", 2) end
    end

    -- 解析边界条件与容差: spline 读 boundary 及附加项，akima 只读 akima_tolerance，其余方法忽略
    local boundary = opts.boundary
    if boundary == nil then boundary = "natural" end
    local dl, dr, ptol, atol = nil, nil, nil, nil
    -- spline 边界校验: clamped 必须给两侧导数，periodic 必须给非负容差且两端样本值足够接近
    if method == "spline" then
        if not BOUNDARIES[boundary] then
            error(who .. ": unknown spline boundary '" .. tostring(boundary) .. "'", 2)
        end
        if boundary == "clamped" then
            dl = opt_scalar(opts, "derivative_left", who)
            dr = opt_scalar(opts, "derivative_right", who)
            if dl == nil or dr == nil then
                error(who .. ": clamped spline requires derivative_left and derivative_right", 2)
            end
        elseif boundary == "periodic" then
            ptol = opt_scalar(opts, "periodic_tolerance", who)
            if ptol == nil then error(who .. ": periodic spline requires periodic_tolerance", 2) end
            if ptol < 0 then error(who .. ": periodic_tolerance must be nonnegative", 2) end
            if math.abs(y[1] - y[n]) > ptol then
                error(who .. ": periodic spline endpoint values differ beyond tolerance", 2)
            end
        end
    elseif method == "akima" then
        -- akima: 容差必填且非负
        atol = opt_scalar(opts, "akima_tolerance", who)
        if atol == nil then error(who .. ": akima requires akima_tolerance", 2) end
        if atol < 0 then error(who .. ": akima_tolerance must be nonnegative", 2) end
    end

    -- Lagrange: 复制一份下标按 x 升序排序（不改动调用方传入的数组），因此允许乱序输入；
    -- 排序后仍会做严格递增检查，重复节点在那里报 order 错误
    if method == "lagrange" then
        local idx = {}
        for i = 1, n do idx[i] = i end
        -- x 相等时用原下标兜底，让排序结果确定、可复现
        table.sort(idx, function(a, b)
            if x[a] ~= x[b] then return x[a] < x[b] end
            return a < b
        end)
        local sx, sy = {}, {}
        for i = 1, n do sx[i] = x[idx[i]]; sy[i] = y[idx[i]] end
        x, y = sx, sy
        for i = 2, n do
            if not (x[i - 1] < x[i]) then
                error(who .. ": invalid interpolation node order", 2)
            end
        end
    else
        -- 其它方法: 节点必须严格递增，且查询点必须落在首尾节点之间（不做外推）
        for i = 2, n do
            if not (x[i - 1] < x[i]) then
                error(who .. ": invalid interpolation node order", 2)
            end
        end
        for i = 1, #qv do
            if qv[i] < x[1] or qv[i] > x[n] then
                error(who .. ": interpolation query outside sampled interval", 2)
            end
        end
    end

    -- 先准备各方法所需的导数 / 系数，再逐个查询点求值
    local out = {}
    if method == "linear" then
        for i = 1, #qv do out[i] = eval_linear(x, y, n, qv[i]) end
    elseif method == "lagrange" then
        local w = lagrange_weights(x, n)
        for i = 1, #qv do out[i] = eval_lagrange(x, y, w, n, qv[i]) end
    elseif method == "spline" then
        local Mv = spline_second_derivs(x, y, n, boundary, dl, dr, who)
        for i = 1, #qv do out[i] = eval_spline(x, y, Mv, n, qv[i]) end
    elseif method == "pchip" then
        local d = pchip_slopes(x, y, n, who)
        for i = 1, #qv do out[i] = eval_pchip(x, y, d, n, qv[i]) end
    else -- akima
        local d = akima_slopes(x, y, n, atol, who)
        for i = 1, #qv do out[i] = eval_akima(x, y, d, n, qv[i]) end
    end
    return make_output(out, prec)
end

------------------------------------------------------------------------------
-- 网格辅助: 单元定位与 4 点 Lagrange 权重
------------------------------------------------------------------------------

-- 在严格递增网格轴 axis[1..n] 上二分定位查询所在单元
-- @param axis table 轴节点数组（严格递增）
-- @param n number 轴节点个数
-- @param q number 查询坐标（假设落在 [axis[1], axis[n]] 内）
-- @return number 未命中时返回单元下标 i 满足 axis[i] <= q <= axis[i+1]；q 恰为节点时返回 -i
local function find_cell(axis, n, q)
    local lo, hi = 1, n
    while lo <= hi do
        local mid = (lo + hi) // 2
        if q == axis[mid] then return -mid end
        if q < axis[mid] then hi = mid - 1 else lo = mid + 1 end
    end
    local i = lo - 1
    if i < 1 then i = 1 end
    if i > n - 1 then i = n - 1 end
    return i
end

-- 计算一维 4 点 Lagrange 插值的基函数在查询点处的权重，用于双三次张量积
-- @param axis table 轴节点数组（严格递增）
-- @param start number 4 点窗口的起始下标（1 基，要求 start + 3 <= #axis）
-- @param q number 查询坐标
-- @return table 长度 4 的权重数组，依次对应 axis[start .. start+3]
local function weights4(axis, start, q)
    local w = {}
    for k = 1, 4 do
        local xk = axis[start + k - 1]
        -- 第 k 个基函数在 q 处的值: prod_{j ~= k} (q - x_j) / (x_k - x_j)
        local l = 1.0
        for j = 1, 4 do
            if j ~= k then l = l * (q - axis[start + j - 1]) / (xk - axis[start + j - 1]) end
        end
        w[k] = l
    end
    return w
end

------------------------------------------------------------------------------
-- 核心导出: interpolate_grid
------------------------------------------------------------------------------

-- 规则网格插值导出：method 支持 bilinear（分段双线性）与 bicubic（张量积 4 点三次 Lagrange）
-- @param matrix matrix 节点或字符串，nx 行 x ny 列的样本矩阵（行主序）
-- @param x_nodes vector 节点 / Lua 数组 / 表达式字符串，x 轴节点（严格递增）
-- @param y_nodes 同 x_nodes，y 轴节点（严格递增）
-- @param query_x vector 节点 / Lua 数组 / 表达式字符串，查询 x 坐标（与 query_y 等长）
-- @param query_y 同 query_x，查询 y 坐标
-- @param opts table|nil 选项: method（"bilinear" | "bicubic"，必填）、precision
-- @return table 与 query_x 等长的 float vector 节点
function M.interpolate_grid(matrix, x_nodes, y_nodes, query_x, query_y, opts)
    opts = opts or {}
    local who = "interpolate_grid"
    local method = opts.method
    if method == nil then error(who .. ": missing opts.method", 2) end
    if method ~= "bilinear" and method ~= "bicubic" then
        error(who .. ": unknown grid interpolation method '" .. tostring(method) .. "'", 2)
    end
    local prec = get_precision(opts, who)
    local nx, ny, z = read_matrix(matrix, who)
    local x = read_vector(x_nodes, who .. " x_nodes", false)
    local y = read_vector(y_nodes, who .. " y_nodes", false)
    local qx = read_vector(query_x, who .. " query_x", true)
    local qy = read_vector(query_y, who .. " query_y", true)
    if #x ~= nx or #y ~= ny then
        error(who .. ": grid sample dimensions differ", 2)
    end
    if #qx ~= #qy then error(who .. ": grid query counts differ", 2) end
    -- 双线性每轴至少 2 个节点，双三次每轴至少 4 个节点
    local minnodes = (method == "bicubic") and 4 or 2
    if nx < minnodes or ny < minnodes then
        error(who .. ": " .. method .. " requires at least " .. minnodes .. " nodes per axis", 2)
    end
    -- 两个轴都必须严格递增，查询点也必须同时落在各自采样区间内
    for i = 2, nx do
        if not (x[i - 1] < x[i]) then error(who .. ": invalid interpolation node order", 2) end
    end
    for i = 2, ny do
        if not (y[i - 1] < y[i]) then error(who .. ": invalid interpolation node order", 2) end
    end
    for i = 1, #qx do
        if qx[i] < x[1] or qx[i] > x[nx] or qy[i] < y[1] or qy[i] > y[ny] then
            error(who .. ": grid query outside sampled interval", 2)
        end
    end
    -- 空查询直接返回空向量
    if #qx == 0 then return E.vector({}) end
    -- 行主序取样本矩阵元素: (i, j) -> items[(i-1)*ny + j]（i、j 均为 1 基下标）
    local function zval(i, j) return z[(i - 1) * ny + j] end
    local out = {}

    -- 双线性: 在查询点所在单元的四角做两次一维线性插值
    if method == "bilinear" then
        for k = 1, #qx do
            local px, py = qx[k], qy[k]
            local ix = find_cell(x, nx, px)
            local iy = find_cell(y, ny, py)
            -- 两个方向都恰为节点时直接取矩阵元素，避免插值舍入
            if ix < 0 and iy < 0 then
                out[k] = zval(-ix, -iy)
            else
                -- 某方向命中节点时把两个端点都设为该节点、权重取 0，该方向退化；否则按单元归一化坐标取权重
                local i0, i1, tx
                if ix < 0 then i0, i1, tx = -ix, -ix, 0.0
                else
                    i0, i1 = ix, ix + 1
                    tx = (px - x[i0]) / (x[i1] - x[i0])
                end
                local j0, j1, ty
                if iy < 0 then j0, j1, ty = -iy, -iy, 0.0
                else
                    j0, j1 = iy, iy + 1
                    ty = (py - y[j0]) / (y[j1] - y[j0])
                end
                local z00, z01 = zval(i0, j0), zval(i0, j1)
                local z10, z11 = zval(i1, j0), zval(i1, j1)
                local a = z00 + tx * (z10 - z00)
                local b = z01 + tx * (z11 - z01)
                out[k] = a + ty * (b - a)
            end
        end
    else -- bicubic
        -- 每轴取 4 点窗口，做张量积 4 点 Lagrange 插值
        for k = 1, #qx do
            local px, py = qx[k], qy[k]
            local ix = find_cell(x, nx, px)
            local iy = find_cell(y, ny, py)
            -- 两个方向都恰为节点时直接返回该矩阵元素
            if ix < 0 and iy < 0 then
                out[k] = zval(-ix, -iy)
            else
                -- 窗口起始下标 sx / sy（0 基）: 夹紧到 [0, n-4] 保证 4 点不越界；命中节点时从该节点起，未命中时覆盖查询区间
                local sx, sy
                if ix < 0 then
                    sx = math.max(0, math.min(-ix - 1, nx - 4))
                else
                    sx = math.max(0, math.min(ix - 1, nx - 4))
                end
                if iy < 0 then
                    sy = math.max(0, math.min(-iy - 1, ny - 4))
                else
                    sy = math.max(0, math.min(iy - 1, ny - 4))
                end
                local wx = weights4(x, sx + 1, px)
                local wy = weights4(y, sy + 1, py)
                local total = 0.0
                for a = 1, 4 do
                    for b = 1, 4 do
                        total = total + wx[a] * wy[b] * zval(sx + a, sy + b)
                    end
                end
                out[k] = total
            end
        end
    end
    return make_output(out, prec)
end

return M
