-- cas.matrix: 精确符号线性代数 (矩阵节点 {k="matrix", rows, cols, items=行优先})
-- 全部输入/输出均为节点; 运算基于 E.add/E.sub/E.mul/E.div/E.pow 保持精确与规范化。
--
-- 主要导出:
--   determinant / inverse / adjugate / rref / rank / nullspace
--   matmul / matvec / transpose / solve_linear
--   identity / diagonal / trace / matrix_power / charpoly / eigenvalues
--   elementwise / norm
--   别名: det, inv, adj, tr, solve_left, diag
local E = require("cas.expr")
local N = require("cas.numbers")
local R = N.R

local M = {}

-- 抛出带模块前缀的矩阵错误（msg 字符串 -> 不返回；调用层为第 2 层）
local function fail(msg)
    error("cas.matrix: " .. msg, 2)
end

------------------------------------------------------------------------------
-- 基础工具
------------------------------------------------------------------------------

-- 把 float 节点规约为精确有理数节点。
-- 说明: 核心 simplify 对 float 的算术目前会产出 r 为 Lua number 的畸形 num 节点,
-- 因此在矩阵入口处统一把浮点条目转成精确有理数, 保证后续 E.* 运算全部安全且精确。
-- @param x 节点 条目
-- @return 节点 归一后的条目（无法转有理数时原样返回）
local function norm_entry(x)
    if type(x) == "table" and x.k == "float" then
        local s = string.format("%.17g", x.v)
        if s:find("[eE]") then s = string.format("%.17f", x.v) end
        local ok, r = pcall(R.from_string, s)
        if ok and r then return E.num(r) end
    end
    return x
end

-- 校验并拆解矩阵节点
-- @param A 节点 待检查的矩阵节点
-- @param who 字符串|nil 报错时的调用方名称
-- @return 整数, 整数, 表 行数, 列数, 归一化后的行优先条目数组
local function as_matrix(A, who)
    who = who or "argument"
    if type(A) ~= "table" or A.k ~= "matrix" then
        local got = type(A)
        if got == "table" then got = tostring(A.k) end
        fail(who .. ": expected a matrix node, got " .. got)
    end
    local r, c = A.rows, A.cols
    if type(r) ~= "number" or type(c) ~= "number" or r < 0 or c < 0
        or r % 1 ~= 0 or c % 1 ~= 0 then
        fail(who .. ": invalid matrix dimensions " .. tostring(r) .. "x" .. tostring(c))
    end
    local items = A.items
    if type(items) ~= "table" then
        fail(who .. ": matrix node has no items table")
    end
    if #items ~= r * c then
        fail(who .. ": matrix entry count " .. #items .. " does not match dimensions "
            .. r .. "x" .. c)
    end
    local norm = {}
    for i = 1, #items do norm[i] = norm_entry(items[i]) end
    return r, c, norm
end

-- 转成 Lua 二维数组
-- @param A 节点 矩阵节点
-- @param who 字符串|nil 报错时的调用方名称
-- @return 表, 整数, 整数 rows[i][j], 行数, 列数
local function to_rows(A, who)
    local r, c, items = as_matrix(A, who)
    local out = {}
    for i = 1, r do
        local row = {}
        local base = (i - 1) * c
        for j = 1, c do row[j] = items[base + j] end
        out[i] = row
    end
    return out, r, c
end

-- 由二维数组构造矩阵节点（参数 rows, 行数 r, 列数 c -> matrix 节点）
local function from_rows(rows, r, c)
    local flat = {}
    local idx = 0
    for i = 1, r do
        for j = 1, c do
            idx = idx + 1
            flat[idx] = rows[i][j]
        end
    end
    return E.matrix(r, c, flat)
end

-- 深拷贝二维数组（参数 rows, r, c -> 新二维数组）
local function copy_rows(rows, r, c)
    local out = {}
    for i = 1, r do
        local row = {}
        for j = 1, c do row[j] = rows[i][j] end
        out[i] = row
    end
    return out
end

-- 精确零判定: 仅当化简后为数值 0 (float 0 亦算零)。符号表达式"无法判定为零"时保守视为非零。
-- @param e 节点 待判定条目
-- @return 布尔 是否为可确定的零
local function is_zero(e)
    if e.k == "num" then return R.is_zero(e.r) end
    if e.k == "float" then return e.v == 0 end
    return false
end

-- 可选: 若 cas.expand 可用则展开结果 (仅让结果更整洁; 失败/不存在则原样返回)
-- @param e 节点 待展开的表达式
-- @return 节点 展开后的结果或原值
local function try_expand(e)
    local ok, ex = pcall(require, "cas.expand")
    if ok and type(ex) == "table" and type(ex.expand) == "function" then
        local ok2, r = pcall(ex.expand, e)
        if ok2 and type(r) == "table" and r.k ~= nil then return r end
    end
    return e
end

-- 所有条目是否均为精确数值（即无符号条目）（参数 rows, r, c -> 布尔）
local function all_numeric(rows, r, c)
    for i = 1, r do
        for j = 1, c do
            if rows[i][j].k ~= "num" then return false end
        end
    end
    return true
end

-- 整数值参数: Lua 整数或 num 节点(整数值)
-- @param v 数字|节点 待转换的参数
-- @param what 字符串 报错信息里的参数名
-- @return 整数 Lua 整数形式的参数值
local function int_arg(v, what)
    if type(v) == "number" then
        if v % 1 ~= 0 then fail(what .. " must be an integer, got " .. tostring(v)) end
        return math.tointeger(v) or v
    end
    if type(v) == "table" and v.k == "num" and R.is_int(v.r) then
        local n = N.I.to_int(R.num(v.r))
        if n == nil then fail(what .. " is too large") end
        return n
    end
    fail(what .. " must be an integer (Lua number or integer num node)")
end

------------------------------------------------------------------------------
-- 行列式: 有理数 Bareiss / 符号余子式 / 符号高斯消元
------------------------------------------------------------------------------

-- Bareiss 无分数消元 (输入为 Rat 二维数组), 精确整除
-- @param A 表 n x n 的有理数矩阵
-- @param n 整数 阶数
-- @return Rat 行列式
local function det_rational(A, n)
    if n == 0 then return R.one end
    if n == 1 then return A[1][1] end
    -- 拷贝, 避免就地消元破坏调用方数据
    local B = {}
    for i = 1, n do
        local row = {}
        for j = 1, n do row[j] = A[i][j] end
        B[i] = row
    end
    local sign = 1
    local prev = R.one
    for k = 1, n - 1 do
        -- 列主元选取: 只要非零即可（有理数域精确, 无舍入问题）
        local piv = nil
        for i = k, n do
            if not R.is_zero(B[i][k]) then piv = i; break end
        end
        if not piv then return R.zero end
        if piv ~= k then
            B[k], B[piv] = B[piv], B[k]
            sign = -sign
        end
        local p = B[k][k]
        for i = k + 1, n do
            local aik = B[i][k]
            for j = k + 1, n do
                local num = R.sub(R.mul(B[i][j], p), R.mul(aik, B[k][j]))
                B[i][j] = R.div(num, prev)
            end
        end
        prev = p
    end
    local d = B[n][n]
    if sign < 0 then d = R.neg(d) end
    return d
end

-- 符号余子式展开 (Laplace 沿首行); 小规模给出多项式形式
-- @param rows 表 n x n 的节点二维数组
-- @param n 整数 阶数
-- @return 节点 行列式表达式
local function det_cofactor(rows, n)
    if n == 1 then return rows[1][1] end
    if n == 2 then
        return E.sub(E.mul(rows[1][1], rows[2][2]), E.mul(rows[1][2], rows[2][1]))
    end
    local res = nil
    for j = 1, n do
        local a = rows[1][j]
        if not is_zero(a) then
            local minor = {}
            for i = 2, n do
                local row = {}
                local p = 0
                for jj = 1, n do
                    if jj ~= j then
                        p = p + 1
                        row[p] = rows[i][jj]
                    end
                end
                minor[i - 1] = row
            end
            local term = E.mul(a, det_cofactor(minor, n - 1))
            if res == nil then
                res = (j % 2 == 1) and term or E.neg(term)
            else
                res = (j % 2 == 1) and E.add(res, term) or E.sub(res, term)
            end
        end
    end
    if res == nil then return E.num(0) end
    return res
end

-- 符号高斯消元 (行变换不缩放, det = 符号位 * 主元乘积)
-- @param rows 表 n x n 的节点二维数组
-- @param n 整数 阶数
-- @return 节点 行列式表达式
local function det_gauss(rows, n)
    local A = copy_rows(rows, n, n)
    local sign = 1
    local det = E.num(1)
    for k = 1, n do
        local piv = nil
        for i = k, n do
            if not is_zero(A[i][k]) then piv = i; break end
        end
        if not piv then return E.num(0) end
        if piv ~= k then
            A[k], A[piv] = A[piv], A[k]
            sign = -sign
        end
        local p = A[k][k]
        det = E.mul(det, p)
        for i = k + 1, n do
            if not is_zero(A[i][k]) then
                local f = E.div(A[i][k], p)
                for j = k + 1, n do
                    if not is_zero(A[k][j]) then
                        A[i][j] = E.sub(A[i][j], E.mul(f, A[k][j]))
                    end
                end
                A[i][k] = E.num(0)
            end
        end
    end
    if sign < 0 then det = E.neg(det) end
    return det
end

-- 对已校验的 n x n 二维数组求 det
-- 按规模与类型选路: 全数值走 Bareiss 精确有理数; n<=5 用余子式展开（结果为多项式,
-- 便于后续化简）; 更大规模走符号高斯消元（避免余子式的阶乘级膨胀）
-- @param rows 表 n x n 的节点二维数组
-- @param n 整数 阶数
-- @return 节点 行列式
local function det_of_rows(rows, n)
    if n == 0 then return E.num(1) end
    if n == 1 then return rows[1][1] end
    if n == 2 then
        return E.sub(E.mul(rows[1][1], rows[2][2]), E.mul(rows[1][2], rows[2][1]))
    end
    if all_numeric(rows, n, n) then
        local B = {}
        for i = 1, n do
            local row = {}
            for j = 1, n do row[j] = rows[i][j].r end
            B[i] = row
        end
        return E.num(det_rational(B, n))
    end
    if n <= 5 then return try_expand(det_cofactor(rows, n)) end
    return det_gauss(rows, n)
end

-- 矩阵行列式
-- @param A 节点 方阵节点
-- @return 节点 行列式
function M.determinant(A)
    local rows, r, c = to_rows(A, "determinant")
    if r ~= c then
        fail("determinant requires a square matrix, got " .. r .. "x" .. c)
    end
    return det_of_rows(rows, r)
end

------------------------------------------------------------------------------
-- 伴随矩阵 / 逆矩阵
------------------------------------------------------------------------------

-- 伴随矩阵: adj[i][j] = 代数余子式 cofactor(j, i)（转置位置）
-- @param A 节点 方阵节点
-- @return 节点 同阶方阵节点
function M.adjugate(A)
    local rows, r, c = to_rows(A, "adjugate")
    if r ~= c then
        fail("adjugate requires a square matrix, got " .. r .. "x" .. c)
    end
    if r == 0 then return from_rows({}, 0, 0) end
    if r == 1 then return from_rows({ { E.num(1) } }, 1, 1) end
    local out = {}
    for i = 1, r do
        local row = {}
        for j = 1, r do
            -- adj[i][j] = cofactor(j, i)
            local minor = {}
            local mi = 0
            for ii = 1, r do
                if ii ~= j then
                    mi = mi + 1
                    local mr = {}
                    local mj = 0
                    for jj = 1, r do
                        if jj ~= i then
                            mj = mj + 1
                            mr[mj] = rows[ii][jj]
                        end
                    end
                    minor[mi] = mr
                end
            end
            local d = det_of_rows(minor, r - 1)
            if (i + j) % 2 == 0 then row[j] = d else row[j] = E.neg(d) end
        end
        out[i] = row
    end
    return from_rows(out, r, r)
end

-- 高斯-约当求逆 (扩增 [A | I]); 数值与符号通用
-- @param rows 表 n x n 的节点二维数组
-- @param n 整数 阶数
-- @return 节点 n x n 逆矩阵节点
local function gauss_jordan_inverse(rows, n)
    local A = {}
    for i = 1, n do
        local row = {}
        for j = 1, n do row[j] = rows[i][j] end
        for j = 1, n do
            row[n + j] = (i == j) and E.num(1) or E.num(0)
        end
        A[i] = row
    end
    local w = 2 * n
    for k = 1, n do
        local piv = nil
        for i = k, n do
            if not is_zero(A[i][k]) then piv = i; break end
        end
        if not piv then fail("matrix is singular (no invertible pivot in column " .. k .. ")") end
        if piv ~= k then A[k], A[piv] = A[piv], A[k] end
        -- 主元为 1 时跳过整行归一化, 减少不必要的除法
        local p = A[k][k]
        if not E.is_one(p) then
            for j = k, w do A[k][j] = E.div(A[k][j], p) end
        end
        for i = 1, n do
            if i ~= k and not is_zero(A[i][k]) then
                local f = A[i][k]
                for j = k, w do
                    if not is_zero(A[k][j]) then
                        A[i][j] = E.sub(A[i][j], E.mul(f, A[k][j]))
                    end
                end
                A[i][k] = E.num(0)
            end
        end
    end
    local out = {}
    for i = 1, n do
        local row = {}
        for j = 1, n do row[j] = A[i][n + j] end
        out[i] = row
    end
    return from_rows(out, n, n)
end

-- 矩阵求逆: 数值方阵走高斯-约当; 小规模符号矩阵走伴随矩阵除以行列式（得到整洁的闭式）;
-- 更大规模符号矩阵退回高斯-约当
-- @param A 节点 方阵节点
-- @return 节点 逆矩阵节点
function M.inverse(A)
    local rows, r, c = to_rows(A, "inverse")
    if r ~= c then
        fail("inverse requires a square matrix, got " .. r .. "x" .. c)
    end
    if r == 0 then return E.matrix(0, 0, {}) end
    if r == 1 then
        local a = rows[1][1]
        if is_zero(a) then fail("matrix is singular (1x1 zero matrix)") end
        return from_rows({ { E.div(E.num(1), a) } }, 1, 1)
    end
    if all_numeric(rows, r, r) then
        return gauss_jordan_inverse(rows, r)
    end
    if r <= 4 then
        local d = det_of_rows(rows, r)
        if is_zero(d) then fail("matrix is singular (determinant is zero)") end
        local adj = M.adjugate(A)
        local _, _, ai = as_matrix(adj)
        local flat = {}
        for k = 1, #ai do
            flat[k] = E.div(ai[k], d)
        end
        return E.matrix(r, r, flat)
    end
    -- 大规模符号矩阵: 符号高斯-约当 (泛型假设下成立)
    return gauss_jordan_inverse(rows, r)
end

------------------------------------------------------------------------------
-- 行最简形 / 秩 / 零空间
------------------------------------------------------------------------------

-- 内部: 返回 RREF 行数组, 主元列列表 pivcols[1..npiv], 主元个数 npiv
-- @param rows 表 r x c 的节点二维数组
-- @param r 整数 行数
-- @param c 整数 列数
-- @return 表, 表, 整数 行最简形数组, 主元列下标数组, 主元个数
local function rref_rows(rows, r, c)
    local B = copy_rows(rows, r, c)
    local pivcols = {}
    local prow = 0
    for col = 1, c do
        local piv = nil
        for i = prow + 1, r do
            if not is_zero(B[i][col]) then piv = i; break end
        end
        if piv then
            prow = prow + 1
            if piv ~= prow then B[prow], B[piv] = B[piv], B[prow] end
            local p = B[prow][col]
            if not E.is_one(p) then
                for j = col, c do B[prow][j] = E.div(B[prow][j], p) end
            end
            for i = 1, r do
                if i ~= prow and not is_zero(B[i][col]) then
                    local f = B[i][col]
                    for j = col, c do
                        if not is_zero(B[prow][j]) then
                            B[i][j] = E.sub(B[i][j], E.mul(f, B[prow][j]))
                        end
                    end
                    B[i][col] = E.num(0)
                end
            end
            pivcols[prow] = col
        end
    end
    return B, pivcols, prow
end

-- 行最简形 (RREF)
-- @param A 节点 矩阵节点
-- @return 节点 同尺寸的行最简形矩阵节点
function M.rref(A)
    local rows, r, c = to_rows(A, "rref")
    if r == 0 or c == 0 then return A end
    local B = rref_rows(rows, r, c)
    return from_rows(B, r, c)
end

-- 秩: RREF 主元个数。对符号矩阵, 无法判定为零的表达式保守计为非零(可能给出过高的上界)。
-- @param A 节点 矩阵节点
-- @return 节点 整数 num 节点
function M.rank(A)
    local rows, r, c = to_rows(A, "rank")
    if r == 0 or c == 0 then return E.num(0) end
    local _, _, npiv = rref_rows(rows, r, c)
    return E.num(npiv)
end

-- 零空间: 返回 vector(v1, v2, ...), 每个 vi 为齐次方程 A*x=0 的基解向量
-- 每个自由变量对应一个基向量: 该自由元取 1, 其余自由元取 0, 主元分量取 -RREF 系数
-- @param A 节点 矩阵节点
-- @return 节点 vector 节点（元素为基解列向量）
function M.nullspace(A)
    local rows, r, c = to_rows(A, "nullspace")
    if c == 0 then return E.vector() end
    local B, pivcols, npiv = rref_rows(rows, r, c)
    local ispiv = {}
    for k = 1, npiv do ispiv[pivcols[k]] = true end
    local vecs = {}
    for f = 1, c do
        if not ispiv[f] then
            local x = {}
            for j = 1, c do x[j] = E.num(0) end
            x[f] = E.num(1)
            for k = 1, npiv do
                local v = B[k][f]
                if not is_zero(v) then x[pivcols[k]] = E.neg(v) end
            end
            vecs[#vecs + 1] = E.vector(x)
        end
    end
    return E.vector(vecs)
end

------------------------------------------------------------------------------
-- 乘法 / 转置 / 向量乘
------------------------------------------------------------------------------

-- 矩阵乘法 A (ar x ac) * B (br x bc)
-- @param A 节点 左矩阵
-- @param B 节点 右矩阵（行数须等于 A 的列数）
-- @return 节点 ar x bc 的矩阵节点
function M.matmul(A, B)
    local ar, ac, ai = as_matrix(A, "matmul")
    local br, bc, bi = as_matrix(B, "matmul")
    if ac ~= br then
        fail("matmul dimension mismatch: left is " .. ar .. "x" .. ac
            .. ", right is " .. br .. "x" .. bc .. " (left cols must equal right rows)")
    end
    local out = {}
    local idx = 0
    for i = 1, ar do
        for j = 1, bc do
            local acc = E.num(0)
            for k = 1, ac do
                local a = ai[(i - 1) * ac + k]
                local b = bi[(k - 1) * bc + j]
                -- 跳过零因子: 结果更简洁, 也避免产生 0*x 这类冗余项
                if not is_zero(a) and not is_zero(b) then
                    acc = E.add(acc, E.mul(a, b))
                end
            end
            idx = idx + 1
            out[idx] = acc
        end
    end
    return E.matrix(ar, bc, out)
end

-- 矩阵乘列向量 A * v
-- @param A 节点 矩阵节点（列数须等于向量长度）
-- @param v 节点 vector 节点或 n x 1 矩阵节点
-- @return 节点 vector 节点
function M.matvec(A, v)
    local ar, ac, ai = as_matrix(A, "matvec")
    local vitems
    if type(v) == "table" and v.k == "vector" then
        vitems = {}
        for j = 1, #v.items do vitems[j] = norm_entry(v.items[j]) end
    elseif type(v) == "table" and v.k == "matrix" and v.cols == 1 then
        vitems = {}
        for j = 1, #v.items do vitems[j] = norm_entry(v.items[j]) end
    else
        fail("matvec: expected a vector node (or n x 1 matrix), got "
            .. (type(v) == "table" and tostring(v.k) or type(v)))
    end
    if #vitems ~= ac then
        fail("matvec dimension mismatch: matrix has " .. ac .. " columns, vector has "
            .. #vitems .. " entries")
    end
    local out = {}
    for i = 1, ar do
        local acc = E.num(0)
        for j = 1, ac do
            local a = ai[(i - 1) * ac + j]
            if not is_zero(a) and not is_zero(vitems[j]) then
                acc = E.add(acc, E.mul(a, vitems[j]))
            end
        end
        out[i] = acc
    end
    return E.vector(out)
end

-- 矩阵转置
-- @param A 节点 ar x ac 矩阵节点
-- @return 节点 ac x ar 矩阵节点
function M.transpose(A)
    local ar, ac, ai = as_matrix(A, "transpose")
    local out = {}
    for i = 1, ar do
        for j = 1, ac do
            out[(j - 1) * ar + i] = ai[(i - 1) * ac + j]
        end
    end
    return E.matrix(ac, ar, out)
end

------------------------------------------------------------------------------
-- 解线性方程组 A*x=b
------------------------------------------------------------------------------

-- 列向量条目; 接受 vector 节点或 n x 1 / 1 x n 矩阵节点
-- @param v 节点 右端项
-- @param who 字符串 报错时的调用方名称
-- @return 表 归一化后的节点数组
local function vec_items(v, who)
    if type(v) == "table" and v.k == "vector" then
        local out = {}
        for j = 1, #v.items do out[j] = norm_entry(v.items[j]) end
        return out
    end
    if type(v) == "table" and v.k == "matrix" then
        if v.cols == 1 then
            local out = {}
            for j = 1, #v.items do out[j] = norm_entry(v.items[j]) end
            return out
        end
        if v.rows == 1 then
            local out = {}
            for j = 1, v.cols do out[j] = norm_entry(v.items[j]) end
            return out
        end
        fail(who .. ": right-hand side matrix must be n x 1 or 1 x n, got "
            .. tostring(v.rows) .. "x" .. tostring(v.cols))
    end
    fail(who .. ": expected a vector node, got " .. (type(v) == "table" and tostring(v.k) or type(v)))
end

-- 解 A*x=b:
--   唯一解 -> vector(x)
--   无解   -> call("no_solution")
--   无穷多解 -> call("parametric_solution", vector(特解), vector(基向量...))
-- @param A 节点 系数矩阵 n x m
-- @param b 节点|表 右端项: vector 节点或 n x 1 / 1 x n 矩阵节点
-- @return 节点 解向量或表示无解/参数解的 call 节点
function M.solve_linear(A, b)
    local rows, n, m = to_rows(A, "solve_linear")
    local bitems = vec_items(b, "solve_linear")
    if #bitems ~= n then
        fail("solve_linear dimension mismatch: A has " .. n .. " rows, b has " .. #bitems .. " entries")
    end
    -- 增广矩阵 n x (m+1)
    local aug = {}
    for i = 1, n do
        local row = {}
        for j = 1, m do row[j] = rows[i][j] end
        row[m + 1] = bitems[i]
        aug[i] = row
    end
    local B, pivcols, npiv = rref_rows(aug, n, m + 1)
    -- 一致性检查: 系数全零但右端非零 -> 无解
    -- （RREF 后零行形如 [0 ... 0 | c], c 非零即矛盾方程）
    for i = 1, n do
        local allz = true
        for j = 1, m do
            if not is_zero(B[i][j]) then allz = false; break end
        end
        if allz and not is_zero(B[i][m + 1]) then
            return E.call("no_solution")
        end
    end
    if npiv > m then
        -- 主元落在增广列上(理论上此时必不相容), 保守返回无解
        return E.call("no_solution")
    end
    local ispiv = {}
    for k = 1, npiv do ispiv[pivcols[k]] = true end
    -- 特解: 自由变量取 0
    local x0 = {}
    for j = 1, m do x0[j] = E.num(0) end
    for k = 1, npiv do
        local v = B[k][m + 1]
        if not is_zero(v) then x0[pivcols[k]] = v end
    end
    if npiv == m then
        return E.vector(x0)
    end
    -- 无穷多解: 构造齐次基
    local basis = {}
    for f = 1, m do
        if not ispiv[f] then
            local v = {}
            for j = 1, m do v[j] = E.num(0) end
            v[f] = E.num(1)
            for k = 1, npiv do
                local coef = B[k][f]
                if not is_zero(coef) then v[pivcols[k]] = E.neg(coef) end
            end
            basis[#basis + 1] = E.vector(v)
        end
    end
    return E.call("parametric_solution", E.vector(x0), E.vector(basis))
end

------------------------------------------------------------------------------
-- 构造器 / 迹 / 幂
------------------------------------------------------------------------------

-- n 阶单位矩阵
-- @param n 数字|节点 阶数（非负整数）
-- @return 节点 n x n 单位矩阵节点
function M.identity(n)
    local k = int_arg(n, "identity dimension")
    if k < 0 then fail("identity dimension must be non-negative, got " .. k) end
    local out = {}
    for i = 1, k do
        for j = 1, k do
            out[(i - 1) * k + j] = (i == j) and E.num(1) or E.num(0)
        end
    end
    return E.matrix(k, k, out)
end

-- 对角矩阵: 以给定向量为对角元
-- @param v 节点 vector 节点（或 1 x n / n x 1 矩阵节点）
-- @return 节点 n x n 对角矩阵节点
function M.diagonal(v)
    local vals
    if type(v) == "table" and v.k == "vector" then
        vals = {}
        for j = 1, #v.items do vals[j] = norm_entry(v.items[j]) end
    elseif type(v) == "table" and v.k == "matrix" and (v.rows == 1 or v.cols == 1) then
        vals = {}
        for j = 1, #v.items do vals[j] = norm_entry(v.items[j]) end
    else
        fail("diagonal: expected a vector node")
    end
    local n = #vals
    local out = {}
    for i = 1, n do
        for j = 1, n do
            out[(i - 1) * n + j] = (i == j) and vals[i] or E.num(0)
        end
    end
    return E.matrix(n, n, out)
end

-- 矩阵的迹（对角元之和）
-- @param A 节点 方阵节点
-- @return 节点 迹
function M.trace(A)
    local rows, r, c = to_rows(A, "trace")
    if r ~= c then fail("trace requires a square matrix, got " .. r .. "x" .. c) end
    local acc = E.num(0)
    for i = 1, r do acc = E.add(acc, rows[i][i]) end
    return acc
end

-- n 为 Lua 整数或整数 num 节点; n<0 用逆矩阵
-- @param A 节点 方阵节点
-- @param n 数字|节点 整数指数（可为负）
-- @return 节点 A^n
function M.matrix_power(A, n)
    local _, r, c = to_rows(A, "matrix_power")
    if r ~= c then fail("matrix_power requires a square matrix, got " .. r .. "x" .. c) end
    local k = int_arg(n, "matrix_power exponent")
    if k == 0 then return M.identity(r) end
    local base = A
    if k < 0 then
        base = M.inverse(A)
        k = -k
    end
    local result = M.identity(r)
    -- 二进制快速幂: 每轮按指数最低位决定是否乘入, 然后底数自乘
    while k > 0 do
        if k % 2 == 1 then result = M.matmul(result, base) end
        k = k // 2
        if k > 0 then base = M.matmul(base, base) end
    end
    return result
end

------------------------------------------------------------------------------
-- 特征多项式 / 特征值
------------------------------------------------------------------------------

-- Faddeev-LeVerrier: 特征多项式 det(lambda*I - A) = lambda^n + c1*lambda^(n-1) + ... + cn
-- 仅需除以整数 k, 对数值/符号矩阵均精确。
-- @param A 节点 方阵节点
-- @param varname 字符串|节点|nil 特征变量名（默认 "lambda", 也接受 sym 节点）
-- @return 节点 关于该变量的多项式
function M.charpoly(A, varname)
    local rows, r, c = to_rows(A, "charpoly")
    if r ~= c then fail("charpoly requires a square matrix, got " .. r .. "x" .. c) end
    local lname = varname or "lambda"
    if type(lname) == "table" and lname.k == "sym" then lname = lname.name end
    local lam = E.sym(lname)
    if r == 0 then return E.num(1) end
    -- B0 = I
    local B = {}
    for i = 1, r do
        local row = {}
        for j = 1, r do row[j] = (i == j) and E.num(1) or E.num(0) end
        B[i] = row
    end
    local coeffs = {}
    for k = 1, r do
        -- AB = A * B
        local AB = {}
        for i = 1, r do
            local row = {}
            for j = 1, r do
                local acc = E.num(0)
                for t = 1, r do
                    local a, b = rows[i][t], B[t][j]
                    if not is_zero(a) and not is_zero(b) then
                        acc = E.add(acc, E.mul(a, b))
                    end
                end
                row[j] = acc
            end
            AB[i] = row
        end
        local tr = E.num(0)
        for i = 1, r do tr = E.add(tr, AB[i][i]) end
        local ck = E.mul(tr, E.rat(-1, k))
        coeffs[k] = ck
        -- B = AB + ck*I
        for i = 1, r do
            for j = 1, r do
                if i == j then
                    B[i][j] = E.add(AB[i][j], ck)
                else
                    B[i][j] = AB[i][j]
                end
            end
        end
    end
    local terms = { E.pow(lam, E.num(r)) }
    -- 按 c_k * lambda^(r-k) 组装各项; 零系数跳过, 常数项与一次项单独处理
    for k = 1, r do
        local ck = coeffs[k]
        if not is_zero(ck) then
            local p = r - k
            local term
            if p == 0 then
                term = ck
            elseif p == 1 then
                term = E.mul(ck, lam)
            else
                term = E.mul(ck, E.pow(lam, E.num(p)))
            end
            terms[#terms + 1] = term
        end
    end
    if #terms == 1 then return terms[1] end
    return try_expand(E.add(terms))
end

-- 特征值:
--   1x1 / 三角(含对角)矩阵直接给出;
--   2x2 用求根公式 (tr ± sqrt(tr^2 - 4det))/2;
--   n>=3 先尝试 cas.solve.roots(charpoly, "lambda"), 不可用/失败则返回未求值 call("eigenvalues", M)
-- @param A 节点 方阵节点
-- @return 节点 vector 节点（特征值）或未求值的 call 节点
function M.eigenvalues(A)
    local rows, r, c = to_rows(A, "eigenvalues")
    if r ~= c then fail("eigenvalues requires a square matrix, got " .. r .. "x" .. c) end
    if r == 0 then return E.vector() end
    if r == 1 then return E.vector({ rows[1][1] }) end
    -- 三角/对角捷径
    local upper, lower = true, true
    for i = 1, r do
        for j = 1, r do
            if i > j and not is_zero(rows[i][j]) then upper = false end
            if i < j and not is_zero(rows[i][j]) then lower = false end
        end
    end
    if upper or lower then
        local vals = {}
        for i = 1, r do vals[i] = rows[i][i] end
        return E.vector(vals)
    end
    if r == 2 then
        local a, b = rows[1][1], rows[1][2]
        local c2, d = rows[2][1], rows[2][2]
        local tr = E.add(a, d)
        local det = E.sub(E.mul(a, d), E.mul(b, c2))
        local disc = E.sub(E.pow(tr, E.num(2)), E.mul(E.num(4), det))
        local sq = E.sqrt(disc)
        local two = E.num(2)
        local l1 = E.div(E.add(tr, sq), two)
        local l2 = E.div(E.sub(tr, sq), two)
        return E.vector({ l1, l2 })
    end
    -- n >= 3: 尝试 solve 模块
    local okS, S = pcall(require, "cas.solve")
    if okS and type(S) == "table" and type(S.roots) == "function" then
        local poly = M.charpoly(A, "lambda")
        local okR, res = pcall(S.roots, poly, "lambda")
        if okR and type(res) == "table" and res.k == "vector" then
            return res
        end
    end
    return E.call("eigenvalues", A)
end

------------------------------------------------------------------------------
-- 逐元素运算
------------------------------------------------------------------------------

-- elementwise(A, B, op): 逐元素运算
-- @param A 节点 矩阵节点
-- @param B 节点 同维矩阵节点, 或标量节点（对标量广播）
-- @param op 字符串 运算名: "add"|"subtract"|"multiply"|"divide"|"power" 及其别名
-- @return 节点 与 A 同尺寸的矩阵节点
function M.elementwise(A, B, op)
    local ar, ac, ai = as_matrix(A, "elementwise")
    local b_scalar = not (type(B) == "table" and B.k == "matrix")
    local bi
    if b_scalar then B = norm_entry(B) end
    if not b_scalar then
        local br, bc, bitems = as_matrix(B, "elementwise")
        if ar ~= br or ac ~= bc then
            fail("elementwise dimension mismatch: " .. ar .. "x" .. ac .. " vs " .. br .. "x" .. bc)
        end
        bi = bitems
    end
    local name = tostring(op)
    local fn
    if name == "add" or name == "plus" or name == "+" then
        -- 逐元素加法闭包
        fn = function(a, b) return E.add(a, b) end
    elseif name == "subtract" or name == "sub" or name == "-" or name == "minus" then
        -- 逐元素减法闭包
        fn = function(a, b) return E.sub(a, b) end
    elseif name == "multiply" or name == "mul" or name == "*" then
        -- 逐元素乘法闭包
        fn = function(a, b) return E.mul(a, b) end
    elseif name == "divide" or name == "div" or name == "/" then
        -- 逐元素除法闭包
        fn = function(a, b) return E.div(a, b) end
    elseif name == "power" or name == "pow" or name == "^" then
        -- 逐元素乘幂闭包
        fn = function(a, b) return E.pow(a, b) end
    else
        fail("elementwise: unknown op '" .. name .. "' (expected add/subtract/multiply/divide/power)")
    end
    local out = {}
    for i = 1, ar * ac do
        local b = b_scalar and B or bi[i]
        out[i] = fn(ai[i], b)
    end
    return E.matrix(ar, ac, out)
end

-- Frobenius 范数 sqrt(sum x_ij^2) (实数域)
-- @param A 节点 矩阵节点
-- @return 节点 范数表达式（平方根节点）
function M.norm(A)
    local _, _, ai = as_matrix(A, "norm")
    local acc = E.num(0)
    for i = 1, #ai do
        local x = ai[i]
        acc = E.add(acc, E.mul(x, x))
    end
    return E.sqrt(acc)
end

------------------------------------------------------------------------------
-- 别名
------------------------------------------------------------------------------
-- 短别名: 行列式 / 逆 / 伴随 / 迹 / 求解 / 对角矩阵
M.det = M.determinant
M.inv = M.inverse
M.adj = M.adjugate
M.tr = M.trace
M.solve_left = M.solve_linear
M.diag = M.diagonal

return M
