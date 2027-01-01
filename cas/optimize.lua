-- cas.optimize: 数值优化 (double 精度)
-- 用途: 提供数值优化求解器，导出 newton_system / broyden / levenberg_marquardt /
--       lbfgs / gradient_descent，统一返回 optimization(...) 结果节点。
--
-- 导出函数签名 (参数 var 可为字符串 "x" 或符号节点; initial 为 vector 节点或 Lua 数组;
-- 表达式参数可为节点/字符串; opts 为 Lua table, 缺省字段用默认值):
--
-- newton_system(f_vector, vars, initial, opts)
--     f_vector: vector 节点或 Lua 数组 (m 个残差表达式), 要求 m == n
--     vars: 变量名数组 / 单个变量名; initial: 初值向量 (n 维)
--     opts: { jacobian = matrix 节点 | function(x)->matrix | nil,
--             max_iterations=100, atol=1e-10, rtol=1e-10 }
--     无 jacobian 时先用 cas.diff 符号求导得到精确 Jacobian, 失败则中心差分
--     返回节点: optimization(stop, vector(解), residual, none, none,
--               iterations, function_evals, jacobian_evals, 0, 0)
--
-- broyden(f_vector, vars, initial, opts)
--     同 newton_system, 但用 Broyden 逆 Jacobian 秩一更新 (初值处取精确 Jacobian 的逆)
--     返回形式同 newton_system (jacobian_evals 计初值处 Jacobian 求值次数)
--
-- levenberg_marquardt(residuals, vars, initial, opts)
--     residuals: m 个残差表达式 (m 可 != n); vars: n 个变量; initial: n 维初值
--     opts: { jacobian=..., max_iterations=100, max_trials=50, damping=1e-3,
--             atol=1e-10, rtol=1e-10, lower=向量|nil, upper=向量|nil }
--     目标 cost = 0.5*||r||^2; 边界内用投影梯度判断收敛 (定义域外分量置 0)
--     返回节点: optimization(stop, vector(解), ||r||, ||投影梯度||, cost,
--               iterations, function_evals, jacobian_evals, 0, 0,
--               residual_count(m), step_rank(rank(J)), rejected_trials(k))
--
-- lbfgs(f_scalar, vars, initial, gradient, opts)
-- gradient_descent(f_scalar, vars, initial, gradient, opts)
--     f_scalar: 标量目标表达式; gradient: vector 节点/Lua 数组 (各分量表达式) 或
--               function(x)->数组; 若为 nil 则用 cas.diff 符号求梯度
--     opts: { max_iterations=100, max_trials=50, atol=1e-10, rtol=1e-10,
--             history=10 (仅 lbfgs) }
--     线搜索: Armijo 回溯 (初值 alpha=1, 每次减半; c1=1e-4), 每轮最多 max_trials 次
--     返回节点: optimization(stop, vector(解), ||梯度||, none, f(解),
--               iterations, 0, 0, objective_evals, gradient_evals)
--
-- stop 名称 (符号): converged | iteration_limit | line_search_failed |
--                    singular_jacobian | stagnation | numerical_failure
-- residual/gradient/objective 不存在时为符号 none (与参考 CLI render 一致)。

local E = require("cas.expr")
local Nd = require("cas.node")
local N = require("cas.numbers")
local R = N.R
local num = require("cas.numeric")

------------------------------------------------------------------------------
-- 常量与输入解析 (内部辅助)
------------------------------------------------------------------------------

local M = {}

-- 判断是否为 AST 节点表（以字符串字段 k 标识种类）（x -> boolean）
local function is_node(x) return type(x) == "table" and type(x.k) == "string" end

-- 从单个变量规格中取出变量名
-- @param v string 或 sym 节点
-- @return string 变量名
local function varname(v)
    if type(v) == "string" then return v end
    if is_node(v) and v.k == "sym" then return v.name end
    error("optimize: variable must be a string or symbol node")
end

-- 解析变量规格为变量名数组；支持单个变量名、变量名数组或 vector 节点
-- @param vars string | sym 节点 | vector 节点 | Lua 数组
-- @return table 变量名字符串数组
local function var_names(vars)
    if type(vars) == "string" or (is_node(vars) and vars.k == "sym") then
        return { varname(vars) }
    end
    if is_node(vars) and vars.k == "vector" then
        local out = {}
        for i, v in ipairs(vars.items) do out[i] = varname(v) end
        return out
    end
    if type(vars) == "table" then
        local out = {}
        for i, v in ipairs(vars) do out[i] = varname(v) end
        return out
    end
    error("optimize: invalid variables specification")
end

-- 把表达式输入统一转换为 AST 节点；数字按整数/浮点分别包装，字符串交给 E.parse
-- @param e 节点 / 表达式字符串 / number
-- @return table AST 节点
local function coerce_expr(e)
    if is_node(e) then return e end
    if type(e) == "string" then return E.parse(e) end
    if type(e) == "number" then
        if math.type(e) == "integer" then return E.num(e) end
        return E.float(e)
    end
    error("optimize: invalid expression")
end

-- 把输入展开为表达式节点数组: vector 节点取元素、Lua 数组逐项转换、标量视为单元素列表
-- @param x vector 节点 / Lua 数组 / 表达式字符串 / number / 单个节点
-- @return table AST 节点数组
local function expr_list(x)
    if is_node(x) then
        if x.k == "vector" then
            local out = {}
            for i, it in ipairs(x.items) do out[i] = it end
            return out
        end
        return { x }
    end
    if type(x) == "table" then
        local out = {}
        for i, it in ipairs(x) do out[i] = coerce_expr(it) end
        return out
    end
    if type(x) == "string" then return expr_list(E.parse(x)) end
    if type(x) == "number" then return { coerce_expr(x) } end
    error("optimize: invalid expression list")
end

-- 把数值输入转换为 Lua number；支持 number、数值节点或表达式字符串
-- @param v 数值输入，可为 nil
-- @param default number|nil v 为 nil 时的返回值
-- @return number
local function num_value(v, default)
    if v == nil then return default end
    if type(v) == "number" then return v end
    -- num 节点取有理数值，float 节点直接取值，其它节点交给 numeric.evaluate_number 求值
    if is_node(v) then
        if v.k == "num" then return R.to_number(v.r) end
        if v.k == "float" then return v.v end
        return num.evaluate_number(v)
    end
    if type(v) == "string" then return num.evaluate_number(E.parse(v)) end
    error("optimize: expected numeric value")
end

-- 把数值输入转换为整数（非整数时向下取整）
-- @param v 数值输入，可为 nil
-- @param default number|nil v 为 nil 时的返回值
-- @return number 整数
local function int_value(v, default)
    if v == nil then return default end
    local n = num_value(v, nil)
    -- 能无损转 integer 就直接转，否则向下取整
    n = math.tointeger(n) or math.floor(n)
    return n
end

-- 把向量输入（vector 节点 / Lua 数组 / 单个值）转成 Lua double 数组
-- @param x vector 节点 / Lua 数组 / 单个数值
-- @return table Lua number 数组
local function to_doubles(x)
    local items
    if is_node(x) then
        if x.k == "vector" then items = x.items else items = { x } end
    elseif type(x) == "table" then
        items = x
    else
        items = { x }
    end
    local out = {}
    for i = 1, #items do out[i] = num_value(items[i], 0) end
    return out
end

-- 把 Lua 数组包装成 vector 节点（arr -> vector 节点）
local function vec_node(arr)
    return E.vector(arr)
end

------------------------------------------------------------------------------
-- 表达式数值求值 (带环境, 避免符号代换开销)
------------------------------------------------------------------------------

-- 数值求值环境可直接识别的内置常量（pi、e、phi）
local CONSTS = {
    pi = math.pi, phi = (1 + math.sqrt(5)) / 2.0, e = math.exp(1),
}

-- 直接在节点树上做数值求值，避开符号代换的开销；自由符号先查环境，再查内置常量
-- @param expr table 表达式 AST 节点
-- @param env table 变量名 -> number 的环境表
-- @return number 求值结果（得到 NaN 时报错）
local function eval_node(expr, env)
    -- 递归求值单棵子树，复用外层的 env；不支持的节点种类直接报错
    -- @param n table AST 节点
    -- @return number 该子树的值
    local function ev(n)
        local k = n.k
        if k == "num" then return R.to_number(n.r)
        elseif k == "float" then return n.v
        elseif k == "sym" then
            -- 自由符号按 环境 -> 内置常量 的顺序解析，两处都没有则报错
            local v = env[n.name]
            if v == nil then v = CONSTS[n.name] end
            if v == nil then error("optimize: cannot evaluate free symbol '" .. tostring(n.name) .. "'") end
            return v
        elseif k == "add" then
            local s = 0.0
            -- add / mul 是变长运算，分别从 0.0 / 1.0 开始归约
            for i = 1, #n.args do s = s + ev(n.args[i]) end
            return s
        elseif k == "mul" then
            local p = 1.0
            for i = 1, #n.args do p = p * ev(n.args[i]) end
            return p
        elseif k == "pow" then
            local b = ev(n.b)
            local ex = ev(n.e)
            -- 负底数配非整数指数在实数域无定义；0 的负数次幂按除零处理
            if b < 0 and ex ~= math.floor(ex) then
                error("optimize: negative base to non-integer power is not real")
            end
            if b == 0 and ex < 0 then error("optimize: division by zero") end
            return b ^ ex
        elseif k == "call" then
            local args = {}
            -- 内置函数调用: 参数先包成 float 节点，交给 numeric.evaluate_number 统一求值
            for i = 1, #n.args do args[i] = Nd.float(ev(n.args[i])) end
            return num.evaluate_number(Nd.call_raw(n.name, args))
        elseif k == "inf" then
            return n.s > 0 and math.huge or -math.huge
        else
            error("optimize: cannot evaluate node kind '" .. tostring(k) .. "'")
        end
    end
    local v = ev(expr)
    -- NaN 结果（如定义域外的运算）直接报错，避免把 NaN 带进优化迭代
    if v ~= v then error("optimize: expression evaluated to NaN") end
    return v
end

-- 把残差表达式数组与变量名列表绑定为系统函数 F(x)
-- @param exprs table 残差表达式节点数组
-- @param names table 变量名字符串数组（与 x 的分量一一对应）
-- @return function (x double 数组) -> double 数组，长度等于表达式个数
local function make_system(exprs, names)
    return function(x)
        local env = {}
        for i = 1, #names do env[names[i]] = x[i] end
        local out = {}
        for i = 1, #exprs do out[i] = eval_node(exprs[i], env) end
        return out
    end
end

-- 把标量表达式与变量名列表绑定为函数 f(x)
-- @param expr table 目标表达式节点
-- @param names table 变量名字符串数组（与 x 的分量一一对应）
-- @return function (x double 数组) -> number
local function make_scalar(expr, names)
    return function(x)
        local env = {}
        for i = 1, #names do env[names[i]] = x[i] end
        return eval_node(expr, env)
    end
end

-- 把矩阵参数（matrix 节点 / 嵌套 Lua 数组）转成 Lua 2D 数组
-- @param m matrix 节点 / 嵌套 Lua 数组
-- @return table 二维 double 数组
-- @return number 行数
-- @return number 列数
local function matrix_to_2d(m)
    if is_node(m) then
        if m.k ~= "matrix" then error("optimize: jacobian must be a matrix") end
        local rows, cols = m.rows, m.cols
        local out = {}
        -- 按行主序 items[(i-1)*cols + j] 还原成按行嵌套表
        for i = 1, rows do
            local row = {}
            for j = 1, cols do row[j] = m.items[(i - 1) * cols + j] end
            out[i] = row
        end
        return out, rows, cols
    end
    if type(m) == "table" and m.rows and m.cols and m.items then
        -- 形如 { rows=, cols=, items= } 的普通表: 先包装成 matrix 节点，再走上面的节点分支
        return matrix_to_2d(Nd.matrix(m.rows, m.cols, m.items))
    end
    if type(m) == "table" then
        -- 嵌套数组: 行数为外层次数，列数取第一行长度
        local rows = #m
        -- 空矩阵视为 0 x 0
        if rows == 0 then return {}, 0, 0 end
        local cols = #m[1]
        return m, rows, cols
    end
    error("optimize: invalid matrix")
end

-- 构造 Jacobian 函数 J(x) -> 2D double 数组
-- 优先级: 显式 opts.jacobian (函数 / matrix 节点 / 嵌套表达式数组) > cas.diff 符号求导 > 中心差分
-- @param jac_arg 用户传入的 opts.jacobian，可为 nil
-- @param exprs table 残差表达式节点数组
-- @param names table 变量名字符串数组
-- @param m number 残差个数（行数）
-- @param n number 变量个数（列数）
-- @return function (x double 数组) -> m x n 的 2D double 数组
local function make_jacobian(jac_arg, exprs, names, m, n)
    if jac_arg ~= nil then
        if type(jac_arg) == "function" then
            -- 函数回调: 每次调用时求值，可返回 matrix 节点或数值二维数组
            return function(x)
                local res = jac_arg(x)
                -- 返回 matrix 节点时先转成 2D 并核对维度，避免后续矩阵运算越界
                if is_node(res) or (type(res) == "table" and res.rows) then
                    local mat, rows, cols = matrix_to_2d(res)
                    if rows ~= m or cols ~= n then
                        error("optimize: jacobian dimensions must be " .. m .. "x" .. n)
                    end
                    local out = {}
                    for i = 1, rows do
                        out[i] = {}
                        for j = 1, cols do out[i][j] = num_value(mat[i][j], 0) end
                    end
                    return out
                end
                -- 直接返回数值二维数组
                local out = {}
                for i = 1, m do
                    out[i] = {}
                    for j = 1, n do out[i][j] = num_value(res[i][j], 0) end
                end
                return out
            end
        end
        -- 提前给出 matrix 节点: 先核对维度，再把元素表达式按行列拆开缓存
        if is_node(jac_arg) and jac_arg.k == "matrix" then
            if jac_arg.rows ~= m or jac_arg.cols ~= n then
                error("optimize: jacobian dimensions must be " .. m .. "x" .. n)
            end
            local entries = {}
            for i = 1, m do
                entries[i] = {}
                for j = 1, n do
                    entries[i][j] = jac_arg.items[(i - 1) * n + j]
                end
            end
            return function(x)
                local env = {}
                for k = 1, n do env[names[k]] = x[k] end
                local out = {}
                for i = 1, m do
                    out[i] = {}
                    for j = 1, n do out[i][j] = eval_node(entries[i][j], env) end
                end
                return out
            end
        end
        -- 嵌套表达式数组: 逐项转成节点后缓存，求值时逐个套 env
        if type(jac_arg) == "table" then
            local out = {}
            for i = 1, m do
                out[i] = {}
                for j = 1, n do out[i][j] = coerce_expr(jac_arg[i][j]) end
            end
            return function(x)
                local env = {}
                for k = 1, n do env[names[k]] = x[k] end
                local res = {}
                for i = 1, m do
                    res[i] = {}
                    for j = 1, n do res[i][j] = eval_node(out[i][j], env) end
                end
                return res
            end
        end
        error("optimize: invalid jacobian option")
    end
    -- 符号求导: 逐项调用 diff.diff；任一项失败都整体回退到中心差分
    local ok, symbolic = pcall(function()
        local diff = require("cas.diff")
        local entries = {}
        for i = 1, m do
            entries[i] = {}
            for j = 1, n do
                entries[i][j] = diff.diff(exprs[i], names[j])
            end
        end
        return entries
    end)
    -- 符号求导成功: 用得到的导数节点构造 Jacobian 求值函数
    if ok then
        return function(x)
            local env = {}
            for k = 1, n do env[names[k]] = x[k] end
            local out = {}
            for i = 1, m do
                out[i] = {}
                for j = 1, n do out[i][j] = eval_node(symbolic[i][j], env) end
            end
            return out
        end
    end
    -- 中心差分回退: 对每个变量做中心差分，步长 h = 1e-6 * (1 + |x_j|) 随变量量级缩放
    local F = make_system(exprs, names)
    return function(x)
        local out = {}
        for i = 1, m do out[i] = {} end
        for j = 1, n do
            local h = 1e-6 * (1 + math.abs(x[j]))
            local xp, xm = {}, {}
            for k = 1, n do xp[k] = x[k]; xm[k] = x[k] end
            xp[j] = x[j] + h
            xm[j] = x[j] - h
            -- 一次差分同时得到第 j 列全部残差的偏导
            local fp, fm = F(xp), F(xm)
            for i = 1, m do out[i][j] = (fp[i] - fm[i]) / (2 * h) end
        end
        return out
    end
end

-- 构造梯度函数 G(x) -> double 数组
-- 优先级: 显式 gradient (函数 / 表达式数组) > cas.diff 符号求导
-- @param grad_arg 用户传入的 gradient，可为 nil
-- @param f_expr table 标量目标表达式节点
-- @param names table 变量名字符串数组
-- @return function (x double 数组) -> 长度等于变量个数的 double 数组
local function make_gradient(grad_arg, f_expr, names)
    if grad_arg ~= nil then
        -- 函数回调: 允许返回 vector 节点或数值数组
        if type(grad_arg) == "function" then
            return function(x)
                local res = grad_arg(x)
                if is_node(res) then
                    if res.k == "vector" then
                        local out = {}
                        for i = 1, #res.items do out[i] = num_value(res.items[i], 0) end
                        return out
                    end
                    error("optimize: gradient function must return a vector")
                end
                local out = {}
                for i = 1, #names do out[i] = num_value(res[i], 0) end
                return out
            end
        end
        -- 表达式形式: 展开成表达式列表后复用 make_system，维度必须与变量数一致
        local exprs = expr_list(grad_arg)
        if #exprs ~= #names then
            error("optimize: gradient dimension mismatch")
        end
        return make_system(exprs, names)
    end
    -- 符号求梯度: 逐变量调用 diff.diff，任一项不支持会直接抛错
    local diff = require("cas.diff")
    local exprs = {}
    for i = 1, #names do exprs[i] = diff.diff(f_expr, names[i]) end
    return make_system(exprs, names)
end

------------------------------------------------------------------------------
-- 线性代数小工具 (内部辅助)
------------------------------------------------------------------------------

-- 欧几里得范数（double 数组 -> number）
local function norm2(v)
    local s = 0.0
    for i = 1, #v do s = s + v[i] * v[i] end
    return math.sqrt(s)
end

-- 用部分主元 Gaussian 消元解 A x = b；复制成增广矩阵后就地消元，不修改入参 A、b
-- @param A table 行数组表示的 n x n 系数矩阵
-- @param b table 右端向量，长度 n
-- @return table|nil 解向量；矩阵奇异或出现 NaN 时返回 nil
local function solve_linear(A, b)
    local n = #A
    -- 先求系数矩阵元素绝对值上界，用于定义相对奇异性阈值
    local scale = 0.0
    local M = {}
    for i = 1, n do
        M[i] = {}
        for j = 1, n do
            local v = A[i][j]
            if math.abs(v) > scale then scale = math.abs(v) end
            M[i][j] = v
        end
        M[i][n + 1] = b[i]
    end
    -- 相对阈值 tol = 1e-14 * scale；scale 为 0 时用 1 兜底
    local tol = 1e-14 * (scale > 0 and scale or 1)
    -- 列主元消元: 每次在剩余行中选当前列绝对值最大的主元
    for col = 1, n do
        local piv, best = col, math.abs(M[col][col])
        for r = col + 1, n do
            local v = math.abs(M[r][col])
            if v > best then best = v; piv = r end
        end
        -- 主元为 NaN 或不超过相对阈值判为奇异
        if best ~= best or best <= tol then return nil end
        if piv ~= col then M[col], M[piv] = M[piv], M[col] end
        local pv = M[col][col]
        -- 用主元行消去下方各行（增广列 n+1 一并更新）
        for r = col + 1, n do
            local f = M[r][col] / pv
            if f ~= 0 then
                for c = col, n + 1 do M[r][c] = M[r][c] - f * M[col][c] end
            end
        end
    end
    -- 回代: 从最后一个方程往上解；主元为 0 或 NaN 同样返回 nil
    local x = {}
    for i = n, 1, -1 do
        local s = M[i][n + 1]
        for j = i + 1, n do s = s - M[i][j] * x[j] end
        local d = M[i][i]
        if d == 0 or d ~= d then return nil end
        x[i] = s / d
    end
    return x
end

-- 用行阶梯消元计算矩阵的数值秩，主元阈值取相对容差
-- @param A table 行数组表示的矩阵
-- @param rows number 行数
-- @param cols number 列数
-- @param tol number|nil 主元阈值；缺省为 1e-10 * 最大元素绝对值
-- @return number 数值秩（整数）
local function matrix_rank(A, rows, cols, tol)
    -- 空矩阵秩为 0；否则先扫描最大元素作为相对容差基准
    if rows == 0 or cols == 0 then return 0 end
    local M, scale = {}, 0.0
    for i = 1, rows do
        M[i] = {}
        for j = 1, cols do
            local v = A[i][j]
            M[i][j] = v
            if math.abs(v) > scale then scale = math.abs(v) end
        end
    end
    -- 全零矩阵直接返回 0，避免容差退化成 0
    if scale == 0 then return 0 end
    tol = tol or (1e-10 * scale)
    local rank = 0
    -- 逐列选主元: 在当前列剩余行里找绝对值超过阈值的最大者，找到就提升秩并消元
    for col = 1, cols do
        local piv, best = nil, tol
        for r = rank + 1, rows do
            local v = math.abs(M[r][col])
            if v > best then best = v; piv = r end
        end
        if piv then
            rank = rank + 1
            if piv ~= rank then M[rank], M[piv] = M[piv], M[rank] end
            local pv = M[rank][col]
            for r = rank + 1, rows do
                local f = M[r][col] / pv
                if f ~= 0 then
                    for c = col, cols do M[r][c] = M[r][c] - f * M[rank][c] end
                end
            end
            -- 秩已等于行数，没有更多主元可找
            if rank == rows then break end
        end
    end
    return rank
end

-- 矩阵乘向量: (m x n 行数组矩阵, 长度 n 的向量) -> 长度 m 的向量
local function mat_vec(A, x)
    local out = {}
    for i = 1, #A do
        local s = 0.0
        for j = 1, #x do s = s + A[i][j] * x[j] end
        out[i] = s
    end
    return out
end

-- 矩阵转置乘向量: A 为 m x n（行数组），返回 A^T x，用于计算 J^T r
-- @param A table m x n 矩阵（行数组）
-- @param m number 行数
-- @param n number 列数
-- @param x table 长度 m 的向量
-- @return table 长度 n 的向量
local function mat_T_vec(A, m, n, x)
    local out = {}
    for j = 1, n do out[j] = 0.0 end
    for i = 1, m do
        local xi = x[i]
        for j = 1, n do out[j] = out[j] + A[i][j] * xi end
    end
    return out
end

-- 读取 opts 中的实数选项，缺省时返回 default（opts, key, default -> number）
local function opt_num(opts, key, default)
    local v = opts[key]
    if v == nil then return default end
    return num_value(v, default)
end

-- 读取 opts 中的整数选项（非整数向下取整），缺省时返回 default（opts, key, default -> number）
local function opt_int(opts, key, default)
    local v = opts[key]
    if v == nil then return default end
    local n = num_value(v, default)
    return math.tointeger(n) or math.floor(n)
end

------------------------------------------------------------------------------
-- 结果节点构造 (内部辅助)
------------------------------------------------------------------------------

-- 按统一约定组装 optimization(...) 节点作为各求解器的返回值
-- @param stop string 停止原因符号名（converged、iteration_limit 等）
-- @param x table 解向量 double 数组
-- @param residual number|nil 残差范数（nil 时输出 none 符号）
-- @param gradient number|nil 梯度或投影梯度范数
-- @param objective number|nil 目标函数值
-- @param iters number 迭代次数
-- @param f_ev number 函数或残差求值次数
-- @param j_ev number Jacobian 或梯度求值次数
-- @param o_ev number 目标函数求值次数（一阶方法用）
-- @param g_ev number 梯度求值次数（一阶方法用）
-- @param extra table|nil 追加在尾部的诊断节点数组（LM 使用）
-- @return table E.call("optimization", ...) 节点
local function result(stop, x, residual, gradient, objective, iters, f_ev, j_ev, o_ev, g_ev, extra)
    local state = {}
    for i = 1, #x do state[i] = E.float(x[i]) end
    -- 诊断量转换: nil -> none 符号，数值 -> float 节点（v -> 节点）
    local function diag(v)
        if v == nil then return E.sym("none") end
        return E.float(v)
    end
    local args = {
        E.sym(stop), vec_node(state), diag(residual), diag(gradient), diag(objective),
        E.num(iters), E.num(f_ev), E.num(j_ev), E.num(o_ev), E.num(g_ev),
    }
    -- 额外诊断参数按顺序追加到 10 个固定字段之后
    if extra then
        for i = 1, #extra do args[#args + 1] = extra[i] end
    end
    return E.call("optimization", args)
end

------------------------------------------------------------------------------
-- 核心导出: Newton 系统 / Broyden
------------------------------------------------------------------------------

-- 校验优化问题的变量数与初值: 至少一个变量、初值维数匹配且全为有限数
-- @param exprs table 残差表达式数组（当前未使用，仅保持统一的校验签名）
-- @param names table 变量名数组
-- @param initial table 初值 double 数组
-- @return number 变量个数 n
local function check_system(exprs, names, initial)
    local n = #names
    if n == 0 then error("optimize: at least one variable required") end
    if #initial ~= n then error("optimize: initial state dimension mismatch") end
    for i = 1, n do
        -- NaN（用 v ~= v 判断）与正负无穷都视为非法初值
        if initial[i] ~= initial[i] or math.abs(initial[i]) == math.huge then
            error("optimize: initial state must be finite numeric")
        end
    end
    return n
end

-- Newton / Broyden 的公共实现，由 kind 选择迭代格式
-- @param kind string "newton" 每轮重算 Jacobian 并解方程；"broyden" 只求一次 Jacobian 逆后做秩一更新
-- @param f_vector vector 节点 / Lua 数组 / 表达式，n 个残差（须为方阵系统）
-- @param vars 变量规格（单个变量名 / 变量名数组 / vector 节点）
-- @param initial table 初值 double 数组，长度 n
-- @param opts table|nil 选项: jacobian, max_iterations, atol, rtol
-- @return table optimization 结果节点
local function newton_like(kind, f_vector, vars, initial, opts)
    opts = opts or {}
    local names = var_names(vars)
    local exprs = expr_list(f_vector)
    local n = check_system(exprs, names, initial)
    if #exprs ~= n then error("optimize: system dimension mismatch (need square system)") end
    local F = make_system(exprs, names)
    local J = make_jacobian(opts.jacobian, exprs, names, n, n)
    local atol = opt_num(opts, "atol", 1e-10)
    local rtol = opt_num(opts, "rtol", 1e-10)
    local max_it = opt_int(opts, "max_iterations", 100)
    local x = {}
    for i = 1, n do x[i] = initial[i] end
    local f_ev, j_ev, iters = 0, 0, 0
    -- 先算初值处残差，并用其范数作为后续相对收敛判据的基准
    local fx = F(x); f_ev = f_ev + 1
    local res = norm2(fx)
    local res0 = res
    local stop = nil
    -- 收敛判据: 当前残差范数 <= atol + rtol * 初始残差范数
    -- @param r number 当前残差范数
    -- @return boolean 是否收敛
    local function converged(r)
        return r <= atol + rtol * res0
    end
    -- 初值已满足绝对容差时直接收敛，不进入迭代
    if res <= atol then stop = "converged" end

    -- Newton 主循环: 每轮解 J delta = -F 并更新 x；Jacobian 奇异时以 singular_jacobian 停止
    if kind == "newton" then
        while not stop and iters < max_it do
            local Jx = J(x); j_ev = j_ev + 1
            local rhs = {}
            for i = 1, n do rhs[i] = -fx[i] end
            local delta = solve_linear(Jx, rhs)
            if not delta then
                stop = "singular_jacobian"
                break
            end
            for i = 1, n do x[i] = x[i] + delta[i] end
            iters = iters + 1
            fx = F(x); f_ev = f_ev + 1
            res = norm2(fx)
            if converged(res) then stop = "converged" end
        end
    else
        -- Broyden: 初值处求 Jacobian 并取逆, 之后秩一更新逆矩阵
        local Jx = J(x); j_ev = j_ev + 1
        local H = {}
        -- 逐列解 J * col = e_j 得到 J^{-1} 的各列，避免单独实现矩阵求逆
        for j = 1, n do
            local e = {}
            for i = 1, n do e[i] = (i == j) and 1.0 or 0.0 end
            -- 任一列求解失败即认定 Jacobian 奇异并停止
            local col = solve_linear(Jx, e)
            if not col then
                stop = "singular_jacobian"
            else
                for i = 1, n do
                    H[i] = H[i] or {}
                    H[i][j] = col[i]
                end
            end
        end
        -- Broyden 主循环: 用当前逆近似 H 走一步，再用 (s, y) 做秩一修正
        while not stop and iters < max_it do
            local delta = mat_vec(H, fx)
            for i = 1, n do delta[i] = -delta[i] end
            local xnew = {}
            for i = 1, n do xnew[i] = x[i] + delta[i] end
            local fnew = F(xnew); f_ev = f_ev + 1
            iters = iters + 1
            local s, y = {}, {}
            for i = 1, n do s[i] = xnew[i] - x[i]; y[i] = fnew[i] - fx[i] end
            -- H <- H + (s - H y) s^T H / (s^T H y)
            local Hy = mat_vec(H, y)
            local diff = {}
            for i = 1, n do diff[i] = s[i] - Hy[i] end
            local sTH = {}
            for j = 1, n do
                local sum = 0.0
                for i = 1, n do sum = sum + s[i] * H[i][j] end
                sTH[j] = sum
            end
            local denom = 0.0
            for i = 1, n do denom = denom + sTH[i] * y[i] end
            -- 分母 s^T H y 为 0、NaN 或过小时跳过更新，避免逆近似被放大到失真
            if denom ~= 0 and denom == denom and math.abs(denom) > 1e-300 then
                for i = 1, n do
                    for j = 1, n do
                        H[i][j] = H[i][j] + diff[i] * sTH[j] / denom
                    end
                end
            end
            x = xnew
            fx = fnew
            res = norm2(fx)
            if converged(res) then stop = "converged" end
        end
    end
    -- 迭代次数用尽仍未收敛时标记 iteration_limit
    if not stop then stop = "iteration_limit" end
    return result(stop, x, res, nil, nil, iters, f_ev, j_ev, 0, 0)
end

-- 导出: Newton 法求解非线性方程组 F(x) = 0
-- @param f_vector vector 节点 / Lua 数组 / 表达式字符串，n 个残差表达式
-- @param vars 变量规格（单个变量名 / 变量名数组 / vector 节点）
-- @param initial vector 节点 / Lua 数组，n 维初值
-- @param opts table|nil 选项: jacobian, max_iterations, atol, rtol
-- @return table optimization 结果节点
function M.newton_system(f_vector, vars, initial, opts)
    return newton_like("newton", f_vector, vars, to_doubles(initial), opts)
end

-- 导出: Broyden 拟 Newton 法求解非线性方程组 F(x) = 0
-- @param f_vector vector 节点 / Lua 数组 / 表达式字符串，n 个残差表达式
-- @param vars 变量规格（单个变量名 / 变量名数组 / vector 节点）
-- @param initial vector 节点 / Lua 数组，n 维初值
-- @param opts table|nil 选项: jacobian, max_iterations, atol, rtol
-- @return table optimization 结果节点（jacobian_evals 计初值处求逆的次数）
function M.broyden(f_vector, vars, initial, opts)
    return newton_like("broyden", f_vector, vars, to_doubles(initial), opts)
end

------------------------------------------------------------------------------
-- 核心导出: Levenberg-Marquardt
------------------------------------------------------------------------------

-- 导出: Levenberg-Marquardt 求解非线性最小二乘 min 0.5 * ||r(x)||^2，支持 m ~= n 与箱式边界
-- @param residuals vector 节点 / Lua 数组 / 表达式，m 个残差表达式
-- @param vars 变量规格（n 个变量）
-- @param initial vector 节点 / Lua 数组，n 维初值
-- @param opts table|nil 选项: jacobian, max_iterations, max_trials, damping, atol, rtol, lower, upper
-- @return table optimization 结果节点（尾部追加 residual_count、step_rank、rejected_trials）
function M.levenberg_marquardt(residuals, vars, initial, opts)
    opts = opts or {}
    local names = var_names(vars)
    local exprs = expr_list(residuals)
    local n = #names
    local m = #exprs
    if n == 0 then error("optimize: at least one variable required") end
    if m == 0 then error("optimize: empty least-squares residual") end
    local x = to_doubles(initial)
    if #x ~= n then error("optimize: initial state dimension mismatch") end
    local F = make_system(exprs, names)
    local J = make_jacobian(opts.jacobian, exprs, names, m, n)
    local atol = opt_num(opts, "atol", 1e-10)
    local rtol = opt_num(opts, "rtol", 1e-10)
    local max_it = opt_int(opts, "max_iterations", 100)
    local max_trials = opt_int(opts, "max_trials", 50)
    local damping = opt_num(opts, "damping", 1e-3)
    -- 阻尼必须为正；非法输入回落到默认值 1e-3
    if damping <= 0 then damping = 1e-3 end
    -- 下界与上界均可选，给出时逐分量约束且维数必须等于 n
    local lower, upper
    if opts.lower ~= nil then lower = to_doubles(opts.lower); if #lower ~= n then error("optimize: LM lower bounds must match dimension") end end
    if opts.upper ~= nil then upper = to_doubles(opts.upper); if #upper ~= n then error("optimize: LM upper bounds must match dimension") end end
    -- 把向量逐分量投影到 [lower, upper] 区间（就地修改并返回）
    -- @param v table double 数组
    -- @return table 投影后的同一数组
    local function clamp(v)
        for i = 1, n do
            if lower and v[i] < lower[i] then v[i] = lower[i] end
            if upper and v[i] > upper[i] then v[i] = upper[i] end
        end
        return v
    end
    clamp(x)

    local f_ev, j_ev, iters, rejected = 0, 0, 0, 0
    -- 计算最小二乘代价 0.5 * sum r_i^2（r double 数组 -> number）
    local function cost_of(r)
        local s = 0.0
        for i = 1, m do s = s + r[i] * r[i] end
        return 0.5 * s
    end
    -- 计算梯度 g = J^T r（Jx 为 m x n 矩阵，r 长度 m -> 长度 n 的数组）
    local function grad_of(Jx, r)
        return mat_T_vec(Jx, m, n, r)
    end
    -- 计算投影梯度: 位于边界且梯度指向可行域外时把该分量置 0
    -- @param g table 原始梯度数组，长度 n
    -- @param xx table 当前点坐标数组，长度 n
    -- @return table 投影后的梯度数组
    local function project(g, xx)
        local out = {}
        for i = 1, n do
            local gi = g[i]
            -- 在下界且梯度为正（沿负梯度走会离开可行域）时该分量置 0；上界反向对称
            if lower and xx[i] <= lower[i] + 1e-14 and gi > 0 then gi = 0.0 end
            if upper and xx[i] >= upper[i] - 1e-14 and gi < 0 then gi = 0.0 end
            out[i] = gi
        end
        return out
    end

    -- 初值处求残差、代价、Jacobian 与投影梯度，并以投影梯度范数作为相对收敛基准
    local r = F(x); f_ev = f_ev + 1
    local cost = cost_of(r)
    local Jx = J(x); j_ev = j_ev + 1
    local g = grad_of(Jx, r)
    local pg = project(g, x)
    local gnorm = norm2(pg)
    local g0 = gnorm
    -- lambda 为叠加到 J^T J 对角线上的阻尼因子，初值取 opts.damping
    local lambda = damping
    local stop = nil
    -- 收敛判据: 投影梯度范数 <= atol + rtol * 初始投影梯度范数（gn -> boolean）
    local function converged(gn)
        return gn <= atol + rtol * g0
    end
    -- 初值已满足一阶最优（投影梯度足够小）时直接收敛
    if gnorm <= atol then stop = "converged" end

    local step_J = Jx
    -- 外层迭代: 每轮从当前点出发尝试若干阻尼值，直到找到可接受步或达到 max_trials
    while not stop and iters < max_it do
        local accepted = false
        local trials = 0
        -- 记录本轮使用的 Jacobian，循环结束后用于计算 step_rank
        step_J = Jx
        -- 内层试探: 失败就增大 lambda 重试，最多 max_trials 次
        while trials < max_trials do
            trials = trials + 1
            -- (J^T J + lambda I) delta = -g
            local A = {}
            for i = 1, n do
                A[i] = {}
                for j = 1, n do
                    local s = 0.0
                    for k = 1, m do s = s + Jx[k][i] * Jx[k][j] end
                    if i == j then s = s + lambda end
                    A[i][j] = s
                end
            end
            local rhs = {}
            for i = 1, n do rhs[i] = -g[i] end
            local delta = solve_linear(A, rhs)
            -- 方程奇异或数值失败: 放大阻尼后重试
            if not delta then
                lambda = lambda * 10
                rejected = rejected + 1
            else
                -- 试探步并投影回边界内
                local xn = {}
                for i = 1, n do xn[i] = x[i] + delta[i] end
                clamp(xn)
                -- 投影后与当前点完全相同说明该方向被边界挡住，同样按失败处理
                local moved = false
                for i = 1, n do
                    if xn[i] ~= x[i] then moved = true; break end
                end
                if not moved then
                    lambda = lambda * 10
                    rejected = rejected + 1
                else
                    local rn = F(xn); f_ev = f_ev + 1
                    local cn = cost_of(rn)
                    local accept = false
                    local updated_j = false
                    -- 接受条件: 新代价有限且严格下降
                    if cn == cn and cn < cost then
                        accept = true
                    elseif cn == cost then
                        -- 代价在 double 下相等 (已到机器精度): 用投影梯度范数是否下降判定
                        -- 代价相等的分支已求过 J(xn)，接受时直接复用，避免重复计算
                        local Jn = J(xn); j_ev = j_ev + 1
                        updated_j = true
                        local gn_raw = grad_of(Jn, rn)
                        local pn = project(gn_raw, xn)
                        if norm2(pn) < gnorm then
                            accept = true
                            Jx = Jn
                            g = gn_raw
                            pg = pn
                            gnorm = norm2(pn)
                        end
                    end
                    -- 接受: 更新状态，阻尼缩小 10 倍并设下限 1e-300 防止下溢
                    if accept then
                        x, r, cost = xn, rn, cn
                        iters = iters + 1
                        lambda = math.max(lambda / 10, 1e-300)
                        if not updated_j then
                            Jx = J(x); j_ev = j_ev + 1
                            g = grad_of(Jx, r)
                            pg = project(g, x)
                            gnorm = norm2(pg)
                        end
                        accepted = true
                        -- 用更新后的投影梯度范数判断收敛
                        if converged(gnorm) then stop = "converged" end
                        break
                    else
                        -- 拒绝: 增大阻尼并计入被拒绝的试探次数
                        lambda = lambda * 10
                        rejected = rejected + 1
                    end
                end
            end
        end
        -- 本轮所有试探都失败: 判定停滞（stagnation）
        if not accepted and not stop then
            stop = "stagnation"
        end
    end
    -- 迭代次数用尽仍未收敛时标记 iteration_limit
    if not stop then stop = "iteration_limit" end

    -- 组装附加诊断量: 残差个数、最后一次 Jacobian 的数值秩、累计被拒绝的试探次数
    local rank = matrix_rank(step_J, m, n)
    local resnorm = norm2(r)
    local extra = {
        E.call("residual_count", E.num(m)),
        E.call("step_rank", E.num(rank)),
        E.call("rejected_trials", E.num(rejected)),
    }
    return result(stop, x, resnorm, gnorm, cost, iters, f_ev, j_ev, 0, 0, extra)
end

------------------------------------------------------------------------------
-- 核心导出: 一阶最小化 (梯度下降 / L-BFGS)
------------------------------------------------------------------------------

-- 一阶最小化公共实现（梯度下降 / L-BFGS），统一用 Armijo 回溯线搜索保证下降
-- @param kind string "lbfgs" 启用 L-BFGS 两循环方向；"gradient" 直接用负梯度方向
-- @param f_scalar 标量目标表达式（节点 / 字符串 / number）
-- @param vars 变量规格（单个变量名 / 变量名数组 / vector 节点）
-- @param initial table 初值 double 数组
-- @param gradient vector 节点 / Lua 数组 / 表达式 / 函数 / nil（nil 时用 cas.diff 符号求梯度）
-- @param opts table|nil 选项: max_iterations, max_trials, atol, rtol, history
-- @return table optimization 结果节点
local function optimize_scalar(kind, f_scalar, vars, initial, gradient, opts)
    -- 允许省略 gradient 直接传 opts: 第 5 个参数是非节点、无数组元素的表时视为 opts
    if opts == nil and type(gradient) == "table" and not is_node(gradient) and gradient[1] == nil then
        opts = gradient
        gradient = nil
    end
    opts = opts or {}
    local names = var_names(vars)
    local n = #names
    if n == 0 then error("optimize: at least one variable required") end
    local x = to_doubles(initial)
    if #x ~= n then error("optimize: initial state dimension mismatch") end
    local f_expr = coerce_expr(f_scalar)
    local F = make_scalar(f_expr, names)
    local G = make_gradient(gradient, f_expr, names)
    local atol = opt_num(opts, "atol", 1e-10)
    local rtol = opt_num(opts, "rtol", 1e-10)
    local max_it = opt_int(opts, "max_iterations", 100)
    local max_trials = opt_int(opts, "max_trials", 50)
    local history = opt_int(opts, "history", 10)
    -- 历史长度至少为 1，否则 L-BFGS 永远无法积累曲率信息
    if history < 1 then history = 1 end

    local f_ev, g_ev, iters = 0, 0, 0
    -- 初值处求目标值与梯度，并以初始梯度范数作为相对收敛基准
    local f = F(x); f_ev = f_ev + 1
    local g = G(x); g_ev = g_ev + 1
    local gnorm = norm2(g)
    local g0 = gnorm
    local stop = nil
    -- 收敛判据: 梯度范数 <= atol + rtol * 初始梯度范数（gn -> boolean）
    local function converged(gn)
        return gn <= atol + rtol * g0
    end
    -- 初值梯度已足够小时直接收敛，不进入线搜索
    if gnorm <= atol then stop = "converged" end

    -- L-BFGS 历史 (s, y, rho)
    -- 三组平行数组保存最近 history 组 (s_k, y_k, rho_k = 1 / (s_k^T y_k))
    local S_hist, Y_hist, RHO = {}, {}, {}
    -- L-BFGS 两循环递推: 用历史 (s, y, rho) 近似计算 H * q
    -- @param q table 长度 n 的向量（通常为 -g）
    -- @return table 长度 n 的向量 H * q，作为搜索方向的候选
    local function two_loop(q)
        local k = #S_hist
        local alpha = {}
        local qv = {}
        for i = 1, n do qv[i] = q[i] end
        -- 第一轮倒序: alpha_i = rho_i * s_i^T q，并更新 q <- q - alpha_i * y_i
        for i = k, 1, -1 do
            local s, y = S_hist[i], Y_hist[i]
            local dot = 0.0
            for j = 1, n do dot = dot + s[j] * qv[j] end
            alpha[i] = RHO[i] * dot
            for j = 1, n do qv[j] = qv[j] - alpha[i] * y[j] end
        end
        -- 初始 Hessian 缩放 gamma = s^T y / y^T y
        local gamma = 1.0
        if k > 0 then
            local s, y = S_hist[k], Y_hist[k]
            local sy, yy = 0.0, 0.0
            for j = 1, n do sy = sy + s[j] * y[j]; yy = yy + y[j] * y[j] end
            if yy > 0 then gamma = sy / yy end
            -- 曲率非正或出现 NaN 时退回单位缩放，保持正定
            if gamma <= 0 or gamma ~= gamma then gamma = 1.0 end
        end
        -- 第二轮正序: beta_i = rho_i * y_i^T r，再累加 s_i * (alpha_i - beta_i)
        local r = {}
        for j = 1, n do r[j] = gamma * qv[j] end
        for i = 1, k do
            local s, y = S_hist[i], Y_hist[i]
            local dot = 0.0
            for j = 1, n do dot = dot + y[j] * r[j] end
            local beta = RHO[i] * dot
            for j = 1, n do
                r[j] = r[j] + s[j] * (alpha[i] - beta)
            end
        end
        return r
    end

    -- 主循环: 每轮确定搜索方向后用 Armijo 回溯找一个可接受步长
    while not stop and iters < max_it do
        -- 搜索方向: L-BFGS 用两循环结果，梯度下降直接用 -g；首次迭代没有历史时也退回 -g
        local d = {}
        if kind == "lbfgs" and #S_hist > 0 then
            local neg = {}
            for i = 1, n do neg[i] = -g[i] end
            d = two_loop(neg)
        else
            for i = 1, n do d[i] = -g[i] end
        end
        -- 保证下降方向
        local gd = 0.0
        for i = 1, n do gd = gd + g[i] * d[i] end
        -- 方向非下降（gd >= 0）或为 NaN 时退回最速下降，保证回溯线搜索有下降可用
        if not (gd < 0) or gd ~= gd then
            for i = 1, n do d[i] = -g[i] end
            gd = 0.0
            for i = 1, n do gd = gd + g[i] * d[i] end
        end
        -- Armijo 回溯: 初值 alpha = 1，每次失败减半，最多 max_trials 次
        local alpha = 1.0
        local accepted = false
        -- Armijo 常数 c1 = 1e-4（充分下降条件: f(x + alpha d) <= f + c1 * alpha * g^T d）
        local c1 = 1e-4
        for trial = 1, max_trials do
            local xn = {}
            for i = 1, n do xn[i] = x[i] + alpha * d[i] end
            local fn
            -- 试探点可能落在定义域外（如 log 负数），用 pcall 兜住求值异常，视该步失败
            local ok = pcall(function() fn = F(xn) end)
            f_ev = f_ev + 1
            -- 仅当函数值有限（非 NaN、非无穷）且满足 Armijo 充分下降时接受该步
            if ok and fn == fn and math.abs(fn) ~= math.huge and fn <= f + c1 * alpha * gd then
                local gn = G(xn); g_ev = g_ev + 1
                -- L-BFGS 历史更新 (仅 kind=="lbfgs")
                if kind == "lbfgs" then
                    local s, y = {}, {}
                    local sy = 0.0
                    for i = 1, n do
                        s[i] = xn[i] - x[i]
                        y[i] = gn[i] - g[i]
                        sy = sy + s[i] * y[i]
                    end
                    -- 仅当 s^T y > 0（曲率正定条件）才记录新对，保证 H 正定
                    if sy > 0 then
                        S_hist[#S_hist + 1] = s
                        Y_hist[#Y_hist + 1] = y
                        RHO[#RHO + 1] = 1.0 / sy
                        if #S_hist > history then
                            table.remove(S_hist, 1)
                            table.remove(Y_hist, 1)
                            table.remove(RHO, 1)
                        end
                    end
                end
                -- 接受: 更新状态与迭代计数，并检查收敛
                x, f, g = xn, fn, gn
                gnorm = norm2(g)
                iters = iters + 1
                accepted = true
                if converged(gnorm) then stop = "converged" end
                break
            end
            -- 不满足 Armijo 条件时步长减半重试
            alpha = alpha * 0.5
        end
        -- 本轮所有回溯步都被拒绝: 线搜索失败，停止迭代
        if not accepted then
            stop = "line_search_failed"
            break
        end
    end
    -- 迭代次数用尽仍未收敛时标记 iteration_limit
    if not stop then stop = "iteration_limit" end
    return result(stop, x, gnorm, nil, f, iters, 0, 0, f_ev, g_ev)
end

-- 导出: 用 L-BFGS（有限内存拟 Newton）加 Armijo 回溯线搜索最小化标量目标
-- @param f_scalar 标量目标表达式（节点 / 字符串 / number）
-- @param vars 变量规格（单个变量名 / 变量名数组 / vector 节点）
-- @param initial vector 节点 / Lua 数组，初值
-- @param gradient vector 节点 / Lua 数组 / 表达式 / 函数 / nil（nil 时用 cas.diff 符号求梯度）
-- @param opts table|nil 选项: max_iterations, max_trials, atol, rtol, history
-- @return table optimization 结果节点
function M.lbfgs(f_scalar, vars, initial, gradient, opts)
    return optimize_scalar("lbfgs", f_scalar, vars, to_doubles(initial), gradient, opts)
end

-- 导出: 用最速下降加 Armijo 回溯线搜索最小化标量目标
-- @param f_scalar 标量目标表达式（节点 / 字符串 / number）
-- @param vars 变量规格（单个变量名 / 变量名数组 / vector 节点）
-- @param initial vector 节点 / Lua 数组，初值
-- @param gradient vector 节点 / Lua 数组 / 表达式 / 函数 / nil（nil 时用 cas.diff 符号求梯度）
-- @param opts table|nil 选项: max_iterations, max_trials, atol, rtol
-- @return table optimization 结果节点
function M.gradient_descent(f_scalar, vars, initial, gradient, opts)
    return optimize_scalar("gradient", f_scalar, vars, to_doubles(initial), gradient, opts)
end

return M
