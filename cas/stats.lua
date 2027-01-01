-- cas.stats: 统计量 / 分布 / 随机数 (double + 精确有理数统计)
--
-- 导出函数签名:
--
-- statistics(values, opts) -> 节点
--     values: vector 节点或 Lua 数组 (观测值, 可为精确有理数/浮点/常量表达式)
--     opts = { method = "mean"|"median"|"quantile"|"variance_population"|
--                            "variance_sample"|"stddev_population"|"stddev_sample"|
--                            "covariance_population"|"covariance_sample"|
--                            "correlation_population"|"correlation_sample",
--              paired = vector (成对统计量必需), probability = 节点/数值 (quantile 必需) }
--     全为精确有理数时用有理数精确计算 (方差/协方差/相关系数尽可能精确;
--     stddev/correlation 若开方不精确则返回 float 节点), 否则用 double。
--     返回 num/float 节点。
--
-- statistics_matrix(m, method) -> 节点
--     m: matrix 节点 (rows x cols 观测矩阵)
--     method = "column_mean" (返回 vector) | "covariance_population"|
--              "covariance_sample"|"correlation_population"|"correlation_sample"
--              (返回 cols x cols matrix 节点)
--
-- histogram(values, bins) -> 节点
--     bins: 正整数; 返回 call("histogram", vector(edges...), vector(counts...))
--     等宽分箱 [edge_i, edge_{i+1}), 最后一个箱闭区间; min==max 时全部计入第 1 箱。
--
-- distribution(params, opts) -> 节点 (float, 离散分位数返回整数 num)
--     params: vector 节点或 Lua 数组, 按分布顺序:
--       normal(mu,sigma) student_t(df) chi_squared(df) f(d1,d2)
--       gamma(shape,scale) beta(a,b) binomial(p) poisson(lambda)
--     opts = { family = "normal"|"student_t"|"chi_squared"|"f"|"gamma"|"beta"|
--                         "binomial"|"poisson",
--              operation = "density"|"cdf"|"quantile" (默认 "density"),
--              argument = 节点/数值 (连续: x 或概率 p),
--              count = 整数 (离散: 计数 k 或分位点搜索),
--              trials = 整数 (binomial 必需),
--              max_iterations = 分位数/离散二分最大迭代 (默认 200) }
--
-- random(params, opts) -> 节点 (连续分布 float, 离散分布整数 num)
--     opts = { family = "uniform"|"normal"|"exponential"|"gamma"|"beta"|
--                         "chi_squared"|"student_t"|"f"|"poisson"|"binomial",
--              seed = 整数或十进制字符串 (默认 0), trials = binomial 必需,
--              jump = n, long_jump = n (可选, 对齐参考 RNG 流跳转) }
--     params 顺序: uniform(lo,hi) normal(mu,sigma) exponential(rate) gamma(shape,scale)
--                  beta(a,b) chi_squared(df) student_t(df) f(d1,d2)
--                  poisson(lambda) binomial(p)
--     随机核心严格对齐参考: xoshiro256** + splitmix64 种子, jump/long_jump 多项式,
--     random_uniform 以 (next>>11)*2^-53 (double 近似; 参考 100 位十进制无法在 double 复现)。
--     同 seed 同结果。分布采样算法与参考 lmmc (任意精度) 在具体数值上不保证逐位一致。
--
-- random_vector(bounds_vector, count, seed) -> vector 节点
--     bounds: vector(lo,hi) 或 Lua {lo,hi}; count 个 [lo,hi) 均匀样本。
-- random_words(count, seed) -> vector 节点 (count 个无符号 64 位原始输出, 精确整数 num)
-- random_words_str(count, seed, opts) -> Lua 字符串数组 (同样的 xoshiro256** 流, 返回精确的
--     无符号 64 位十进制字符串, 用于超过 2^63-1 的完整 64 位字)
-- random_integer(lower, upper, seed) -> num 节点 (闭区间均匀整数, 64 位)
-- random_shuffle(vector, seed) -> vector 节点 (Fisher-Yates 降序, j = next % (i+1))
-- random_choice(vector, seed) -> 元素节点 (index = next % n)
--     以上 seed 之后的 jump/long_jump 无入口, 保持参考基本语义。

local E = require("cas.expr")
local Nd = require("cas.node")
local N = require("cas.numbers")
local R = N.R
local num = require("cas.numeric")

local M = {}

-- 主要导出: M.statistics, M.statistics_matrix, M.histogram
--           M.distribution, M.random, M.random_words, M.random_words_str
--           M.random_vector, M.random_integer, M.random_shuffle, M.random_choice

------------------------------------------------------------------------------
-- 节点与数值校验工具
------------------------------------------------------------------------------

-- 是否为 AST 节点（判断是否有字符串类型标记 k, 参数 -> 布尔）
local function is_node(x) return type(x) == "table" and type(x.k) == "string" end

-- 把 number / 字符串 / 节点统一转成节点, 非有限浮点直接报错
-- @param x number|string|node 待转换的输入
-- @return node 对应的 AST 节点
local function coerce_node(x)
    if is_node(x) then return x end
    if type(x) == "number" then
        if x ~= x or x == math.huge or x == -math.huge then
            error("statistics: expected finite numeric value")
        end
        return E.num(x)
    end
    if type(x) == "string" then return E.parse(x) end
    error("statistics: expected a number, string or expression node")
end

-- 节点求值并转成 double, 失败或非有限值时报统计错误
-- @param e node 观测值节点
-- @return number 有限的 Lua double
local function node_double(e)
    local ok, v = pcall(num.evaluate_number, e)
    if not ok then error("statistics: observation is not a finite real numeric value") end
    if v ~= v or v == math.huge or v == -math.huge then
        error("statistics: observation is not a finite real numeric value")
    end
    return v
end

-- 取向量项: vector 节点或 Lua 数组
-- @param values node|table vector 节点或 Lua 数组
-- @param what string|nil 报错前缀（默认 "statistics"）
-- @return table, boolean 条目数组, 恒为 true（保留第二个返回值以兼容旧调用）
local function vector_items(values, what)
    what = what or "statistics"
    if is_node(values) then
        if values.k ~= "vector" then error(what .. ": requires an explicit vector") end
        return values.items, true
    end
    if type(values) == "table" then
        local out = {}
        for i = 1, #values do out[i] = coerce_node(values[i]) end
        return out, true
    end
    error(what .. ": requires an explicit vector")
end

-- 是否全部为精确有理数 num 节点（参数 nodes 数组 -> 布尔）
local function all_exact(nodes)
    for i = 1, #nodes do
        local n = nodes[i]
        if not (n.k == "num") then return false end
    end
    return true
end

-- 把 Lua number 按其十进制最短表示转成 Rat; 非有限值返回 nil（参数 number -> Rat|nil）
local function rat_of_number_or_float(x)
    if type(x) ~= "number" then return nil end
    if x ~= x or math.abs(x) == math.huge then return nil end
    local s = string.format("%.17g", x)
    return R.from_string(s)
end

-- 从 num / float 节点取精确有理值, 其余节点返回 nil（节点 -> Rat|nil）
local function node_exact_rat(e)
    if e.k == "num" then return e.r end
    if e.k == "float" then return rat_of_number_or_float(e.v) end
    return nil
end

-- 包装为 float 节点, NaN 视为数值失败（double -> float 节点）
local function wrap_float(v)
    if v ~= v then error("statistics: numerical failure (NaN)") end
    return E.float(v)
end

------------------------------------------------------------------------------
-- 精确有理数统计
------------------------------------------------------------------------------

local RZERO, RONE = R.zero, R.one

-- 有理数求和（Rat 数组 -> Rat）
local function rsum(xs)
    local s = RZERO
    for i = 1, #xs do s = R.add(s, xs[i]) end
    return s
end

-- 有理数升序排序（返回新数组, 不改动入参）
-- @param xs Rat 数组
-- @return table 排好序的 Rat 数组
local function rsort(xs)
    local out = {}
    for i = 1, #xs do out[i] = xs[i] end
    table.sort(out, function(a, b) return R.cmp(a, b) < 0 end)
    return out
end

-- 有理数均值（Rat 数组 -> Rat）
local function rmean(xs)
    return R.div(rsum(xs), R.rat(#xs, 1))
end

-- 线性插值分位数: 秩 = p*(n-1), 在相邻次序统计量间按小数部分加权
-- @param sorted table 已升序排列的 Rat 数组
-- @param p Rat 概率（0..1）
-- @return Rat 分位数值
local function rquantile(sorted, p)
    local n = #sorted
    if n == 1 then return sorted[1] end
    local rank = R.mul(p, R.rat(n - 1, 1))
    local fl = R.floor(rank) -- Rat integer
    local idx = R.to_number(fl)
    if idx >= n - 1 then return sorted[n] end
    local weight = R.sub(rank, fl)
    local lo, hi = sorted[idx + 1], sorted[idx + 2]
    return R.add(lo, R.mul(weight, R.sub(hi, lo)))
end

-- 有理数方差（先求均值再累加平方偏差, 避免大数相消）
-- @param xs table Rat 数组
-- @param sample boolean true 为样本方差（除以 n-1）, false 为总体方差（除以 n）
-- @return Rat 方差
local function rvar(xs, sample)
    local m = rmean(xs)
    local s = RZERO
    for i = 1, #xs do
        local d = R.sub(xs[i], m)
        s = R.add(s, R.mul(d, d))
    end
    local div = #xs - (sample and 1 or 0)
    return R.div(s, R.rat(div, 1))
end

-- 有理数协方差（双中心化后累加乘积）
-- @param xs table 第一组 Rat 数组
-- @param ys table 第二组 Rat 数组（等长）
-- @param sample boolean true 为样本协方差（除以 n-1）, false 为总体协方差
-- @return Rat 协方差
local function rcov(xs, ys, sample)
    local mx, my = rmean(xs), rmean(ys)
    local s = RZERO
    for i = 1, #xs do
        s = R.add(s, R.mul(R.sub(xs[i], mx), R.sub(ys[i], my)))
    end
    local div = #xs - (sample and 1 or 0)
    return R.div(s, R.rat(div, 1))
end

-- 开方: 能开尽则返回精确 num 节点, 否则退回 float 节点
-- @param r Rat 被开方数
-- @return node num 或 float 节点
local function exact_sqrt_or_float(r)
    local s = R.sqrt(r)
    if s then return E.num(s) end
    return wrap_float(math.sqrt(R.to_number(r)))
end

-- 精确路径统计量派发
-- @param xs table 观测值的 Rat 数组
-- @param method string 统计量名称
-- @param ys table|nil 成对统计所需的第二组 Rat 数组
-- @param p Rat|nil quantile 的概率
-- @return node num/float 节点
local function summarize_exact(xs, method, ys, p)
    local n = #xs
    if method == "mean" then
        return E.num(rmean(xs))
    elseif method == "median" then
        return E.num(rquantile(rsort(xs), R.rat(1, 2)))
    elseif method == "quantile" then
        return E.num(rquantile(rsort(xs), p))
    elseif method == "variance_population" then
        return E.num(rvar(xs, false))
    elseif method == "variance_sample" then
        if n < 2 then error("statistics: insufficient observations") end
        return E.num(rvar(xs, true))
    elseif method == "stddev_population" then
        return exact_sqrt_or_float(rvar(xs, false))
    elseif method == "stddev_sample" then
        if n < 2 then error("statistics: insufficient observations") end
        return exact_sqrt_or_float(rvar(xs, true))
    elseif method == "covariance_population" or method == "covariance_sample" then
        if #ys ~= n then error("statistics: paired samples require equal-sized vectors") end
        local sample = method == "covariance_sample"
        if sample and n < 2 then error("statistics: insufficient observations") end
        return E.num(rcov(xs, ys, sample))
    elseif method == "correlation_population" or method == "correlation_sample" then
        if #ys ~= n then error("statistics: paired samples require equal-sized vectors") end
        local sample = method == "correlation_sample"
        if sample and n < 2 then error("statistics: insufficient observations") end
        local mx, my = rmean(xs), rmean(ys)
        local xx, yy, xy = RZERO, RZERO, RZERO
        for i = 1, n do
            local dx, dy = R.sub(xs[i], mx), R.sub(ys[i], my)
            xx = R.add(xx, R.mul(dx, dx))
            yy = R.add(yy, R.mul(dy, dy))
            xy = R.add(xy, R.mul(dx, dy))
        end
        if R.cmp(xx, RZERO) <= 0 or R.cmp(yy, RZERO) <= 0 then
            error("statistics: correlation requires positive variances")
        end
        -- 相关系数分母 = sqrt(xx*yy); 开不尽时退回 double 计算比值
        local denom = R.sqrt(R.mul(xx, yy))
        if denom then return E.num(R.div(xy, denom)) end
        return wrap_float(R.to_number(xy) / math.sqrt(R.to_number(xx) * R.to_number(yy)))
    end
    error("statistics: unknown statistic '" .. tostring(method) .. "'")
end

------------------------------------------------------------------------------
-- double 统计
------------------------------------------------------------------------------

-- double 路径统计量派发（两遍法求方差, 避免大均值下的相消误差）
-- @param xs table double 数组
-- @param method string 统计量名称
-- @param ys table|nil 成对统计所需的第二组 double 数组
-- @param pd number|nil quantile 的概率
-- @return node float 节点
local function summarize_double(xs, method, ys, pd)
    local n = #xs
    if method == "mean" then
        local s = 0.0
        for i = 1, n do s = s + xs[i] end
        return wrap_float(s / n)
    elseif method == "median" or method == "quantile" then
        local p = (method == "median") and 0.5 or pd
        local sorted = {}
        for i = 1, n do sorted[i] = xs[i] end
        table.sort(sorted)
        if n == 1 then return wrap_float(sorted[1]) end
        local rank = p * (n - 1)
        local lo = math.floor(rank)
        if lo >= n - 1 then return wrap_float(sorted[n]) end
        local w = rank - lo
        return wrap_float(sorted[lo + 1] + w * (sorted[lo + 2] - sorted[lo + 1]))
    elseif method == "variance_population" or method == "variance_sample" then
        local sample = method == "variance_sample"
        if sample and n < 2 then error("statistics: insufficient observations") end
        local m = 0.0
        for i = 1, n do m = m + xs[i] end
        m = m / n
        local s = 0.0
        for i = 1, n do local d = xs[i] - m; s = s + d * d end
        return wrap_float(s / (n - (sample and 1 or 0)))
    elseif method == "stddev_population" or method == "stddev_sample" then
        local sample = method == "stddev_sample"
        if sample and n < 2 then error("statistics: insufficient observations") end
        local m = 0.0
        for i = 1, n do m = m + xs[i] end
        m = m / n
        local s = 0.0
        for i = 1, n do local d = xs[i] - m; s = s + d * d end
        return wrap_float(math.sqrt(s / (n - (sample and 1 or 0))))
    elseif method == "covariance_population" or method == "covariance_sample" then
        if #ys ~= n then error("statistics: paired samples require equal-sized vectors") end
        local sample = method == "covariance_sample"
        if sample and n < 2 then error("statistics: insufficient observations") end
        local mx, my = 0.0, 0.0
        for i = 1, n do mx = mx + xs[i]; my = my + ys[i] end
        mx, my = mx / n, my / n
        local s = 0.0
        for i = 1, n do s = s + (xs[i] - mx) * (ys[i] - my) end
        return wrap_float(s / (n - (sample and 1 or 0)))
    elseif method == "correlation_population" or method == "correlation_sample" then
        if #ys ~= n then error("statistics: paired samples require equal-sized vectors") end
        local sample = method == "correlation_sample"
        if sample and n < 2 then error("statistics: insufficient observations") end
        local mx, my = 0.0, 0.0
        for i = 1, n do mx = mx + xs[i]; my = my + ys[i] end
        mx, my = mx / n, my / n
        local xx, yy, xy = 0.0, 0.0, 0.0
        for i = 1, n do
            local dx, dy = xs[i] - mx, ys[i] - my
            xx = xx + dx * dx; yy = yy + dy * dy; xy = xy + dx * dy
        end
        if xx <= 0 or yy <= 0 then error("statistics: correlation requires positive variances") end
        return wrap_float(xy / math.sqrt(xx * yy))
    end
    error("statistics: unknown statistic '" .. tostring(method) .. "'")
end

------------------------------------------------------------------------------
-- statistics / statistics_matrix
------------------------------------------------------------------------------

-- 成对统计量名称集合（这些方法必须提供 opts.paired）
local PAIRED = {
    covariance_population = true, covariance_sample = true,
    correlation_population = true, correlation_sample = true,
}

-- 统计量入口: 观测全为精确有理数时走有理数精确路径, 否则走 double 路径
-- @param values node|table vector 节点或 Lua 观测数组
-- @param opts table 选项: method, paired（成对统计必需）, probability（quantile 必需）
-- @return node num 或 float 节点
function M.statistics(values, opts)
    opts = opts or {}
    local method = opts.method
    if type(method) ~= "string" then error("statistics: method is required") end
    local items = vector_items(values, "statistics")
    if #items == 0 then error("statistics: insufficient observations") end
    if PAIRED[method] and opts.paired == nil then
        error("statistics: paired statistic requires two vectors")
    end
    local yitems
    if PAIRED[method] then
        yitems = vector_items(opts.paired, "statistics")
        if #yitems ~= #items then error("statistics: paired samples require equal-sized vectors") end
    end
    local prob_node
    if method == "quantile" then
        if opts.probability == nil then error("statistics: quantile requires a probability") end
        prob_node = coerce_node(opts.probability)
    end
    local exact = all_exact(items) and (not yitems or all_exact(yitems))
    if exact then
        local xs = {}
        for i = 1, #items do xs[i] = items[i].r end
        local ys
        if yitems then
            ys = {}
            for i = 1, #yitems do ys[i] = yitems[i].r end
        end
        if method == "quantile" then
            local p = node_exact_rat(prob_node)
            if p then
                if R.cmp(p, RZERO) < 0 or R.cmp(p, RONE) > 0 then
                    error("statistics: quantile probability must be between zero and one")
                end
                return summarize_exact(xs, method, ys, p)
            end
            -- 概率为非精确常量: 走 double
        else
            return summarize_exact(xs, method, ys, nil)
        end
    end
    local xs = {}
    for i = 1, #items do xs[i] = node_double(items[i]) end
    local ys
    if yitems then
        ys = {}
        for i = 1, #yitems do ys[i] = node_double(yitems[i]) end
    end
    local pd
    if method == "quantile" then
        pd = node_double(prob_node)
        if pd < 0 or pd > 1 or pd ~= pd then
            error("statistics: quantile probability must be between zero and one")
        end
    end
    return summarize_double(xs, method, ys, pd)
end

-- 按列的矩阵统计量名称集合
local MATRIX_METHODS = {
    column_mean = true, covariance_population = true, covariance_sample = true,
    correlation_population = true, correlation_sample = true,
}

-- 按列计算统计量: column_mean 返回 vector, 其余返回 cols x cols 矩阵
-- @param m node|table 矩阵节点（或 {items, rows, cols} 的 Lua 表）
-- @param method string MATRIX_METHODS 中的方法名
-- @return node vector（列均值）或 matrix（协方差/相关矩阵）
function M.statistics_matrix(m, method)
    if not MATRIX_METHODS[method] then
        error("statistics_matrix: unknown matrix statistic '" .. tostring(method) .. "'")
    end
    local mat, rows, cols
    if is_node(m) then
        if m.k ~= "matrix" then error("statistics_matrix: requires a matrix") end
        mat, rows, cols = m.items, m.rows, m.cols
    elseif type(m) == "table" and m.rows and m.cols and m.items then
        mat, rows, cols = m.items, m.rows, m.cols
    else
        error("statistics_matrix: requires a matrix")
    end
    if rows < 1 or cols < 1 then error("statistics_matrix: insufficient observations") end
    local sample = (method == "covariance_sample" or method == "correlation_sample")
    if sample and rows < 2 then error("statistics_matrix: insufficient observations") end

    local nodes = {}
    local exact = true
    for i = 1, rows * cols do
        local it = mat[i]
        if not is_node(it) then it = coerce_node(it) end
        nodes[i] = it
        if it.k ~= "num" then exact = false end
    end

    local cols_items = {}
    for j = 1, cols do
        local col = {}
        for i = 1, rows do col[i] = nodes[(i - 1) * cols + j] end
        cols_items[j] = col
    end

    if method == "column_mean" then
        local out = {}
        for j = 1, cols do
            if exact then
                local xs = {}
                for i = 1, rows do xs[i] = cols_items[j][i].r end
                out[j] = E.num(rmean(xs))
            else
                local xs = {}
                for i = 1, rows do xs[i] = node_double(cols_items[j][i]) end
                out[j] = summarize_double(xs, "mean")
            end
        end
        return E.vector(out)
    end

    local correlation = (method == "correlation_population" or method == "correlation_sample")
    if exact then
        local rcols = {}
        for j = 1, cols do
            rcols[j] = {}
            for i = 1, rows do rcols[j][i] = cols_items[j][i].r end
        end
        local values = {}
        local values_float = {}
        -- 同时记录精确节点与对应的 double 近似（值本身是 float 时供未使用）
        local function setval(idx, node, fv)
            values[idx] = node
            values_float[idx] = fv
        end
        -- 协方差/相关矩阵对称: 只算上三角, 下三角直接复用
        for r = 1, cols do
            for c = 1, cols do
                local idx = (r - 1) * cols + c
                if c < r then
                    values[idx] = values[(c - 1) * cols + r]
                    values_float[idx] = values_float[(c - 1) * cols + r]
                else
                    if correlation then
                        local mr, mc = rmean(rcols[r]), rmean(rcols[c])
                        local xx, yy, xy = RZERO, RZERO, RZERO
                        for i = 1, rows do
                            local dr, dc = R.sub(rcols[r][i], mr), R.sub(rcols[c][i], mc)
                            xx = R.add(xx, R.mul(dr, dr))
                            yy = R.add(yy, R.mul(dc, dc))
                            xy = R.add(xy, R.mul(dr, dc))
                        end
                        if R.cmp(xx, RZERO) <= 0 or R.cmp(yy, RZERO) <= 0 then
                            error("statistics_matrix: correlation requires positive variances")
                        end
                        local den = R.sqrt(R.mul(xx, yy))
                        if den then
                            local v = R.div(xy, den)
                            setval(idx, E.num(v), R.to_number(v))
                        else
                            local fv = R.to_number(xy) / math.sqrt(R.to_number(xx) * R.to_number(yy))
                            setval(idx, E.float(fv), fv)
                        end
                    else
                        local v = rcov(rcols[r], rcols[c], sample)
                        setval(idx, E.num(v), R.to_number(v))
                    end
                end
            end
        end
        return E.matrix(cols, cols, values)
    end

    -- double 路径
    local dcols = {}
    for j = 1, cols do
        dcols[j] = {}
        for i = 1, rows do dcols[j][i] = node_double(cols_items[j][i]) end
    end
    local values = {}
    for r = 1, cols do
        for c = 1, cols do
            local idx = (r - 1) * cols + c
            if c < r then
                values[idx] = values[(c - 1) * cols + r]
            elseif correlation then
                local v = summarize_double(dcols[r], "correlation_" .. (sample and "sample" or "population"), dcols[c])
                values[idx] = v
            else
                local v = summarize_double(dcols[r], "covariance_" .. (sample and "sample" or "population"), dcols[c])
                values[idx] = v
            end
        end
    end
    return E.matrix(cols, cols, values)
end

------------------------------------------------------------------------------
-- histogram
------------------------------------------------------------------------------

-- 直方图: 等宽分箱 [edge_i, edge_{i+1}), 最后一箱闭区间; 所有观测相等时全部计入第 1 箱
-- @param values node|table vector 节点或 Lua 观测数组
-- @param bins integer|node|string 正整数箱数
-- @return node call("histogram", vector(edges...), vector(counts...))
function M.histogram(values, bins)
    bins = math.tointeger(tonumber(bins) or (is_node(bins) and node_double(bins)) or 0)
    if not bins or bins < 1 then error("histogram: bins must be a positive integer") end
    local items = vector_items(values, "histogram")
    if #items == 0 then error("histogram: insufficient observations") end
    local exact = all_exact(items)
    local edges, counts = {}, {}
    for i = 1, bins do counts[i] = 0 end
    if exact then
        local xs = {}
        for i = 1, #items do xs[i] = items[i].r end
        local sorted = rsort(xs)
        local mn, mx = sorted[1], sorted[#sorted]
        for i = 0, bins do
            edges[i + 1] = R.add(mn, R.mul(R.div(R.sub(mx, mn), R.rat(bins, 1)), R.rat(i, 1)))
        end
        if R.cmp(mn, mx) == 0 then
            counts[1] = #xs
        else
            for i = 1, #xs do
                local rel = R.div(R.sub(xs[i], mn), R.sub(mx, mn))
                local pos = R.mul(rel, R.rat(bins, 1))
                local idx = R.to_number(R.floor(pos))
                if idx >= bins then idx = bins - 1 end
                if idx < 0 then idx = 0 end
                counts[idx + 1] = counts[idx + 1] + 1
            end
        end
        local ev, cv = {}, {}
        for i = 1, bins + 1 do ev[i] = E.num(edges[i]) end
        for i = 1, bins do cv[i] = E.num(counts[i]) end
        return E.call("histogram", E.vector(ev), E.vector(cv))
    end
    -- double 路径
    local xs = {}
    for i = 1, #items do xs[i] = node_double(items[i]) end
    local mn, mx = xs[1], xs[1]
    for i = 2, #xs do
        if xs[i] < mn then mn = xs[i] end
        if xs[i] > mx then mx = xs[i] end
    end
    for i = 0, bins do
        edges[i + 1] = mn + (mx - mn) * i / bins
    end
    if mn == mx then
        counts[1] = #xs
    else
        for i = 1, #xs do
            local idx = math.floor((xs[i] - mn) / (mx - mn) * bins)
            if idx >= bins then idx = bins - 1 end
            if idx < 0 then idx = 0 end
            counts[idx + 1] = counts[idx + 1] + 1
        end
    end
    local ev, cv = {}, {}
    for i = 1, bins + 1 do ev[i] = E.float(edges[i]) end
    for i = 1, bins do cv[i] = E.num(counts[i]) end
    return E.call("histogram", E.vector(ev), E.vector(cv))
end

------------------------------------------------------------------------------
-- 特殊函数与分布
------------------------------------------------------------------------------

local PI = math.pi
local SQRT2 = math.sqrt(2)
local SQRT2PI = math.sqrt(2 * PI)
local lgamma = num.log_gamma
local erfc = num.erfc
local erf = num.erf

-- 标准正态密度 phi(z)（z double -> double）
local function norm_pdf_z(z) return math.exp(-0.5 * z * z) / SQRT2PI end
-- 标准正态分布函数 Phi(z), 用 erfc 避免尾部相消（z double -> double）
local function norm_cdf_z(z) return 0.5 * erfc(-z / SQRT2) end

-- 标准正态分位数（Acklam 有理逼近 + 两步 Halley 修正）
-- @param p number 概率（0..1）
-- @return number 分位数; p<=0 / p>=1 时返回 -inf / +inf
local function norm_quantile_z(p)
    if p <= 0 then return -math.huge end
    if p >= 1 then return math.huge end
    local A = { -3.969683028665376e+01, 2.209460984245205e+02, -2.759285104469687e+02,
                1.383577518672690e+02, -3.066479806614716e+01, 2.506628277459239e+00 }
    local B = { -5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02,
                6.680131188771972e+01, -1.328068155288572e+01 }
    local C = { -7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00,
                -2.549732539343734e+00, 4.374664141464968e+00, 2.938163982698783e+00 }
    local D = { 7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e+00,
                3.754408661907416e+00 }
    local plow, phigh = 0.02425, 1 - 0.02425
    local x
    if p < plow then
        local q = math.sqrt(-2 * math.log(p))
        x = (((((C[1]*q + C[2])*q + C[3])*q + C[4])*q + C[5])*q + C[6]) /
            ((((D[1]*q + D[2])*q + D[3])*q + D[4])*q + 1)
    elseif p <= phigh then
        local q = p - 0.5
        local r = q * q
        x = (((((A[1]*r + A[2])*r + A[3])*r + A[4])*r + A[5])*r + A[6]) * q /
            (((((B[1]*r + B[2])*r + B[3])*r + B[4])*r + B[5])*r + 1)
    else
        local q = math.sqrt(-2 * math.log(1 - p))
        x = -(((((C[1]*q + C[2])*q + C[3])*q + C[4])*q + C[5])*q + C[6]) /
            ((((D[1]*q + D[2])*q + D[3])*q + D[4])*q + 1)
    end
    -- Newton  refinement (2 steps)
    for _ = 1, 2 do
        local e = norm_cdf_z(x) - p
        local pdf = norm_pdf_z(x)
        if pdf > 0 and pdf == pdf then
            local u = e / pdf
            x = x - u / (1 + x * u / 2)
        end
    end
    return x
end

-- 正则化不完全 gamma P(a,x)
-- @param a number 形状参数（正）
-- @param x number 自变量
-- @return number P(a,x), 取整到 [0,1]
local function gammainc_P(a, x)
    if x <= 0 then return 0.0 end
    if a <= 0 then error("distribution: gamma parameter must be positive") end
    local logpref = a * math.log(x) - x - lgamma(a)
    if x < a + 1 then
        -- x 较小时用级数, x 较大时用连分式, 保证两边都快速收敛
        local ap = a
        local sum = 1.0 / ap
        local del = sum
        for _ = 1, 1000 do
            ap = ap + 1
            del = del * x / ap
            sum = sum + del
            if math.abs(del) <= math.abs(sum) * 1e-17 then break end
        end
        local r = sum * math.exp(logpref)
        if r < 0 then r = 0 end
        if r > 1 then r = 1 end
        return r
    else
        local b = x + 1 - a
        local c = 1e300
        local d = 1 / b
        local h = d
        for i = 1, 1000 do
            local an = -i * (i - a)
            b = b + 2
            d = an * d + b
            if math.abs(d) < 1e-300 then d = 1e-300 end
            c = b + an / c
            if math.abs(c) < 1e-300 then c = 1e-300 end
            d = 1 / d
            local del = d * c
            h = h * del
            if math.abs(del - 1) <= 1e-16 then break end
        end
        local q = math.exp(logpref) * h
        if q < 0 then q = 0 end
        if q > 1 then q = 1 end
        return 1 - q
    end
end

-- 不完全 beta 的连分式（修正 Lentz 迭代）
-- @param a number, b number 形状参数（正）
-- @param x number 自变量（0..1）
-- @return number 连分式值
local function betacf(a, b, x)
    local qab, qap, qam = a + b, a + 1, a - 1
    local c = 1.0
    local d = 1 - qab * x / qap
    if math.abs(d) < 1e-300 then d = 1e-300 end
    d = 1 / d
    local h = d
    for m = 1, 500 do
        local m2 = 2 * m
        local aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1 + aa * d
        if math.abs(d) < 1e-300 then d = 1e-300 end
        c = 1 + aa / c
        if math.abs(c) < 1e-300 then c = 1e-300 end
        d = 1 / d
        h = h * d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1 + aa * d
        if math.abs(d) < 1e-300 then d = 1e-300 end
        c = 1 + aa / c
        if math.abs(c) < 1e-300 then c = 1e-300 end
        d = 1 / d
        local del = d * c
        h = h * del
        if math.abs(del - 1) <= 1e-16 then break end
    end
    return h
end

-- 正则化不完全 beta I_x(a,b)
-- @param a number, b number 形状参数（正）
-- @param x number 自变量（0..1）
-- @return number I_x(a,b), 取整到 [0,1]
local function betainc(a, b, x)
    if x <= 0 then return 0.0 end
    if x >= 1 then return 1.0 end
    local bt = math.exp(lgamma(a + b) - lgamma(a) - lgamma(b) + a * math.log(x) + b * math.log(1 - x))
    local r
    -- 连分式在 x 偏小时收敛快, 否则用对称恒等式换到 1-x 一侧计算
    if x < (a + 1) / (a + b + 2) then
        r = bt * betacf(a, b, x) / a
    else
        r = 1 - bt * betacf(b, a, 1 - x) / b
    end
    if r < 0 then r = 0 end
    if r > 1 then r = 1 end
    return r
end

-- 把数值/字符串/节点转成 Lua 整数, 否则报错
-- @param v number|string|node 待转换值
-- @param name string 错误信息中的参数名
-- @return integer 整数值
local function to_integer_arg(v, name)
    if type(v) == "number" then
        if math.type(v) == "integer" then return v end
        local i = math.tointeger(v)
        if i then return i end
    elseif is_node(v) then
        local d = node_double(v)
        local i = math.tointeger(d)
        if i then return i end
    elseif type(v) == "string" then
        local i = math.tointeger(tonumber(v))
        if i then return i end
    end
    error("stats: " .. tostring(name) .. " must be an integer")
end

-- 按分布族构造 { pdf, cdf, quantile?, continuous, ... } 描述表
-- @param family string 分布族名
-- @param params table double 参数数组（已按族顺序排列）
-- @param opts table 选项（binomial 需要 opts.trials）
-- @return table 分布描述表, 含 pdf/cdf 闭包与 continuous 标记
local function make_family(family, params, opts)
    -- 校验参数个数, 不符即报错（参数个数 -> 无返回）
    local function need(n)
        if #params ~= n then
            error("distribution: family '" .. family .. "' expects " .. n .. " parameter(s)")
        end
    end
    if family == "normal" then
        need(2)
        local mu, sigma = params[1], params[2]
        if sigma <= 0 then error("distribution: normal sigma must be positive") end
        -- 正态分布密度 pdf(x)
        local function pdf(x) return norm_pdf_z((x - mu) / sigma) / sigma end
        -- 正态分布 CDF, 经标准化后复用标准正态
        local function cdf(x) return norm_cdf_z((x - mu) / sigma) end
        -- 正态分位数, 直接解析反函数
        local function q(p) return mu + sigma * norm_quantile_z(p) end
        return { pdf = pdf, cdf = cdf, quantile = q, continuous = true }
    elseif family == "student_t" then
        need(1)
        local df = params[1]
        if df <= 0 then error("distribution: student_t df must be positive") end
        local lg = lgamma((df + 1) / 2) - lgamma(df / 2) - 0.5 * math.log(df * PI)
        -- student_t 密度, 预先在 lg 中合并对数归一化常数
        local function pdf(x) return math.exp(lg - ((df + 1) / 2) * math.log(1 + x * x / df)) end
        -- student_t CDF, 先经 t^2 变换再化为不完全 beta
        local function cdf(x)
            if x == 0 then return 0.5 end
            local t = df / (df + x * x)
            if x > 0 then return 1 - 0.5 * betainc(df / 2, 0.5, t) end
            return 0.5 * betainc(df / 2, 0.5, t)
        end
        return { pdf = pdf, cdf = cdf, continuous = true, symmetric = true }
    elseif family == "chi_squared" then
        need(1)
        local df = params[1]
        if df <= 0 then error("distribution: chi_squared df must be positive") end
        local k = df / 2
        -- 卡方密度（对数形式计算, 避免大数溢出）
        local function pdf(x)
            if x <= 0 then return 0 end
            return math.exp((k - 1) * math.log(x) - x / 2 - k * math.log(2) - lgamma(k))
        end
        -- 卡方 CDF 化为正则化不完全 gamma P(k, x/2)
        local function cdf(x)
            if x <= 0 then return 0 end
            return gammainc_P(k, x / 2)
        end
        return { pdf = pdf, cdf = cdf, continuous = true, lower = 0 }
    elseif family == "f" then
        need(2)
        local d1, d2 = params[1], params[2]
        if d1 <= 0 or d2 <= 0 then error("distribution: f degrees of freedom must be positive") end
        local logB = lgamma(d1 / 2) + lgamma(d2 / 2) - lgamma((d1 + d2) / 2)
        -- F 分布密度, 用对数形式累加避免中间溢出
        local function pdf(x)
            if x <= 0 then return 0 end
            local a, b = d1 * x, d2
            return math.exp(0.5 * (d1 * math.log(a) + d2 * math.log(b) - (d1 + d2) * math.log(a + b))
                - math.log(x) - logB)
        end
        -- F 分布 CDF 经 t = d1*x/(d1*x+d2) 化为不完全 beta
        local function cdf(x)
            if x <= 0 then return 0 end
            local t = d1 * x / (d1 * x + d2)
            return betainc(d1 / 2, d2 / 2, t)
        end
        return { pdf = pdf, cdf = cdf, continuous = true, lower = 0 }
    elseif family == "gamma" then
        need(2)
        local shape, scale = params[1], params[2]
        if shape <= 0 or scale <= 0 then error("distribution: gamma parameters must be positive") end
        -- gamma 分布密度（对数形式）
        local function pdf(x)
            if x <= 0 then return 0 end
            return math.exp((shape - 1) * math.log(x) - x / scale - lgamma(shape) - shape * math.log(scale))
        end
        -- gamma 分布 CDF = P(shape, x/scale)
        local function cdf(x)
            if x <= 0 then return 0 end
            return gammainc_P(shape, x / scale)
        end
        return { pdf = pdf, cdf = cdf, continuous = true, lower = 0 }
    elseif family == "beta" then
        need(2)
        local a, b = params[1], params[2]
        if a <= 0 or b <= 0 then error("distribution: beta parameters must be positive") end
        local logB = lgamma(a) + lgamma(b) - lgamma(a + b)
        -- beta 分布密度; x 落在 (0,1) 外时密度为 0（退化情形另行处理）
        local function pdf(x)
            if x <= 0 or x >= 1 then
                if x == 0 and a == 1 then return 1 / (math.exp(math.log(1)) * 1) end
                return 0
            end
            return math.exp((a - 1) * math.log(x) + (b - 1) * math.log(1 - x) - logB)
        end
        -- beta 分布 CDF = I_x(a,b)
        local function cdf(x)
            if x <= 0 then return 0 end
            if x >= 1 then return 1 end
            return betainc(a, b, x)
        end
        return { pdf = pdf, cdf = cdf, continuous = true, lower = 0, upper = 1 }
    elseif family == "binomial" then
        need(1)
        local p = params[1]
        local n = opts.trials
        if n == nil then error("distribution: binomial requires opts.trials") end
        n = to_integer_arg(n, "trials")
        if n < 0 then error("distribution: binomial trials must be nonnegative") end
        if p < 0 or p > 1 then error("distribution: binomial probability must be in [0,1]") end
        -- 二项分布概率质量函数（k 为成功次数; 用对数阶乘避免组合数溢出）
        local function pdf(k)
            if k < 0 or k > n or k ~= math.floor(k) then return 0 end
            if p == 0 then return (k == 0) and 1 or 0 end
            if p == 1 then return (k == n) and 1 or 0 end
            local lc = lgamma(n + 1) - lgamma(k + 1) - lgamma(n - k + 1)
            return math.exp(lc + k * math.log(p) + (n - k) * math.log(1 - p))
        end
        -- 二项分布 CDF, 借助不完全 beta 恒等式一次算出
        local function cdf(k)
            if k < 0 then return 0 end
            if k >= n then return 1 end
            if p == 0 then return 1 end
            if p == 1 then return 0 end
            return betainc(n - k, k + 1, 1 - p)
        end
        return { pdf = pdf, cdf = cdf, continuous = false, pmax = n }
    elseif family == "poisson" then
        need(1)
        local lambda = params[1]
        if lambda < 0 then error("distribution: poisson lambda must be nonnegative") end
        -- Poisson 概率质量函数
        local function pdf(k)
            if k < 0 or k ~= math.floor(k) then return 0 end
            if lambda == 0 then return (k == 0) and 1 or 0 end
            return math.exp(k * math.log(lambda) - lambda - lgamma(k + 1))
        end
        -- Poisson CDF = 1 - Q(k+1, lambda), Q 为不完全 gamma 的补函数
        local function cdf(k)
            if k < 0 then return 0 end
            if lambda == 0 then return 1 end
            return 1 - gammainc_P(k + 1, lambda)
        end
        return { pdf = pdf, cdf = cdf, continuous = false }
    end
    error("distribution: unknown distribution family '" .. tostring(family) .. "'")
end

-- 连续分布分位数: 二分求 CDF 的反函数
-- @param fam table make_family 返回的分布描述
-- @param p number 概率（0..1）
-- @param max_iter integer 二分最大迭代次数
-- @return number 分位数
local function continuous_quantile(fam, p, max_iter)
    if p <= 0 then return fam.lower or -math.huge end
    if p >= 1 then return fam.upper or math.huge end
    -- 支撑集为 [0,1] 的分布（beta）直接在区间上二分
    if fam.upper == 1 and fam.lower == 0 then
        local lo, hi = 0.0, 1.0
        for _ = 1, max_iter do
            local mid = 0.5 * (lo + hi)
            if fam.cdf(mid) < p then lo = mid else hi = mid end
        end
        return 0.5 * (lo + hi)
    end
    local lo, hi
    if fam.symmetric then
        -- 对称分布取对称区间 [-1,1], 否则从 [0,1] 开始
        lo, hi = -1.0, 1.0
        local guard = 0
        -- 端点扩张求解区间: 每步翻倍, 用计数器防止无界循环
        while fam.cdf(lo) > p and guard < 500 do lo = lo * 2; guard = guard + 1 end
        guard = 0
        while fam.cdf(hi) < p and guard < 500 do hi = hi * 2; guard = guard + 1 end
    else
        lo, hi = 0.0, 1.0
        local guard = 0
        while fam.cdf(hi) < p and guard < 1000 do hi = hi * 2; guard = guard + 1 end
    end
    for _ = 1, max_iter do
        local mid = 0.5 * (lo + hi)
        if fam.cdf(mid) < p then lo = mid else hi = mid end
        if hi - lo <= 1e-16 * math.max(1.0, math.abs(mid)) then break end
    end
    return 0.5 * (lo + hi)
end

-- 离散分布分位数: 整数二分找最小满足 CDF(k) >= p 的 k
-- @param fam table 离散分布的描述表（须含 cdf, 可选 pmax）
-- @param p number 概率（0..1）
-- @param max_iter integer 保留参数（当前实现不需要）
-- @return integer 分位点
local function discrete_quantile(fam, p, max_iter)
    if p <= 0 then return 0 end
    if p >= 1 then
        if fam.pmax then return fam.pmax end
        error("distribution: poisson quantile requires probability in (0,1)")
    end
    local lo, hi = 0, 1
    local guard = 0
    while fam.cdf(hi) < p and guard < 200 do hi = hi * 2; guard = guard + 1 end
    while lo < hi do
        local mid = (lo + hi) // 2
        if fam.cdf(mid) >= p then hi = mid else lo = mid + 1 end
    end
    return lo
end

-- double 转节点, 无穷大转成 inf 节点（double -> float/inf 节点）
local function node_from_real(v)
    if v ~= v then error("distribution: numerical failure (NaN)") end
    if v == math.huge then return E.inf(1) end
    if v == -math.huge then return E.inf(-1) end
    return E.float(v)
end

-- 分布入口: 密度 / 累积分布 / 分位数
-- @param params node|table vector 节点或 Lua 参数数组（顺序随分布族而定）
-- @param opts table { family, operation="density"|"cdf"|"quantile", argument, count,
--               trials, max_iterations }
-- @return node 连续分布返回 float 节点（分位数可为 inf）, 离散分位数返回整数 num 节点
function M.distribution(params, opts)
    opts = opts or {}
    local family = opts.family
    if type(family) ~= "string" then error("distribution: --family is required") end
    local pitems = vector_items(params, "distribution")
    local pvals = {}
    for i = 1, #pitems do pvals[i] = node_double(coerce_node(pitems[i])) end
    local fam = make_family(family, pvals, opts)
    local operation = opts.operation or "density"
    local max_iter = 200
    if opts.max_iterations ~= nil then
        max_iter = to_integer_arg(opts.max_iterations, "max_iterations")
        if max_iter < 1 then error("distribution: max_iterations must be positive") end
    end
    if operation == "density" then
        if fam.continuous then
            if opts.argument == nil then error("distribution: continuous density requires opts.argument") end
            local x = node_double(coerce_node(opts.argument))
            return E.float(fam.pdf(x))
        else
            if opts.count == nil then error("distribution: discrete density requires opts.count") end
            local k = to_integer_arg(opts.count, "count")
            return E.float(fam.pdf(k))
        end
    elseif operation == "cdf" then
        if fam.continuous then
            if opts.argument == nil then error("distribution: cdf requires opts.argument") end
            local x = node_double(coerce_node(opts.argument))
            return E.float(fam.cdf(x))
        else
            if opts.count == nil then error("distribution: discrete cdf requires opts.count") end
            local k = to_integer_arg(opts.count, "count")
            return E.float(fam.cdf(k))
        end
    elseif operation == "quantile" then
        if opts.argument == nil then error("distribution: quantile requires opts.argument (probability)") end
        local p = node_double(coerce_node(opts.argument))
        if p ~= p or p < 0 or p > 1 then
            error("distribution: quantile probability must be between zero and one")
        end
        if fam.continuous then
            local x = fam.quantile and fam.quantile(p) or continuous_quantile(fam, p, max_iter)
            return node_from_real(x)
        else
            return E.num(discrete_quantile(fam, p, max_iter))
        end
    end
    error("distribution: unknown operation '" .. tostring(operation) .. "'")
end

------------------------------------------------------------------------------
-- 随机数: xoshiro256** + splitmix64 (与参考 LMCAS RNG 对齐)
------------------------------------------------------------------------------

-- 64 位循环左移（x 为有符号位模式的 64 位整数, k 为位移量 -> 结果）
local function rotl64(x, k)
    return (x << k) | (x >> (64 - k))
end

-- splitmix64 单步: 状态自增 0x9E3779B97F4A7C15 后做三层混合
-- @param state integer 当前状态
-- @return integer, integer 新状态, 64 位伪随输出
local function splitmix_next(state)
    state = state + 0x9E3779B97F4A7C15
    local z = state
    z = (z ~ (z >> 30)) * 0xBF58476D1CE4E5B9
    z = (z ~ (z >> 27)) * 0x94D049BB133111EB
    return state, z ~ (z >> 31)
end

local RNG = {}
RNG.__index = RNG

-- 把 seed 统一成无符号 64 位位模式: 支持整数、十进制字符串和节点
-- @param seed integer|string|node|nil 种子（nil 视为 0）
-- @return integer 有符号 64 位位模式表示的无符号值
local function seed_to_u64(seed)
    if seed == nil then return 0 end
    if type(seed) == "number" then
        local i = math.tointeger(seed)
        if not i then
            i = math.tointeger(math.floor(seed))
        end
        if not i then error("random: seed must be an integer") end
        if i < 0 then error("random: seed must be an unsigned integer") end
        return i
    end
    if is_node(seed) then
        if seed.k == "num" then
            return seed_to_u64(R.tostring(seed.r))
        elseif seed.k == "float" then
            return seed_to_u64(math.tointeger(seed.v) or math.floor(seed.v))
        end
        error("random: invalid seed node")
    end
    if type(seed) == "string" then
        local t = seed:match("^%s*(.-)%s*$")
        if t:sub(1, 1) == "-" then error("random: seed must be an unsigned decimal integer") end
        if not t:match("^%d+$") or #t == 0 then error("random: seed must be an unsigned decimal integer") end
        -- 逐位累加（不用 tonumber 以保留完整的 64 位精度）
        local v = 0
        for i = 1, #t do
            v = v * 10 + (t:byte(i) - 48)
        end
        return v
    end
    error("random: seed must be an integer or decimal string")
end

-- 用 splitmix64 从种子展开出 4 个 xoshiro256** 初始状态字
-- @param seed integer|string|node|nil 种子
-- @return table RNG 对象（自带方法, 经 setmetatable 绑定）
local function new_rng(seed)
    local state = seed_to_u64(seed)
    local s = {}
    -- 状态非全零即可; splitmix64 从一个字顺序派生 4 个字
    local x = state
    for i = 1, 4 do
        local z
        x, z = splitmix_next(x)
        s[i] = z
    end
    return setmetatable({ s = s }, RNG)
end

-- xoshiro256** 核心: 推进状态并输出一个 64 位伪随机字
-- @return integer 64 位字（有符号位模式）
function RNG:next()
    local s = self.s
    local res = rotl64(s[2] * 5, 7) * 9
    local t = s[2] << 17
    s[3] = s[3] ~ s[1]
    s[4] = s[4] ~ s[2]
    s[2] = s[2] ~ s[3]
    s[1] = s[1] ~ s[4]
    s[3] = s[3] ~ t
    s[4] = rotl64(s[4], 45)
    return res
end

-- 0 <= result < 1 的 double 近似: 取高 53 位再乘 2^-53
-- @return number [0,1) 的 double
function RNG:uniform()
    return (self:next() >> 11) * (1.0 / 9007199254740992.0)
end

-- 多项式跳跃系数（与参考实现一致的固定常量）
local JUMP_POLY = {
    0x180ec6d33cfd0aba, 0xd5a61266f0c9392c, 0xa9582618e03fc9aa, 0x39abdc4529b1661c,
}
local LONG_JUMP_POLY = {
    0x76e15d3efefdcbbf, 0xc5004e441c522fb3, 0x77710069854ee241, 0x39109bb02acbe635,
}

-- xoshiro 跳转: 把多项式 poly 对应的 GF(2) 线性组合作用到当前状态上,
-- 等价于向前跳 2^64 步（jump）/ 2^128 步（long_jump）
-- @param poly table 4 个 64 位多项式系数
function RNG:jump_poly(poly)
    local acc = { 0, 0, 0, 0 }
    -- 逐位扫描多项式: 系数为 1 的位把当前状态异或进累加器, 每步推进一步生成器
    for i = 1, 4 do
        local c = poly[i]
        for b = 0, 63 do
            if ((c >> b) & 1) == 1 then
                for k = 1, 4 do acc[k] = acc[k] ~ self.s[k] end
            end
            self:next()
        end
    end
    self.s = acc
end

-- 单次 jump（跳 2^64 步）
function RNG:jump() self:jump_poly(JUMP_POLY) end
-- 单次 long_jump（跳 2^128 步）
function RNG:long_jump() self:jump_poly(LONG_JUMP_POLY) end

-- 按 opts.jump / opts.long_jump 次数推进随机流（参数 opts -> 无返回）
local function apply_stream_options(rng, opts)
    if not opts then return end
    if opts.jump ~= nil then
        local n = to_integer_arg(opts.jump, "jump")
        for _ = 1, n do rng:jump() end
    end
    if opts.long_jump ~= nil then
        local n = to_integer_arg(opts.long_jump, "long_jump")
        for _ = 1, n do rng:long_jump() end
    end
end

-- 无符号 64 位转十进制字符串 (Lua 整数为有符号 64 位)
-- 做法: 拆成高/低 32 位, 每次用 hi 取余并借用高位余数拼低位, 避免 2^64 溢出
-- @param u integer 有符号位模式表示的无符号 64 位数
-- @return string 十进制表示
local function u64_to_string(u)
    if u == 0 then return "0" end
    local B = 4294967296
    local hi = (u >> 32) & 0xFFFFFFFF
    local lo = u & 0xFFFFFFFF
    local digits = {}
    while hi ~= 0 or lo ~= 0 do
        local rem = hi % 10
        hi = hi // 10
        local cur = rem * B + lo
        local d = cur % 10
        lo = cur // 10
        digits[#digits + 1] = string.char(48 + d)
    end
    local out = {}
    for i = #digits, 1, -1 do out[#out + 1] = digits[i] end
    return table.concat(out)
end

-- 64 位字转节点: 非负时给精确 num, 负数（>= 2^63）超出有符号整数范围时退回 float
-- @param u integer 有符号位模式的 64 位字
-- @return node num 或 float 节点
local function u64_node(u)
    if u >= 0 then return E.num(u) end
    -- 无符号 64 位值 > 2^63-1: 超出 Lua 内置有符号整数范围, 以浮点近似节点返回
    -- (精确十进制字面量可用 M.random_words_str 获取)
    return E.float(tonumber(u64_to_string(u)))
end

-- 无符号取模: u (有符号位模式) mod m, 0 <= m <= 2^63-1; m==0 表示 2^64
-- 输入要求: u 视为无符号值, m 为正
-- @param u integer 有符号位模式的 64 位字
-- @param m integer 模数（0 代表 2^64）
-- @return integer [0, m) 内的余数
local function unsigned_mod(u, m)
    if m == 0 then return u end
    local r = u % m -- Lua floor mod: 对正 m 结果非负
    if u < 0 then
        -- 有符号位模式 u_s 代表无符号值 u_s + 2^64; 修正 2^64 mod m
        -- 用 2^32 mod m 的平方再取模, 避免 2^64 在 Lua 整数里溢出
        local b = 4294967296 % m
        r = (r + (b * b) % m) % m
    end
    return r
end

-- 在 [lower, upper] 上取样一个均匀整数
-- @param rng table RNG 对象
-- @param lower integer 下界
-- @param upper integer 上界
-- @return integer 区间内的伪随机整数
local function rand_int_range(rng, lower, upper)
    local width = upper - lower + 1 -- 64 位回绕: 全范围时等于 0
    if width <= 0 then
        -- 全范围或越界: 按位模式映射
        local k = rng:next()
        return lower + k
    end
    local r = unsigned_mod(rng:next(), width)
    return lower + r
end

-- 若参数实为 opts 表则返回它, 否则返回 nil（表 -> 表|nil）
local function maybe_opts(v)
    if type(v) == "table" and not is_node(v) then return v end
    return nil
end

-- 批量无符号 64 位随机字
-- @param count integer|node 个数
-- @param seed integer|string|node|table 种子, 或直接传 opts 表（含 seed 字段）
-- @param opts table|nil { seed, jump, long_jump }
-- @return node vector 节点（每项 num 或 float）
function M.random_words(count, seed, opts)
    local opt = maybe_opts(seed)
    if opt then seed = opt.seed; opts = opt end
    count = to_integer_arg(count, "count")
    if count < 0 then error("random_words: count must be nonnegative") end
    local rng = new_rng(seed)
    apply_stream_options(rng, opts)
    local out = {}
    for i = 1, count do out[i] = u64_node(rng:next()) end
    return E.vector(out)
end

-- 与 random_words 相同的 xoshiro256** 流, 但返回精确的无符号 64 位十进制字符串数组
-- (不经过 Lua 有符号整数节点, 用于 > 2^63-1 的完整 64 位字)
-- @param count integer|node 个数
-- @param seed integer|string|node|table 种子, 或直接传 opts 表
-- @param opts table|nil { seed, jump, long_jump }
-- @return table Lua 字符串数组（不是节点）
function M.random_words_str(count, seed, opts)
    local opt = maybe_opts(seed)
    if opt then seed = opt.seed; opts = opt end
    count = to_integer_arg(count, "count")
    if count < 0 then error("random_words_str: count must be nonnegative") end
    local rng = new_rng(seed)
    apply_stream_options(rng, opts)
    local out = {}
    for i = 1, count do out[i] = u64_to_string(rng:next()) end
    return out
end

-- 闭区间 [lower, upper] 上的均匀随机整数
-- @param lower integer|string|node 下界
-- @param upper integer|string|node 上界（须 >= lower）
-- @param seed integer|string|node|table 种子, 或直接传 opts 表
-- @param opts table|nil { seed, jump, long_jump }
-- @return node 整数 num 节点
function M.random_integer(lower, upper, seed, opts)
    local opt = maybe_opts(seed)
    if opt then seed = opt.seed; opts = opt end
    -- 局部工具: 把 Lua 整数 / 字符串 / 精确 num 节点转成 int64（值, 名称 -> 整数）
    local function int64(v, name)
        if type(v) == "number" then
            local i = math.tointeger(v)
            if i then return i end
        elseif type(v) == "string" then
            local i = math.tointeger(v)
            if i then return i end
            error("random_integer: invalid " .. name)
        elseif is_node(v) and v.k == "num" then
            local s = R.tostring(v.r)
            local i = math.tointeger(s)
            if i then return i end
        end
        error("random_integer: invalid " .. name)
    end
    local lo = int64(lower, "lower")
    local hi = int64(upper, "upper")
    if hi < lo then error("random_integer: upper must be >= lower") end
    local rng = new_rng(seed)
    apply_stream_options(rng, opts)
    return E.num(rand_int_range(rng, lo, hi))
end

-- 生成 count 个 [lo, hi) 均匀样本
-- @param bounds node|table vector(lo, hi) 节点或 Lua 二元数组
-- @param count integer|node 样本个数（正）
-- @param seed integer|string|node|table 种子, 或直接传 opts 表
-- @param opts table|nil { seed, jump, long_jump }
-- @return node vector 节点（各项为 float）
function M.random_vector(bounds, count, seed, opts)
    local opt = maybe_opts(seed)
    if opt then seed = opt.seed; opts = opt end
    local items = vector_items(bounds, "random_vector")
    if #items ~= 2 then error("random_vector: uniform batch requires two endpoints") end
    local lo, hi = node_double(coerce_node(items[1])), node_double(coerce_node(items[2]))
    if hi < lo then error("random_vector: endpoints must be increasing") end
    count = to_integer_arg(count, "count")
    if count < 1 then error("random_vector: count must be positive") end
    local rng = new_rng(seed)
    apply_stream_options(rng, opts)
    local out = {}
    for i = 1, count do
        out[i] = E.float(lo + (hi - lo) * rng:uniform())
    end
    return E.vector(out)
end

-- Fisher-Yates 洗牌（从末尾向前的降序扫描, j = next % i）
-- @param values node|table vector 节点或 Lua 数组
-- @param seed integer|string|node|table 种子, 或直接传 opts 表
-- @param opts table|nil { seed, jump, long_jump }
-- @return node vector 节点（元素顺序被打乱）
function M.random_shuffle(values, seed, opts)
    local opt = maybe_opts(seed)
    if opt then seed = opt.seed; opts = opt end
    local items = vector_items(values, "random_shuffle")
    if #items == 0 then return E.vector({}) end
    local rng = new_rng(seed)
    apply_stream_options(rng, opts)
    local a = {}
    for i = 1, #items do a[i] = items[i] end
    for i = #a, 2, -1 do
        local j = unsigned_mod(rng:next(), i) + 1 -- [1, i]
        a[i], a[j] = a[j], a[i]
    end
    return E.vector(a)
end

-- 等概率随机抽取一个元素（index = next % n）
-- @param values node|table 非空 vector 节点或 Lua 数组
-- @param seed integer|string|node|table 种子, 或直接传 opts 表
-- @param opts table|nil { seed, jump, long_jump }
-- @return node 被选中元素的节点
function M.random_choice(values, seed, opts)
    local opt = maybe_opts(seed)
    if opt then seed = opt.seed; opts = opt end
    local items = vector_items(values, "random_choice")
    if #items == 0 then error("random_choice: requires a nonempty vector") end
    local rng = new_rng(seed)
    apply_stream_options(rng, opts)
    local idx = unsigned_mod(rng:next(), #items) + 1
    return items[idx]
end

-- 采样算法 (double)
-- Box-Muller 标准正态采样（rng -> double）
local function sample_normal(rng)
    local u1 = rng:uniform()
    -- u1 不能为 0（log(0) 无定义）, 夹到最小正正规概率
    if u1 <= 0 then u1 = 1.0 / 9007199254740992.0 end
    local u2 = rng:uniform()
    return math.sqrt(-2 * math.log(u1)) * math.cos(2 * PI * u2)
end

-- Marsaglia-Tsang 法采样 gamma(shape, scale)
-- @param rng table RNG 对象
-- @param shape number 形状参数（正）
-- @param scale number 尺度参数（正）
-- @return number gamma 样本
local function sample_gamma(rng, shape, scale)
    if shape <= 0 or scale <= 0 then error("random: gamma parameters must be positive") end
    if shape < 1 then
        -- shape < 1 时用提升法: 先采 shape+1, 再乘以 U^(1/shape)
        local u = rng:uniform()
        if u <= 0 then u = 1e-300 end
        return sample_gamma(rng, shape + 1, scale) * (u ^ (1 / shape))
    end
    -- shape >= 1: 挤压拒绝采样（拒绝循环用外层 for 限制次数防死循环）
    local d = shape - 1 / 3
    local c = 1 / math.sqrt(9 * d)
    for _ = 1, 10000 do
        local x, v
        repeat
            x = sample_normal(rng)
            v = 1 + c * x
        until v > 0
        v = v * v * v
        local u = rng:uniform()
        if u < 1 - 0.0331 * (x * x) * (x * x) then
            return d * v * scale
        end
        if math.log(u) < 0.5 * x * x + d * (1 - v + math.log(v)) then
            return d * v * scale
        end
    end
    error("random: gamma sampler failed to converge")
end

-- Poisson 采样: lambda 小时用乘积法, 大时用正态近似
-- @param rng table RNG 对象
-- @param lambda number 均值（非负）
-- @return integer 非负整数样本
local function sample_poisson(rng, lambda)
    if lambda < 0 then error("random: poisson lambda must be nonnegative") end
    if lambda == 0 then return 0 end
    if lambda <= 100 then
        -- Knuth 乘积法: 累乘 U 直到乘积 <= e^-lambda
        local L = math.exp(-lambda)
        local k = 0
        local p = 1.0
        repeat
            k = k + 1
            p = p * rng:uniform()
        until p <= L
        return k - 1
    end
    local z = sample_normal(rng)
    local k = math.floor(lambda + math.sqrt(lambda) * z + 0.5)
    if k < 0 then k = 0 end
    return k
end

-- 二项分布采样: n 小时逐次伯努利, n 大时用正态近似
-- @param rng table RNG 对象
-- @param p number 成功概率（0..1）
-- @param n number 试验次数
-- @return integer 成功次数样本（0..n）
local function sample_binomial(rng, p, n)
    if p < 0 or p > 1 then error("random: binomial probability must be in [0,1]") end
    if n <= 1000 then
        local k = 0
        for _ = 1, n do
            if rng:uniform() < p then k = k + 1 end
        end
        return k
    end
    local z = sample_normal(rng)
    local mean, sd = n * p, math.sqrt(n * p * (1 - p))
    local k = math.floor(mean + sd * z + 0.5)
    if k < 0 then k = 0 end
    if k > n then k = n end
    return k
end

-- 各采样分布族所需的参数个数
local RANDOM_FAMILIES = {
    uniform = 2, normal = 2, exponential = 1, gamma = 2, beta = 2,
    chi_squared = 1, student_t = 1, f = 2, poisson = 1, binomial = 1,
}

-- 从指定分布族抽取一个随机样本
-- @param params node|table vector 节点或 Lua 参数数组（顺序见文件头）
-- @param opts table { family, seed, trials（binomial 必需）, jump, long_jump }
-- @return node 连续分布为 float 节点, 离散分布（poisson/binomial）为整数 num 节点
function M.random(params, opts)
    opts = opts or {}
    local family = opts.family
    if type(family) ~= "string" then error("random: family is required") end
    local npar = RANDOM_FAMILIES[family]
    if not npar then error("random: unknown sampling family '" .. family .. "'") end
    local pitems = vector_items(params, "random")
    if #pitems ~= npar then
        error("random: family '" .. family .. "' expects " .. npar .. " parameter(s)")
    end
    local p = {}
    for i = 1, npar do p[i] = node_double(coerce_node(pitems[i])) end
    local rng = new_rng(opts.seed or 0)
    apply_stream_options(rng, opts)
    if family == "uniform" then
        local lo, hi = p[1], p[2]
        if hi < lo then error("random: uniform endpoints must be increasing") end
        return E.float(lo + (hi - lo) * rng:uniform())
    elseif family == "normal" then
        if p[2] <= 0 then error("random: normal sigma must be positive") end
        return E.float(p[1] + p[2] * sample_normal(rng))
    elseif family == "exponential" then
        if p[1] <= 0 then error("random: exponential rate must be positive") end
        -- 用 1-U 避免 U=0 时 log(0)
        local u = 1 - rng:uniform()
        return E.float(-math.log(u) / p[1])
    elseif family == "gamma" then
        return E.float(sample_gamma(rng, p[1], p[2]))
    elseif family == "beta" then
        if p[1] <= 0 or p[2] <= 0 then error("random: beta parameters must be positive") end
        -- X/(X+Y), X~Gamma(a,1), Y~Gamma(b,1) 服从 Beta(a,b)
        local x = sample_gamma(rng, p[1], 1)
        local y = sample_gamma(rng, p[2], 1)
        return E.float(x / (x + y))
    elseif family == "chi_squared" then
        if p[1] <= 0 then error("random: chi_squared df must be positive") end
        -- 卡方(df) = Gamma(df/2, 2)
        return E.float(sample_gamma(rng, p[1] / 2, 2))
    elseif family == "student_t" then
        if p[1] <= 0 then error("random: student_t df must be positive") end
        -- t = Z / sqrt(chi2(df)/df), Z 为标准正态
        local z = sample_normal(rng)
        local c = sample_gamma(rng, p[1] / 2, 2)
        return E.float(z / math.sqrt(c / p[1]))
    elseif family == "f" then
        if p[1] <= 0 or p[2] <= 0 then error("random: f degrees of freedom must be positive") end
        -- F(d1,d2) = (chi2(d1)/d1) / (chi2(d2)/d2)
        local x = sample_gamma(rng, p[1] / 2, 2) / p[1]
        local y = sample_gamma(rng, p[2] / 2, 2) / p[2]
        return E.float(x / y)
    elseif family == "poisson" then
        return E.num(sample_poisson(rng, p[1]))
    elseif family == "binomial" then
        if opts.trials == nil then error("random: binomial requires opts.trials") end
        local trials = to_integer_arg(opts.trials, "trials")
        return E.num(sample_binomial(rng, p[1], trials))
    end
    error("random: unsupported family")
end

return M
