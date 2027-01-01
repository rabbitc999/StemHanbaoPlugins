-- cas.expand: 完全展开（乘积对和分配、整数幂展开、分母分别展开）
-- 导出: expand(e) -> 节点
local E = require("cas.expr")
local Nd = require("cas.node")
local N = require("cas.numbers")
local R = N.R

local M = {}

------------------------------------------------------------------------------
-- 常量
------------------------------------------------------------------------------

local MAX_POW = 200          -- 展开 (a+b)^n 的指数上限
local MAX_EXPAND_TERMS = 4000 -- 展开后项数上限（超过则保留幂/乘积结构以防爆炸）

------------------------------------------------------------------------------
-- 内部辅助
------------------------------------------------------------------------------

-- 取节点的整数值（整数常量 -> Lua 整数，否则 nil）
local function int_value(e)
    if type(e) == "table" and e.k == "num" and R.is_int(e.r) then
        return N.I.to_int(R.num(e.r))
    end
    return nil
end

-- 判断 C(n+k-1, k-1) <= limit，用于预估 (和式)^n 展开项数是否超限（n: 指数, k: 项数, limit: 上限 -> boolean）
local function binom_leq(n, k, limit)
    -- C(n+k-1, k-1) <= limit ?
    k = k - 1
    if k <= 0 then return true end
    local c = 1
    for i = 1, k do
        -- c 从 C(n+i-1, i) 递推为 C(n+i, i)，途中已超限即可提前返回
        c = c * (n + i) // i
        if c > limit then return false end
    end
    return true
end

-- 节点展开后的项数估计（add -> 参数个数, 其它 -> 1）
local function node_terms(n)
    if n.k == "add" then return #n.args end
    return 1
end

-- 分母含和式 (如 (x-1)^-1) 时保持分式整体; 单项式分母可安全分配到各项
local function has_sum_base(n)
    if n.k == "add" then return true end
    if n.k == "mul" then
        for i = 1, #n.args do if has_sum_base(n.args[i]) then return true end end
    end
    return false
end

-- 节点是否为受保护的负整数幂分式（底数含和式, 不可拆开; 或乘积中含此类因子）
local function is_protected_den(n)
    if n.k == "pow" then
        local ex = int_value(n.e)
        return ex ~= nil and ex < 0 and has_sum_base(n.b)
    elseif n.k == "mul" then
        for i = 1, #n.args do if is_protected_den(n.args[i]) then return true end end
    end
    return false
end

local expand_node

-- 分配乘法：把和式逐个分配到因子，遇到受保护分母时保留整体（a, b: 节点 -> 节点）
local function dist_mul(a, b)
    -- 分母为和式的分式保持整体结构, 不拆开和式
    if a.k == "add" and is_protected_den(b) then return E.mul(a, b) end
    if b.k == "add" and is_protected_den(a) then return E.mul(a, b) end
    if a.k == "add" then
        local args = {}
        for i = 1, #a.args do args[i] = dist_mul(a.args[i], b) end
        return E.add(args)
    end
    if b.k == "add" then
        local args = {}
        for i = 1, #b.args do args[i] = dist_mul(a, b.args[i]) end
        return E.add(args)
    end
    return E.mul(a, b)
end

------------------------------------------------------------------------------
-- 幂展开
------------------------------------------------------------------------------

-- 展开正幂 base^n (base 已展开, n >= 1 整数) -> 节点
local function expand_positive_power(base, n)
    if n == 0 then return E.num(1) end
    if n == 1 then return base end
    if base.k == "add" then
        if n > MAX_POW then return E.pow(base, E.num(n)) end
        if not binom_leq(n, #base.args, MAX_EXPAND_TERMS) then
            return E.pow(base, E.num(n))
        end
        -- 反复乘以底数实现展开；上式已保证项数不会爆炸
        local res = base
        for _ = 2, n do res = dist_mul(res, base) end
        return res
    end
    -- 非和式: 直接幂（E.pow 会自动分配乘方的常数/乘积因子）
    return E.pow(base, E.num(n))
end

-- 展开 pow 节点：先展开底数与指数；负整数幂转为 1/展开后的正幂（e: pow 节点 -> 节点）
local function expand_pow(e)
    local base = expand_node(e.b)
    local exp = expand_node(e.e)
    local n = int_value(exp)
    if n == nil then
        -- 非整数 / 符号指数: 底数展开, 指数保持
        return E.pow(base, exp)
    end
    if n >= 0 then
        return expand_positive_power(base, n)
    else
        local m = -n
        if m > MAX_POW then
            return E.pow(base, E.num(n))
        end
        local den = expand_positive_power(base, m)
        return E.div(E.num(1), den)
    end
end

-- 展开乘积节点：各因子先展开，项数超限则保留乘积结构，否则逐对分配相乘（e: mul 节点 -> 节点）
local function expand_mul(e)
    local factors = {}
    local total = 1
    for i = 1, #e.args do
        local f = expand_node(e.args[i])
        factors[i] = f
        total = total * node_terms(f)
        if total > MAX_EXPAND_TERMS then
            -- 防爆: 保留乘积结构（各因子已展开）
            return E.mul(factors)
        end
    end
    local res = factors[1]
    for i = 2, #factors do res = dist_mul(res, factors[i]) end
    return res
end

------------------------------------------------------------------------------
-- 核心递归
------------------------------------------------------------------------------

-- 按节点类型递归展开（e: 节点 -> 节点）
expand_node = function(e)
    local k = e.k
    if k == "num" or k == "sym" or k == "float" or k == "inf" or k == "bool" then
        return e
    end
    if k == "call" then
        local args = {}
        for i = 1, #e.args do args[i] = expand_node(e.args[i]) end
        return E.call(e.name, args)
    end
    if k == "add" then
        local args = {}
        for i = 1, #e.args do args[i] = expand_node(e.args[i]) end
        return E.add(args)
    end
    if k == "mul" then return expand_mul(e) end
    if k == "pow" then return expand_pow(e) end
    if k == "rel" then
        return E.rel(e.op, expand_node(e.lhs), expand_node(e.rhs))
    end
    if k == "logic" then
        local args = {}
        for i = 1, #e.args do args[i] = expand_node(e.args[i]) end
        return E.logic(e.op, args)
    end
    if k == "vector" then
        local items = {}
        for i = 1, #e.items do items[i] = expand_node(e.items[i]) end
        return E.vector(items)
    end
    if k == "matrix" then
        local items = {}
        for i = 1, #e.items do items[i] = expand_node(e.items[i]) end
        return E.matrix(e.rows, e.cols, items)
    end
    if k == "finite_set" or k == "interval_union" then
        local items = {}
        for i = 1, #e.items do items[i] = expand_node(e.items[i]) end
        return Nd.rebuild(e, expand_node)
    end
    if k == "interval" then
        return E.interval(expand_node(e.lo), expand_node(e.hi), e.lo_c, e.hi_c)
    end
    -- 其余节点 (integral/limit/sum/product/...) 展开内部表达式
    return Nd.rebuild(e, expand_node)
end

------------------------------------------------------------------------------
-- 对外接口
------------------------------------------------------------------------------

-- 完全展开表达式（e: 节点或字符串 -> 节点；非法输入原样返回）
function M.expand(e)
    if type(e) == "string" then e = E.parse(e) end
    if type(e) ~= "table" or e.k == nil then return e end
    return expand_node(e)
end

return M
