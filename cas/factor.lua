-- cas.factor: 在 Q 上因式分解（单变量为主，多变量基础分解）
-- 导出: factor(e, vars?) -> 节点, factor_trig(e, var) -> 节点
local E = require("cas.expr")
local Nd = require("cas.node")
local N = require("cas.numbers")
local R = N.R
local P = require("cas.poly")

local M = {}

------------------------------------------------------------------------------
-- 内部辅助
------------------------------------------------------------------------------

-- 因子排序键（节点 -> 规范字符串）
local function factor_sort_key(node)
    return Nd.key(node)
end

-- 把 factor_list 转回节点：unit * prod(factor^mult)，按次数升序、同次数按 key 排序（fl: { unit, factors } -> 节点）
local function build_poly_factor_node(fl)
    -- fl = { unit = Rat, factors = { {poly, mult}, ... } }
    local unit = fl.unit
    if R.is_zero(unit) then return E.num(0) end
    local items = {}
    for _, f in ipairs(fl.factors) do
        local node = P.to_node(f.poly)
        local deg = P.total_degree(f.poly)
        items[#items + 1] = { node = node, mult = f.mult, deg = deg, key = factor_sort_key(node) }
    end
    table.sort(items, function(a, b)
        if a.deg ~= b.deg then return a.deg < b.deg end
        return a.key < b.key
    end)
    local parts = {}
    if not R.is_one(unit) then parts[#parts + 1] = E.num(unit) end
    for _, it in ipairs(items) do
        if it.mult == 1 then
            parts[#parts + 1] = it.node
        else
            parts[#parts + 1] = E.pow(it.node, E.num(it.mult))
        end
    end
    if #parts == 0 then return E.num(1) end
    if #parts == 1 then return parts[1] end
    -- 直接构造 mul 节点以保留规范顺序（内容在前、按次数升序、同次数按 key）
    return Nd.mul_raw(parts)
end

local factor_node

-- 分解 pow 节点：底数先分解再取幂，负幂由 E.pow 转入分母（e: pow 节点 -> 节点）
local function factor_pow(e)
    -- e = pow(b, ex): 底数分解后再取幂; 负幂使因子进入分母
    local fb = factor_node(e.b)
    return E.pow(fb, e.e)
end

-- 分解乘积节点：逐个因子分解后重新组装（e: mul 节点 -> 节点）
local function factor_mul(e)
    local args = {}
    for i = 1, #e.args do args[i] = factor_node(e.args[i]) end
    return E.mul(args)
end

------------------------------------------------------------------------------
-- 核心递归
------------------------------------------------------------------------------

-- 递归因式分解：能转多项式则走多项式分解，否则按结构递归（e: 节点 -> 节点）
factor_node = function(e)
    local k = e.k
    if k == "num" or k == "sym" then return e end
    -- 1) 多项式 → factor_list
    local p = P.from_node(e)
    if p then
        if P.total_degree(p) <= 0 then return P.to_node(p) end
        local fl = P.factor_list(p)
        return build_poly_factor_node(fl)
    end
    -- 2) 结构递归
    if k == "pow" then return factor_pow(e) end
    if k == "mul" then return factor_mul(e) end
    if k == "call" then
        local args = {}
        for i = 1, #e.args do args[i] = factor_node(e.args[i]) end
        return E.call(e.name, args)
    end
    if k == "rel" then
        return E.rel(e.op, factor_node(e.lhs), factor_node(e.rhs))
    end
    if k == "logic" then
        local args = {}
        for i = 1, #e.args do args[i] = factor_node(e.args[i]) end
        return E.logic(e.op, args)
    end
    return e
end

------------------------------------------------------------------------------
-- 对外接口
------------------------------------------------------------------------------

-- factor(e, vars?): 因式分解; vars 参数保留(当前总是对全部变量分解)
-- @param e 表达式节点或字符串
-- @param vars 可选变量列表（保留参数，当前未使用）
-- @return 分解后的节点；无法处理时返回原表达式
function M.factor(e, vars)
    if type(e) == "string" then e = E.parse(e) end
    if type(e) ~= "table" or e.k == nil then return e end
    -- 用 pcall 保护，内部出错时退回原式而不是抛出
    local ok, r = pcall(factor_node, e)
    if not ok then return e end
    return r
end

-- factor_trig(e, var): 先尝试 factor; 无法分解则原样返回
-- @param e 表达式节点或字符串
-- @param var 可选变量（保留参数）
-- @return 分解后的节点；失败时返回原表达式
function M.factor_trig(e, var)
    if type(e) == "string" then e = E.parse(e) end
    if type(e) ~= "table" or e.k == nil then return e end
    local ok, r = pcall(factor_node, e)
    if ok and r then return r end
    return e
end

return M
