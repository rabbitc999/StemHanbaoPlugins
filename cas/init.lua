-- cas: 顶层入口（对外统一门面）
-- 用途: 汇总 cas.expr 的常用 API，并把各子模块挂到顶层表 M，供 require("cas") 后直接访问。
-- 主要导出 (返回表 M):
--   E / expr、node                         表达式门面与节点模块
--   parse / tostring / simplify / expand / factor / diff / integrate /
--   integrate_def / limit / series / sum / solve / roots / evalf / truth
--   <子模块名>                             按需加载的子模块，如 poly、matrix、stats、latex 等
--   version                                版本号字符串
------------------------------------------------------------------------------
-- 依赖与对外门面
------------------------------------------------------------------------------
local E = require("cas.expr")
local Nd = require("cas.node")

local M = {}
M.E = E
M.expr = E
M.node = Nd
M.parse = E.parse
M.tostring = E.tostring
M.simplify = E.simplify
M.expand = E.expand
M.factor = E.factor
M.diff = E.diff
M.integrate = E.integrate
-- 定积分: 延迟加载 cas.integrate 后再调用 (e 表达式, v 积分变量, a 下限, b 上限 -> 节点)
M.integrate_def = function(e, v, a, b) return require("cas.integrate").integrate_def(e, v, a, b) end
M.limit = E.limit
M.series = E.series
M.sum = E.summation
M.solve = E.solve
M.roots = E.roots
M.evalf = E.evalf
-- 真值判定: 延迟加载 cas.solve 后调用 (e 表达式 -> 布尔/节点)
M.truth = function(e) return require("cas.solve").truth(e) end

------------------------------------------------------------------------------
-- 子模块按需挂载
------------------------------------------------------------------------------
-- 各子模块（按需加载后挂到顶层，供 require("cas") 后直接访问）
local submodules = {
    "poly", "expand", "factor", "diff", "integrate", "series", "series_ext", "limit",
    "summation", "solve", "numeric", "matrix", "transforms", "ode", "polysys",
    "parametric", "sets", "codec", "calculus", "multivar", "complex_analysis",
    "geometry", "tensor", "sparse", "quadrature", "interp", "optimize", "stats",
    "units", "format", "latex", "parser", "assumptions", "float", "linalg_hp",
}
-- 子模块属于可选依赖: 加载失败的跳过，不阻断顶层入口
for _, name in ipairs(submodules) do
    local ok, mod = pcall(require, "cas." .. name)
    if ok then M[name] = mod end
end

M.version = "0.4.0"

return M
