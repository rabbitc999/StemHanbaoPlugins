-- cas.expr: 对外统一门面 (构造即化简)
-- 用途: 提供节点构造、化简、解析、代换、数值求值与语义假设的统一 API,
--       并按需惰性转发展开/因式分解/微积分/方程求解等功能模块.
-- 主要导出: E.num/rat/float/sym/fn, E.add/sub/mul/div/pow, E.simplify/parse,
--           E.subs/replace, E.evalf/to_number, E.assuming/assume,
--           以及 E.expand/factor/diff/integrate/limit/series/solve 等转发函数.
local N = require("cas.numbers")
local R = N.R
local Nd = require("cas.node")
local S = require("cas.simplify")

local E = {}

------------------------------------------------------------------------------
-- 数值与基本构造
------------------------------------------------------------------------------

-- 节点判定: 节点的 k 恒为字符串; 普通表 (如代换 map 的键 "k") 不算节点
local function is_node(x)
    return type(x) == "table" and type(x.k) == "string"
end
E.is_node = is_node

-- 多形态输入统一转为有理数对象: 节点取内部有理数, 有理数表原样返回,
-- 浮点按 %.17g 文本转精确有理数, 字符串解析为有理数, 其余按整数处理
-- @param x 待转换值 (node|table|number|string)
-- @return 有理数对象 (R 有理数)
local function to_rat(x)
    if type(x) == "table" then
        if x.k == "num" then return x.r end
        if x.n and x.d then return x end
    end
    if type(x) == "number" and math.type(x) == "float" then
        return R.from_string(string.format("%.17g", x))
    end
    if type(x) == "string" then
        return R.from_string(x)
    end
    return R.rat(x, 1)
end
-- 构造数值节点: 已是节点则原样返回, 否则先归一化为有理数再包装为 num 节点
-- @param v 数值 (node|number|string|有理数表)
-- @return num 节点 (node)
function E.num(v)
    if is_node(v) then return v end
    return Nd.num(to_rat(v))
end
-- 整数构造别名, 等价于 E.num (v -> node)
E.int = E.num

-- 构造有理数节点 n/d
-- @param n 分子 (integer|string)
-- @param d 分母 (integer|string)
-- @return num 节点 (node)
function E.rat(n, d)
    return Nd.num(R.rat(n, d))
end

-- 构造浮点节点, 保留浮点语义而不转成有理数
-- @param v 浮点值 (number)
-- @param prec 有效数字位数, 可省略 (integer|nil)
-- @return float 节点 (node)
function E.float(v, prec)
    return Nd.float(v, prec)
end

-- 构造符号节点 (name -> sym 节点)
function E.sym(name) return Nd.sym(name) end
-- 构造无穷大节点, s 省略时取 +1 (s -> inf 节点)
function E.inf(s) return Nd.inf(s or 1) end
-- 构造布尔节点 (b -> bool 节点)
function E.bool(b) return Nd.bool(b) end

-- 宽松输入归一化: 数字转 num 节点, 字符串按表达式解析, 其余原样返回
-- @param x 原始输入 (node|number|string|any)
-- @return 归一化后的节点或原值 (node|any)
local function coerce(x)
    if type(x) == "number" then return E.num(x) end
    if type(x) == "string" then return E.parse(x) end
    return x
end

-- 归一化可变参数为节点列表: 单个非节点表会展开为参数列表, 其余按多参数处理
-- @param ... 参数, 可为节点/数字/字符串, 或单个普通表 (any)
-- @return 归一化后的节点列表 (node[])
local function args_from(...)
    local n = select("#", ...)
    if n == 1 then
        local a = ...
        -- 单个表参数视为参数列表 (如 E.add({x, 1}))
        if type(a) == "table" and not is_node(a) then
            local list = {}
            for i = 1, #a do list[i] = coerce(a[i]) end
            return list
        end
    end
    local list = { ... }
    for i = 1, #list do list[i] = coerce(list[i]) end
    return list
end

-- 化简加法, 参数归一化后交给 S.add (... -> node)
function E.add(...)
    return S.add(args_from(...))
end

-- 化简乘法, 参数归一化后交给 S.mul (... -> node)
function E.mul(...)
    return S.mul(args_from(...))
end

-- 化简减法 a - b (a, b -> node)
function E.sub(a, b) return S.sub(coerce(a), coerce(b)) end
-- 化简取负 -a (a -> node)
function E.neg(a) return S.neg(coerce(a)) end
-- 化简除法 a / b (a, b -> node)
function E.div(a, b) return S.div(coerce(a), coerce(b)) end
-- 化简乘幂 b^e (b, e -> node)
function E.pow(b, e) return S.pow(coerce(b), coerce(e)) end
-- 开平方, 即 1/2 次幂 (a -> node)
function E.sqrt(a) return S.pow(coerce(a), Nd.num(R.rat(1, 2))) end

-- 构造并化简函数调用, 实参先逐个化简
-- @param name 函数名 (string)
-- @param ... 实参, 可为节点/数字/字符串或单个普通表 (any)
-- @return 化简后的调用节点 (node)
function E.call(name, ...)
    local args = args_from(...)
    for i = 1, #args do args[i] = S.simplify(args[i]) end
    return S.call(name, args)
end

-- 生成以 name 为名的函数构造器, 如 local sin = E.fn("sin"); sin(x)
-- @param name 函数名 (string)
-- @return 调用该函数的构造器 (function)
function E.fn(name)
    return function(...) return E.call(name, ...) end
end

-- 构造关系节点并化简两侧与整体
-- @param op 关系运算符, 如 "=" "<" "<=" (string)
-- @param lhs 左操作数 (node|number|string)
-- @param rhs 右操作数 (node|number|string)
-- @return 化简后的关系节点 (node)
function E.rel(op, lhs, rhs)
    lhs, rhs = coerce(lhs), coerce(rhs)
    return S.simplify(Nd.rel(op, S.simplify(lhs), S.simplify(rhs)))
end
-- 相等关系简写, 等价于 E.rel("=", l, r) (l, r -> node)
function E.eq(l, r) return E.rel("=", l, r) end

-- 构造逻辑节点并化简
-- @param op 逻辑运算符 and/or/not (string)
-- @param ... 操作数 (any)
-- @return 化简后的逻辑节点 (node)
function E.logic(op, ...)
    return S.simplify(Nd.logic(op, args_from(...)))
end

-- 构造向量节点, 各分量先化简
-- @param ... 分量, 或单个分量表 (any)
-- @return vector 节点 (node)
function E.vector(...)
    local items = args_from(...)
    for i = 1, #items do items[i] = S.simplify(items[i]) end
    return Nd.vector(items)
end

-- 构造矩阵节点: 支持 E.matrix(rows, cols, ...) 或 E.matrix({{...}, ...}) 嵌套表形式
-- @param rows 行数, 嵌套表形式下为行列表 (integer|table)
-- @param cols 列数, 嵌套表形式下省略 (integer|nil)
-- @param ... 矩阵元素, 按行优先展开 (any)
-- @return matrix 节点 (node)
function E.matrix(rows, cols, ...)
    local items = args_from(...)
    if type(rows) == "table" and not is_node(rows) and cols == nil then
        -- E.matrix({rows...}) 形式: 嵌套表
        items = {}
        for i = 1, #rows do
            for j = 1, #rows[i] do items[#items + 1] = S.simplify(rows[i][j]) end
        end
        return Nd.matrix(#rows, #rows[1] or 0, items)
    end
    for i = 1, #items do items[i] = S.simplify(items[i]) end
    return Nd.matrix(rows, cols, items)
end

-- 构造有限集合节点并化简
-- @param ... 元素, 或单个元素表 (any)
-- @return finite_set 节点 (node)
function E.finite_set(...)
    local items = args_from(...)
    for i = 1, #items do items[i] = S.simplify(items[i]) end
    return S.simplify(Nd.finite_set(items))
end

-- 构造区间节点, 端点开闭标志转为布尔
-- @param lo 下端点 (node|number|string)
-- @param hi 上端点 (node|number|string)
-- @param lo_c 下端点是否闭合, 非空真值即闭合 (any)
-- @param hi_c 上端点是否闭合, 非空真值即闭合 (any)
-- @return interval 节点 (node)
function E.interval(lo, hi, lo_c, hi_c)
    return Nd.interval(S.simplify(coerce(lo)), S.simplify(coerce(hi)), lo_c and true or false, hi_c and true or false)
end

-- 构造区间并节点
-- @param ... 区间节点或区间列表 (any)
-- @return interval_union 节点 (node)
function E.interval_union(...)
    local items = args_from(...)
    return Nd.interval_union(items)
end

-- 构造布尔节点 (b -> bool 节点)
function E.bool_val(b) return Nd.bool(b) end

------------------------------------------------------------------------------
-- 化简 / 解析 / 输出
------------------------------------------------------------------------------

-- 判断调用栈上的真实调用者是否来自其它 cas 模块 (跳过自身与 simplify 帧)
-- @return 由其它 cas 模块发起调用时为 true (boolean)
local function called_from_cas_module()
    if type(debug) ~= "table" or not debug.getinfo then
        -- 嵌入式宿主未开放 debug 库时无法区分调用方，统一按模块内部调用处理走裸化简，
        -- 避免内部运算拿到 conditional 包装；外部需要条件的入口用 E.parse_conditional。
        return true
    end
    local lvl = 2
    while true do
        local info = debug.getinfo(lvl, "S")
        if not info then return false end
        local src = (info.source or ""):gsub("\\", "/")
        if src:sub(1, 1) == "@" then
            if src:match("/cas/expr%.lua$") or src:match("/cas/simplify%.lua$") then
                -- 自身/化简模块帧: 继续向上找真实调用者
            elseif src:find("/cas/", 1, true) then
                return true
            else
                return false
            end
        end
        -- 跳过 C 帧 (pcall/xpcall 等): 真实 Lua 调用者在其上方
        lvl = lvl + 1
    end
end

-- 公共化简入口: 若约分/约去因子引入定义域条件, 返回 conditional(value, nonzero(...))
-- 传入字符串时在条件收集下解析+化简 (内部模块的 E.parse 仍保持裸表达式)
-- @param e 表达式节点或表达式字符串 (node|string)
-- @return 化简结果, 公共边界下可能带 conditional 包装 (node)
function E.simplify(e)
    if type(e) == "string" then
        return S.collect(function() return E.parse(e) end)
    end
    if S.is_collecting() or called_from_cas_module() then
        return S.simplify(e)
    end
    return S.simplify_conditional(e)
end
-- 判断节点是否为数值零 (e -> boolean)
function E.is_zero(e) return e.k == "num" and R.is_zero(e.r) end
-- 判断节点是否为数值一 (e -> boolean)
function E.is_one(e) return e.k == "num" and R.is_one(e.r) end

-- 解析表达式字符串并化简
-- @param src 表达式源码 (string)
-- @return 化简后的节点 (node)
function E.parse(src)
    local P = require("cas.parser")
    return S.simplify(P.parse(src, E))
end

-- 解析并收集化简过程中产生的定义域条件 (CLI simplify 等公共边界使用)
-- @param src 表达式源码 (string)
-- @return 化简结果, 有定义域条件时为 conditional 包装 (node)
function E.parse_conditional(src)
    return S.collect(function() return E.parse(src) end)
end

-- 仅解析不化简, 返回原始语法树
-- @param src 表达式源码 (string)
-- @return 未化简的节点 (node)
function E.parse_raw(src)
    local P = require("cas.parser")
    return P.parse(src, E)
end

-- 解析并化简, 但保留有理式的分母不约分 (保留可去间断点/定义域信息)
-- @param src 表达式源码 (string)
-- @return 不约分分母的化简结果 (node)
function E.parse_domain(src)
    local P = require("cas.parser")
    local raw = P.parse(src, E)
    local old = S._enable_cancel
    S._enable_cancel = false
    local ok, r = pcall(S.simplify, raw)
    S._enable_cancel = old
    -- 化简失败时退回未化简结果, 保证解析本身不抛错
    if ok then return r end
    return raw
end

-- 表达式转文本, 委托 cas.format
-- @param e 表达式节点 (node)
-- @return 文本表示 (string)
function E.tostring(e)
    return require("cas.format").tostring(e)
end
-- 打印别名, 等价于 E.tostring (e -> string)
E.print = function(e) return E.tostring(e) end

-- 结构相等判断 (a, b -> boolean)
function E.equals(a, b) return Nd.equals(a, b) end
-- 规范化结构键, 用于比较与去重 (e -> string)
function E.key(e) return Nd.key(e) end
-- 判断表达式是否依赖符号 v (e, v -> boolean)
function E.depends(e, v) return Nd.depends(e, v) end
-- 自由符号集合, 键为符号名 (e -> table<name, true>)
function E.free_symbols(e) return Nd.free_symbols(e) end
-- 直接子节点列表 (e -> node[])
function E.children(e) return Nd.children(e) end

-- 自由符号名按字典序排列, 便于稳定输出
-- @param e 表达式节点 (node)
-- @return 符号名列表 (string[])
function E.symbols(e)
    local set = Nd.free_symbols(e)
    local out = {}
    for name in pairs(set) do out[#out + 1] = name end
    -- pairs 遍历顺序不固定, 排序保证输出稳定
    table.sort(out)
    return out
end

------------------------------------------------------------------------------
-- 代换
------------------------------------------------------------------------------

-- 代换值归一化: 节点原样, 字符串解析, 数字转 num 节点
-- @param v 代换值 (node|string|number|any)
-- @return 归一化后的值 (node|any)
local function coerce_sub(v)
    if is_node(v) then return v end
    if type(v) == "string" then return E.parse(v) end
    if type(v) == "number" then return E.num(v) end
    return v
end

-- 判断节点是否为常量 0: 必须不含自由符号, 且化简后为数值零
-- @param n 待判断节点 (node)
-- @return 是否为常量零 (boolean)
local function is_const_zero(n)
    if type(n) ~= "table" or type(n.k) ~= "string" then return false end
    local okfs, fs = pcall(Nd.free_symbols, n)
    -- 含自由符号的表达式不能断言恒为零
    if okfs and next(fs) ~= nil then return false end
    local ok, s = pcall(S.simplify, n)
    if ok and s.k == "num" then return R.is_zero(s.r) end
    return false
end

-- 检查代入后的表达式是否在求值路径上出现未定义 (除零/0^负/0^0/ln(0) 等)
-- @param n 代入后的表达式节点 (node)
-- @return 存在未定义点时为 true (boolean)
local function has_undefined_at(n)
    local k = n.k
    if k == "pow" then
        -- 仅当底数为确定的 0 时才需要检查指数
        if is_const_zero(n.b) then
            local ex = n.e
            local okfs, fs = pcall(Nd.free_symbols, ex)
            if okfs and next(fs) ~= nil then return false end
            local ok, se = pcall(S.simplify, ex)
            if ok then ex = se end
            -- 实指数 <= 0 时 0^e 未定义
            if ex.k == "num" then
                return R.cmp(ex.r, R.zero) <= 0
            elseif ex.k == "float" then
                return ex.v <= 0
            elseif ex.k == "inf" then
                return ex.s < 0
            end
        end
    elseif k == "call" then
        if n.name == "undefined" then return true end
        if n.name == "ln" and n.args[1] and is_const_zero(n.args[1]) then return true end
    end
    local ch = Nd.children(n)
    for i = 1, #ch do
        if has_undefined_at(ch[i]) then return true end
    end
    return false
end

-- 代换: E.subs(e, {x = val, ...}) 或 E.subs(e, "x", val)
-- @param e 目标表达式 (node|string)
-- @param a 代换表, 或单个变量名/节点 (table|node|string)
-- @param b 单个代换时的值, 代换表形式下省略 (node|string|number|nil)
-- @return 代入后化简的结果; 代入点出现未定义时返回 undefined (node)
function E.subs(e, a, b)
    local map
    if type(a) == "table" and not is_node(a) then
        map = {}
        for k, v in pairs(a) do map[k] = coerce_sub(v) end
    else
        map = { [a] = coerce_sub(b) }
    end
    -- 先在结构层面代换 (不触发化简), 再统一检查未定义与化简
    local raw = Nd.subs_raw(e, map)
    if has_undefined_at(raw) then
        return Nd.call_raw("undefined", {})
    end
    return S.simplify(raw)
end

-- 结构替换: 将子表达式 target 替换为 replacement
-- @param e 目标表达式 (node|string)
-- @param target 被替换的子表达式 (node)
-- @param replacement 替换后的表达式 (node)
-- @return 替换后化简的结果 (node)
function E.replace(e, target, replacement)
    -- 按规范结构键匹配, 数学上等价的子表达式都能命中
    local tkey = Nd.key(target)
    return S.simplify(Nd.subs_raw(e, function(node)
        if Nd.key(node) == tkey then return replacement end
        return nil
    end))
end

------------------------------------------------------------------------------
-- 数值求值
------------------------------------------------------------------------------

-- 求数值近似值, 委托 cas.numeric
-- @param e 表达式节点 (node)
-- @return 数值结果 (number|nil)
function E.to_number(e)
    local num = require("cas.numeric")
    return num.evaluate_number(e)
end

-- 按有效数字位数求值, 委托 cas.numeric
-- @param e 表达式节点 (node)
-- @param digits 有效数字位数 (integer|nil)
-- @param mode 求值模式 (string|nil)
-- @return 求值结果 (string|number)
function E.evalf(e, digits, mode)
    local num = require("cas.numeric")
    return num.evalf(e, digits, mode)
end

------------------------------------------------------------------------------
-- 语义假设 / 条件包装 (由 cas.assumptions 提供)
------------------------------------------------------------------------------

-- 惰性加载 cas.assumptions, 避免模块间循环依赖 (... -> module)
local function assumptions_mod() return require("cas.assumptions") end

-- 在语义假设作用域内求值: x 为函数则直接调用, 否则解析并化简表达式
-- @param conds 假设条件 (node|node[])
-- @param x 函数, 或待化简的节点/字符串/数 (function|node|string|number)
-- @return 与 x 对应的结果 (any)
function E.assuming(conds, x)
    local A = assumptions_mod()
    if type(x) == "function" then return A.with(conds, x) end
    return A.with(conds, function()
        local e = x
        if type(e) == "string" then
            return S.collect(function() return E.parse(e) end)
        elseif type(e) == "number" then e = E.num(e) end
        return S.simplify_conditional(e)
    end)
end

-- 压入一层语义假设 (conds -> 原实现返回值)
function E.assume(conds) return assumptions_mod().push(conds) end
-- 弹出最近一层语义假设 (... -> 原实现返回值)
function E.unassume() return assumptions_mod().pop() end
-- 当前生效的假设集合 (... -> table|nil)
function E.assumptions() return assumptions_mod().current() end
-- 用条件包装表达式 (v, conds -> node)
function E.conditional(v, conds) return assumptions_mod().conditional(v, conds) end
-- 取出 conditional 包装中的条件 (v -> node[])
function E.conditions_of(v) return assumptions_mod().conditions_of(v) end
-- 判断表达式符号; 传入字符串时先解析 (e -> 符号判定结果)
function E.sign_of(e)
    if type(e) == "string" then e = E.parse(e) end
    return assumptions_mod().sign_of(e)
end
-- 判断条件在当前假设下是否恒成立 (cond -> boolean)
function E.holds(cond) return assumptions_mod().holds(cond) end
-- 连续性查询: 判断 e 关于 var 是否连续 (e, var -> boolean)
function E.continuous(e, var) return assumptions_mod().continuous(e, var) end
-- 周期性查询: 判断 e 关于 var 是否周期 (e, var -> boolean)
function E.periodic(e, var) return assumptions_mod().periodic(e, var) end
-- 单调性查询: 判断 e 关于 var 的单调性 (e, var -> 判定结果)
function E.monotonic(e, var) return assumptions_mod().monotonic(e, var) end

------------------------------------------------------------------------------
-- 各功能模块的惰性转发
------------------------------------------------------------------------------

-- 生成惰性转发函数: 调用时才 require 目标模块, 避免启动时加载全部功能模块
-- @param modname 模块短名, 不含 cas. 前缀 (string)
-- @param fnname 模块内函数名, 模块自身即函数时回退到模块 (string)
-- @return 转发函数 (function)
local function delegate(modname, fnname)
    return function(...)
        local mod = require("cas." .. modname)
        -- 模块可直接导出单个函数, 也可按名导出
        local fn = mod[fnname] or mod
        if type(fn) ~= "function" then
            error("module cas." .. modname .. " has no function '" .. fnname .. "'")
        end
        return fn(...)
    end
end

-- 以下转发均为调用时按需加载对应模块
-- 代数变形与微积分: expand/factor/factor_trig/diff/integrate/limit
E.expand = delegate("expand", "expand")
E.factor = delegate("factor", "factor")
E.factor_trig = delegate("factor", "factor_trig")
E.diff = delegate("diff", "diff")
E.integrate = delegate("integrate", "integrate")
E.limit = delegate("limit", "limit")
-- 级数展开与求和: series/asymptotic_series/laurent_series/.../summation
E.series = delegate("series", "series")
E.asymptotic_series = delegate("series", "asymptotic_series")
E.laurent_series = delegate("series", "laurent_series")
E.differentiate_series = delegate("series", "differentiate_series")
E.integrate_series = delegate("series", "integrate_series")
E.inverse_series = delegate("series", "inverse_series")
E.series_coefficient = delegate("series", "series_coefficient")
E.summation = delegate("summation", "summation")
E.sum = E.summation
-- 方程与不等式求解: solve/roots/inequality/truth
E.solve = delegate("solve", "solve")
E.roots = delegate("solve", "roots")
E.inequality = delegate("solve", "inequality")
E.truth = delegate("solve", "truth")

return E
