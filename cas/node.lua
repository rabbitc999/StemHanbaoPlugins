-- cas.node: 表达式 AST 的原始构造器、判定、遍历与结构化比较
-- 所有节点视为不可变；"智能"构造与化简在 cas.simplify 中。
--
-- 节点统一为 { k = 种类, ... } 的普通 table, 导出表 Node 提供:
--   构造器   num/int/rat/float/sym/inf/bool/add_raw/mul_raw/pow_raw/call_raw/rel/logic/
--            vector/matrix/finite_set/interval/interval_union/integral/limit/sum/product
--   判定     is_num/is_float/is_sym/is_inf/is_add/is_mul/is_pow/is_call/is_rel/is_bool/
--            is_vector/is_matrix/is_finite_set/is_interval/is_logic/is_int/is_ratnum/numval
--   键与比较 key/equals/cmp
--   遍历替换 children/rebuild/depends/depends_any/free_symbols/subs_raw/size/is_const
local N = require("cas.numbers")
local R = N.R

local Node = {}

-- 节点种类排序优先级: Node.cmp 据此让不同种类的节点有稳定的先后顺序
local KIND_RANK = {
    num = 1, float = 1, sym = 2, inf = 3, pow = 4, call = 5, mul = 6, add = 7,
    rel = 8, logic = 9, vector = 10, matrix = 11, finite_set = 12, interval = 13,
    interval_union = 14, integral = 15, limit = 16, sum = 17, product = 18, bool = 19,
}

------------------------------------------------------------------------------
-- 原始构造器
------------------------------------------------------------------------------

-- 有理数节点, r 为 { n, d }（r -> num 节点）
function Node.num(r) return { k = "num", r = r } end
-- 整数节点, 内部转成 Rat（n -> num 节点）
function Node.int(n) return { k = "num", r = R.rat(n, 1) } end
-- 分数节点, 由分子分母构造（n, d -> num 节点）
function Node.rat(n, d) return { k = "num", r = R.rat(n, d) } end
-- 浮点节点, v 为 double, prec 为精度标记（v, prec -> float 节点）
function Node.float(v, prec) return { k = "float", v = v, prec = prec } end
-- 符号节点（name -> sym 节点）
function Node.sym(name) return { k = "sym", name = name } end
-- 无穷节点, s 为 "inf"/"-inf" 等标记（s -> inf 节点）
function Node.inf(s) return { k = "inf", s = s } end
-- 布尔节点, 规范化为 true/false（b -> bool 节点）
function Node.bool(b) return { k = "bool", v = b and true or false } end
-- 加法节点, args 为项节点数组（args -> add 节点）
function Node.add_raw(args) return { k = "add", args = args } end
-- 乘法节点, args 为因子节点数组（args -> mul 节点）
function Node.mul_raw(args) return { k = "mul", args = args } end
-- 幂节点（b 为底, e 为指数 -> pow 节点）
function Node.pow_raw(b, e) return { k = "pow", b = b, e = e } end
-- 函数调用节点（name 为函数名, args 为参数数组 -> call 节点）
function Node.call_raw(name, args) return { k = "call", name = name, args = args } end
-- 关系节点（op 为比较符, lhs/rhs 为左右节点 -> rel 节点）
function Node.rel(op, lhs, rhs) return { k = "rel", op = op, lhs = lhs, rhs = rhs } end
-- 逻辑节点（op 为 and/or/not, args 为参数数组 -> logic 节点）
function Node.logic(op, args) return { k = "logic", op = op, args = args } end
-- 向量节点（items 为元素节点数组 -> vector 节点）
function Node.vector(items) return { k = "vector", items = items } end
-- 矩阵节点（rows/cols 为行数列数, items 为按行展开的元素数组 -> matrix 节点）
function Node.matrix(rows, cols, items) return { k = "matrix", rows = rows, cols = cols, items = items } end
-- 有限集节点（items 为元素节点数组 -> finite_set 节点）
function Node.finite_set(items) return { k = "finite_set", items = items } end
-- 区间节点: 注意 LMCAS 文本顺序为 interval(lower, upper, lower_closed, upper_closed)
-- @param lo table 下界节点
-- @param hi table 上界节点
-- @param lo_c boolean 下界是否闭
-- @param hi_c boolean 上界是否闭
-- @return table interval 节点
function Node.interval(lo, hi, lo_c, hi_c) return { k = "interval", lo = lo, hi = hi, lo_c = lo_c, hi_c = hi_c } end
-- 区间并节点（items 为区间节点数组 -> interval_union 节点）
function Node.interval_union(items) return { k = "interval_union", items = items } end
-- 定积分节点（body 为被积式, var 为积分变量名, lower/upper 可为 nil -> integral 节点）
function Node.integral(body, var, lower, upper) return { k = "integral", body = body, var = var, lower = lower, upper = upper } end
-- 极限节点（body, var, point, dir 为趋近方向, 缺省 "both" -> limit 节点）
function Node.limit(body, var, point, dir) return { k = "limit", body = body, var = var, point = point, dir = dir or "both" } end
-- 求和节点（body 为通项, var 为求和变量, lower/upper 为上下限 -> sum 节点）
function Node.sum(body, var, lower, upper) return { k = "sum", body = body, var = var, lower = lower, upper = upper } end
-- 连乘节点（body 为通项, var 为连乘变量, lower/upper 为上下限 -> product 节点）
function Node.product(body, var, lower, upper) return { k = "product", body = body, var = var, lower = lower, upper = upper } end

------------------------------------------------------------------------------
-- 判定
------------------------------------------------------------------------------

-- 生成种类判定函数: 返回判断 e.k 是否等于给定种类的闭包（k -> 判定函数）
local function is_kind(k) return function(e) return type(e) == "table" and e.k == k end end

-- 是否为 num 节点（e -> boolean）
Node.is_num = is_kind("num")
-- 是否为 float 节点（e -> boolean）
Node.is_float = is_kind("float")
-- 是否为 sym 节点, 给出 name 时同时匹配名字（e, name? -> boolean）
Node.is_sym = function(e, name) return type(e) == "table" and e.k == "sym" and (name == nil or e.name == name) end
-- 是否为 inf 节点, 给出 s 时同时匹配标记（e, s? -> boolean）
Node.is_inf = function(e, s) return type(e) == "table" and e.k == "inf" and (s == nil or e.s == s) end
-- 是否为 add 节点（e -> boolean）
Node.is_add = is_kind("add")
-- 是否为 mul 节点（e -> boolean）
Node.is_mul = is_kind("mul")
-- 是否为 pow 节点（e -> boolean）
Node.is_pow = is_kind("pow")
-- 是否为 call 节点, 给出 name 时同时匹配函数名（e, name? -> boolean）
Node.is_call = function(e, name) return type(e) == "table" and e.k == "call" and (name == nil or e.name == name) end
-- 是否为 rel 节点（e -> boolean）
Node.is_rel = is_kind("rel")
-- 是否为 bool 节点（e -> boolean）
Node.is_bool = is_kind("bool")
-- 是否为 vector 节点（e -> boolean）
Node.is_vector = is_kind("vector")
-- 是否为 matrix 节点（e -> boolean）
Node.is_matrix = is_kind("matrix")
-- 是否为 finite_set 节点（e -> boolean）
Node.is_finite_set = is_kind("finite_set")
-- 是否为 interval 节点（e -> boolean）
Node.is_interval = is_kind("interval")
-- 是否为 logic 节点（e -> boolean）
Node.is_logic = is_kind("logic")

-- 是否为整数节点: 种类为 num 且分母为 1
-- @param e table 待判定节点
-- @return boolean
function Node.is_int(e)
    return e.k == "num" and R.is_int(e.r)
end

-- 是否为等于指定有理数 n/d 的 num 节点 (按规范字符串比较)
-- @param e table 待判定节点
-- @param n integer|string 分子 (省略 d 时表示整数 n)
-- @param d integer|string|nil 分母
-- @return boolean
function Node.is_ratnum(e, n, d)
    if e.k ~= "num" then return false end
    -- 有理数统一存为既约形式, 比较规范字符串即可判断等值
    if d == nil then return R.tostring(e.r) == R.tostring(R.rat(n, 1)) end
    return R.tostring(e.r) == R.tostring(R.rat(n, d))
end

-- 取 num 节点的有理数值
-- @param e table 节点
-- @return table|nil 有理数 { n, d }; 非 num 节点返回 nil
function Node.numval(e)
    if e.k == "num" then return e.r end
    return nil
end

------------------------------------------------------------------------------
-- 结构化键与比较
------------------------------------------------------------------------------

-- 节点不可变: 以弱键表缓存结构化键, 避免共享 DAG 上的指数级重复遍历
local key_cache = setmetatable({}, { __mode = "k" })
local key_of_raw

-- 取节点的结构化键 (带记忆化)
-- @param e table 节点
-- @return string 规范描述该节点结构的字符串
local function key_of(e)
    local cached = key_cache[e]
    if cached ~= nil then return cached end
    local r = key_of_raw(e)
    key_cache[e] = r
    return r
end

-- 结构化键的实际计算: 按种类加前缀, 递归拼接子节点的键
-- @param e table 节点
-- @return string 结构化键
key_of_raw = function(e)
    local k = e.k
    if k == "num" then return "n" .. R.tostring(e.r)
    elseif k == "float" then return "f" .. string.format("%.17g", e.v)
    elseif k == "sym" then return "s" .. e.name
    elseif k == "inf" then return "i" .. tostring(e.s)
    elseif k == "bool" then return e.v and "T" or "F"
    elseif k == "add" or k == "mul" then
        local parts = {}
        for i = 1, #e.args do parts[i] = key_of(e.args[i]) end
        return (k == "add" and "a(" or "m(") .. table.concat(parts, ",") .. ")"
    elseif k == "pow" then return "p(" .. key_of(e.b) .. "," .. key_of(e.e) .. ")"
    elseif k == "call" then
        local parts = {}
        for i = 1, #e.args do parts[i] = key_of(e.args[i]) end
        -- 键里带函数名长度, 避免函数名与参数串直接拼接时产生歧义
        return "c" .. #e.name .. ":" .. e.name .. "(" .. table.concat(parts, ",") .. ")"
    elseif k == "rel" then return "r" .. e.op .. "(" .. key_of(e.lhs) .. "," .. key_of(e.rhs) .. ")"
    elseif k == "logic" then
        local parts = {}
        for i = 1, #e.args do parts[i] = key_of(e.args[i]) end
        return "l" .. e.op .. "(" .. table.concat(parts, ",") .. ")"
    elseif k == "vector" or k == "finite_set" or k == "interval_union" then
        local parts = {}
        for i = 1, #e.items do parts[i] = key_of(e.items[i]) end
        return k .. "(" .. table.concat(parts, ",") .. ")"
    elseif k == "matrix" then
        local parts = {}
        for i = 1, #e.items do parts[i] = key_of(e.items[i]) end
        return "mat" .. e.rows .. "x" .. e.cols .. "(" .. table.concat(parts, ",") .. ")"
    elseif k == "interval" then
        return "iv(" .. key_of(e.lo) .. "," .. key_of(e.hi) .. "," .. (e.lo_c and "1" or "0") .. "," .. (e.hi_c and "1" or "0") .. ")"
    elseif k == "integral" then
        return "int(" .. e.var .. "," .. key_of(e.lower or Node.sym("?")) .. "," .. key_of(e.upper or Node.sym("?")) .. "," .. key_of(e.body) .. ")"
    elseif k == "limit" then
        return "lim(" .. e.var .. "," .. e.dir .. "," .. key_of(e.point) .. "," .. key_of(e.body) .. ")"
    elseif k == "sum" or k == "product" then
        return k .. "(" .. e.var .. "," .. key_of(e.lower) .. "," .. key_of(e.upper) .. "," .. key_of(e.body) .. ")"
    end
    return k
end

-- 对外暴露结构化键函数（e -> string）
Node.key = key_of

-- 记忆化结构相等: 共享 DAG 上避免同一对子节点反复比较
local eq_memo = setmetatable({}, { __mode = "k" })
local equals_impl

-- 取或创建节点 a 对应的记忆化行 (行本身也是以右节点为键的弱键表)
-- @param a table 左节点
-- @param b table 右节点 (占位, 实际只按 a 取行)
-- @return table 弱键表
local function eq_pair(a, b)
    local row = eq_memo[a]
    if not row then row = setmetatable({}, { __mode = "k" }); eq_memo[a] = row end
    return row
end

-- 结构相等判定 (带记忆化), 供外部调用
-- @param a table 节点
-- @param b table 节点
-- @return boolean 两节点结构是否相等
function Node.equals(a, b)
    if a == b then return true end
    if type(a) ~= "table" or type(b) ~= "table" then return false end
    return equals_impl(a, b)
end

-- 结构相等的递归实现: 同种类按字段比较, 未特化的种类退回结构化键比较
-- @param a table 节点
-- @param b table 节点
-- @return boolean 两节点结构是否相等
equals_impl = function(a, b)
    if a == b then return true end
    if type(a) ~= "table" or type(b) ~= "table" then return false end
    local row = eq_memo[a]
    if row then
        local v = row[b]
        if v ~= nil then return v end
    end
    local res = false
    if a.k == b.k then
        local k = a.k
        if k == "num" then res = R.cmp(a.r, b.r) == 0
        elseif k == "float" then res = a.v == b.v
        elseif k == "sym" then res = a.name == b.name
        elseif k == "inf" then res = a.s == b.s
        elseif k == "bool" then res = a.v == b.v
        elseif k == "add" or k == "mul" or k == "logic" then
            if #a.args == #b.args then
                res = true
                for i = 1, #a.args do
                    if not equals_impl(a.args[i], b.args[i]) then res = false; break end
                end
            end
        elseif k == "pow" then res = equals_impl(a.b, b.b) and equals_impl(a.e, b.e)
        elseif k == "call" then
            if a.name == b.name and #a.args == #b.args then
                res = true
                for i = 1, #a.args do
                    if not equals_impl(a.args[i], b.args[i]) then res = false; break end
                end
            end
        elseif k == "rel" then
            res = a.op == b.op and equals_impl(a.lhs, b.lhs) and equals_impl(a.rhs, b.rhs)
        elseif k == "vector" or k == "finite_set" or k == "interval_union" then
            if #a.items == #b.items then
                res = true
                for i = 1, #a.items do
                    if not equals_impl(a.items[i], b.items[i]) then res = false; break end
                end
            end
        elseif k == "matrix" then
            if a.rows == b.rows and a.cols == b.cols and #a.items == #b.items then
                res = true
                for i = 1, #a.items do
                    if not equals_impl(a.items[i], b.items[i]) then res = false; break end
                end
            end
        elseif k == "interval" then
            res = a.lo_c == b.lo_c and a.hi_c == b.hi_c and equals_impl(a.lo, b.lo) and equals_impl(a.hi, b.hi)
        else
            -- 未逐项特化的种类 (微积分/求和/区间并等) 退回结构化键比较
            res = key_of(a) == key_of(b)
        end
    end
    eq_pair(a, b)[b] = res
    return res
end

-- 确定性全序（用于排序项/因子）; 同样按节点对记忆化
local cmp_memo = setmetatable({}, { __mode = "k" })
local cmp_body

-- 节点确定性全序 (带记忆化), 用于排序项与因子
-- @param a table 节点
-- @param b table 节点
-- @return number -1/0/1 表示 a 排在 b 之前、相同、之后
local function cmp(a, b)
    if a == b then return 0 end
    local cacheable = type(a) == "table" and type(b) == "table"
    if cacheable then
        local row = cmp_memo[a]
        if row then
            local v = row[b]
            if v ~= nil then return v end
        end
    end
    local r = cmp_body(a, b)
    if cacheable then
        local row = cmp_memo[a]
        if not row then row = setmetatable({}, { __mode = "k" }); cmp_memo[a] = row end
        row[b] = r
    end
    return r
end
-- 导出节点比较函数（a, b -> -1|0|1）
Node.cmp = cmp

-- 全序比较的实现: 先比种类优先级, 再按字段字典序逐项比较
-- @param a table 节点
-- @param b table 节点
-- @return number -1/0/1
cmp_body = function(a, b)
    local ra, rb = KIND_RANK[a.k] or 99, KIND_RANK[b.k] or 99
    if ra ~= rb then return ra < rb and -1 or 1 end
    local k = a.k
    if k == "num" then return R.cmp(a.r, b.r)
    elseif k == "float" then
        if a.v == b.v then return 0 end
        return a.v < b.v and -1 or 1
    elseif k == "sym" then
        if a.name == b.name then return 0 end
        return a.name < b.name and -1 or 1
    elseif k == "inf" then return a.s < b.s and -1 or 1
    elseif k == "bool" then return a.v == b.v and 0 or (a.v and 1 or -1)
    elseif k == "pow" then
        local c = cmp(a.b, b.b)
        if c ~= 0 then return c end
        return cmp(a.e, b.e)
    elseif k == "call" then
        if a.name ~= b.name then return a.name < b.name and -1 or 1 end
        for i = 1, math.min(#a.args, #b.args) do
            local c = cmp(a.args[i], b.args[i])
            if c ~= 0 then return c end
        end
        return #a.args < #b.args and -1 or (#a.args > #b.args and 1 or 0)
    elseif k == "add" or k == "mul" or k == "logic" or k == "vector" or k == "finite_set" or k == "interval_union" then
        -- add/mul/logic 的子项在 args, vector/finite_set/interval_union 的子项在 items
        local la, lb = a.args or a.items, b.args or b.items
        for i = 1, math.min(#la, #lb) do
            local c = cmp(la[i], lb[i])
            if c ~= 0 then return c end
        end
        return #la < #lb and -1 or (#la > #lb and 1 or 0)
    end
    -- 其余种类退回结构化键的字典序, 保证任意节点对都有确定顺序
    local ka, kb = key_of(a), key_of(b)
    if ka == kb then return 0 end
    return ka < kb and -1 or 1
end

------------------------------------------------------------------------------
-- 遍历
------------------------------------------------------------------------------

-- 返回节点的直接子节点列表; add/mul/logic/call 与 vector 等列表类节点直接返回内部数组, 其余按需新建
-- @param e table 节点
-- @return table 子节点数组 (只读使用, 不要原地修改)
function Node.children(e)
    local k = e.k
    if k == "add" or k == "mul" or k == "logic" or k == "call" then return e.args
    elseif k == "pow" then return { e.b, e.e }
    elseif k == "rel" then return { e.lhs, e.rhs }
    elseif k == "vector" or k == "finite_set" or k == "interval_union" or k == "matrix" then return e.items
    elseif k == "interval" then return { e.lo, e.hi }
    elseif k == "integral" or k == "sum" or k == "product" then
        local t = { e.body }
        if e.lower then t[#t + 1] = e.lower end
        if e.upper then t[#t + 1] = e.upper end
        return t
    elseif k == "limit" then return { e.body, e.point }
    end
    return {}
end

-- 用 fn 重建节点: 对每个直接子节点调用 fn, 用其返回值作为替换后的子节点
-- @param e table 节点
-- @param fn function(child) -> node 子节点变换函数, 返回原节点表示不变
-- @return table 列表/树节点子节点均未变化时返回 e 本身, 否则返回重建的新节点
function Node.rebuild(e, fn)
    local k = e.k
    -- 列表型节点先逐个替换子节点, 全部引用不变时复用原节点, 方便上层判断是否发生改写
    if k == "add" or k == "mul" then
        local changed = false
        local args = {}
        for i = 1, #e.args do
            local c = fn(e.args[i]); args[i] = c
            if c ~= e.args[i] then changed = true end
        end
        if not changed then return e end
        if k == "add" then return Node.add_raw(args) end
        return Node.mul_raw(args)
    elseif k == "call" then
        local changed, args = false, {}
        for i = 1, #e.args do
            local c = fn(e.args[i]); args[i] = c
            if c ~= e.args[i] then changed = true end
        end
        if not changed then return e end
        return Node.call_raw(e.name, args)
    elseif k == "logic" then
        local changed, args = false, {}
        for i = 1, #e.args do
            local c = fn(e.args[i]); args[i] = c
            if c ~= e.args[i] then changed = true end
        end
        if not changed then return e end
        return Node.logic(e.op, args)
    elseif k == "pow" then
        local b, ex = fn(e.b), fn(e.e)
        if b == e.b and ex == e.e then return e end
        return Node.pow_raw(b, ex)
    elseif k == "rel" then
        local l, r = fn(e.lhs), fn(e.rhs)
        if l == e.lhs and r == e.rhs then return e end
        return Node.rel(e.op, l, r)
    elseif k == "vector" or k == "finite_set" or k == "interval_union" or k == "matrix" then
        local changed, items = false, {}
        for i = 1, #e.items do
            local c = fn(e.items[i]); items[i] = c
            if c ~= e.items[i] then changed = true end
        end
        if not changed then return e end
        if k == "matrix" then return Node.matrix(e.rows, e.cols, items) end
        return { k = k, items = items }
    elseif k == "interval" then
        local lo, hi = fn(e.lo), fn(e.hi)
        if lo == e.lo and hi == e.hi then return e end
        return Node.interval(lo, hi, e.lo_c, e.hi_c)
    elseif k == "integral" then
        -- 微积分类直接重建, 不比较子节点引用是否变化
        local body = fn(e.body)
        local lo = e.lower and fn(e.lower) or nil
        local hi = e.upper and fn(e.upper) or nil
        return Node.integral(body, e.var, lo, hi)
    elseif k == "limit" then
        return Node.limit(fn(e.body), e.var, fn(e.point), e.dir)
    elseif k == "sum" or k == "product" then
        local body, lo, hi = fn(e.body), fn(e.lower), fn(e.upper)
        if k == "sum" then return Node.sum(body, e.var, lo, hi) end
        return Node.product(body, e.var, lo, hi)
    end
    return e
end

-- 绑定变量的节点种类: var 只在 body 内绑定, 上下限与趋近点中的同名符号仍可能外露
local BINDERS = { integral = true, limit = true, sum = true, product = true }

-- 表达式是否依赖变量 (var 可以是单个名字或名字集合)
-- @param e table 节点
-- @param var string|table 变量名, 或 { 名字 = true } 形式的集合
-- @return boolean 是否含该变量的自由出现
function Node.depends(e, var)
    -- 统一单名与集合两种查询形式
    local function has(name)
        if type(var) == "table" then return var[name] == true end
        return var == name
    end
    if e.k == "sym" then return has(e.name) end
    if e.k == "num" or e.k == "float" or e.k == "inf" or e.k == "bool" then return false end
    if BINDERS[e.k] then
        if has(e.var) then
            -- 只看上下限中是否出现（体中被该变量绑定遮蔽）
            local lo = e.lower and Node.depends(e.lower, var) or false
            local hi = e.upper and Node.depends(e.upper, var) or false
            local pt = e.point and Node.depends(e.point, var) or false
            return lo or hi or pt
        end
    end
    for _, c in ipairs(Node.children(e)) do
        if Node.depends(c, var) then return true end
    end
    return false
end

-- 是否具有变量依赖的结构: 本身是符号或含有子节点（e -> boolean）
function Node.depends_any(e)
    return #Node.children(e) > 0 or e.k == "sym"
end

-- 收集表达式中的自由符号名集合
-- @param e table 节点
-- @param out table|nil 复用的输出集合 { 名字 = true }, 省略时新建
-- @return table 名字 -> true 的集合
function Node.free_symbols(e, out)
    out = out or {}
    if e.k == "sym" then
        out[e.name] = true
        return out
    end
    if BINDERS[e.k] then
-- 绑定变量不计入: 先单独收集 body 中的符号再剔除被绑定的名字, 避免泄漏到外层
        local inner = Node.free_symbols(e.body, {})
        inner[e.var] = nil
        for name in pairs(inner) do out[name] = true end
        -- 上下限与趋近点不受绑定约束, 其中的符号直接并入 out
        for _, k in ipairs({ "lower", "upper", "point" }) do
            if e[k] then Node.free_symbols(e[k], out) end
        end
        return out
    end
    for _, c in ipairs(Node.children(e)) do Node.free_symbols(c, out) end
    return out
end

-- 结构替换 (不化简)
-- map 为表时按 符号名 -> 替换节点 替换; map 为函数时对每个节点调用 fn(node), 返回非 nil 即替换
-- @param e table 待替换节点
-- @param map table|function 替换表或节点级替换函数
-- @return table 替换后的节点
function Node.subs_raw(e, map)
    if type(map) == "function" then
        local r = map(e)
        if r ~= nil then return r end
    elseif e.k == "sym" and map[e.name] ~= nil then
        return map[e.name]
    elseif e.k == "num" or e.k == "float" or e.k == "inf" or e.k == "bool" then
        return e
    end
    if BINDERS[e.k] and type(map) == "table" then
        -- 绑定变量被遮蔽
        if map[e.var] ~= nil then
            local saved = map[e.var]
            -- 临时从 map 中摘掉被绑定的变量, 重建后再恢复, 不修改调用方的表
            map[e.var] = nil
            local r = Node.rebuild(e, function(c) return Node.subs_raw(c, map) end)
            map[e.var] = saved
            return r
        end
    end
    return Node.rebuild(e, function(c) return Node.subs_raw(c, map) end)
end

-- 节点规模: 叶节点计 1, 复合节点计 1 加各子树规模之和
-- @param e table 节点
-- @return integer 节点总数 (用于代价启发式)
function Node.size(e)
    if e.k == "num" or e.k == "float" or e.k == "sym" or e.k == "inf" or e.k == "bool" then return 1 end
    local n = 1
    for _, c in ipairs(Node.children(e)) do n = n + Node.size(c) end
    return n
end

-- 是否为常数表达式: 不含任何自由符号
-- @param e table 节点
-- @return boolean
function Node.is_const(e)
    return next(Node.free_symbols(e)) == nil
end

return Node
