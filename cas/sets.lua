-- cas.sets: 实数轴上的集合运算（幂等规范化）
--
-- 导出函数（参数/返回值均为 AST 节点，除注明外）：
--   normalize(set)                  -- set: interval | interval_union | finite_set；返回规范形
--                                     interval/interval_union -> interval_union(...)（按端点排序、去空、合并重叠/相接）
--                                     finite_set -> finite_set(...)（去重排序，由 core E.finite_set 完成）
--   union(a, b)                     -- 并集；两个有限集 -> finite_set，其余 -> interval_union
--   intersection(a, b)              -- 交集；任一操作数为 finite_set -> finite_set，否则 interval_union
--   difference(a, b)                -- 差集 a \ b；a 为 finite_set -> finite_set，否则 interval_union
--   symmetric_difference(a, b)      -- 对称差；两个有限集 -> finite_set，否则 interval_union
--   complement(s)                   -- 关于实数轴的补集；返回 interval_union
--   contains(set, x)                -- 成员判定；返回 bool 节点（无法判定时返回 call("undetermined")）
--   subset(a, b)                    -- 子集判定；返回 bool 节点
--   empty_set()                     -- 空集节点 interval_union()
--   entire_line()                   -- 整个实数轴 interval_union(interval(-inf,inf,0,0))
--
-- 约定与限制：
--   * interval 的文本顺序为 interval(lower, upper, lower_closed, upper_closed)。
--   * finite_set 中的元素在集合运算中按“实轴上的孤立点”转成退化闭区间 [p,p] 处理；
--     仅当运算结果完全来自 finite_set 且仍为有限点集时输出 finite_set，否则输出 interval_union。
--   * 端点比较：num 之间精确有理比较；float 按 %.17g 十进制精确值比较；含常量的表达式（pi, sqrt 等）
--     数值求值后比较（1e-12 相对容差视为相等）；符号端点顺序不可判定时按结构键排序，且不做合并。
--   * interval_union 内可嵌套 finite_set / interval_union（会被展平）。
--   * 空区间（lo > hi，或 lo == hi 且两端不全闭）被视为空集丢弃。
local N = require("cas.numbers")
local R = N.R
local E = require("cas.expr")
local Nd = require("cas.node")

local M = {}

------------------------------------------------------------------------------
-- 端点比较与区间工具
------------------------------------------------------------------------------

-- 判断端点节点是否为无穷（n: node -> boolean）
local function is_inf(n)
    return n.k == "inf"
end

-- 将有限浮点数按其最短精确十进制表示转为有理数，非有限值返回 nil（v: number -> rational|nil）
local function float_rat(v)
    if v == math.huge or v == -math.huge or v ~= v then return nil end
    -- 用 %.17g 固化浮点数的十进制值，避免二进制误差影响端点比较。
    return R.from_string(string.format("%.17g", v))
end

-- 提取 num/float 端点的精确有理数表示，其它节点返回 nil（n: node -> rational|nil）
local function rat_of_node(n)
    if n.k == "num" then return n.r end
    if n.k == "float" then return float_rat(n.v) end
    return nil
end

-- 数值近似（用于含常量的表达式端点）（n: node -> number|nil）
local function approx_number(n)
    if n.k == "num" then
        local ok, v = pcall(R.to_number, n.r)
        if ok then return v end
        return nil
    elseif n.k == "float" then
        return n.v
    end
    -- 数值求值可能因定义域或未实现函数失败，失败时返回 nil 让调用方回退到结构键。
    local ok, v = pcall(function() return require("cas.numeric").evaluate_number(n) end)
    if ok and type(v) == "number" and v == v then return v end
    return nil
end

-- 比较两个端点，无法判定顺序时返回 nil
-- @param a 左端点节点 (node)
-- @param b 右端点节点 (node)
-- @return -1、0、1 或 nil (integer|nil)
local function cmp_endpoint(a, b)
    if a == b then return 0 end
    local ka, kb = Nd.key(a), Nd.key(b)
    if ka == kb then return 0 end
    local ai, bi = is_inf(a), is_inf(b)
    if ai or bi then
        if ai and bi then
            if a.s == b.s then return 0 end
            return a.s < b.s and -1 or 1
        elseif ai then
            return a.s < 0 and -1 or 1
        else
            return b.s > 0 and -1 or 1
        end
    end
    -- 精确有理数（含 float 的精确十进制表示）
    local ra, rb = rat_of_node(a), rat_of_node(b)
    if ra and rb then
        return R.cmp(ra, rb)
    end
    -- 至少一方是表达式：数值近似
    local va, vb = approx_number(a), approx_number(b)
    if va and vb then
        -- 相对 1e-12 的容差把浮点求值噪声视作相等，避免同值端点被拆成相离区间。
        local scale = math.max(1, math.abs(va), math.abs(vb))
        local diff = va - vb
        if math.abs(diff) <= 1e-12 * scale then return 0 end
        return diff < 0 and -1 or 1
    end
    return nil
end

-- 带结构键回退的端点比较，保证排序阶段始终得到全序
-- @param a 左端点节点 (node)
-- @param b 右端点节点 (node)
-- @return -1、0 或 1 (integer)
local function cmp_or(a, b)
    local c = cmp_endpoint(a, b)
    if c ~= nil then return c end
    local ka, kb = Nd.key(a), Nd.key(b)
    if ka == kb then return 0 end
    return ka < kb and -1 or 1
end

-- 构造负无穷端点节点（无 -> node）
local function neg_inf() return E.inf(-1) end
-- 构造正无穷端点节点（无 -> node）
local function pos_inf() return E.inf(1) end

-- 构造内部区间记录并把端点开闭标志规范为布尔值（lo, hi: node, lc, hc: any -> table）
local function mk_span(lo, hi, lc, hc)
    return { lo = lo, hi = hi, lc = lc and true or false, hc = hc and true or false }
end

-- 判断区间是否非空；端点无法比较时保守保留（s: table -> boolean）
local function span_nonempty(s)
    local c = cmp_endpoint(s.lo, s.hi)
    if c == nil then return true end -- 未知时保留
    if c < 0 then return true end
    if c > 0 then return false end
    return s.lc and s.hc
end

-- 区间排序比较器：按下端点、左闭优先、上端点、右闭优先（a, b: table -> boolean）
local function span_less(a, b)
    local c = cmp_endpoint(a.lo, b.lo)
    if c == nil then c = cmp_or(a.lo, b.lo) end
    if c ~= 0 then return c < 0 end
    if a.lc ~= b.lc then return a.lc end
    local u = cmp_endpoint(a.hi, b.hi)
    if u == nil then u = cmp_or(a.hi, b.hi) end
    if u ~= 0 then return u < 0 end
    if a.hc ~= b.hc then return a.hc end
    return false
end

-- 丢弃空区间、排序并合并重叠或相接的区间
-- @param list 待规范化的内部区间列表 (table[])
-- @return 两两相离且按端点升序的区间列表 (table[])
local function normalize_spans(list)
    local spans = {}
    for i = 1, #list do
        if span_nonempty(list[i]) then spans[#spans + 1] = list[i] end
    end
    table.sort(spans, span_less)
    local out = {}
    for i = 1, #spans do
        local cur = spans[i]
        local prev = out[#out]
        local merged = false
        if prev then
            local c = cmp_endpoint(cur.lo, prev.hi)
            -- 端点相交或恰好相接（至少一侧闭合）才合并；开开相接处缺一个点，不能并。
            if c ~= nil and (c < 0 or (c == 0 and (prev.hc or cur.lc))) then
                local lo, lc = prev.lo, prev.lc
                local cue = cmp_endpoint(cur.lo, prev.lo)
                if cue ~= nil and cue < 0 then
                    lo, lc = cur.lo, cur.lc
                elseif cue == 0 then
                    lc = prev.lc or cur.lc
                end
                local hi, hc = prev.hi, prev.hc
                local cue2 = cmp_endpoint(cur.hi, prev.hi)
                if cue2 ~= nil and cue2 > 0 then
                    hi, hc = cur.hi, cur.hc
                elseif cue2 == 0 then
                    hc = prev.hc or cur.hc
                end
                prev.lo, prev.lc, prev.hi, prev.hc = lo, lc, hi, hc
                merged = true
            end
        end
        if not merged then
            out[#out + 1] = mk_span(cur.lo, cur.hi, cur.lc, cur.hc)
        end
    end
    return out
end

------------------------------------------------------------------------------
-- 集合规范化与区间运算
------------------------------------------------------------------------------

-- 将集合节点递归展平为规范化区间列表
-- @param set interval、interval_union 或 finite_set 节点 (node)
-- @return 规范化后的内部区间列表 (table[])
local function read_spans(set)
    if type(set) ~= "table" or type(set.k) ~= "string" then
        error("sets: expected a set node (interval, interval_union or finite_set)")
    end
    local k = set.k
    if k ~= "interval" and k ~= "interval_union" and k ~= "finite_set" then
        error("sets: expected a set node (interval, interval_union or finite_set), got " .. tostring(k))
    end
    local spans = {}
    -- 收集单个区间节点（iv: node -> 无）
    local function add_interval(iv)
        spans[#spans + 1] = mk_span(iv.lo, iv.hi, iv.lo_c, iv.hi_c)
    end
    -- 将有限集的元素点转为退化闭区间 [p,p]（p: node -> 无）
    local function add_point(p)
        spans[#spans + 1] = mk_span(p, p, true, true)
    end
    -- 递归展平 interval_union 中可能嵌套的集合节点（node: node -> 无）
    local function walk(node)
        if node.k == "interval" then
            add_interval(node)
        elseif node.k == "finite_set" then
            for i = 1, #node.items do add_point(node.items[i]) end
        elseif node.k == "interval_union" then
            for i = 1, #node.items do walk(node.items[i]) end
        else
            error("sets: expected interval, interval_union or finite_set, got " .. tostring(node.k))
        end
    end
    walk(set)
    return normalize_spans(spans)
end

-- 将内部区间记录转为 interval 节点（s: table -> node）
local function spans_to_item(s)
    return E.interval(s.lo, s.hi, s.lc, s.hc)
end

-- 将内部区间列表转为规范 interval_union 节点（spans: table[] -> node）
local function spans_to_union(spans)
    local items = {}
    for i = 1, #spans do items[i] = spans_to_item(spans[i]) end
    return E.interval_union(items)
end

-- 将全部由单点组成的区间列表转为 finite_set 节点（spans: table[] -> node）
local function spans_to_finite(spans)
    local items = {}
    for i = 1, #spans do
        -- 能成为有限点集的只应是退化闭区间 [p,p]
        items[#items + 1] = spans[i].lo
    end
    return E.finite_set(items)
end

-- 识别集合节点的种类，非集合节点返回 nil（set: any -> "finite"|"interval"|nil）
local function set_kind(set)
    if type(set) ~= "table" then return nil end
    local k = set.k
    if k == "finite_set" then return "finite" end
    if k == "interval" or k == "interval_union" then return "interval" end
    return nil
end

-- 判断规范化区间列表是否为空集（spans: table[] -> boolean）
local function is_empty_spans(spans)
    return #spans == 0
end

-- 求两组规范区间的交集，使用双指针合并扫描（a, b: table[] -> table[]）
local function intersect_spans(a, b)
    local res = {}
    local i, j = 1, 1
    while i <= #a and j <= #b do
        local x, y = a[i], b[j]
        local lo, lc
        local cl = cmp_or(x.lo, y.lo)
        if cl > 0 then lo, lc = x.lo, x.lc
        elseif cl < 0 then lo, lc = y.lo, y.lc
        else lo, lc = x.lo, (x.lc and y.lc) end
        local hi, hc
        local ch = cmp_or(x.hi, y.hi)
        if ch < 0 then hi, hc = x.hi, x.hc
        elseif ch > 0 then hi, hc = y.hi, y.hc
        else hi, hc = x.hi, (x.hc and y.hc) end
        local cand = mk_span(lo, hi, lc, hc)
        if span_nonempty(cand) then res[#res + 1] = cand end
        -- 谁的上端点更小就推进谁，上端点相同则同时推进，保持双指针不回退。
        if ch < 0 then
            i = i + 1
        elseif ch > 0 then
            j = j + 1
        else
            i = i + 1
            j = j + 1
        end
    end
    return normalize_spans(res)
end

-- 求有限个相离区间关于实数轴的补集（spans: table[] -> table[]）
local function complement_spans(spans)
    local res = {}
    local n = #spans
    -- 补集由 n+1 个空隙组成：最左外侧、相邻区间之间、最右外侧；空隙端点开闭恰与原区间相反。
    for k = 0, n do
        local lo, lc, hi, hc
        if k == 0 then lo, lc = neg_inf(), false
        else lo, lc = spans[k].hi, not spans[k].hc end
        if k == n then hi, hc = pos_inf(), false
        else hi, hc = spans[k + 1].lo, not spans[k + 1].lc end
        local cand = mk_span(lo, hi, lc, hc)
        if span_nonempty(cand) then res[#res + 1] = cand end
    end
    return normalize_spans(res)
end

-- 借助 `a ∩ complement(b)` 计算差集 a \ b（a, b: table[] -> table[]）
local function difference_spans(a, b)
    return intersect_spans(a, complement_spans(b))
end

------------------------------------------------------------------------------
-- 导出
------------------------------------------------------------------------------

-- 构造空集节点（无 -> node）
function M.empty_set()
    return E.interval_union()
end

-- 构造整个实数轴节点（无 -> node）
function M.entire_line()
    return E.interval_union(E.interval(neg_inf(), pos_inf(), false, false))
end

-- 将集合化为规范形：区间族排序合并，有限集去重排序
-- @param set interval、interval_union 或 finite_set 节点 (node)
-- @return 规范化集合节点 (node)
function M.normalize(set)
    local k = set_kind(set)
    if not k then error("sets.normalize: expected interval, interval_union or finite_set") end
    if k == "finite" then
        return E.finite_set(set.items)
    end
    local spans = read_spans(set)
    return spans_to_union(spans)
end

-- 求两个集合的并集
-- @param a 集合节点 (node)
-- @param b 集合节点 (node)
-- @return 均为有限集时返回 finite_set，否则返回 interval_union (node)
function M.union(a, b)
    local ka, kb = set_kind(a), set_kind(b)
    if not ka or not kb then error("sets.union: expected set nodes") end
    local sa, sb = read_spans(a), read_spans(b)
    for i = 1, #sb do sa[#sa + 1] = sb[i] end
    local spans = normalize_spans(sa)
    if ka == "finite" and kb == "finite" then
        return spans_to_finite(spans)
    end
    return spans_to_union(spans)
end

-- 求两个集合的交集
-- @param a 集合节点 (node)
-- @param b 集合节点 (node)
-- @return 任一操作数为有限集时返回 finite_set，否则返回 interval_union (node)
function M.intersection(a, b)
    local ka, kb = set_kind(a), set_kind(b)
    if not ka or not kb then error("sets.intersection: expected set nodes") end
    local spans = intersect_spans(read_spans(a), read_spans(b))
    if ka == "finite" or kb == "finite" then
        return spans_to_finite(spans)
    end
    return spans_to_union(spans)
end

-- 求差集 a \ b
-- @param a 被减集合节点 (node)
-- @param b 减去的集合节点 (node)
-- @return a 为有限集时返回 finite_set，否则返回 interval_union (node)
function M.difference(a, b)
    local ka, kb = set_kind(a), set_kind(b)
    if not ka or not kb then error("sets.difference: expected set nodes") end
    local spans = difference_spans(read_spans(a), read_spans(b))
    if ka == "finite" then
        return spans_to_finite(spans)
    end
    return spans_to_union(spans)
end

-- 求对称差 (a \ b) ∪ (b \ a)
-- @param a 集合节点 (node)
-- @param b 集合节点 (node)
-- @return 两个均为有限集时返回 finite_set，否则返回 interval_union (node)
function M.symmetric_difference(a, b)
    local ka, kb = set_kind(a), set_kind(b)
    if not ka or not kb then error("sets.symmetric_difference: expected set nodes") end
    local sa, sb = read_spans(a), read_spans(b)
    local left = difference_spans(sa, sb)
    local right = difference_spans(sb, sa)
    for i = 1, #right do left[#left + 1] = right[i] end
    local spans = normalize_spans(left)
    if ka == "finite" and kb == "finite" then
        return spans_to_finite(spans)
    end
    return spans_to_union(spans)
end

-- 求集合在实数轴上的补集
-- @param s 集合节点 (node)
-- @return 补集的 interval_union 节点 (node)
function M.complement(s)
    if not set_kind(s) then error("sets.complement: expected set node") end
    local spans = read_spans(s)
    return spans_to_union(complement_spans(spans))
end

-- 判断两个元素是否数值相等；优先精确有理比较，表达式按相对容差近似比较（a, b: node -> boolean）
local function numeric_equal(a, b)
    local ra, rb = rat_of_node(a), rat_of_node(b)
    if ra and rb then return R.cmp(ra, rb) == 0 end
    local va, vb = approx_number(a), approx_number(b)
    if va and vb then
        local scale = math.max(1, math.abs(va), math.abs(vb))
        return math.abs(va - vb) <= 1e-12 * scale
    end
    return false
end

-- 判断元素 x 是否属于集合；符号端点无法判定时返回 undetermined 调用
-- @param set 集合节点 (node)
-- @param x 待判断的元素节点 (node)
-- @return bool 节点，或 `call("undetermined")` 表示无法判定 (node)
function M.contains(set, x)
    local k = set_kind(set)
    if not k then error("sets.contains: expected set node") end
    if k == "finite" then
        for i = 1, #set.items do
            local item = set.items[i]
            if Nd.key(item) == Nd.key(x) or numeric_equal(item, x) then
                return E.bool(true)
            end
        end
        return E.bool(false)
    end
    -- 区间族：x 必须为有限值
    if is_inf(x) then return E.bool(false) end
    local unknown = false
    -- 检查单个区间是否包含 x，端点无法比较时记录 unknown 并返回否（iv: node -> boolean）
    local function check(iv)
        local clo = cmp_endpoint(x, iv.lo)
        if clo == nil then unknown = true; return false end
        local oklo = clo > 0 or (clo == 0 and iv.lo_c)
        if not oklo then return false end
        local chi = cmp_endpoint(x, iv.hi)
        if chi == nil then unknown = true; return false end
        local okhi = chi < 0 or (chi == 0 and iv.hi_c)
        return okhi
    end
    -- 递归检查集合节点；只要有一个成员命中就返回真（node: node -> boolean）
    local function walk(node)
        if node.k == "interval" then
            return check(node)
        elseif node.k == "interval_union" then
            for i = 1, #node.items do
                if walk(node.items[i]) then return true end
            end
            return false
        elseif node.k == "finite_set" then
            for i = 1, #node.items do
                if Nd.key(node.items[i]) == Nd.key(x) or numeric_equal(node.items[i], x) then return true end
            end
            return false
        end
        unknown = true
        return false
    end
    if walk(set) then return E.bool(true) end
    if unknown then return E.call("undetermined") end
    return E.bool(false)
end

-- 判断 a 是否为 b 的子集，等价于 a \ b 为空
-- @param a 候选子集节点 (node)
-- @param b 候选超集节点 (node)
-- @return 表示子集关系的 bool 节点 (node)
function M.subset(a, b)
    local ka, kb = set_kind(a), set_kind(b)
    if not ka or not kb then error("sets.subset: expected set nodes") end
    local spans = difference_spans(read_spans(a), read_spans(b))
    return E.bool(is_empty_spans(spans))
end

-- 可选辅助（不属于核心契约，便于包装/调试）

-- 判断集合是否为空集
-- @param s 集合节点 (node)
-- @return 表示是否为空的 bool 节点 (node)
function M.is_empty(s)
    if not set_kind(s) then error("sets.is_empty: expected set node") end
    return E.bool(is_empty_spans(read_spans(s)))
end

-- 判断集合是否恰好等于整个实数轴
-- @param s 集合节点 (node)
-- @return 表示是否为全实数轴的 bool 节点 (node)
function M.is_entire_line(s)
    if not set_kind(s) then error("sets.is_entire_line: expected set node") end
    local spans = read_spans(s)
    if #spans ~= 1 then return E.bool(false) end
    local sp = spans[1]
    return E.bool(is_inf(sp.lo) and sp.lo.s < 0 and is_inf(sp.hi) and sp.hi.s > 0
        and not sp.lc and not sp.hc)
end

return M
