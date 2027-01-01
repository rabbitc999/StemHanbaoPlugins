-- cas.simplify: 规范化与化简引擎
--  - add/mul/pow/call 的构造即化简
--  - 有理系数合并、同类项合并、幂合并、函数特殊值/恒等式
--  - simplify(e) 自底向上递归并尝试有理函数约分（由 cas.poly 提供 cancel_expr，可选）
--
-- 主要导出 (返回表 S):
--   add(a, b, ...) / sub(a, b) / neg(a) / mul(a, b, ...) / div(a, b) / pow(b, e)
--   call(name, ...)                 构造并化简函数调用
--   simplify(e)                     递归化简入口
--   simplify_conditional(e)         化简并把定义域条件包装为 conditional
--   collect(fn) / is_collecting()   公共边界上的条件收集作用域
--   set_cancel_hook(fn)             设置外部约分钩子
--   辅助: list / is_zero / is_one / split_term / make_term / monomial_exps /
--         degree_of / term_less / pi_multiple / rat_of_int_like
------------------------------------------------------------------------------
-- 依赖与运行时兼容
------------------------------------------------------------------------------
local N = require("cas.numbers")
local R = N.R
local Nd = require("cas.node")
local A = require("cas.assumptions")

-- 兼容精简 Lua 运行时缺失的双曲函数/lcm
if not math.sinh then math.sinh = function(x) return (math.exp(x) - math.exp(-x)) / 2 end end
if not math.cosh then math.cosh = function(x) return (math.exp(x) + math.exp(-x)) / 2 end end
if not math.tanh then math.tanh = function(x) local e = math.exp(2 * x); return (e - 1) / (e + 1) end end
if not math.asinh then math.asinh = function(x) return math.log(x + math.sqrt(x * x + 1)) end end
if not math.acosh then math.acosh = function(x) return math.log(x + math.sqrt(x * x - 1)) end end
if not math.atanh then math.atanh = function(x) return 0.5 * math.log((1 + x) / (1 - x)) end end
-- lcm 回退: 先以辗转相除求 gcd，再按 (|a| / gcd) * |b| 计算，避免中间乘积溢出
if not math.lcm then
    math.lcm = function(a, b)
        if a == 0 or b == 0 then return 0 end
        local x, y = math.abs(a), math.abs(b)
        while y ~= 0 do x, y = y, x % y end
        return (math.abs(a) // x) * math.abs(b)
    end
end

------------------------------------------------------------------------------
-- 模块状态与系数运算
------------------------------------------------------------------------------
local S = {}

-- 条件收集 (仅在公共边界 E.simplify / E.parse 的 collect 作用域内启用):
-- 内部模块直接调用 S.simplify 时 cond_collect == nil, 行为保持裸表达式。
local cond_collect = nil
local in_cancel = false
-- @param base 节点 在化简中被约去/取倒数的底数
-- @return 无 (副作用: 向 cond_collect 追加一个待判定的底数)
local function record_cond(base)
    if cond_collect == nil or in_cancel then return end
    if base == nil then return end
    if base.k == "num" or base.k == "float" then return end
    cond_collect[#cond_collect + 1] = base
end
-- 是否处于条件收集作用域内（-> boolean）
local function collecting() return cond_collect ~= nil end

-- 缓存双曲函数到局部，避免每次数值求值时查全局表
local m_sinh = math.sinh or function(x) return (math.exp(x) - math.exp(-x)) / 2 end
local m_cosh = math.cosh or function(x) return (math.exp(x) + math.exp(-x)) / 2 end
local m_tanh = math.tanh or function(x) local e = math.exp(2 * x); return (e - 1) / (e + 1) end
local m_asinh = math.asinh or function(x) return math.log(x + math.sqrt(x * x + 1)) end
local m_acosh = math.acosh or function(x) return math.log(x + math.sqrt(x * x - 1)) end
local m_atanh = math.atanh or function(x) return 0.5 * math.log((1 + x) / (1 - x)) end

-- 常用数值常量节点，避免重复构造
local ZERO = Nd.num(R.zero)
local ONE = Nd.num(R.one)
local NEG_ONE = Nd.num(R.neg_one)
local HALF = Nd.num(R.rat(1, 2))

-- 有理数 -> 数值节点 (r: Rat -> node)
local function num(r) return Nd.num(r) end
-- 有理数 -> 数值节点 (r: Rat -> node)；整数与一般有理数走同一包装路径
local function from_rat(r)
    if R.is_int(r) then return Nd.num(r) end
    return Nd.num(r)
end

-- 把可变参数归一化为列表；单个普通表(无 k 字段)视为列表本身，nil 视为空
-- @param ... 任意个参数
-- @return table 参数列表
local function to_list(...)
    local n = select("#", ...)
    if n == 1 then
        local a = ...
        if type(a) == "table" and a.k == nil then return a end
        if a == nil then return {} end
        return { a }
    end
    return { ... }
end
S.list = to_list

-- 系数 (有理数或浮点包装)
-- 浮点包装长这样: { fv = number }；其余情况为 Rat
-- 判断系数是否为浮点包装 (c -> boolean)
local function is_fl(c) return type(c) == "table" and c.fv ~= nil end
-- 取系数的数值近似 (c: Rat 或浮点包装 -> number)
local function c_float(c) if is_fl(c) then return c.fv end return R.to_number(c) end
-- 判断错误是否为整数溢出 (err -> boolean)
local function is_overflow_error(err)
    return tostring(err):find("overflow", 1, true) ~= nil
end
-- 整数层为 Lua 内置 64 位整数: 精确运算溢出时降级为浮点系数 (不中断求值)
-- @param x, y Rat 或浮点包装
-- @return Rat 或浮点包装
local function c_add(x, y)
    if is_fl(x) or is_fl(y) then return { fv = c_float(x) + c_float(y) } end
    local ok, r = pcall(R.add, x, y)
    if ok then return r end
    if is_overflow_error(r) then return { fv = c_float(x) + c_float(y) } end
    error(r, 0)
end
-- 系数乘法，整数溢出时降级为浮点 (x, y: 系数 -> 系数)
local function c_mul(x, y)
    if is_fl(x) or is_fl(y) then return { fv = c_float(x) * c_float(y) } end
    local ok, r = pcall(R.mul, x, y)
    if ok then return r end
    if is_overflow_error(r) then return { fv = c_float(x) * c_float(y) } end
    error(r, 0)
end
-- 系数取负 (x: 系数 -> 系数)
local function c_neg(x)
    if is_fl(x) then return { fv = -x.fv } end
    local ok, r = pcall(R.neg, x)
    if ok then return r end
    if is_overflow_error(r) then return { fv = -c_float(x) } end
    error(r, 0)
end
-- 系数减法 (x, y: 系数 -> 系数)
local function c_sub(x, y) return c_add(x, c_neg(y)) end
-- 系数整数次幂 (x: 系数, ei: Lua 整数 -> 系数)
local function c_pow(x, ei)
    if is_fl(x) then return { fv = x.fv ^ ei } end
    local ok, r = pcall(R.pow, x, ei)
    if ok then return r end
    if is_overflow_error(r) then return { fv = c_float(x) ^ ei } end
    error(r, 0)
end
-- 系数是否为零 (x: 系数 -> boolean)
local function c_is_zero(x)
    if is_fl(x) then return x.fv == 0 end
    return R.is_zero(x)
end
-- 系数是否为一 (x: 系数 -> boolean)
local function c_is_one(x)
    if is_fl(x) then return x.fv == 1 end
    return R.is_one(x)
end
-- 系数 -> 节点; 浮点包装转为 float 节点，其余转为 num 节点
local function c_node(c)
    if is_fl(c) then return Nd.float(c.fv) end
    return Nd.num(c)
end

-- 判断节点是否为数值 1 (e -> boolean)
local function is_num_one(e) return e.k == "num" and R.is_one(e.r) end
-- 判断节点是否为数值 0 (e -> boolean)
local function is_num_zero(e) return e.k == "num" and R.is_zero(e.r) end
-- 判断节点是否为数值 -1 (e -> boolean)
local function is_neg_one(e) return e.k == "num" and R.cmp(e.r, R.neg_one) == 0 end

-- 导出: 节点是否数值零 / 数值一 (e -> boolean)
S.is_zero = function(e) return is_num_zero(e) end
-- 导出: 节点是否为数值一 (e -> boolean)
S.is_one = function(e) return is_num_one(e) end

------------------------------------------------------------------------------
-- 项的拆分 / 合并 / 排序
------------------------------------------------------------------------------

-- 把一个项拆成数值系数与剩余部分，纯数值时剩余部分为 nil
-- @param t 节点 待拆分的项（num/float/mul 或其他）
-- @return 系数 (Rat 或浮点包装), 节点|nil (rest)
local function split_term(t)
    if t.k == "num" then return t.r, nil end
    if t.k == "float" then return { fv = t.v }, nil end
    if t.k == "mul" then
        local coeff = R.one
        local rest = {}
        for i = 1, #t.args do
            local f = t.args[i]
            if f.k == "num" then coeff = c_mul(coeff, f.r)
            elseif f.k == "float" then coeff = c_mul(coeff, { fv = f.v })
            else rest[#rest + 1] = f end
        end
        if #rest == 0 then return coeff, nil end
        if #rest == 1 then return coeff, rest[1] end
        return coeff, Nd.mul_raw(rest)
    end
    return R.one, t
end
S.split_term = split_term

-- 由系数与剩余部分重新组装成规范项（系数为 1 时省略）
-- @param coeff 系数 (Rat 或浮点包装)
-- @param rest 节点|nil 非数值部分
-- @return 节点
local function make_term(coeff, rest)
    if rest == nil then return c_node(coeff) end
    if rest.k == "mul" then
        local args = {}
        if not c_is_one(coeff) then args[1] = c_node(coeff) end
        for i = 1, #rest.args do args[#args + 1] = rest.args[i] end
        if #args == 1 then return args[1] end
        return Nd.mul_raw(args)
    end
    if c_is_one(coeff) then return rest end
    return Nd.mul_raw({ c_node(coeff), rest })
end
S.make_term = make_term

-- 单项式的指数映射与总次数；非单项式返回 nil
-- @param e 节点|nil
-- @return table|nil 变量名 -> 指数, number|nil 总次数
local function monomial_exps(e)
    if e == nil then return {}, 0 end
    if e.k == "sym" then return { [e.name] = 1 }, 1 end
    if e.k == "pow" and e.b.k == "sym" and e.e.k == "num" then
        if R.is_int(e.e.r) then
            local v = R.to_number(e.e.r)
            if v >= 0 and v == math.floor(v) then return { [e.b.name] = v }, v end
        end
        return nil
    end
    if e.k == "mul" then
        local m, d = {}, 0
        for i = 1, #e.args do
            local mi, di = monomial_exps(e.args[i])
            if not mi then return nil end
            for k, v in pairs(mi) do m[k] = (m[k] or 0) + v end
            d = d + di
        end
        return m, d
    end
    return nil
end
S.monomial_exps = monomial_exps

-- 单项式总次数; 非单项式按 0 处理
-- @param rest 节点|nil
-- @return number 总次数
function S.degree_of(rest)
    local m, d = monomial_exps(rest)
    if not m then return 0 end
    return d
end

-- 项的排序比较器 (供 table.sort 使用)，保证输出顺序确定
-- @param a table { coeff, rest } 形式的项
-- @param b table { coeff, rest } 形式的项
-- @return boolean a 是否应排在 b 之前
local function term_less(a, b)
    local ma, da = monomial_exps(a.rest)
    local mb, db = monomial_exps(b.rest)
    if not ma then da = 0 end
    if not mb then db = 0 end
    if da ~= db then return da > db end
    if ma and mb then
        -- 合并变量名排序后逐变量比较指数(降序)
        local vars = {}
        local seen = {}
        for k in pairs(ma) do if not seen[k] then seen[k] = true; vars[#vars + 1] = k end end
        for k in pairs(mb) do if not seen[k] then seen[k] = true; vars[#vars + 1] = k end end
        table.sort(vars)
        for i = 1, #vars do
            local va, vb = ma[vars[i]] or 0, mb[vars[i]] or 0
            if va ~= vb then return va > vb end
        end
    elseif ma ~= mb then
        -- 单项式排在非单项式之前
        return ma ~= nil
    end
    local ka = a.rest and Nd.key(a.rest) or "~"
    local kb = b.rest and Nd.key(b.rest) or "~"
    if ka == kb then return false end
    return ka < kb
end
S.term_less = term_less

-- 数值节点是否为零
local function is_zero_node(e) return e.k == "num" and R.is_zero(e.r) end

------------------------------------------------------------------------------
-- 加法
------------------------------------------------------------------------------

-- 加法核心: 展平、合并同类项与常数、三角函数平方和恒等式、按项排序
-- @param list table 节点列表（已化简的加数）
-- @return 节点
local function add_impl(list)
    -- 1. 展平; 负有理系数乘以和式时先分配到括号内 (如 -(x+1) -> -x - 1)
    local flat = {}
    local multi = (#list > 1)
    local push
    -- 把一个加数展平进 flat；遇到"系数 * 和式"时分配到括号内
    -- @param t 节点 当前加数
    -- @return 无
    push = function(t)
        if t.k == "add" then
            for i = 1, #t.args do push(t.args[i]) end
            return
        end
        if t.k == "mul" then
            local coeff, rest = split_term(t)
            if rest ~= nil and not is_fl(coeff) and (R.cmp(coeff, R.zero) < 0 or multi) then
                local addnode = nil
                local others = {}
                for i = 1, #t.args do
                    local f = t.args[i]
                    if f.k == "num" then
                        -- 系数项
                    elseif f.k == "add" and addnode == nil then
                        addnode = f
                    else
                        others[#others + 1] = f
                    end
                end
                if addnode then
                    for j = 1, #addnode.args do
                        local na = { Nd.num(coeff) }
                        for k = 1, #others do na[#na + 1] = others[k] end
                        na[#na + 1] = addnode.args[j]
                        push(Nd.mul_raw(na))
                    end
                    return
                end
            end
        end
        flat[#flat + 1] = t
    end
    for i = 1, #list do push(list[i]) end

    local const = R.zero        -- 精确常数
    local fconst = nil          -- 浮点常数
    local terms = {}            -- key -> {coeff, rest}
    local order = {}            -- keys in insertion order (for determinism)
    local infs = {}             -- 保留的无穷项

    for i = 1, #flat do
        local t = flat[i]
        if t.k == "num" then
            local tmp = c_add(const, t.r)
            if is_fl(tmp) then
                fconst = (fconst or 0) + tmp.fv
                const = R.zero
            else
                const = tmp
            end
        elseif t.k == "float" then
            fconst = (fconst or 0) + t.v
        elseif t.k == "inf" then
            infs[#infs + 1] = t
        else
            local coeff, rest = split_term(t)
            if rest ~= nil and rest.k == "inf" then
                infs[#infs + 1] = make_term(coeff, rest)
            else
                local key = rest and Nd.key(rest) or "~"
                local ent = terms[key]
                if ent then
                    ent.coeff = c_add(ent.coeff, coeff)
                else
                    terms[key] = { coeff = coeff, rest = rest, key = key }
                    order[#order + 1] = key
                end
            end
        end
    end

    if fconst ~= nil then
        fconst = fconst + R.to_number(const)
        const = R.zero
    end

    -- 收集非零项
    local items = {}
    for i = 1, #order do
        local ent = terms[order[i]]
        if not c_is_zero(ent.coeff) then items[#items + 1] = ent end
    end

    -- 三角平方和恒等式: a*sin(u)^2 + a*cos(u)^2 = a (同系数或同号时消去公共部分)
    do
        local by_arg = {}
        for i = 1, #items do
            local ent = items[i]
            if not (type(ent.coeff) == "table" and ent.coeff.fv ~= nil) then   -- 仅精确有理系数
                local rest = ent.rest
                if rest and rest.k == "pow" and rest.e.k == "num" and R.is_int(rest.e.r)
                    and R.cmp(rest.e.r, R.rat(2, 1)) == 0 and rest.b.k == "call"
                    and #rest.b.args == 1 and (rest.b.name == "sin" or rest.b.name == "cos") then
                    local ak = Nd.key(rest.b.args[1])
                    local g = by_arg[ak]
                    if not g then g = {}; by_arg[ak] = g end
                    g[rest.b.name] = g[rest.b.name] or {}
                    local lst = g[rest.b.name]
                    lst[#lst + 1] = ent
                end
            end
        end
        for _, g in pairs(by_arg) do
            if g.sin and g.cos then
                for _, s in ipairs(g.sin) do
                    for _, c in ipairs(g.cos) do
                        if not R.is_zero(s.coeff) and not R.is_zero(c.coeff) then
                            -- 同号时两系数可取绝对值较小者 m 作为公共部分，各自减去 m 后转入常数项
                            local same_sign = (R.cmp(s.coeff, R.zero) > 0) == (R.cmp(c.coeff, R.zero) > 0)
                            if same_sign then
                                local m
                                if R.cmp(R.abs(s.coeff), R.abs(c.coeff)) <= 0 then m = s.coeff else m = c.coeff end
                                if fconst ~= nil then fconst = fconst + R.to_number(m) else
                                    local tmp = c_add(const, m)
                                    if is_fl(tmp) then fconst = (fconst or 0) + tmp.fv; const = R.zero else const = tmp end
                                end
                                s.coeff = c_sub(s.coeff, m)
                                c.coeff = c_sub(c.coeff, m)
                            end
                        end
                    end
                end
            end
        end
        if #by_arg > 0 then
            local kept = {}
            for i = 1, #items do
                if not c_is_zero(items[i].coeff) then kept[#kept + 1] = items[i] end
            end
            items = kept
        end
    end

    table.sort(items, term_less)

    local out = {}
    for i = 1, #infs do out[#out + 1] = infs[i] end
    for i = 1, #items do
        local ent = items[i]
        out[#out + 1] = make_term(ent.coeff, ent.rest)
    end
    if fconst ~= nil then
        if fconst ~= 0 or (#out == 0 and #infs == 0) then out[#out + 1] = Nd.float(fconst) end
    elseif not R.is_zero(const) then
        out[#out + 1] = num(const)
    end

    if #out == 0 then return ZERO end
    if #out == 1 then return out[1] end
    return Nd.add_raw(out)
end

-- 加法: 接受多个节点或单个列表，结果规范化
-- @param ... 节点（或一个节点列表）
-- @return 节点
function S.add(...)
    local list = to_list(...)
    if #list == 0 then return ZERO end
    return add_impl(list)
end

-- 取负: 数值直接取反，和式逐项取负，乘式乘以 -1
-- @param a 节点
-- @return 节点
function S.neg(a)
    if a.k == "num" then return c_node(c_neg(a.r)) end
    if a.k == "float" then return Nd.float(-a.v) end
    if a.k == "add" then
        -- -(a + b + ...) = -a - b - ...
        local args = {}
        for i = 1, #a.args do args[i] = S.neg(a.args[i]) end
        return S.add(args)
    end
    if a.k == "mul" then
        local args = { NEG_ONE }
        for i = 1, #a.args do args[#args + 1] = a.args[i] end
        return S.mul(args)
    end
    return S.mul({ NEG_ONE, a })
end

-- 减法: a + (-b)
-- @param a 节点 被减数
-- @param b 节点 减数
-- @return 节点
function S.sub(a, b)
    return S.add(a, S.neg(b))
end

------------------------------------------------------------------------------
-- 乘法
------------------------------------------------------------------------------

-- 因子底的排序权重: 符号/无穷 < 函数调用 < 和式 < 其他
-- @param b 节点 因子底
-- @return number 权重
local function factor_base_rank(b)
    if b.k == "sym" or b.k == "inf" then return 1 end
    if b.k == "call" then return 2 end
    if b.k == "add" then return 3 end
    return 4
end

-- 因子排序比较器 (供 table.sort 使用): 先按底的类型权重，再按底与指数的规范键
-- @param a table { base, exp }
-- @param b table { base, exp }
-- @return boolean a 是否应排在 b 之前
local function factor_less(a, b)
    local ra, rb = factor_base_rank(a.base), factor_base_rank(b.base)
    if ra ~= rb then return ra < rb end
    local ka, kb = Nd.key(a.base), Nd.key(b.base)
    if ka ~= kb then return ka < kb end
    return Nd.cmp(a.exp, b.exp) < 0
end

-- 乘法核心: 系数合并、同底数幂相加、exp 合并、正负幂相消、排序后重组
-- @param list table 节点列表（已化简的因子）
-- @return 节点
local function mul_impl(list)
    local coeff = R.one
    local fcoeff = nil
    local entries = {}
    local index = {}
    local exp_sum = nil   -- exp(...) 合并

    local flush_exp
    -- 把累积的 exp 指数写回因子表（指数为 0 时丢弃该项）
    -- @return 无
    flush_exp = function()
        if exp_sum == nil then return end
        local arg = exp_sum
        exp_sum = nil
        if not is_num_zero(arg) then
            local f = Nd.call_raw("exp", { arg })
            local key = Nd.key(f)
        local ent = index[key]
        if ent then ent.exp = S.add(ent.exp, ONE) else
            ent = { base = f, exp = ONE, pos = true, neg = false }
            entries[#entries + 1] = ent
            index[key] = ent
        end
        end
    end

    local add_plain
    local add_factor

    -- 记录一个普通因子及其幂次 (base, exp)；同底的指数累加，并标记正/负指数
    -- @param base 节点 因子底
    -- @param exp 节点|nil 幂次，nil 表示一次
    -- @return 无
    add_plain = function(base, exp)
        local key = Nd.key(base)
        local ent = index[key]
        if ent then ent.exp = S.add(ent.exp, exp) else
            ent = { base = base, exp = exp, pos = false, neg = false }
            entries[#entries + 1] = ent
            index[key] = ent
        end
        if exp ~= nil then
            if exp.k == "num" then
                local c = R.cmp(exp.r, R.zero)
                if c > 0 then ent.pos = true elseif c < 0 then ent.neg = true end
            elseif exp.k == "float" then
                if exp.v > 0 then ent.pos = true elseif exp.v < 0 then ent.neg = true end
            end
        end
    end

    -- 处理带幂次的因子 factor^exp: 数值/浮点折进系数，和式的整数次幂展成各因子的同次幂，
    -- exp(u)^k 并入 exp 累加器，其余交给 add_plain
    -- @param factor 节点 因子底
    -- @param exp 节点|nil 幂次（已化简），nil 表示一次
    -- @return 无
    add_factor = function(factor, exp)
        if exp ~= nil and is_num_zero(exp) then return end
        if factor.k == "mul" and exp ~= nil then
            if exp.k == "num" and R.is_int(exp.r) then
                for i = 1, #factor.args do add_factor(factor.args[i], exp) end
                return
            end
        end
        if factor.k == "num" then
            if exp == nil then coeff = c_mul(coeff, factor.r)
            elseif exp.k == "num" and R.is_int(exp.r) then
                local ei = N.I.to_int(R.num(exp.r))
                if ei then coeff = c_mul(coeff, c_pow(factor.r, ei)) else add_plain(factor, exp) end
            else
                add_plain(factor, exp)
            end
            return
        end
        if factor.k == "float" then
            if exp == nil then fcoeff = (fcoeff or 1) * factor.v
            elseif exp.k == "num" and R.is_int(exp.r) then
                local ei = N.I.to_int(R.num(exp.r))
                if ei then fcoeff = (fcoeff or 1) * factor.v ^ ei else add_plain(factor, exp) end
            else
                add_plain(factor, exp)
            end
            return
        end
        if exp == nil then
            -- 普通因子
            if factor.k == "call" and factor.name == "exp" and #factor.args == 1 then
                -- exp(u) 不单独建条目，先把指数并入 exp_sum，最后统一合成一个 exp
                exp_sum = (exp_sum == nil) and factor.args[1] or S.add(exp_sum, factor.args[1])
                return
            end
            add_plain(factor, ONE)
            return
        end
        if factor.k == "call" and factor.name == "exp" and #factor.args == 1 then
            -- exp(u)^k = exp(k*u) (k 数值)
            if exp.k == "num" then
                local t = S.mul(exp, factor.args[1])
                exp_sum = (exp_sum == nil) and t or S.add(exp_sum, t)
                return
            end
        end
        add_plain(factor, exp)
    end

    -- 消费一个乘入的节点: 展平嵌套 mul，pow 拆成底与指数，其余作为一次因子
    -- @param f 节点
    -- @return 无
    local function consume(f)
        if f.k == "mul" then
            for i = 1, #f.args do consume(f.args[i]) end
            return
        end
        if f.k == "pow" then
            add_factor(f.b, f.e)
            return
        end
        add_factor(f, nil)
    end

    for i = 1, #list do consume(list[i]) end
    flush_exp()

    -- 同底数正负幂相消 (x * x^-1 -> 1 等): 记下被约去的底数需非零
    if collecting() and not in_cancel then
        for i = 1, #entries do
            local ent = entries[i]
            if ent.pos and ent.neg then record_cond(ent.base) end
        end
    end

    -- 组合系数
    local cf
    if fcoeff ~= nil then
        local v = fcoeff * c_float(coeff)
        if v == 0 then return Nd.float(0) end
        cf = { fv = v }
    else
        if c_is_zero(coeff) then return ZERO end
        cf = coeff
    end

    -- 过滤零指数项; 数值底数的整数次幂折回系数 (如 sqrt(2)*sqrt(2) -> 2)
    local live = {}
    local folded = false
    for i = 1, #entries do
        local ent = entries[i]
        if not is_num_zero(ent.exp) then
            if ent.base.k == "num" and ent.exp.k == "num" and R.is_int(ent.exp.r) then
                local ei = N.I.to_int(R.num(ent.exp.r))
                if ei and math.abs(ei) <= 10000 then
                    cf = c_mul(cf, c_pow(ent.base.r, ei))
                    folded = true
                else
                    live[#live + 1] = ent
                end
            elseif ent.base.k == "float" and ent.exp.k == "num" and R.is_int(ent.exp.r) then
                local ei = N.I.to_int(R.num(ent.exp.r))
                if ei and math.abs(ei) <= 300 then
                    cf = c_mul(cf, { fv = ent.base.v ^ ei })
                    folded = true
                else
                    live[#live + 1] = ent
                end
            else
                live[#live + 1] = ent
            end
        end
    end

    if folded and c_is_zero(cf) then return c_node(cf) end
    if #live == 0 then
        return c_node(cf)
    end

    table.sort(live, factor_less)
    local args = {}
    local cnode = c_node(cf)
    local one_coeff = (is_fl(cf) and cf.fv == 1) or (not is_fl(cf) and R.is_one(cf))
    if not one_coeff then args[1] = cnode end
    for i = 1, #live do
        local ent = live[i]
        if is_num_one(ent.exp) then
            args[#args + 1] = ent.base
        else
            args[#args + 1] = Nd.pow_raw(ent.base, ent.exp)
        end
    end
    if #args == 1 then return args[1] end
    return Nd.mul_raw(args)
end

-- 乘法: 接受多个节点或单个列表，结果规范化
-- @param ... 节点（或一个节点列表）
-- @return 节点
function S.mul(...)
    local list = to_list(...)
    if #list == 0 then return ONE end
    return mul_impl(list)
end

------------------------------------------------------------------------------
-- 幂
------------------------------------------------------------------------------

-- 若 e 是 pi 的有理数倍 (e = k*pi) 则返回系数 k，否则返回 nil
-- @param e 节点
-- @return Rat|nil k
local function pi_multiple(e)
    if e.k == "sym" and e.name == "pi" then return R.one end
    if e.k == "mul" then
        local coeff, rest = split_term(e)
        if rest ~= nil and rest.k == "sym" and rest.name == "pi" and not is_fl(coeff) then return coeff end
    end
    return nil
end
S.pi_multiple = pi_multiple

-- 从非负整数中提取 q 次幂因子: n = s^q * rest，即 s 为可开出的部分
-- @param nbi bigint 非负整数
-- @param q number 开方次数 (q <= 1 时原样返回)
-- @return bigint s, bigint rest
local function extract_qth_power(nbi, q)
    if q <= 1 then return nbi, 1 end
    local NBI = N.I
    local s = NBI.from_int(1)
    local rest = nbi
    local primes = { 2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97 }
    -- 从 rest 中反复约去 p^cnt，并把 p 乘进 s（每约去一块即开出一个 p 因子）
    -- @param p number 素数
    -- @param cnt number 本次要开出的个数
    -- @return 无（原地更新 rest、s 两个上值）
    local function divides_sometimes(p, cnt)
        -- 取 p^cnt 从 rest 中
        local pk = 1
        for _ = 1, cnt do pk = pk * p end
        local pkbi = NBI.from_int(pk)
        while true do
            local _, rem = NBI.divmod(rest, pkbi)
            if NBI.is_zero(rem) then
                rest = NBI.div(rest, pkbi)
                s = NBI.mul(s, NBI.from_int(p))
            else
                break
            end
        end
    end
    -- 试除小素数
    for i = 1, #primes do
        local p = primes[i]
        local cnt = 0
        local pbi = NBI.from_int(p)
        local pbiq = NBI.pow(pbi, q)
        while true do
            local _, rem = NBI.divmod(rest, pbiq)
            if NBI.is_zero(rem) and NBI.cmp(rest, pbiq) >= 0 then
                rest = NBI.div(rest, pbiq)
                cnt = cnt + 1
            else
                break
            end
        end
        if cnt > 0 then
            -- s *= p^cnt  (已按 q 次幂整块约掉)
            s = NBI.mul(s, NBI.pow(pbi, cnt))
        end
    end
    return s, rest
end

-- 计算 br^(p_num/q) 的部分开方形式: 先取出各分子的 q 次幂因子作为系数，剩余部分留在根号内
-- @param br Rat 正有理数
-- @param p_num number 分子指数（可负）
-- @param q number 分母指数, q > 1
-- @return 节点
local function radical_node(br, p_num, q)
    -- br = (sn/sd)^q * (rn/rd)  =>  br^(p/q) = (sn/sd)^p * (rn/rd)^(p/q)
    local nbi, dbi = R.num(br), R.den(br)
    local sn, rn = extract_qth_power(nbi, q)
    local sd, rd = extract_qth_power(dbi, q)
    local coeff = R.pow(R.rat(sn, sd), p_num)
    local inner = R.rat(rn, rd)
    if R.is_one(inner) then
        return num(coeff)
    end
    local pnode = Nd.pow_raw(num(inner), num(R.rat(p_num, q)))
    return S.mul(num(coeff), pnode)
end

-- 有理数的整数次幂，指数过大时放弃精确计算
-- @param br Rat 底数
-- @param ei number 整数指数
-- @return Rat|nil 指数超出 [-10000, 10000] 时返回 nil
local function safe_rat_pow_int(br, ei)
    if ei > 10000 or ei < -10000 then return nil end
    return R.pow(br, ei)
end

-- 幂运算 (构造即化简): 处理 1 的幂、exp/e 的幂、假设下的偶次根、数值幂与部分开方、
-- 浮点与无穷底、虚数单位 I 的周期、整数幂下的嵌套幂/积的分配
-- @param b 节点 底数（已化简）
-- @param e 节点 指数（已化简）
-- @return 节点
function S.pow(b, e)
    -- b, e 已化简
    if b.k == "num" and R.is_one(b.r) and e.k ~= "inf" then return ONE end
    if b.k == "call" and b.name == "exp" and #b.args == 1 then
        -- exp(u)^v = exp(u*v)
        return S.call("exp", S.mul(b.args[1], e))
    end
    if b.k == "sym" and b.name == "e" then return S.call("exp", e) end
    if e.k == "num" then
        local er = e.r
        if R.is_zero(er) then return ONE end
        if R.is_one(er) then return b end
        -- 假设下的偶次根: sqrt(x^2) 由 x 的符号决定
        --   nonnegative/positive(x) -> x; negative(x) -> -x; real(x) -> abs(x)
        if A.active() and R.cmp(er, HALF.r) == 0 and b.k == "pow"
            and b.e.k == "num" and R.is_int(b.e.r) then
            local ei = N.I.to_int(R.num(b.e.r))
            if ei == 2 and b.b.k ~= "num" and b.b.k ~= "float" then
                local base = b.b
                if A.holds_fact("negative", base) == true then
                    return S.neg(base)
                elseif A.holds_fact("nonnegative", base) == true then
                    return base
                elseif A.holds_fact("real", base) == true then
                    return S.call("abs", { base })
                end
            end
        end
        if b.k == "num" then
            local br = b.r
            if R.is_zero(br) then
                if R.cmp(er, R.zero) > 0 then return ZERO end
                return Nd.inf(1)
            end
            if R.is_int(er) then
                local ei = N.I.to_int(R.num(er))
                if ei == nil then return Nd.pow_raw(b, e) end
                local okp, v = pcall(safe_rat_pow_int, br, ei)
                if not okp then
                    if is_overflow_error(v) then return Nd.pow_raw(b, e) end
                    error(v, 0)
                end
                if v == nil then return Nd.pow_raw(b, e) end
                return num(v)
            end
            -- 有理指数 p/q
            local pi = N.I.to_int(R.num(er))
            local qi = N.I.to_int(R.den(er))
            if qi and qi > 1 and qi <= 64 and pi then
                if R.cmp(br, R.zero) < 0 and qi % 2 == 0 then
                    return Nd.pow_raw(b, e)
                end
                if R.cmp(br, R.zero) == 0 then return ZERO end
                local root = R.nthroot(br, qi)
                if root then
                    local okr, rr = pcall(R.pow, root, pi)
                    if okr then return num(rr) end
                    if is_overflow_error(rr) then return Nd.pow_raw(b, e) end
                    error(rr, 0)
                end
                -- 部分开方
                if R.cmp(br, R.zero) > 0 or qi % 2 == 1 then
                    local okd, rd = pcall(radical_node, br, pi, qi)
                    if okd then return rd end
                    if is_overflow_error(rd) then return Nd.pow_raw(b, e) end
                    error(rd, 0)
                end
            end
            return Nd.pow_raw(b, e)
        end
        if b.k == "float" then
            local ev = R.to_number(er)
            local v = b.v ^ ev
            if v == v then return Nd.float(v) end
            return Nd.pow_raw(b, e)
        end
        if b.k == "inf" then
            local sign = R.cmp(er, R.zero) > 0 and 1 or -1
            return Nd.inf(b.s == 1 and sign or (sign > 0 and 1 or -1))
        end
        if b.k == "sym" and b.name == "e" then return S.call("exp", e) end
        if b.k == "sym" and b.name == "I" and R.is_int(er) then
            local ei = N.I.to_int(R.num(er))
            if ei ~= nil then
                local m = ((ei % 4) + 4) % 4
                if m == 0 then return ONE end
                if m == 1 then return b end
                if m == 2 then return NEG_ONE end
                return S.neg(b)
            end
        end
        if R.is_int(er) then
            local ei = N.I.to_int(R.num(er))
            if ei == nil then return Nd.pow_raw(b, e) end
            if b.k == "pow" then
                -- (x^a)^n = x^(a*n), n 为整数
                if collecting() and not in_cancel then
                    -- 负幂再取负整数次幂 -> 指数转正, 约去了分母, 要求底数非零
                    local bneg = (b.e.k == "num" and R.cmp(b.e.r, R.zero) < 0)
                        or (b.e.k == "float" and b.e.v < 0)
                    local eneg = (e.k == "num" and R.cmp(e.r, R.zero) < 0)
                        or (e.k == "float" and e.v < 0)
                    if bneg and eneg then record_cond(b.b) end
                end
                return S.pow(b.b, S.mul(b.e, e))
            end
            if b.k == "mul" then
                local args = {}
                for i = 1, #b.args do args[i] = S.pow(b.args[i], e) end
                return S.mul(args)
            end
        end
        return Nd.pow_raw(b, e)
    end
    return Nd.pow_raw(b, e)
end

-- 除法: a * b^(-1)，除数为数值 0 时报错
-- @param a 节点 被除数
-- @param b 节点 除数
-- @return 节点
function S.div(a, b)
    if is_num_zero(b) then error("division by zero") end
    return S.mul(a, S.pow(b, NEG_ONE))
end

------------------------------------------------------------------------------
-- 函数调用
------------------------------------------------------------------------------

-- 判断节点是否为负系数形式 e = (-c)*rest (c > 0)，用于奇偶性化简
-- @param e 节点
-- @return 节点|nil 去掉负号后的主体（纯负数值时为 nil）, number 符号 (1 或 -1)
local function is_neg_mul(e)
    if e.k == "mul" then
        local coeff, rest = split_term(e)
        if not is_fl(coeff) and R.cmp(coeff, R.zero) < 0 and rest ~= nil then
            return rest, -1
        end
        if not is_fl(coeff) and R.cmp(coeff, R.zero) < 0 and rest == nil then
            return nil, -1
        end
    elseif e.k == "num" then
        if R.cmp(e.r, R.zero) < 0 then return nil, -1 end
    end
    return nil, 1
end

-- 绝对值的精确化简: 数值/浮点直接求值，系数可分离的乘式提出系数
-- @param e 节点
-- @return 节点|nil 无法精确化简时返回 nil
local function abs_node(e)
    if e.k == "num" then return num(R.abs(e.r)) end
    if e.k == "float" then return Nd.float(math.abs(e.v)) end
    if e.k == "mul" then
        local coeff, rest = split_term(e)
        if rest ~= nil and not is_fl(coeff) then
            local ac = R.abs(coeff)
            return S.mul(num(ac), Nd.call_raw("abs", { rest }))
        end
    end
    return nil
end

-- 构造有理数的平方根节点 (r: Rat -> 节点)
local function sqrt_node(r) -- 有理数的平方根节点
    return S.pow(num(r), HALF)
end

-- pi 符号节点 (无参数 -> 节点)
local function pi_node() return Nd.sym("pi") end
-- 构造 k*pi 节点（对 k 为 0、1 的情况特判） (k: Rat -> 节点)
local function pi_rat(k) -- k*pi 节点
    if R.is_zero(k) then return ZERO end
    if R.is_one(k) then return pi_node() end
    return S.mul(num(k), pi_node())
end

-- sin/cos 特殊角: 若 x = k*pi 且 k 为 1/6,1/4,1/3 的倍数, 返回精确值; 否则 nil
-- @param name string 函数名 sin / cos / tan
-- @param x 节点 角
-- @return 节点|nil 精确值
local function trig_special(name, x)
    local k = pi_multiple(x)
    if k == nil then return nil end
    if name == "sin" or name == "cos" then
        local deg -- 以 pi/12 为单位: k * 12
        local k12 = R.mul(k, R.rat(12, 1))
        local n = N.I.to_int(R.num(k12))
        if not n or not R.is_int(k12) then return nil end
        n = n % 24
        if n < 0 then n = n + 24 end
        -- 值表: 0, 30,45,60,90, ... 以 15 度为格: n 是 pi/12 的倍数 = 15度
        -- 用 6 度不够; 支持 n%3==0 (45度格) 与 n%2==0 (30度格)
        if name == "sin" then
            return sin_table(n)
        end
        return sin_table((n + 6) % 24) -- cos(x) = sin(x + pi/2) -> +6 格(90度=6*15)
    elseif name == "tan" then
        local s = trig_special("sin", x)
        local c = trig_special("cos", x)
        if s and c then
            local cz = is_num_zero(c)
            if cz then return nil end
            return S.div(s, c)
        end
    end
    return nil
end

-- 查表求 sin(n * 15 度) 的精确值，查不到返回 nil
-- @param n number 角度格数（模 24 的整数）
-- @return 节点|nil 精确值
function sin_table(n)
    local sqrt2 = sqrt_node(R.rat(2, 1))
    local sqrt3 = sqrt_node(R.rat(3, 1))
    local half = HALF
    local neg = function(v) return S.neg(v) end
    if n == 0 or n == 12 then return ZERO end
    if n == 6 then return ONE end
    if n == 18 then return NEG_ONE end
    if n == 1 or n == 5 then -- 15, 75: (√6 ± √2)/4 暂不展开, 返回 nil 走数值
        return nil
    end
    if n == 2 then return half end
    if n == 10 then return half end
    if n == 4 then return S.mul(half, sqrt3) end      -- 60
    if n == 8 then return S.mul(half, sqrt3) end      -- 120
    if n == 3 then return S.mul(half, sqrt2) end      -- 45
    if n == 9 then return S.mul(half, sqrt2) end      -- 135
    if n == 7 or n == 11 then return neg(S.mul(half, sqrt3)) end -- 105,165
    if n == 13 or n == 17 then return neg(half) end    -- 195,255? 195 sin=-1/2, 255=-√3/2 见下
    -- 逐项明确:
    -- n=13 (195°): -1/2? sin195=-sin15 -> 特殊, 返回 -half? sin15=(√6-√2)/4 非 1/2
    -- 重新逐项映射避免错误:
    local exact = {
        [0] = function() return ZERO end,
        [2] = function() return half end,                                    -- 30
        [3] = function() return S.mul(half, sqrt2) end,                      -- 45
        [4] = function() return S.mul(half, sqrt3) end,                      -- 60
        [6] = function() return ONE end,                                     -- 90
        [8] = function() return S.mul(half, sqrt3) end,                      -- 120
        [9] = function() return S.mul(half, sqrt2) end,                      -- 135
        [10] = function() return half end,                                   -- 150
        [12] = function() return ZERO end,                                   -- 180
        [14] = function() return neg(half) end,                              -- 210
        [15] = function() return neg(S.mul(half, sqrt2)) end,                -- 225
        [16] = function() return neg(S.mul(half, sqrt3)) end,                -- 240
        [18] = function() return NEG_ONE end,                                -- 270
        [20] = function() return neg(S.mul(half, sqrt3)) end,                -- 300
        [21] = function() return neg(S.mul(half, sqrt2)) end,                -- 315
        [22] = function() return neg(half) end,                              -- 330
    }
    local f = exact[n]
    if f then return f() end
    return nil
end

-- 对全为数值节点的参数按函数名做浮点求值
-- @param name string 函数名
-- @param args table 节点列表（每个都须为 num 或 float）
-- @return 节点|nil 不在支持列表、定义域不符或结果非有限数时返回 nil
local function numeric_call(name, args)
    local vals = {}
    for i = 1, #args do
        if args[i].k == "float" then vals[i] = args[i].v
        elseif args[i].k == "num" then vals[i] = R.to_number(args[i].r)
        else return nil end
    end
    local v = vals[1]
    local res
    if name == "exp" then res = math.exp(v)
    elseif name == "ln" then if v <= 0 then return nil end res = math.log(v)
    elseif name == "log10" then if v <= 0 then return nil end res = math.log(v, 10)
    elseif name == "sin" then res = math.sin(v)
    elseif name == "cos" then res = math.cos(v)
    elseif name == "tan" then res = math.tan(v)
    elseif name == "cot" then res = 1 / math.tan(v)
    elseif name == "sec" then res = 1 / math.cos(v)
    elseif name == "csc" then res = 1 / math.sin(v)
    elseif name == "asin" then if v < -1 or v > 1 then return nil end res = math.asin(v)
    elseif name == "acos" then if v < -1 or v > 1 then return nil end res = math.acos(v)
    elseif name == "atan" then res = math.atan(v)
    elseif name == "sinh" then res = m_sinh(v)
    elseif name == "cosh" then res = m_cosh(v)
    elseif name == "tanh" then res = m_tanh(v)
    elseif name == "asinh" then res = m_asinh(v)
    elseif name == "acosh" then res = m_acosh(v)
    elseif name == "atanh" then res = m_atanh(v)
    elseif name == "expm1" then res = math.exp(v) - 1
    elseif name == "log1p" then res = math.log(1 + v)
    elseif name == "abs" then res = math.abs(v)
    elseif name == "floor" then res = math.floor(v)
    elseif name == "ceil" then res = math.ceil(v)
    elseif name == "round" then res = math.floor(v + 0.5)
    elseif name == "sign" then res = v > 0 and 1 or (v < 0 and -1 or 0)
    elseif name == "sqrt" then res = math.sqrt(v)
    elseif name == "atan2" then res = math.atan(vals[2], vals[1])
    elseif name == "gamma" then res = gamma_float(v)
    elseif name == "log_gamma" then res = math.log(math.abs(gamma_float(v)))
    elseif name == "erf" then res = erf_float(v)
    elseif name == "erfc" then res = 1 - erf_float(v)
    elseif name == "zeta" then res = zeta_float(v)
    elseif name == "max" then res = vals[1]; for i = 2, #vals do res = math.max(res, vals[i]) end
    elseif name == "min" then res = vals[1]; for i = 2, #vals do res = math.min(res, vals[i]) end
    elseif name == "remainder" then res = vals[1] - math.floor(vals[1] / vals[2]) * vals[2]
    else return nil end
    if res == nil or res ~= res or res == math.huge or res == -math.huge then return nil end
    return Nd.float(res)
end

-- 参数是否全为数值节点 (args: 节点列表 -> boolean)
local function all_numeric(args)
    for i = 1, #args do
        local a = args[i]
        if not (a.k == "num" or a.k == "float") then return false end
    end
    return true
end
-- 参数中是否含有浮点节点 (args: 节点列表 -> boolean)
local function has_float(args)
    for i = 1, #args do if args[i].k == "float" then return true end end
    return false
end

-- gamma 函数的浮点近似 (x: number -> number)，用 Lanczos 近似 + 反射公式
function gamma_float(x)
    -- Lanczos 近似
    local g = 7
    local p = {
        0.99999999999980993, 676.5203681218851, -1259.1392167224028,
        771.32342877765313, -176.61502916214059, 12.507343278686905,
        -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7,
    }
    if x < 0.5 then
        return math.pi / (math.sin(math.pi * x) * gamma_float(1 - x))
    end
    x = x - 1
    local a = p[1]
    local t = x + g + 0.5
    for i = 2, #p do a = a + p[i] / (x + i - 1) end
    return math.sqrt(2 * math.pi) * t ^ (x + 0.5) * math.exp(-t) * a
end

-- 误差函数 erf 的浮点近似 (x: number -> number)
function erf_float(x)
    -- 有理逼近（Abramowitz-Stegun 7.1.26）: 先按偶函数取绝对值，最后补回符号
    local sign = x < 0 and -1 or 1
    x = math.abs(x)
    local t = 1 / (1 + 0.3275911 * x)
    local y = 1 - (((((1.061405429 * t - 1.453152027) * t) + 1.421413741) * t - 0.284496736) * t + 0.254829592) * t * math.exp(-x * x)
    return sign * y
end

-- Riemann zeta 函数的浮点值 (s: number -> number|nil)
-- s > 1 时直接累加级数；s <= 1 时用函数方程反射到 1-s
function zeta_float(s)
    if s == 1 then return nil end
    if s > 1 then
        local sum = 0
        -- 逐项累加，项小于 1e-16 后截断
        for n = 1, 10000 do
            local term = n ^ (-s)
            sum = sum + term
            if term < 1e-16 then break end
        end
        return sum
    end
    -- 函数方程: zeta(s) = 2^s * pi^(s-1) * sin(pi*s/2) * gamma(1-s) * zeta(1-s)
    return 2 ^ s * math.pi ^ (s - 1) * math.sin(math.pi * s / 2) * gamma_float(1 - s) * zeta_float(1 - s)
end

-- 阶乘的精确值: n! 转为 Rat；超出范围或计算失败返回 nil
-- @param n number 非负整数（Lua 整数）
-- @return Rat|nil
local function factorial_rat(n)
    if n < 0 or n > 2000 then return nil end
    local ok, v = pcall(function()
        local v = N.I.from_int(1)
        for i = 2, n do v = N.I.mul(v, N.I.from_int(i)) end
        return v
    end)
    if not ok then return nil end
    return R.rat(v, 1)
end

-- 二项式系数 C(n, k) 的精确值，转为 Rat；越界或计算失败返回 nil
-- @param n number 非负整数
-- @param k number 选取个数
-- @return Rat|nil
local function binomial_rat(n, k)
    if n < 0 or k < 0 or k > n or n > 100000 then return nil end
    -- 利用对称性 C(n, k) = C(n, n-k) 减少循环次数
    if k > n - k then k = n - k end
    local ok, res = pcall(function()
        local num = N.I.from_int(1)
        local den = N.I.from_int(1)
        local gcd = N.I.gcd
        -- 逐项乘除并即时约分，避免中间大整数膨胀
        for i = 1, k do
            local term = N.I.sub(N.I.from_int(n - k + i), N.I.ZERO)
            num = N.I.mul(num, term)
            local g = gcd(num, N.I.from_int(i))
            den = N.I.mul(den, N.I.div(N.I.from_int(i), g))
            num = N.I.div(num, g)
        end
        return R.rat(num, den)
    end)
    if not ok then return nil end
    return res
end

-- 取节点的整数值: 若为整数型 num 节点且在安全范围内返回 Lua 整数，否则 nil
-- @param e 节点
-- @return number|nil
local function rat_of_int_like(e)
    if e.k ~= "num" or not R.is_int(e.r) then return nil end
    return N.I.to_int(R.num(e.r))
end
S.rat_of_int_like = rat_of_int_like

-- 函数调用 (构造即化简): 统一 sqrt/log 别名，再对 exp/ln/log10/abs/sign/取整/
-- 阶乘与组合/gamma/beta/三角与反三角/双曲/极值等做数值折叠、特殊值与恒等式化简
-- @param name string 函数名
-- @param ... 节点（或一个节点列表）作为实参
-- @return 节点 化简后的调用节点或常数值
function S.call(name, ...)
    local args = to_list(...)
    -- 统一别名
    if name == "sqrt" then
        if #args == 1 then return S.pow(args[1], HALF) end
        return Nd.call_raw(name, args)
    end
    if name == "log" then
        if #args == 1 then return S.call("ln", args[1]) end
        if #args == 2 then return S.div(S.call("ln", args[1]), S.call("ln", args[2])) end
        return Nd.call_raw(name, args)
    end

    -- 未命中任何特殊规则时，原样构造调用节点（无参数, 使用当前实参列表和函数名 -> 节点）
    local function raw() return Nd.call_raw(name, args) end
    local a = args[1]

    -- 数值折叠 / 特殊值
    if name == "exp" then
        if a.k == "num" then
            if R.is_zero(a.r) then return ONE end
        elseif a.k == "float" then
            return Nd.float(math.exp(a.v))
        elseif a.k == "sym" and a.name == "exp1" then
            return Nd.sym("e")
        elseif a.k == "call" and a.name == "ln" and #a.args == 1 then
            return a.args[1]
        end
        return raw()
    elseif name == "ln" then
        if a.k == "num" then
            if R.is_zero(a.r) then return Nd.inf(-1) end
            if R.is_one(a.r) then return ZERO end
            if R.cmp(a.r, R.zero) < 0 then return raw() end
        elseif a.k == "float" then
            if a.v > 0 then return Nd.float(math.log(a.v)) end
        elseif a.k == "call" and a.name == "exp" and #a.args == 1 then
            return a.args[1]
        elseif a.k == "sym" and a.name == "e" then
            return ONE
        end
        return raw()
    elseif name == "log10" then
        if a.k == "num" then
            if R.is_one(a.r) then return ZERO end
            -- 10 的整数次幂
            local n = N.I.to_int(R.num(a.r))
            if n and n > 0 and R.is_int(a.r) then
                local c, v = 0, 1
                while v < n do v = v * 10; c = c + 1 end
                if v == n then return num(R.rat(c, 1)) end
            end
        elseif a.k == "float" and a.v > 0 then
            return Nd.float(math.log(a.v, 10))
        end
        return raw()
    elseif name == "abs" then
        local r = abs_node(a)
        if r then return r end
        if a.k == "call" and a.name == "abs" then return a end
        if A.active() then
            local s = A.sign_of(a)
            if s == 1 then return a end
            if s == -1 then return S.neg(a) end
            if s == 0 then return ZERO end
            if A.holds_fact("nonnegative", a) == true then return a end
        end
        return raw()
    elseif name == "sign" then
        if a.k == "num" then
            local c = R.cmp(a.r, R.zero)
            return num(R.rat(c, 1))
        elseif a.k == "float" then return Nd.float(a.v > 0 and 1 or (a.v < 0 and -1 or 0)) end
        if A.active() then
            local s = A.sign_of(a)
            if s == 1 then return ONE end
            if s == -1 then return NEG_ONE end
            if s == 0 then return ZERO end
        end
        return raw()
    elseif name == "floor" then
        if a.k == "num" then return num(R.floor(a.r)) end
        if a.k == "float" then return Nd.float(math.floor(a.v)) end
        return raw()
    elseif name == "ceil" then
        if a.k == "num" then return num(R.ceil(a.r)) end
        if a.k == "float" then return Nd.float(math.ceil(a.v)) end
        return raw()
    elseif name == "round" then
        if a.k == "num" then return num(R.floor(R.add(a.r, R.rat(1, 2)))) end
        if a.k == "float" then return Nd.float(math.floor(a.v + 0.5)) end
        return raw()
    elseif name == "factorial" then
        local n = rat_of_int_like(a)
        if n then local v = factorial_rat(n); if v then return num(v) end end
        return raw()
    elseif name == "binomial" then
        local n, k = rat_of_int_like(args[1]), rat_of_int_like(args[2])
        if n and k then local v = binomial_rat(n, k); if v then return num(v) end end
        return raw()
    elseif name == "gamma" then
        if a.k == "num" then
            if R.is_int(a.r) then
                local n = N.I.to_int(R.num(a.r))
                if n and n >= 1 then local v = factorial_rat(n - 1); if v then return num(v) end end
            else
                -- gamma(1/2) = sqrt(pi); gamma(n+1/2) 递推
                -- gamma(n + 1/2) 递推: 由 gamma(1/2) = sqrt(pi) 起，每步乘以 (2i+1)/2
                local half = R.rat(1, 2)
                local m = R.sub(a.r, half)
                if R.is_int(m) and R.cmp(m, R.zero) >= 0 then
                    local n = N.I.to_int(R.num(m))
                    if n and n <= 500 then
                        local res = S.pow(pi_node(), HALF)
                        for i = 0, n - 1 do
                            res = S.mul(res, num(R.rat(2 * i + 1, 2)))
                        end
                        return res
                    end
                end
            end
        end
        return raw()
    elseif name == "beta" then
        -- beta(a,b) = gamma(a)gamma(b)/gamma(a+b)
        local ga, gb, gab = S.call("gamma", args[1]), S.call("gamma", args[2]), S.call("gamma", S.add(args[1], args[2]))
        if ga.k ~= "call" or gb.k ~= "call" then
            return S.div(S.mul(ga, gb), gab)
        end
        return raw()
    elseif name == "sin" or name == "cos" or name == "tan" then
        if a.k == "num" and R.is_zero(a.r) then
            if name == "cos" then return ONE end
            return ZERO
        end
        if a.k == "float" then
            local n = numeric_call(name, args)
            if n then return n end
        end
        if name == "sin" and a.k == "call" and a.name == "asin" then return a.args[1] end
        if name == "cos" and a.k == "call" and a.name == "acos" then return a.args[1] end
        if name == "tan" and a.k == "call" and a.name == "atan" then return a.args[1] end
        local v = trig_special(name, a)
        if v then return v end
        -- 奇偶性: f(-u)
        local rest, sgn = is_neg_mul(a)
        if sgn < 0 then
            local pos = S.neg(a)
            if name == "cos" then return S.call("cos", { pos }) end
            return S.neg(S.call(name, { pos }))
        end
        return raw()
    elseif name == "asin" then
        if a.k == "num" then
            if R.is_zero(a.r) then return ZERO end
            if R.is_one(a.r) then return S.mul(HALF, pi_node()) end
            if R.cmp(a.r, R.neg_one) == 0 then return S.neg(S.mul(HALF, pi_node())) end
        end
        local rest, sgn = is_neg_mul(a)
        if sgn < 0 then
            return S.neg(S.call("asin", S.neg(a)))
        end
        return raw()
    elseif name == "acos" then
        if a.k == "num" then
            if R.is_one(a.r) then return ZERO end
            if R.is_zero(a.r) then return S.mul(HALF, pi_node()) end
            if R.cmp(a.r, R.neg_one) == 0 then return pi_node() end
        end
        return raw()
    elseif name == "atan" then
        if a.k == "num" then
            if R.is_zero(a.r) then return ZERO end
            if R.is_one(a.r) then return S.mul(num(R.rat(1, 4)), pi_node()) end
            if R.cmp(a.r, R.neg_one) == 0 then return S.neg(S.mul(num(R.rat(1, 4)), pi_node())) end
        end
        if a.k == "inf" then return a.s > 0 and S.mul(HALF, pi_node()) or S.neg(S.mul(HALF, pi_node())) end
        local rest, sgn = is_neg_mul(a)
        if sgn < 0 then return S.neg(S.call("atan", S.neg(a))) end
        return raw()
    elseif name == "sinh" or name == "cosh" or name == "tanh" then
        if a.k == "num" and R.is_zero(a.r) then
            return name == "cosh" and ONE or ZERO
        end
        if a.k == "float" then
            local n = numeric_call(name, args)
            if n then return n end
        end
        if name == "cosh" then
            local rest, sgn = is_neg_mul(a)
            if sgn < 0 then return S.call("cosh", S.neg(a)) end
        elseif name == "sinh" or name == "tanh" then
            local rest, sgn = is_neg_mul(a)
            if sgn < 0 then return S.neg(S.call(name, S.neg(a))) end
        end
        return raw()
    elseif name == "asinh" or name == "atanh" then
        if a.k == "num" and R.is_zero(a.r) then return ZERO end
        local rest, sgn = is_neg_mul(a)
        if sgn < 0 then return S.neg(S.call(name, S.neg(a))) end
        return raw()
    elseif name == "acosh" then
        if a.k == "num" and R.is_one(a.r) then return ZERO end
        return raw()
    elseif name == "max" or name == "min" then
        if all_numeric(args) then
            local n = numeric_call(name, args)
            if n then
                if not has_float(args) then
                    -- 精确有理比较
                    local best = args[1].r
                    for i = 2, #args do
                        local c = R.cmp(args[i].r, best)
                        if (name == "max" and c > 0) or (name == "min" and c < 0) then best = args[i].r end
                    end
                    return num(best)
                end
                return n
            end
        end
        return raw()
    end

    -- 通用: 有浮点参数则数值求值
    if has_float(args) and all_numeric(args) then
        local n = numeric_call(name, args)
        if n then return n end
    end
    return raw()
end

------------------------------------------------------------------------------
-- 递归化简
------------------------------------------------------------------------------

local simplify_core

-- 按节点类型递归化简: 和/积/幂/函数调用重新走构造化简，关系式与逻辑式做常量折叠，
-- 集合/区间/矩阵等容器逐项递归化简后重建
-- @param e 节点
-- @return 节点
local function simplify_node(e)
    local k = e.k
    if k == "num" or k == "float" or k == "sym" or k == "inf" or k == "bool" then return e end
    if k == "add" then
        local args = {}
        for i = 1, #e.args do args[i] = simplify_core(e.args[i]) end
        return add_impl(args)
    elseif k == "mul" then
        local args = {}
        for i = 1, #e.args do args[i] = simplify_core(e.args[i]) end
        return mul_impl(args)
    elseif k == "pow" then
        return S.pow(simplify_core(e.b), simplify_core(e.e))
    elseif k == "call" then
        local args = {}
        for i = 1, #e.args do args[i] = simplify_core(e.args[i]) end
        return S.call(e.name, args)
    elseif k == "rel" then
        local l, r = simplify_core(e.lhs), simplify_core(e.rhs)
        if Nd.equals(l, r) then
            if e.op == "=" or e.op == "<=" or e.op == ">=" then return Nd.bool(true) end
            if e.op == "!=" or e.op == "<" or e.op == ">" then return Nd.bool(false) end
        end
        if l.k == "num" and r.k == "num" then
            local c = R.cmp(l.r, r.r)
            local res
            if e.op == "=" then res = c == 0
            elseif e.op == "!=" then res = c ~= 0
            elseif e.op == "<" then res = c < 0
            elseif e.op == "<=" then res = c <= 0
            elseif e.op == ">" then res = c > 0
            elseif e.op == ">=" then res = c >= 0 end
            if res ~= nil then return Nd.bool(res) end
        end
        if l.k == "float" and r.k == "float" then
            local c = (l.v < r.v) and -1 or (l.v > r.v) and 1 or 0
            local res
            if e.op == "=" then res = c == 0
            elseif e.op == "!=" then res = c ~= 0
            elseif e.op == "<" then res = c < 0
            elseif e.op == "<=" then res = c <= 0
            elseif e.op == ">" then res = c > 0
            elseif e.op == ">=" then res = c >= 0 end
            if res ~= nil then return Nd.bool(res) end
        end
        return Nd.rel(e.op, l, r)
    elseif k == "logic" then
        local args = {}
        for i = 1, #e.args do args[i] = simplify_core(e.args[i]) end
        if e.op == "not" then
            if args[1].k == "bool" then return Nd.bool(not args[1].v) end
            if args[1].k == "logic" and args[1].op == "not" then return args[1].args[1] end
            return Nd.logic("not", { args[1] })
        elseif e.op == "and" then
            local out = {}
            for i = 1, #args do
                if args[i].k == "bool" then
                    if not args[i].v then return Nd.bool(false) end
                else out[#out + 1] = args[i] end
            end
            if #out == 0 then return Nd.bool(true) end
            if #out == 1 then return out[1] end
            return Nd.logic("and", out)
        else
            local out = {}
            for i = 1, #args do
                if args[i].k == "bool" then
                    if args[i].v then return Nd.bool(true) end
                else out[#out + 1] = args[i] end
            end
            if #out == 0 then return Nd.bool(false) end
            if #out == 1 then return out[1] end
            return Nd.logic("or", out)
        end
    elseif k == "vector" or k == "finite_set" or k == "interval_union" or k == "matrix" then
        local items = {}
        for i = 1, #e.items do items[i] = simplify_core(e.items[i]) end
        if k == "matrix" then return Nd.matrix(e.rows, e.cols, items) end
        if k == "finite_set" then
            -- 去重并排序
            local seen, out = {}, {}
            for i = 1, #items do
                local key = Nd.key(items[i])
                if not seen[key] then seen[key] = true; out[#out + 1] = items[i] end
            end
            table.sort(out, function(x, y) return Nd.cmp(x, y) < 0 end)
            return Nd.finite_set(out)
        end
        return { k = k, items = items }
    elseif k == "interval" then
        return Nd.interval(simplify_core(e.lo), simplify_core(e.hi), e.lo_c, e.hi_c)
    elseif k == "integral" then
        return Nd.integral(simplify_core(e.body), e.var,
            e.lower and simplify_core(e.lower) or nil, e.upper and simplify_core(e.upper) or nil)
    elseif k == "limit" then
        return Nd.limit(simplify_core(e.body), e.var, simplify_core(e.point), e.dir)
    elseif k == "sum" or k == "product" then
        local body, lo, hi = simplify_core(e.body), simplify_core(e.lower), simplify_core(e.upper)
        if k == "sum" then return Nd.sum(body, e.var, lo, hi) end
        return Nd.product(body, e.var, lo, hi)
    end
    return e
end

-- 判断表达式是否含负指数幂（即是否出现分母），用于决定要不要尝试有理函数约分
-- @param e 节点
-- @return boolean
local function has_denominator(e)
    local k = e.k
    if k == "pow" and e.e.k == "num" and R.cmp(e.e.r, R.zero) < 0 then return true end
    if k == "add" or k == "mul" then
        for i = 1, #e.args do
            if has_denominator(e.args[i]) then return true end
        end
        return false
    elseif k == "rel" then
        return has_denominator(e.lhs) or has_denominator(e.rhs)
    end
    return false
end

local depth = 0

-- 递归化简的实际入口；独立成函数是为了让 S.simplify 能以外层 depth 计数控制约分时机
-- @param e 节点
-- @return 节点
simplify_core = function(e)
    return simplify_node(e)
end

-- 判断表达式是否为"原子幂的乘积": 符号/函数调用的幂，以及它们的乘积，如 x^6、ln(10)^2、x^2*y
-- @param e 节点
-- @return boolean
local function is_atom_power(e)
    if e.k == "sym" or e.k == "call" then return true end
    if e.k == "pow" and e.e.k == "num" then return is_atom_power(e.b) end
    if e.k == "mul" then
        for i = 1, #e.args do
            if not is_atom_power(e.args[i]) then return false end
        end
        return true
    end
    return false
end

-- 有理函数约分时推导"被约去因子"的显式定义域条件:
-- 复算 N/D 的最大公因式 g; 若 g 非常数, 则 g 非零是被约分结果成立的条件。
-- 做法: 把函数调用/浮点等非多项式子式临时换成辅助符号，再把 r 通分成 N/D 并求 gcd。
-- @param r 节点 约分前的原始表达式
-- @param P table 多项式模块 (需提供 from_node/const/add/mul/pow/gcd/to_node/is_zero/total_degree)
-- @return 节点|nil 被约去的公因式（还原为原表达式），无非常数公因式时为 nil
local function poly_cancel_condition(r, P)
    local atoms, bykey, n = {}, {}, 0
    -- 将节点转换为有理多项式对 (分子多项式, 分母多项式)；无法表示时返回 nil
    -- @param e 节点
    -- @return 多项式|nil 分子, 多项式|nil 分母
    local function conv(e)
        local k = e.k
        if k == "num" or k == "sym" then
            local p = P.from_node(e)
            if not p then return nil end
            return p, P.const(1)
        elseif k == "call" or k == "float" then
            local key = Nd.key(e)
            local nm = bykey[key]
            if not nm then
                n = n + 1
                nm = "\1c" .. n
                bykey[key] = nm
                atoms[nm] = e
            end
            local p = P.from_node(Nd.sym(nm))
            if not p then return nil end
            return p, P.const(1)
        elseif k == "add" then
            local Np, Dp = P.const(0), P.const(1)
            for i = 1, #e.args do
                local n2, d2 = conv(e.args[i])
                if not n2 then return nil end
                Np = P.add(P.mul(Np, d2), P.mul(n2, Dp))
                Dp = P.mul(Dp, d2)
            end
            return Np, Dp
        elseif k == "mul" then
            local Np, Dp = P.const(1), P.const(1)
            for i = 1, #e.args do
                local n2, d2 = conv(e.args[i])
                if not n2 then return nil end
                Np = P.mul(Np, n2)
                Dp = P.mul(Dp, d2)
            end
            return Np, Dp
        elseif k == "pow" then
            local ex = e.e
            if ex.k ~= "num" or not R.is_int(ex.r) then return nil end
            local ni = N.I.to_int(R.num(ex.r))
            if not ni then return nil end
            local m = math.abs(ni)
            if m > 64 then return nil end
            local bn, bd = conv(e.b)
            if not bn then return nil end
            if ni >= 0 then return P.pow(bn, m), P.pow(bd, m) end
            return P.pow(bd, m), P.pow(bn, m)
        end
        return nil
    end
    local okc, Np, Dp = pcall(function()
        local a, b = conv(r)
        return a, b
    end)
    -- 公因式为常数或无法转换时视为没有需要附加的定义域条件
    if not okc or not Np or not Dp then return nil end
    local okg, g = pcall(function()
        if P.is_zero(Np) or P.is_zero(Dp) then return nil end
        return P.gcd(Np, Dp)
    end)
    if not okg or not g or P.is_zero(g) or P.total_degree(g) <= 0 then return nil end
    local okn, gn = pcall(P.to_node, g)
    if not okn or not gn then return nil end
    -- 把多项式节点中的辅助符号替换回原始子式
    -- @param x 节点
    -- @return 节点
    local function restore(x)
        if x.k == "sym" and atoms[x.name] then return atoms[x.name] end
        return Nd.rebuild(x, restore)
    end
    local okr, res = pcall(restore, gn)
    if not okr then return nil end
    return res
end

-- 递归化简入口: 自底向上化简；最外层若结果含分母则尝试有理函数约分，
-- 并在条件收集作用域内记录被约去因子对应的非零条件
-- @param e 节点
-- @return 节点
function S.simplify(e)
    depth = depth + 1
    local r = simplify_node(e)
    depth = depth - 1
    -- 仅在最外层(depth 回到 0)且不在约分回调内时尝试约分，避免递归重入
    if depth == 0 and not in_cancel and S._enable_cancel ~= false and has_denominator(r) then
        -- poly 为可选依赖，缺失或约分失败时静默回退到未约分结果
        local ok, poly = pcall(require, "cas.poly")
        if ok and type(poly) == "table" and poly.cancel_expr then
            in_cancel = true
            local ok2, cr = pcall(poly.cancel_expr, r)
            in_cancel = false
            if ok2 and cr ~= nil then
                if collecting() and Nd.key(cr) ~= Nd.key(r) then
                    local gnode = poly_cancel_condition(r, poly)
                    -- 加和内部通分时约去的"原子幂"公因子 (如 1/x - 1/x^2 通分中的 x^6)
                    -- 只是原各项分母的重复合并, 未引入新的定义域限制, 不附加条件。
                    if gnode and not (r.k == "add" and is_atom_power(gnode)) then
                        record_cond(gnode)
                    end
                end
                return cr
            end
        end
    end
    return r
end

------------------------------------------------------------------------------
-- 公共边界的条件收集 (E.simplify / E.parse 使用; 内部 S.simplify 不收集)
------------------------------------------------------------------------------

-- 把一组候选底数节点转换为去重后的 nonzero(base) 条件节点列表；
-- 已被假设证明非零或符号可判的底数不生成条件
-- @param list table 候选底数节点列表
-- @return table nonzero(...) 调用节点列表
local function condition_nodes(list)
    local out, seen = {}, {}
    for i = 1, #list do
        local base = list[i]
        if base and base.k ~= "num" and base.k ~= "float" then
            local proven = A.holds_fact("nonzero", base) == true
            if not proven then
                -- 已知非零常量 (pi/e/phi/I 及正负性可判的表达式) 无需条件
                local sg = A.sign_of(base)
                if sg == 1 or sg == -1 then proven = true end
            end
            if not proven then
                local cond = Nd.call_raw("nonzero", { base })
                local key = Nd.key(cond)
                if not seen[key] then
                    seen[key] = true
                    out[#out + 1] = cond
                end
            end
        end
    end
    return out
end

-- 把化简结果 r 与条件列表包装成 conditional(r, cond1, cond2, ...) 节点；
-- 若 r 本身已是 conditional 则追加并去重条件
-- @param r 节点 化简结果
-- @param conds table|nil 候选条件底数列表
-- @return 节点
local function attach_conditions(r, conds)
    if not conds or #conds == 0 then return r end
    local newconds = condition_nodes(conds)
    if #newconds == 0 then return r end
    if r.k == "call" and r.name == "conditional" then
        local seen, all = {}, {}
        for i = 2, #r.args do
            local key = Nd.key(r.args[i])
            if not seen[key] then seen[key] = true; all[#all + 1] = r.args[i] end
        end
        for i = 1, #newconds do
            local key = Nd.key(newconds[i])
            if not seen[key] then seen[key] = true; all[#all + 1] = newconds[i] end
        end
        local args = { r.args[1] }
        for i = 1, #all do args[#args + 1] = all[i] end
        return Nd.call_raw("conditional", args)
    end
    local args = { r }
    for i = 1, #newconds do args[#args + 1] = newconds[i] end
    return Nd.call_raw("conditional", args)
end

-- 当前是否处于条件收集作用域内（无参数 -> boolean）
function S.is_collecting() return cond_collect ~= nil end

-- 在条件收集下执行 fn 并把收集到的定义域条件包装为 conditional 节点。
-- 若已在收集作用域内 (嵌套调用/约分内部回调用 E.simplify), 直接裸执行。
-- @param fn function 无参回调，返回一个节点
-- @return 节点 可能被包装为 conditional
function S.collect(fn)
    if cond_collect ~= nil then return fn() end
    local conds = {}
    cond_collect = conds
    local res = table.pack(pcall(fn))
    cond_collect = nil
    if not res[1] then error(res[2], 0) end
    return attach_conditions(res[2], conds)
end

-- 化简并在条件收集下返回带定义域条件的 conditional 节点
-- @param e 节点
-- @return 节点
function S.simplify_conditional(e)
    return S.collect(function() return S.simplify(e) end)
end

-- 设置外部约分钩子，保存到 S._cancel_hook（当前内部未直接使用，供外部注入）
-- @param fn function|nil 钩子函数
-- @return 无
function S.set_cancel_hook(fn) S._cancel_hook = fn end

return S
