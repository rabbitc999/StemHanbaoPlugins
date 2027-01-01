-- cas.format: 表达式文本输出，展示风格与 LMCAS 一致（如 x^2 + 2*x + 1、sqrt(2)、vector(-1,1)）
--
-- 主要导出：
--   format(e, parent?) / tostring(e)
--     e: AST 节点；parent: 外层优先级，省略为 0。返回可被 parser 重新解析的表达式文本 (string)。

local N = require("cas.numbers")
local R = N.R
local Nd = require("cas.node")

local F = {}

------------------------------------------------------------------------------
-- 常量与通用辅助
------------------------------------------------------------------------------

-- 输出优先级：数值越大结合越紧；parent 优先级高于自身时需要加括号
local P_REL = 10
local P_OR = 12
local P_AND = 14
local P_NOT = 16
local P_ADD = 20
local P_MUL = 30
local P_POW = 40
local P_ATOM = 50

local fmt -- 前向声明，供互相递归的格式化函数使用

-- 格式化浮点数，整数值省略小数点，非有限值写成函数记号（v: number -> string）
local function fmt_float(v)
    if v ~= v then return "nan" end
    if v == math.huge then return "infinity(1)" end
    if v == -math.huge then return "infinity(-1)" end
    if v == 0 then return "0" end
    if v == math.floor(v) and math.abs(v) < 1e15 then
        return string.format("%d", math.floor(v))
    end
    local s = string.format("%.15g", v)
    return s
end

-- 判断按当前优先级是否需要给子表达式加括号（own, parent: integer -> boolean）
local function need_parens(own, parent)
    return own < parent
end

-- 用分隔符连接字符串列表（items: string[], sep: string -> string）
local function join(items, sep)
    return table.concat(items, sep)
end

------------------------------------------------------------------------------
-- 节点格式化
------------------------------------------------------------------------------

-- 格式化幂表达式，处理 1 次幂、平方根、负指数倒数与普通幂（e: node, parent: integer -> string）
local function fmt_pow(e, parent)
    local b, ex = e.b, e.e
    local base_s
    local own = P_POW
    if ex.k == "num" then
        local er = ex.r
        if R.cmp(er, R.one) == 0 then return fmt(b, parent) end
        -- sqrt 形式
        if R.cmp(er, R.rat(1, 2)) == 0 then
            local s = "sqrt(" .. fmt(b, 0) .. ")"
            if need_parens(P_ATOM, parent) then return "(" .. s .. ")" end
            return s
        end
        -- 负指数: 倒数形式
        if R.cmp(er, R.zero) < 0 then
            local pos = Nd.num(R.neg(er))
            local den
            if R.cmp(er, R.neg_one) == 0 then
                den = fmt(b, P_POW + 1)
            else
                den = fmt_pow({ k = "pow", b = b, e = pos }, P_POW + 1)
            end
            local s = "1/" .. den
            if need_parens(P_MUL, parent) then return "(" .. s .. ")" end
            return s
        end
    end
    -- 一般情形 base^exponent
    base_s = fmt(b, P_POW + 1)
    local ex_s
    if ex.k == "num" then
        local er = ex.r
        if R.is_int(er) and R.cmp(er, R.zero) > 0 then
            ex_s = R.tostring(er)
        elseif R.cmp(er, R.zero) < 0 then
            ex_s = "(" .. R.tostring(er) .. ")"
        else
            -- 正分数指数
            ex_s = "(" .. R.tostring(er) .. ")"
        end
    else
        ex_s = fmt(ex, P_ATOM)
    end
    local s = base_s .. "^" .. ex_s
    if need_parens(own, parent) then return "(" .. s .. ")" end
    return s
end

-- 格式化乘法：提取有理/浮点系数，把负指数因子归入分母并合并为单个分式（e: node, parent: integer -> string）
local function fmt_mul(e, parent)
    local factors = e.args
    local idx = 1
    local coeff = R.one
    local fcoeff = 1
    local has_f = false
    if factors[1] and factors[1].k == "num" then
        coeff = factors[1].r
        idx = 2
    elseif factors[1] and factors[1].k == "float" then
        fcoeff = factors[1].v
        has_f = true
        idx = 2
    end
    local numf, denf = {}, {}
    for i = idx, #factors do
        local f = factors[i]
        -- 负指数等价于分母中的正指数，提取出来后可在分式层面统一排版。
        if f.k == "pow" and f.e.k == "num" and R.cmp(f.e.r, R.zero) < 0 then
            local pos = Nd.num(R.neg(f.e.r))
            if R.is_one(pos.r) then
                denf[#denf + 1] = fmt(f.b, P_MUL + 1)
            else
                denf[#denf + 1] = fmt({ k = "pow", b = f.b, e = pos }, P_MUL + 1)
            end
        else
            numf[#numf + 1] = fmt(f, P_MUL + 1)
        end
    end

    local neg = false
    local p_str, q_str = "1", "1"
    if has_f then
        if fcoeff < 0 then neg = true; fcoeff = -fcoeff end
    else
        if R.cmp(coeff, R.zero) < 0 then neg = true; coeff = R.neg(coeff) end
        p_str = N.I.tostring(R.num(coeff))
        q_str = N.I.tostring(R.den(coeff))
    end

    local s
    if #denf == 0 then
        local parts = {}
        if has_f then
            if fcoeff ~= 1 or #numf == 0 then parts[#parts + 1] = fmt_float(fcoeff) end
        elseif p_str ~= "1" or q_str ~= "1" then
            -- 有理系数整体作为第一个因子 (如 1/2*x)
            parts[#parts + 1] = R.tostring(coeff)
        end
        for i = 1, #numf do parts[#parts + 1] = numf[i] end
        if #parts == 0 then parts[1] = "1" end
        s = join(parts, "*")
    else
        -- 有分母
        local nparts = {}
        if has_f then
            if fcoeff ~= 1 or #numf == 0 then nparts[#nparts + 1] = fmt_float(fcoeff) end
        else
            if q_str ~= "1" then
                if p_str ~= "1" or #numf == 0 then nparts[#nparts + 1] = p_str end
                table.insert(denf, 1, q_str)
            elseif p_str ~= "1" then
                nparts[#nparts + 1] = p_str
            end
        end
        for i = 1, #numf do nparts[#nparts + 1] = numf[i] end
        local num_s = #nparts == 0 and "1" or join(nparts, "*")
        local den_s = join(denf, "*")
        if #denf > 1 then den_s = "(" .. den_s .. ")" end
        s = num_s .. "/" .. den_s
    end
    if neg then s = "-" .. s end
    local own = (#denf > 0) and P_MUL or P_MUL
    if need_parens(own, parent) then return "(" .. s .. ")" end
    return s
end

-- 将加法项拆为符号与去掉负号的节点，供统一排版成 a - b（t: node -> string, node）
local function split_sign(t)
    if t.k == "num" then
        if R.cmp(t.r, R.zero) < 0 then return "-", Nd.num(R.neg(t.r)) end
        return "+", t
    end
    if t.k == "mul" and t.args[1] and t.args[1].k == "num" then
        local c = t.args[1].r
        if R.cmp(c, R.zero) < 0 then
            local args = { Nd.num(R.neg(c)) }
            for i = 2, #t.args do args[#args + 1] = t.args[i] end
            return "-", Nd.mul_raw(args)
        end
    end
    if t.k == "float" then
        if t.v < 0 then return "-", Nd.float(-t.v) end
    end
    if t.k == "mul" and t.args[1] and t.args[1].k == "float" then
        if t.args[1].v < 0 then
            local args = { Nd.float(-t.args[1].v) }
            for i = 2, #t.args do args[#args + 1] = t.args[i] end
            return "-", Nd.mul_raw(args)
        end
    end
    return "+", t
end

-- 格式化加法链，把各项符号提到运算符位置并用空格分隔（e: node, parent: integer -> string）
local function fmt_add(e, parent)
    local parts = {}
    local first = true
    for i = 1, #e.args do
        local sgn, abs_t = split_sign(e.args[i])
        local body
        if abs_t.k == "mul" then body = fmt_mul(abs_t, P_ADD)
        elseif abs_t.k == "add" then body = "(" .. fmt_add(abs_t, 0) .. ")"
        else body = fmt(abs_t, P_ADD) end
        -- 若项本身是有理数系数 1 的 mul 已被拆掉
        if first then
            if sgn == "-" then parts[#parts + 1] = "-" .. body
            else parts[#parts + 1] = body end
            first = false
        else
            parts[#parts + 1] = (sgn == "-" and " - " or " + ") .. body
        end
    end
    local s = join(parts, "")
    if need_parens(P_ADD, parent) then return "(" .. s .. ")" end
    return s
end

------------------------------------------------------------------------------
-- 分派入口与导出
------------------------------------------------------------------------------

-- 按节点种类分派到对应格式化器，并按 parent 优先级决定是否加括号
-- @param e 待格式化的 AST 节点 (node)
-- @param parent 外层运算符优先级，省略为 0 (integer|nil)
-- @return 表达式文本 (string)
fmt = function(e, parent)
    parent = parent or 0
    local k = e.k
    if k == "num" then
        local s = R.tostring(e.r)
        return s
    elseif k == "float" then
        return fmt_float(e.v)
    elseif k == "sym" then
        return e.name
    elseif k == "inf" then
        return e.s > 0 and "infinity(1)" or "infinity(-1)"
    elseif k == "bool" then
        return e.v and "true" or "false"
    elseif k == "add" then
        return fmt_add(e, parent)
    elseif k == "mul" then
        return fmt_mul(e, parent)
    elseif k == "pow" then
        return fmt_pow(e, parent)
    elseif k == "call" then
        local parts = {}
        for i = 1, #e.args do parts[i] = fmt(e.args[i], 0) end
        return e.name .. "(" .. join(parts, ",") .. ")"
    elseif k == "rel" then
        local s = fmt(e.lhs, P_REL + 1) .. " " .. e.op .. " " .. fmt(e.rhs, P_REL + 1)
        if need_parens(P_REL, parent) then return "(" .. s .. ")" end
        return s
    elseif k == "logic" then
        if e.op == "not" then
            local s = "not " .. fmt(e.args[1], P_NOT)
            if need_parens(P_NOT, parent) then return "(" .. s .. ")" end
            return s
        end
        local p = e.op == "and" and P_AND or P_OR
        local parts = {}
        for i = 1, #e.args do parts[i] = fmt(e.args[i], p + 1) end
        local s = join(parts, e.op == "and" and " and " or " or ")
        if need_parens(p, parent) then return "(" .. s .. ")" end
        return s
    elseif k == "vector" then
        local parts = {}
        for i = 1, #e.items do parts[i] = fmt(e.items[i], 0) end
        return "vector(" .. join(parts, ",") .. ")"
    elseif k == "matrix" then
        local parts = { tostring(e.rows), tostring(e.cols) }
        for i = 1, #e.items do parts[#parts + 1] = fmt(e.items[i], 0) end
        return "matrix(" .. join(parts, ",") .. ")"
    elseif k == "finite_set" then
        local parts = {}
        for i = 1, #e.items do parts[i] = fmt(e.items[i], 0) end
        return "finite_set(" .. join(parts, ",") .. ")"
    elseif k == "interval" then
        return "interval(" .. fmt(e.lo, 0) .. "," .. fmt(e.hi, 0) .. "," ..
            (e.lo_c and "1" or "0") .. "," .. (e.hi_c and "1" or "0") .. ")"
    elseif k == "interval_union" then
        local parts = {}
        for i = 1, #e.items do parts[i] = fmt(e.items[i], 0) end
        return "interval_union(" .. join(parts, ",") .. ")"
    elseif k == "integral" then
        if e.lower then
            return "integral(" .. e.var .. "," .. fmt(e.lower, 0) .. "," .. fmt(e.upper, 0) .. "," .. fmt(e.body, 0) .. ")"
        end
        return "integral(" .. e.var .. "," .. fmt(e.body, 0) .. ")"
    elseif k == "limit" then
        return "limit(" .. fmt(e.body, 0) .. "," .. e.var .. "," .. fmt(e.point, 0) .. "," .. e.dir .. ")"
    elseif k == "sum" or k == "product" then
        return k .. "(" .. fmt(e.body, 0) .. "," .. e.var .. "," .. fmt(e.lower, 0) .. "," .. fmt(e.upper, 0) .. ")"
    end
    return "<" .. tostring(k) .. ">"
end

-- 以最低外层优先级格式化表达式（e: node -> string）
F.format = fmt

-- 将 AST 节点格式化为表达式文本
-- @param e AST 节点 (node)
-- @return 表达式文本 (string)
function F.tostring(e)
    return fmt(e, 0)
end

return F
