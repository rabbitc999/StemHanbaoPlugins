-- cas.latex: 表达式 AST -> LaTeX 输出
--
-- 用法:
--   local LATEX = require("cas.latex")
--   LATEX.tostring(node)   -- LaTeX 字符串 (无外层 $...$)
--   LATEX.latex(node)      -- 等价于 tostring
--   LATEX.format(node)     -- 等价于 tostring
-- CLI: cas_cli latex 'x^2+1/2'  ->  x^{2} + \frac{1}{2}
--
-- 约定 (与 cas.format 的节点一一对应):
--   * 有理数 p/q -> \frac{p}{q}; 负数符号提到分式外
--   * 幂: x^n -> x^{n}; x^(1/2) -> \sqrt{x}; x^(-1) -> \frac{1}{x}
--   * 乘法: 因子用 " \cdot " 连接; 负指数因子归入分母, 整体写成一个 \frac{}{}
--   * 函数: sin/cos/ln/... -> \sin(x) / \ln(x); exp(x) -> e^{x};
--           abs(x) -> \left|x\right|; sqrt(x) -> \sqrt{x}; floor/ceil -> \lfloor...\rfloor
--   * vector -> pmatrix 列向量; matrix -> pmatrix 矩阵; finite_set -> \left\{...\right\}
--   * interval -> \left[lo, hi\right] (端点开闭用 ( 或 ) 表示); interval_union -> \cup
--   * integral/limit/sum/product (节点或 call) -> \int / \lim / \sum / \prod
--   * call: 已知函数按数学记号; complex(a,b) -> a + b\mathrm{i};
--           conditional(v,c...) / piecewise(...) -> cases; decimal(...) -> 原样数字串;
--           其他 call 统一为 \operatorname{name}\left(args\right)
--   * rel: <= -> \le, >= -> \ge, != -> \ne; logic: and/or/not -> \land/\lor/\neg
local N = require("cas.numbers")
local R = N.R
local Nd = require("cas.node")

local LATEX = {}

------------------------------------------------------------------------------
-- 优先级常量与通用辅助
------------------------------------------------------------------------------

-- LaTeX 输出优先级：数值越大结合越紧
local P_OR = 1
local P_AND = 2
local P_NOT = 5
local P_REL = 4
local P_ADD = 10
local P_MUL = 20
local P_POW = 30
local P_ATOM = 40

-- 用 \left( \right) 包裹子表达式（s: string -> string）
local function paren(s)
    return "\\left(" .. s .. "\\right)"
end

-- 子表达式优先级低于外层时加括号（own, parent: integer -> string）
local function wrap(s, own, parent)
    if own < parent then return paren(s) end
    return s
end

-- 转义普通文本中的 LaTeX 特殊字符，并把反斜杠写成 \backslash（s: any -> string）
local function escape_text(s)
    s = tostring(s)
    s = s:gsub("\\", "\\backslash ")
    -- 逐字符给 LaTeX 特殊字符加反斜杠（c: string -> string）
    s = s:gsub("([_%%%$#&{}~^])", function(c) return "\\" .. c end)
    return s
end

-- 仅转义 \operatorname 名称中的下划线，保留其可读性（s: any -> string）
local function escape_operatorname(s)
    return tostring(s):gsub("_", "\\_")
end

-- 取变量的符号名用于下标排版（v: node|string -> string）
local function varname(v)
    if type(v) == "table" and v.k == "sym" then return v.name end
    return tostring(v)
end

-- 常见希腊字母 / 常量符号 -> LaTeX 命令
local SYMBOLS = {
    alpha = "\\alpha", beta = "\\beta", gamma = "\\gamma", delta = "\\delta",
    epsilon = "\\epsilon", varepsilon = "\\varepsilon", zeta = "\\zeta", eta = "\\eta",
    theta = "\\theta", vartheta = "\\vartheta", iota = "\\iota", kappa = "\\kappa",
    lambda = "\\lambda", mu = "\\mu", nu = "\\nu", xi = "\\xi", omicron = "o",
    pi = "\\pi", varpi = "\\varpi", rho = "\\rho", varrho = "\\varrho",
    sigma = "\\sigma", varsigma = "\\varsigma", tau = "\\tau", upsilon = "\\upsilon",
    phi = "\\phi", varphi = "\\varphi", chi = "\\chi", psi = "\\psi", omega = "\\omega",
    Gamma = "\\Gamma", Delta = "\\Delta", Theta = "\\Theta", Lambda = "\\Lambda",
    Xi = "\\Xi", Pi = "\\Pi", Sigma = "\\Sigma", Upsilon = "\\Upsilon",
    Phi = "\\Phi", Psi = "\\Psi", Omega = "\\Omega",
}

-- 将符号名转为 LaTeX：希腊字母用命令，带下标的名字拆为 base_{sub}，其余多字符名用 \mathrm（name: string -> string）
local function fmt_sym_name(name)
    if SYMBOLS[name] then return SYMBOLS[name] end
    if name == "I" then return "\\mathrm{i}" end
    -- 下标记法: x_1 -> x_{1}
    local base, sub = name:match("^(.-)_(.+)$")
    if base and base ~= "" then
        return fmt_sym_name(base) .. "_{" .. escape_text(sub) .. "}"
    end
    if name:match("^[A-Za-z]$") then return name end
    return "\\mathrm{" .. escape_text(name) .. "}"
end

local fmt -- 前向声明，供互相递归的格式化函数使用

-- 格式化浮点数，整数值不带小数点，非有限值写成 \pm\infty 或 NaN（v: number -> string）
local function fmt_float(v)
    if v ~= v then return "\\mathrm{NaN}" end
    if v == math.huge then return "+\\infty" end
    if v == -math.huge then return "-\\infty" end
    if v == 0 then return "0" end
    if v == math.floor(v) and math.abs(v) < 1e15 then
        return string.format("%.0f", v)
    end
    return string.format("%.15g", v)
end

-- 格式化有理数：整数直接输出，真分式写成 \frac 并把负号提到分式外（r: rational -> string）
local function fmt_rat(r)
    local p = N.I.tostring(R.num(r))
    local q = N.I.tostring(R.den(r))
    if q == "1" then return p end
    local neg = false
    if p:sub(1, 1) == "-" then neg = true; p = p:sub(2) end
    local s = "\\frac{" .. p .. "}{" .. q .. "}"
    if neg then s = "-" .. s end
    return s
end

-- 将加法项拆为符号与去掉负号的节点（t: node -> string, node）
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

-- 格式化加法链，统一用 ` + ` / ` - ` 连接各项（e: node, parent: integer -> string）
local function fmt_add(e, parent)
    local parts = {}
    local first = true
    for i = 1, #e.args do
        local sgn, abs_t = split_sign(e.args[i])
        local body
        if abs_t.k == "add" then
            body = paren(fmt_add(abs_t, 0))
        else
            body = fmt(abs_t, P_ADD)
        end
        if first then
            parts[#parts + 1] = (sgn == "-" and "-" or "") .. body
            first = false
        else
            parts[#parts + 1] = (sgn == "-" and " - " or " + ") .. body
        end
    end
    local s = table.concat(parts, "")
    return wrap(s, P_ADD, parent)
end

-- 格式化乘法：系数留在分子，负指数因子移入分母，整体合并为单个 \frac（e: node, parent: integer -> string）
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
        -- 负指数因子统一收进分母，避免输出嵌套的 1/x 再参与乘法。
        if f.k == "pow" and f.e.k == "num" and R.cmp(f.e.r, R.zero) < 0 then
            local pos = Nd.num(R.neg(f.e.r))
            if R.is_one(pos.r) then
                denf[#denf + 1] = fmt(f.b, 0)
            else
                denf[#denf + 1] = fmt({ k = "pow", b = f.b, e = pos }, 0)
            end
        else
            numf[#numf + 1] = fmt(f, P_MUL)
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

    local nparts = {}
    if has_f then
        if fcoeff ~= 1 or (#numf == 0 and #denf == 0) then
            nparts[#nparts + 1] = fmt_float(fcoeff)
        end
    else
        if q_str ~= "1" then
            if p_str ~= "1" then nparts[#nparts + 1] = p_str end
            denf[#denf + 1] = q_str
        else
            if p_str ~= "1" or (#numf == 0 and #denf == 0) then
                nparts[#nparts + 1] = p_str
            end
        end
    end
    for i = 1, #numf do nparts[#nparts + 1] = numf[i] end

    local s
    if #denf > 0 then
        local num_s = #nparts == 0 and "1" or table.concat(nparts, " \\cdot ")
        local den_s = table.concat(denf, " \\cdot ")
        s = "\\frac{" .. num_s .. "}{" .. den_s .. "}"
    else
        if #nparts == 0 then nparts[1] = "1" end
        s = table.concat(nparts, " \\cdot ")
    end
    if neg then s = "-" .. s end
    return wrap(s, P_MUL, parent)
end

-- 格式化幂：处理 1 次幂、平方根、负指数倒数、整数与有理指数（e: node, parent: integer -> string）
local function fmt_pow(e, parent)
    local b, ex = e.b, e.e
    if ex.k == "num" then
        local er = ex.r
        if R.cmp(er, R.one) == 0 then return fmt(b, parent) end
        if R.cmp(er, R.rat(1, 2)) == 0 then
            local s = "\\sqrt{" .. fmt(b, 0) .. "}"
            return wrap(s, P_ATOM, parent)
        end
        if R.cmp(er, R.rat(-1, 2)) == 0 then
            local s = "\\frac{1}{\\sqrt{" .. fmt(b, 0) .. "}}"
            return wrap(s, P_MUL, parent)
        end
        -- 负指数改写成倒数的正指数，先构造正指数幂再交给分式模板。
        if R.cmp(er, R.zero) < 0 then
            local pos = Nd.num(R.neg(er))
            local den
            if R.is_one(pos.r) then
                den = fmt(b, 0)
            else
                den = fmt({ k = "pow", b = b, e = pos }, 0)
            end
            local s = "\\frac{1}{" .. den .. "}"
            return wrap(s, P_MUL, parent)
        end
        if R.is_int(er) then
            local base_s = fmt(b, P_POW + 1)
            local s = base_s .. "^{" .. N.I.tostring(R.num(er)) .. "}"
            return wrap(s, P_POW, parent)
        end
        local base_s = fmt(b, P_POW + 1)
        local s = base_s .. "^{" .. fmt_rat(er) .. "}"
        return wrap(s, P_POW, parent)
    end
    local base_s = fmt(b, P_POW + 1)
    local s = base_s .. "^{" .. fmt(ex, 0) .. "}"
    return wrap(s, P_POW, parent)
end

------------------------------------------------------------------------------
-- 函数调用格式化
------------------------------------------------------------------------------

-- 函数命令映射 (单参数)
local FN_CMD = {
    sin = "\\sin", cos = "\\cos", tan = "\\tan", cot = "\\cot", sec = "\\sec", csc = "\\csc",
    sinh = "\\sinh", cosh = "\\cosh", tanh = "\\tanh", coth = "\\coth", sech = "\\sech", csch = "\\csch",
    asin = "\\arcsin", acos = "\\arccos", atan = "\\arctan",
    arcsin = "\\arcsin", arccos = "\\arccos", arctan = "\\arctan",
    acot = "\\operatorname{arccot}", asec = "\\operatorname{arcsec}", acsc = "\\operatorname{arccsc}",
    asinh = "\\operatorname{arsinh}", acosh = "\\operatorname{arcosh}", atanh = "\\operatorname{artanh}",
    ln = "\\ln", log = "\\log",
    sign = "\\operatorname{sign}", erf = "\\operatorname{erf}", erfc = "\\operatorname{erfc}",
    gamma = "\\Gamma", digamma = "\\psi",
    re = "\\operatorname{Re}", im = "\\operatorname{Im}", arg = "\\arg",
    ei = "\\operatorname{Ei}", si = "\\operatorname{Si}", ci = "\\operatorname{Ci}", li = "\\operatorname{Li}",
    elliptic_k = "\\operatorname{K}", elliptic_e = "\\operatorname{E}",
    lambert_w = "\\operatorname{W}",
    heaviside = "\\operatorname{H}", step = "\\operatorname{H}",
    dirac_delta = "\\delta", delta = "\\delta",
    ramp = "\\operatorname{ramp}",
    max = "\\max", min = "\\min",
    gcd = "\\gcd",
}

-- 从 args[from] 起逐个格式化实参并用逗号连接（args: node[], from: integer|nil -> string）
local function join_args(args, from)
    local parts = {}
    for i = from or 1, #args do parts[#parts + 1] = fmt(args[i], 0) end
    return table.concat(parts, ", ")
end

-- 将各行拼成 LaTeX cases 环境，行间用 \\ 分隔（rows: string[] -> string）
local function fmt_cases(rows)
    return "\\begin{cases} " .. table.concat(rows, " \\\\ ") .. " \\end{cases}"
end

-- 格式化函数调用：优先匹配已知数学记号，其余回退到 \operatorname（e: node, parent: integer -> string）
local function fmt_call(e, parent)
    local name = e.name
    local args = e.args
    local n = #args

    -- 复合数学记号
    if name == "exp" and n == 1 then
        return wrap("e^{" .. fmt(args[1], 0) .. "}", P_POW, parent)
    end
    if name == "sqrt" and n == 1 then
        return wrap("\\sqrt{" .. fmt(args[1], 0) .. "}", P_ATOM, parent)
    end
    if name == "abs" and n == 1 then
        return wrap("\\left|" .. fmt(args[1], 0) .. "\\right|", P_ATOM, parent)
    end
    if name == "floor" and n == 1 then
        return wrap("\\left\\lfloor " .. fmt(args[1], 0) .. " \\right\\rfloor", P_ATOM, parent)
    end
    if name == "ceil" and n == 1 then
        return wrap("\\left\\lceil " .. fmt(args[1], 0) .. " \\right\\rceil", P_ATOM, parent)
    end
    if name == "factorial" and n == 1 then
        local a = args[1]
        local body
        if a.k == "sym" or a.k == "num" then
            body = fmt(a, P_POW)
        else
            body = paren(fmt(a, 0))
        end
        return wrap(body .. "!", P_ATOM, parent)
    end
    if name == "binomial" and n == 2 then
        return wrap("\\binom{" .. fmt(args[1], 0) .. "}{" .. fmt(args[2], 0) .. "}", P_ATOM, parent)
    end
    if name == "conjugate" and n == 1 then
        return wrap("\\overline{" .. fmt(args[1], 0) .. "}", P_ATOM, parent)
    end
    if name == "log" and n == 2 then
        return wrap("\\log_{" .. fmt(args[2], 0) .. "}(" .. fmt(args[1], 0) .. ")", P_ATOM, parent)
    end
    if name == "complex" and n == 2 then
        local re, im = args[1], args[2]
        local im_zero = (im.k == "num" and R.is_zero(im.r)) or (im.k == "float" and im.v == 0)
        local re_zero = (re.k == "num" and R.is_zero(re.r)) or (re.k == "float" and re.v == 0)
        -- 把虚部格式化为带符号的 `<系数>\mathrm{i}`（无 -> string）
        local function imag_part()
            local neg, abs_im = split_sign(im)
            local mag
            -- 虚部系数为 1 时省略数字，直接写 i，避免出现 1i。
            if abs_im.k == "num" and R.is_one(abs_im.r) then
                mag = ""
            elseif abs_im.k == "float" and abs_im.v == 1 then
                mag = ""
            else
                mag = fmt(abs_im, P_MUL)
            end
            return (neg == "-" and "-" or "") .. mag .. "\\mathrm{i}"
        end
        if im_zero then return fmt(re, parent) end
        if re_zero then
            local s = imag_part()
            return wrap(s, P_ADD, parent)
        end
        -- 拼装 a ± bi：sign 已决定中间运算符，im_s 在负号情形下需去掉自身开头的负号。
        local sign, abs_im = split_sign(im)
        local im_s = imag_part()
        local s = fmt(re, 0) .. (sign == "-" and " - " or " + ") .. (sign == "-" and im_s:sub(2) or im_s)
        return wrap(s, P_ADD, parent)
    end
    if name == "decimal" and n >= 1 then
        local a = args[1]
        if a.k == "sym" then return a.name end
        return fmt(a, parent)
    end
    if name == "conditional" and n >= 1 then
        local conds = {}
        for i = 2, n do conds[#conds + 1] = fmt(args[i], 0) end
        local rows = { fmt(args[1], 0) .. " & \\text{if } " .. table.concat(conds, " \\land ") }
        return wrap(fmt_cases(rows), P_ATOM, parent)
    end
    if name == "piecewise" and n >= 2 then
        local rows = {}
        local i = 1
        while i + 1 <= n do
            rows[#rows + 1] = fmt(args[i], 0) .. " & " .. fmt(args[i + 1], 0)
            i = i + 2
        end
        if i <= n then
            rows[#rows + 1] = fmt(args[i], 0) .. " & \\text{otherwise}"
        end
        return wrap(fmt_cases(rows), P_ATOM, parent)
    end
    if name == "integral" then
        -- 兼容 call 形式: integral(var, body) 或 integral(body, var)
        local var, body
        if n >= 2 and args[1].k == "sym" then
            var, body = args[1].name, args[2]
        elseif n >= 2 then
            body, var = args[1], varname(args[2])
        end
        if body ~= nil then
            local s = "\\int " .. fmt(body, 0) .. " \\, \\mathrm{d} " .. fmt_sym_name(var)
            return wrap(s, P_ATOM, parent)
        end
    end
    if (name == "limit" or name == "sum" or name == "product") and n >= 3 then
        local body = args[1]
        local var = varname(args[2])
        if name == "limit" then
            local point = args[3]
            local dir = args[4]
            local arrow = fmt_sym_name(var) .. " \\to " .. fmt(point, 0)
            if dir ~= nil then
                local d = varname(dir)
                if d == "left" then arrow = arrow .. "^{-}"
                elseif d == "right" then arrow = arrow .. "^{+}" end
            end
            local s = "\\lim_{" .. arrow .. "} " .. fmt(body, 0)
            return wrap(s, P_ATOM, parent)
        elseif n >= 4 then
            local cmd = name == "sum" and "\\sum" or "\\prod"
            local s = cmd .. "_{" .. fmt_sym_name(var) .. "=" .. fmt(args[3], 0) .. "}^{" ..
                fmt(args[4], 0) .. "} " .. fmt(body, 0)
            return wrap(s, P_ATOM, parent)
        end
    end
    if FN_CMD[name] then
        if n == 0 then return "\\" .. name end
        return wrap(FN_CMD[name] .. "(" .. join_args(args) .. ")", P_ATOM, parent)
    end

    -- 通用 fallback: \operatorname{name}\left(args\right)
    local cmd = "\\operatorname{" .. escape_operatorname(name) .. "}"
    if n == 0 then return cmd end
    return wrap(cmd .. "\\left(" .. join_args(args) .. "\\right)", P_ATOM, parent)
end

------------------------------------------------------------------------------
-- 结构节点格式化
------------------------------------------------------------------------------

-- 格式化 interval 节点，按端点开闭选择 [ / ( 与 ] / )（e: node, parent: integer -> string）
local function fmt_interval(e, parent)
    local lbr = e.lo_c and "[" or "("
    local rbr = e.hi_c and "]" or ")"
    local s = "\\left" .. lbr .. fmt(e.lo, 0) .. ", " .. fmt(e.hi, 0) .. "\\right" .. rbr
    return wrap(s, P_ATOM, parent)
end

-- 格式化 integral 节点，上下限缺省时省略对应角标（e: node, parent: integer -> string）
local function fmt_integral_node(e, parent)
    local lo, hi = e.lower, e.upper
    local s = "\\int"
    if lo ~= nil or hi ~= nil then
        s = s .. "_{" .. (lo ~= nil and fmt(lo, 0) or "") .. "}^{" .. (hi ~= nil and fmt(hi, 0) or "") .. "}"
    end
    s = s .. " " .. fmt(e.body, 0) .. " \\, \\mathrm{d} " .. fmt_sym_name(varname(e.var))
    return wrap(s, P_ATOM, parent)
end

-- 格式化 limit 节点，左/右趋近分别加上标 - / +（e: node, parent: integer -> string）
local function fmt_limit_node(e, parent)
    local arrow = fmt_sym_name(varname(e.var)) .. " \\to " .. fmt(e.point, 0)
    if e.dir == "left" then arrow = arrow .. "^{-}"
    elseif e.dir == "right" then arrow = arrow .. "^{+}" end
    return wrap("\\lim_{" .. arrow .. "} " .. fmt(e.body, 0), P_ATOM, parent)
end

-- 格式化 sum/product 节点，cmd 为 \sum 或 \prod（e: node, parent: integer, cmd: string -> string）
local function fmt_sumprod_node(e, parent, cmd)
    local s = cmd .. "_{" .. fmt_sym_name(varname(e.var)) .. "=" .. fmt(e.lower, 0) .. "}^{" ..
        fmt(e.upper, 0) .. "} " .. fmt(e.body, 0)
    return wrap(s, P_ATOM, parent)
end

------------------------------------------------------------------------------
-- 分派入口与导出
------------------------------------------------------------------------------

-- 按节点种类分派到对应格式化器，必要时根据外层优先级加括号
-- @param e 待格式化的 AST 节点 (node)
-- @param parent 外层优先级，省略为 0 (integer|nil)
-- @return LaTeX 字符串，不含外层 $...$ (string)
fmt = function(e, parent)
    parent = parent or 0
    local k = e.k
    if k == "num" then
        return fmt_rat(e.r)
    elseif k == "float" then
        return fmt_float(e.v)
    elseif k == "sym" then
        return fmt_sym_name(e.name)
    elseif k == "inf" then
        return e.s > 0 and "+\\infty" or "-\\infty"
    elseif k == "bool" then
        return e.v and "\\mathrm{true}" or "\\mathrm{false}"
    elseif k == "add" then
        return fmt_add(e, parent)
    elseif k == "mul" then
        return fmt_mul(e, parent)
    elseif k == "pow" then
        return fmt_pow(e, parent)
    elseif k == "call" then
        return fmt_call(e, parent)
    elseif k == "rel" then
        local opmap = { ["<"] = "<", [">"] = ">", ["<="] = "\\le", [">="] = "\\ge",
                        ["!="] = "\\ne", ["=="] = "=", ["="] = "=", ["<>"] = "\\ne" }
        local op = opmap[e.op] or escape_text(e.op)
        local s = fmt(e.lhs, P_REL + 1) .. " " .. op .. " " .. fmt(e.rhs, P_REL + 1)
        return wrap(s, P_REL, parent)
    elseif k == "logic" then
        if e.op == "not" then
            local s = "\\neg " .. fmt(e.args[1], P_NOT)
            return wrap(s, P_NOT, parent)
        end
        local p = e.op == "and" and P_AND or P_OR
        local parts = {}
        for i = 1, #e.args do parts[i] = fmt(e.args[i], p + 1) end
        local s = table.concat(parts, e.op == "and" and " \\land " or " \\lor ")
        return wrap(s, p, parent)
    elseif k == "vector" then
        local parts = {}
        for i = 1, #e.items do parts[i] = fmt(e.items[i], 0) end
        return "\\begin{pmatrix} " .. table.concat(parts, " \\\\ ") .. " \\end{pmatrix}"
    elseif k == "matrix" then
        local rows = e.rows or 0
        local cols = e.cols or 0
        local items = e.items or {}
        local out = {}
        for i = 1, rows do
            local row = {}
            for j = 1, cols do
                local idx = (i - 1) * cols + j
                row[#row + 1] = items[idx] ~= nil and fmt(items[idx], 0) or ""
            end
            out[#out + 1] = table.concat(row, " & ")
        end
        return "\\begin{pmatrix} " .. table.concat(out, " \\\\ ") .. " \\end{pmatrix}"
    elseif k == "finite_set" then
        local parts = {}
        for i = 1, #e.items do parts[i] = fmt(e.items[i], 0) end
        return "\\left\\{" .. table.concat(parts, ", ") .. "\\right\\}"
    elseif k == "interval" then
        return fmt_interval(e, parent)
    elseif k == "interval_union" then
        local parts = {}
        for i = 1, #e.items do parts[i] = fmt(e.items[i], P_ATOM) end
        return wrap(table.concat(parts, " \\cup "), P_ADD, parent)
    elseif k == "integral" then
        return fmt_integral_node(e, parent)
    elseif k == "limit" then
        return fmt_limit_node(e, parent)
    elseif k == "sum" then
        return fmt_sumprod_node(e, parent, "\\sum")
    elseif k == "product" then
        return fmt_sumprod_node(e, parent, "\\prod")
    end
    return "\\text{" .. escape_text(k) .. "}"
end

-- 将 AST 节点或表达式字符串转为 LaTeX 文本
-- @param e AST 节点；传字符串时会先经 cas.expr.parse 解析 (node|string)
-- @return LaTeX 字符串，不含外层 $...$ (string)
function LATEX.tostring(e)
    if type(e) == "string" then
        -- 允许直接传表达式串
        e = require("cas.expr").parse(e)
    end
    return fmt(e, 0)
end

-- 兼容别名，均指向 tostring
LATEX.latex = LATEX.tostring
LATEX.format = LATEX.tostring
LATEX.to_latex = LATEX.tostring

return LATEX
