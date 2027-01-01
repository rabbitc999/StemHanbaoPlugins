-- cas.cli: 命令行接口（cas_cli），负责参数解析、命令分派、结果输出与帮助文本
--
-- 主要导出：
--   cli.main(argv)      执行一条命令并返回进程退出码（argv: string[] -> integer）
--   cli.handlers        命令名到处理函数的映射表
--   require("cas.cli").main 由可执行入口调用；高级命令在加载时向 handlers 注册。

local E = require("cas.expr")
local Nd = require("cas.node")

local cli = {}

------------------------------------------------------------------------------
-- 参数解析与通用工具
------------------------------------------------------------------------------

-- 向标准输出写一行文本（s: any -> 无）
local function out(s) io.write(tostring(s), "\n") end

-- 从标准输入读取全部文本（无 -> string）
local function read_stdin()
    local data = io.read("*a")
    if not data then error("failed to read expression from stdin") end
    return data
end

-- 将命令行参数拆成位置参数与 `--name [value]` 选项表
-- @param argv 完整参数数组，argv[1] 为命令名 (string[])
-- @param start 开始扫描的位置，通常为 2 (integer)
-- @return 位置参数数组，以及 `选项名 -> 值列表` 的表 (string[], table)
local function split_args(argv, start)
    local pos, opts = {}, {}
    local i = start
    while i <= #argv do
        local a = argv[i]
        if type(a) == "string" and a:sub(1, 2) == "--" then
            local name = a:sub(3)
            local val = "true"
            local nxt = argv[i + 1]
            -- 下一个参数不是另一个 -- 选项时视为当前选项的值，否则当前选项取布尔默认值 "true"。
            if nxt ~= nil and not (type(nxt) == "string" and nxt:sub(1, 2) == "--") then
                val = nxt
                i = i + 2
            else
                i = i + 1
            end
            opts[name] = opts[name] or {}
            table.insert(opts[name], val)
        else
            pos[#pos + 1] = a
            i = i + 1
        end
    end
    return pos, opts
end

-- 取选项最后一次出现的值（opts: table, name: string, default: any -> any）
local function opt1(opts, name, default)
    local v = opts[name]
    if v == nil then return default end
    return v[#v]
end

-- 取选项全部出现值，未出现时返回空表（opts: table, name: string -> any[]）
local function optall(opts, name)
    return opts[name] or {}
end

-- 将命令行实参统一为表达式节点，字符串 "-" 表示从标准输入读取
-- @param s 数值、AST 节点或表达式字符串 (any)
-- @return 表达式节点 (node)
local function to_expr_node(s)
    if type(s) == "number" then return E.num(s) end
    if type(s) == "table" and s.k then return s end
    if type(s) == "string" and s == "-" then s = read_stdin() end
    return E.parse(tostring(s))
end

-- 解析命令行整数并校验（s: string, what: string|nil -> integer）
local function to_int(s, what)
    local n = tonumber(s)
    if not n or n ~= math.floor(n) then
        error("expected integer for " .. (what or "argument") .. ", got '" .. tostring(s) .. "'")
    end
    return math.tointeger(n)
end

-- 取变量参数的符号名，节点取 name，其余转字符串（s: node|string -> string）
local function var_name(s)
    if type(s) == "table" and s.k == "sym" then return s.name end
    return tostring(s)
end

-- 校验位置参数个数，不足时抛出带用法提示的错误（pos: string[], n: integer, usage: string|nil -> 无）
local function assert_pos(pos, n, usage)
    if #pos < n then error("missing argument; usage: " .. (usage or "cas_cli help")) end
end

-- 求值表达式里保留的 evalf/approximate 调用，其余节点原样返回
-- @param e 表达式节点 (node)
-- @return 求值后的节点；非求值调用时返回原节点 (node)
local function resolve_held(e)
    if e.k == "call" and e.name == "evalf" then
        local num = require("cas.numeric")
        local digits = 15
        if e.args[2] and e.args[2].k == "num" then
            digits = tonumber(require("cas.numbers").I.tostring(require("cas.numbers").R.num(e.args[2].r))) or 15
        end
        return num.evalf(e.args[1], digits)
    end
    if e.k == "call" and e.name == "approximate" then
        local num = require("cas.numeric")
        return num.evalf(e.args[1], 15)
    end
    return e
end

------------------------------------------------------------------------------
-- 命令注册基础设施
------------------------------------------------------------------------------

local handlers = {}
local usage_text = {}

-- 注册命令处理函数及其用法说明（name: string, spec: string, fn: function -> 无）
local function add(name, spec, fn)
    handlers[name] = fn
    usage_text[name] = spec
end

------------------------------------------------------------------------------
-- 基础符号运算
------------------------------------------------------------------------------

-- eval: 化简表达式，指定 --precision 时额外求值（pos, opts -> node）
add("eval", "eval EXPR [--precision DIGITS]", function(pos, opts)
    assert_pos(pos, 1, usage_text.eval)
    local src = pos[1]
    if src == "-" then src = read_stdin() end
    local e = E.simplify(E.parse(src))
    local prec = opt1(opts, "precision")
    if prec then
        return require("cas.numeric").evalf(e, to_int(prec, "precision"))
    end
    return resolve_held(e)
end)

-- simplify: 解析并化简表达式（pos, opts -> node）
add("simplify", "simplify EXPR", function(pos, opts)
    assert_pos(pos, 1, usage_text.simplify)
    return E.parse_conditional(pos[1] == "-" and read_stdin() or pos[1])
end)

-- expand: 展开表达式（pos, opts -> node）
add("expand", "expand EXPR", function(pos, opts)
    assert_pos(pos, 1, usage_text.expand)
    return require("cas.expand").expand(E.parse(pos[1] == "-" and read_stdin() or pos[1]))
end)

-- factor: 对指定变量或因式分解，未给变量时使用表达式中全部符号（pos, opts -> node）
add("factor", "factor EXPR [VAR ...]", function(pos, opts)
    assert_pos(pos, 1, usage_text.factor)
    local e = E.parse(pos[1] == "-" and read_stdin() or pos[1])
    local vars = {}
    for i = 2, #pos do vars[#vars + 1] = var_name(pos[i]) end
    for _, v in ipairs(optall(opts, "variable")) do vars[#vars + 1] = var_name(v) end
    if #vars == 0 then
        local syms = E.symbols(e)
        if #syms == 0 then return e end
        vars = syms
    end
    return require("cas.factor").factor(e, vars)
end)

-- diff: 求导，指定 --at 时在给定点求导数值（pos, opts -> node）
add("diff", "diff EXPR VAR [--at POINT]", function(pos, opts)
    assert_pos(pos, 2, usage_text.diff)
    local e = E.parse(pos[1] == "-" and read_stdin() or pos[1])
    local var = var_name(pos[2])
    local diff = require("cas.diff")
    local at = opt1(opts, "at")
    if at then
        return diff.diff_at(e, var, E.parse(at))
    end
    return diff.diff(e, var)
end)

-- differentiate: diff 的别名命令（pos, opts -> node）
add("differentiate", "differentiate EXPR VAR [--at POINT]", function(pos, opts)
    return handlers.diff(pos, opts)
end)

-- integrate: 求不定积分，或带上下限求定积分；--at 用于给不定积分结果代入取点（pos, opts -> node）
add("integrate", "integrate EXPR VAR [LOWER UPPER] [--at POINT]", function(pos, opts)
    assert_pos(pos, 2, usage_text.integrate)
    local integ = require("cas.integrate")
    local e = E.parse(pos[1] == "-" and read_stdin() or pos[1])
    local var = var_name(pos[2])
    if pos[3] and pos[4] then
        return integ.integrate_def(e, var, to_expr_node(pos[3]), to_expr_node(pos[4]))
    end
    local ant = integ.integrate(e, var)
    local at = opt1(opts, "at")
    if at then
        return E.simplify(E.subs(ant, var, E.parse(at)))
    end
    return ant
end)

-- limit: 求单侧或双侧极限，可指定实数或复数域（pos, opts -> node）
add("limit", "limit EXPR VAR POINT [--side left|right|both] [--domain real|complex]", function(pos, opts)
    assert_pos(pos, 3, usage_text.limit)
    local e = E.parse(pos[1] == "-" and read_stdin() or pos[1])
    local var = var_name(pos[2])
    local point = to_expr_node(pos[3])
    local lim = require("cas.limit")
    return lim.limit(e, var, point, {
        dir = opt1(opts, "side", "both"),
        domain = opt1(opts, "domain", "real"),
    })
end)

-- solve: 解方程，直接把原始表达式串交给求解器（pos, opts -> node）
add("solve", "solve EXPR VAR [--domain real|complex]", function(pos, opts)
    assert_pos(pos, 2, usage_text.solve)
    local src = pos[1] == "-" and read_stdin() or pos[1]
    local var = var_name(pos[2])
    -- 传原始表达式串给 solve：保留分式分母信息，正确排除/守卫分母零点。
    return require("cas.solve").solve(src, var, { domain = opt1(opts, "domain", "real") })
end)

-- roots: 求表达式的根（pos, opts -> node）
add("roots", "roots EXPR VAR [--domain real|complex]", function(pos, opts)
    assert_pos(pos, 2, usage_text.roots)
    local e = E.parse(pos[1] == "-" and read_stdin() or pos[1])
    local var = var_name(pos[2])
    return require("cas.solve").roots(e, var, { domain = opt1(opts, "domain", "real") })
end)

-- truth: 判定谓词真假，输出 true/false/undetermined（pos, opts -> string）
add("truth", "truth PREDICATE", function(pos, opts)
    assert_pos(pos, 1, usage_text.truth)
    local e = E.parse(pos[1] == "-" and read_stdin() or pos[1])
    local v = require("cas.solve").truth(e)
    if type(v) == "table" and v.k == "bool" then v = v.v end
    if v == nil then return "undetermined" end
    return v and "true" or "false"
end)

-- inequality: 按 --variable 与 --relation 求不等式解集（pos, opts -> node）
add("inequality", "inequality EXPR --variable X --relation gt|ge|lt|le", function(pos, opts)
    assert_pos(pos, 1, usage_text.inequality)
    local e = E.parse(pos[1] == "-" and read_stdin() or pos[1])
    local v = opt1(opts, "variable")
    if not v then error("missing --variable") end
    local relmap = { gt = ">", ge = ">=", lt = "<", le = "<=" }
    local rel = relmap[opt1(opts, "relation", "gt")]
    if not rel then error("invalid --relation (use gt|ge|lt|le)") end
    return require("cas.solve").inequality(e, v, rel, {})
end)

------------------------------------------------------------------------------
-- 级数
------------------------------------------------------------------------------

-- series: 在原点附近展开泰勒级数（pos, opts -> node）
add("series", "series EXPR VAR ORDER", function(pos, opts)
    assert_pos(pos, 3, usage_text.series)
    local e = E.parse(pos[1] == "-" and read_stdin() or pos[1])
    return require("cas.series").series(e, var_name(pos[2]), to_int(pos[3], "order"))
end)

-- asymptotic_series: 计算渐近展开（pos, opts -> node）
add("asymptotic_series", "asymptotic_series EXPR VAR ORDER", function(pos, opts)
    assert_pos(pos, 3, usage_text.asymptotic_series)
    local e = E.parse(pos[1] == "-" and read_stdin() or pos[1])
    return require("cas.series").asymptotic_series(e, var_name(pos[2]), to_int(pos[3], "order"))
end)

-- laurent_series: 在指定中心展开洛朗级数，分别给出负阶与正阶上界（pos, opts -> node）
add("laurent_series", "laurent_series EXPR VAR CENTER NEG_ORDER ORDER", function(pos, opts)
    assert_pos(pos, 5, usage_text.laurent_series)
    local e = E.parse(pos[1] == "-" and read_stdin() or pos[1])
    return require("cas.series").laurent_series(e, var_name(pos[2]), to_expr_node(pos[3]),
        to_int(pos[4], "negative order"), to_int(pos[5], "order"))
end)

-- series_coefficient: 取级数指定阶系数，整数索引转节点，其余按表达式解析（pos, opts -> node）
add("series_coefficient", "series_coefficient EXPR VAR INDEX", function(pos, opts)
    assert_pos(pos, 3, usage_text.series_coefficient)
    local e = E.parse(pos[1] == "-" and read_stdin() or pos[1])
    local idx
    local n = tonumber(pos[3])
    if n and n == math.floor(n) then idx = E.num(math.tointeger(n)) else idx = E.parse(pos[3]) end
    return require("cas.series").series_coefficient(e, var_name(pos[2]), idx)
end)

-- differentiate_series: 对级数逐项求导（pos, opts -> node）
add("differentiate_series", "differentiate_series EXPR VAR ORDER", function(pos, opts)
    assert_pos(pos, 3, usage_text.differentiate_series)
    local e = E.parse(pos[1] == "-" and read_stdin() or pos[1])
    return require("cas.series").differentiate_series(e, var_name(pos[2]), to_int(pos[3], "order"))
end)

-- integrate_series: 对级数逐项积分（pos, opts -> node）
add("integrate_series", "integrate_series EXPR VAR ORDER", function(pos, opts)
    assert_pos(pos, 3, usage_text.integrate_series)
    local e = E.parse(pos[1] == "-" and read_stdin() or pos[1])
    return require("cas.series").integrate_series(e, var_name(pos[2]), to_int(pos[3], "order"))
end)

-- inverse_series: 求级数的反函数展开（pos, opts -> node）
add("inverse_series", "inverse_series EXPR VAR ORDER", function(pos, opts)
    assert_pos(pos, 3, usage_text.inverse_series)
    local e = E.parse(pos[1] == "-" and read_stdin() or pos[1])
    return require("cas.series").inverse_series(e, var_name(pos[2]), to_int(pos[3], "order"))
end)

-- sum: 对表达式按变量与上下限求和（pos, opts -> node）
add("sum", "sum EXPR VAR LOWER UPPER", function(pos, opts)
    assert_pos(pos, 4, usage_text.sum)
    local e = E.parse(pos[1] == "-" and read_stdin() or pos[1])
    local lower, upper = E.parse(pos[3]), E.parse(pos[4])
    return require("cas.summation").summation(e, var_name(pos[2]), lower, upper)
end)

------------------------------------------------------------------------------
-- 矩阵
------------------------------------------------------------------------------

-- 将第 idx 个位置参数解析为矩阵表达式节点（pos: string[], idx: integer -> node）
local function matrix_arg(pos, idx)
    return E.parse(pos[idx])
end

-- det: 计算矩阵行列式（pos, opts -> node）
add("det", "det MATRIX", function(pos)
    return require("cas.matrix").determinant(matrix_arg(pos, 1))
end)
-- inv: 计算矩阵逆（pos, opts -> node）
add("inv", "inv MATRIX", function(pos)
    return require("cas.matrix").inverse(matrix_arg(pos, 1))
end)
-- rank: 计算矩阵秩（pos, opts -> node）
add("rank", "rank MATRIX", function(pos)
    return require("cas.matrix").rank(matrix_arg(pos, 1))
end)
-- rref: 计算行最简形（pos, opts -> node）
add("rref", "rref MATRIX", function(pos)
    return require("cas.matrix").rref(matrix_arg(pos, 1))
end)
-- nullspace: 计算零空间基（pos, opts -> node）
add("nullspace", "nullspace MATRIX", function(pos)
    return require("cas.matrix").nullspace(matrix_arg(pos, 1))
end)
-- transpose: 求矩阵转置（pos, opts -> node）
add("transpose", "transpose MATRIX", function(pos)
    return require("cas.matrix").transpose(matrix_arg(pos, 1))
end)
-- trace: 计算矩阵迹（pos, opts -> node）
add("trace", "trace MATRIX", function(pos)
    return require("cas.matrix").trace(matrix_arg(pos, 1))
end)
-- adjoint: 计算伴随矩阵（pos, opts -> node）
add("adjoint", "adjoint MATRIX", function(pos)
    return require("cas.matrix").adjugate(matrix_arg(pos, 1))
end)
-- matmul: 矩阵乘法，右操作数由 --right 给出（pos, opts -> node）
add("matmul", "matmul MATRIX --right MATRIX", function(pos, opts)
    local r = opt1(opts, "right")
    if not r then error("missing --right") end
    return require("cas.matrix").matmul(matrix_arg(pos, 1), E.parse(r))
end)
-- solve_left: 解左乘线性方程 A*X=RHS（pos, opts -> node）
add("solve_left", "solve_left MATRIX --right RHS", function(pos, opts)
    local r = opt1(opts, "right")
    if not r then error("missing --right") end
    return require("cas.matrix").solve_left(matrix_arg(pos, 1), E.parse(r))
end)
-- identity: 生成指定阶数的单位矩阵（pos, opts -> node）
add("identity", "identity SIZE", function(pos)
    return require("cas.matrix").identity(to_int(pos[1], "size"))
end)
-- diagonal: 由向量构造对角矩阵（pos, opts -> node）
add("diagonal", "diagonal VECTOR", function(pos)
    return require("cas.matrix").diagonal(matrix_arg(pos, 1))
end)
-- matrix_power: 计算整数次矩阵幂，指数由 --exponent 给出（pos, opts -> node）
add("matrix_power", "matrix_power MATRIX --exponent INTEGER", function(pos, opts)
    local ex = opt1(opts, "exponent")
    if not ex then error("missing --exponent") end
    return require("cas.matrix").matrix_power(matrix_arg(pos, 1), to_int(ex, "exponent"))
end)
-- eigenvalues: 计算矩阵特征值（pos, opts -> node）
add("eigenvalues", "eigenvalues MATRIX", function(pos)
    return require("cas.matrix").eigenvalues(matrix_arg(pos, 1))
end)
-- charpoly: 计算特征多项式（pos, opts -> node）
add("charpoly", "charpoly MATRIX", function(pos)
    return require("cas.matrix").charpoly(matrix_arg(pos, 1))
end)
-- elementwise: 逐元素施加算术运算，运算名由 --operation 给出（pos, opts -> node）
add("elementwise", "elementwise LEFT --right RIGHT --operation add|subtract|multiply|divide|power", function(pos, opts)
    local r = opt1(opts, "right")
    if not r then error("missing --right") end
    return require("cas.matrix").elementwise(matrix_arg(pos, 1), E.parse(r), opt1(opts, "operation", "add"))
end)

------------------------------------------------------------------------------
-- LaTeX 输出
------------------------------------------------------------------------------

-- latex: 解析表达式并输出 LaTeX 文本（pos, opts -> string）
add("latex", "latex EXPR", function(pos, opts)
    assert_pos(pos, 1, usage_text.latex)
    local src = pos[1] == "-" and read_stdin() or pos[1]
    return require("cas.latex").tostring(E.parse(src))
end)

------------------------------------------------------------------------------
-- 高级功能命令（积分变换、级数补充、ODE、多项式系统、集合、微积分、多元积分、
-- 复分析、几何、张量、稀疏矩阵、数值积分、插值、优化、统计、假设系统等）
------------------------------------------------------------------------------
-- 向 CLI 注册全部高级命令。
-- @param api table CLI 上下文，需提供 define / opt1 / optall / to_int / var_name /
--                  to_expr_node / E / out 等字段
-- @return nil
local function register(api)
    -- 先把 API 解构为局部变量, 避免闭包内反复做表查找
    local define = api.define
    local opt1 = api.opt1
    local optall = api.optall
    local to_int = api.to_int
    local var_name = api.var_name
    local to_expr_node = api.to_expr_node
    local E = api.E
    local out = api.out

    -- ------------------------------------------------------------------ 通用工具
    -- 表达式字符串 -> 节点（nil 透传）。
    -- @param s string|nil 表达式源码
    -- @return table|nil 解析后的 AST 节点
    local function ex(s)
        if s == nil then return nil end
        return to_expr_node(s)
    end

    -- 数值参数: 能转 number 就转, 否则解析为节点表达式
    -- @param s string|nil 数值或表达式字符串
    -- @return number|table|nil 数值字面量优先, 否则返回 AST 节点
    local function val(s)
        if s == nil then return nil end
        local n = tonumber(s)
        if n ~= nil then return n end
        return ex(s)
    end

    -- 读取整数选项, 缺省时回退默认值。
    -- @param opts table 选项表
    -- @param name string 选项名
    -- @param default integer|nil 缺省值
    -- @return integer|nil 转换后的整数或默认值
    local function intopt(opts, name, default)
        local v = opt1(opts, name)
        if v == nil then return default end
        return to_int(v, name)
    end

    -- 读取布尔选项（接受 true/1/yes/on 视为真）。
    -- @param opts table 选项表
    -- @param name string 选项名
    -- @param default boolean|nil 未提供时的返回值
    -- @return boolean|nil 解析后的布尔值或默认值
    local function boolopt(opts, name, default)
        local v = opt1(opts, name)
        if v == nil then return default end
        return v == "true" or v == "1" or v == "yes" or v == "on"
    end

    -- 收集重复 --variable X ... (返回变量名字符串数组)
    -- @param opts table 选项表
    -- @return string[] 变量名列表
    local function vlist(opts)
        local vs = {}
        for _, v in ipairs(optall(opts, "variable")) do
            vs[#vs + 1] = var_name(v)
        end
        return vs
    end

    -- 收集任意可重复选项的变量名列表。
    -- @param opts table 选项表
    -- @param name string 选项名（如 parameter）
    -- @return string[] 规范后的变量名列表
    local function plist(opts, name)
        local vs = {}
        for _, v in ipairs(optall(opts, name)) do
            vs[#vs + 1] = var_name(v)
        end
        return vs
    end

    -- 读取必填单值选项, 缺失时直接报错。
    -- @param opts table 选项表
    -- @param name string 选项名
    -- @return string 选项原始值
    local function req(opts, name)
        local v = opt1(opts, name)
        if v == nil then error("missing --" .. name) end
        return v
    end

    -- 重复 --integration-domain -> 节点数组
    -- @param opts table 选项表
    -- @return table[] 依次解析出的积分域 AST 节点
    local function domains_of(opts)
        local ds = {}
        for _, v in ipairs(optall(opts, "integration-domain")) do
            ds[#ds + 1] = ex(v)
        end
        return ds
    end

    -- 从 vector(var, lower, upper) 域节点提取 (var, lower, upper)
    -- @param d table 积分域节点
    -- @return string, table, table 变量名、下限节点、上限节点
    local function dom_parts(d)
        if type(d) == "table" and d.k == "vector" and #d.items == 3 then
            return var_name(d.items[1]), d.items[2], d.items[3]
        end
        error("integration-domain must be vector(variable,lower,upper)")
    end

    -- 单区间命令 (arc_length / volume_of_revolution / ...) 的域名参数提取:
    -- 支持 --integration-domain 'vector(x,lo,hi)', 也兼容位置参数 VAR LOWER UPPER.
    -- @param pos table 位置参数数组
    -- @param opts table 选项表
    -- @return string, table, table 变量名、下限节点、上限节点
    local function single_domain(pos, opts)
        local ds = domains_of(opts)
        if #ds > 0 then
            -- 多次给出时取最后一个, 符合后者覆盖前者的命令行习惯
            return dom_parts(ds[#ds])
        end
        if pos[2] and pos[3] and pos[4] then
            return var_name(pos[2]), ex(pos[3]), ex(pos[4])
        end
        error("missing --integration-domain 'vector(variable,lower,upper)'")
    end

    -- 复制数值/节点选项到 opts 表 (按候选 CLI 名依次查找)
    -- 以下 put_* 系列都按 names 中的候选别名顺序匹配, 只取第一个命中的选项。
    -- @param o table 目标选项表
    -- @param opts table 原始 CLI 选项表
    -- @param key string 写入目标表的键名
    -- @param names string[] 候选 CLI 选项名
    -- @return nil (就地修改 o)
    local function put_num(o, opts, key, names)
        for _, n in ipairs(names) do
            local v = opt1(opts, n)
            if v ~= nil then o[key] = val(v); return end
        end
    end

    -- 写入整数选项。
    -- @param o table 目标选项表
    -- @param opts table 原始 CLI 选项表
    -- @param key string 目标键名
    -- @param names string[] 候选 CLI 选项名
    -- @return nil (就地修改 o)
    local function put_int(o, opts, key, names)
        for _, n in ipairs(names) do
            local v = opt1(opts, n)
            if v ~= nil then o[key] = to_int(v, n); return end
        end
    end

    -- 写入表达式节点选项。
    -- @param o table 目标选项表
    -- @param opts table 原始 CLI 选项表
    -- @param key string 目标键名
    -- @param names string[] 候选 CLI 选项名
    -- @return nil (就地修改 o)
    local function put_expr(o, opts, key, names)
        for _, n in ipairs(names) do
            local v = opt1(opts, n)
            if v ~= nil then o[key] = ex(v); return end
        end
    end

    -- 写入原始字符串选项。
    -- @param o table 目标选项表
    -- @param opts table 原始 CLI 选项表
    -- @param key string 目标键名
    -- @param names string[] 候选 CLI 选项名
    -- @return nil (就地修改 o)
    local function put_str(o, opts, key, names)
        for _, n in ipairs(names) do
            local v = opt1(opts, n)
            if v ~= nil then o[key] = v; return end
        end
    end

    -- ------------------------------------------------------------------ 积分变换
    local TR = require("cas.transforms")

    -- 解析 --conditions 开关, 开启时返回变换模块所需的选项表。
    -- @param opts table 选项表
    -- @return table|nil { conditions = true } 或 nil（表示不附加条件）
    local function tr_opts(opts)
        if opt1(opts, "conditions") ~= nil and boolopt(opts, "conditions") then
            return { conditions = true }
        end
        return nil
    end

    define("laplace", "laplace EXPR --variable INPUT --variable OUTPUT [--conditions true]", function(pos, opts)
        local vs = vlist(opts)
        return TR.laplace(ex(pos[1]), vs[1] or "t", vs[2] or "s", tr_opts(opts))
    end)

    define("inverse_laplace", "inverse_laplace EXPR --variable INPUT --variable OUTPUT [--conditions true]", function(pos, opts)
        local vs = vlist(opts)
        return TR.inverse_laplace(ex(pos[1]), vs[1] or "s", vs[2] or "t", tr_opts(opts))
    end)

    define("fourier", "fourier EXPR --variable INPUT --variable OUTPUT [--conditions true]", function(pos, opts)
        local vs = vlist(opts)
        return TR.fourier(ex(pos[1]), vs[1] or "t", vs[2] or "w", tr_opts(opts))
    end)

    define("inverse_fourier", "inverse_fourier EXPR --variable INPUT --variable OUTPUT [--conditions true]", function(pos, opts)
        local vs = vlist(opts)
        return TR.inverse_fourier(ex(pos[1]), vs[1] or "w", vs[2] or "t", tr_opts(opts))
    end)

    define("z_transform", "z_transform EXPR --variable INPUT --variable OUTPUT [--conditions true]", function(pos, opts)
        local vs = vlist(opts)
        return TR.z_transform(ex(pos[1]), vs[1] or "n", vs[2] or "z", tr_opts(opts))
    end)

    define("transform_conditions", "transform_conditions TRANSFORM_EXPR", function(pos)
        local conds = TR.conditions_of(ex(pos[1]))
        if #conds == 0 then return E.sym("none") end
        return E.vector(table.unpack(conds))
    end)

    define("convolve", "convolve EXPR --right EXPR --variable X", function(pos, opts)
        local x = vlist(opts)[1] or "x"
        return TR.convolve(ex(pos[1]), ex(req(opts, "right")), x)
    end)

    define("fourier_series", "fourier_series EXPR --variable X --right PERIOD --order HARMONICS", function(pos, opts)
        local x = vlist(opts)[1] or "x"
        return TR.fourier_series(ex(pos[1]), x, ex(req(opts, "right")), to_int(req(opts, "order"), "order"))
    end)

    -- ------------------------------------------------------------------ 级数补充
    local SE = require("cas.series_ext")

    define("add_series", "add_series COEFFICIENT_VECTOR --right COEFFICIENT_VECTOR", function(pos, opts)
        return SE.add_series(ex(pos[1]), ex(req(opts, "right")))
    end)

    define("multiply_series", "multiply_series COEFFICIENT_VECTOR --right COEFFICIENT_VECTOR [--order N]", function(pos, opts)
        return SE.multiply_series(ex(pos[1]), ex(req(opts, "right")), intopt(opts, "order"))
    end)

    define("compose_series", "compose_series COEFFICIENT_VECTOR --right COEFFICIENT_VECTOR [--order N]", function(pos, opts)
        return SE.compose_series(ex(pos[1]), ex(req(opts, "right")), intopt(opts, "order"))
    end)

    define("revert_series", "revert_series COEFFICIENT_VECTOR [--order N]", function(pos, opts)
        return SE.revert_series(ex(pos[1]), intopt(opts, "order"))
    end)

    define("convergence_radius", "convergence_radius TERM_OR_VECTOR --variable INDEX", function(pos, opts)
        local idx = vlist(opts)[1] or "n"
        return SE.convergence_radius(ex(pos[1]), idx)
    end)

    define("convergence_test", "convergence_test TERM --variable INDEX", function(pos, opts)
        local idx = vlist(opts)[1] or "n"
        return SE.convergence_test(ex(pos[1]), idx)
    end)

    define("lim_sup", "lim_sup TERM --variable INDEX", function(pos, opts)
        local idx = vlist(opts)[1] or "n"
        return SE.lim_sup(ex(pos[1]), idx)
    end)

    define("lim_inf", "lim_inf TERM --variable INDEX", function(pos, opts)
        local idx = vlist(opts)[1] or "n"
        return SE.lim_inf(ex(pos[1]), idx)
    end)

    define("compare_scales", "compare_scales LEFT RIGHT VAR", function(pos, opts)
        return SE.compare_scales(ex(pos[1]), ex(pos[2]), var_name(pos[3]))
    end)

    -- ------------------------------------------------------------------ ODE
    local OD = require("cas.ode")

    -- 收集 ODE 命令通用的初值/定义域/附加条件选项。
    -- @param opts table 选项表
    -- @return table 选项表, 可含 initial_time / initial_state / domain / conditions
    local function ode_initial_opts(opts)
        local o = {}
        local it = opt1(opts, "initial-time")
        if it ~= nil then o.initial_time = val(it) end
        local ist = opt1(opts, "initial-state")
        if ist ~= nil then o.initial_state = ex(ist) end
        local d = opt1(opts, "domain")
        if d ~= nil then o.domain = d end
        local c = opt1(opts, "conditions")
        if c ~= nil then o.conditions = (c == "true" or c == "1" or c == "yes" or c == "on") end
        return o
    end

    -- 为常系数线性 ODE 家族生成 handler, 三者参数形态一致, 仅实现函数不同。
    -- @param fnname string cas.ode 模块中的函数名
    -- @return function handler(pos, opts), 返回解记录
    local function ode_coeff_linear(fnname)
        return function(pos, opts)
            local vs = vlist(opts)
            local o = ode_initial_opts(opts)
            local r = opt1(opts, "right")
            if r ~= nil then o.forcing = ex(r) end
            return OD[fnname](ex(pos[1]), vs[1] or "x", o)
        end
    end
    define("ode_constant_coefficients", "ode_constant_coefficients COEFFICIENT_VECTOR --right FORCING --variable X [--initial-time TIME --initial-state VECTOR]",
        ode_coeff_linear("constant_coefficients"))
    define("ode_euler", "ode_euler COEFFICIENT_VECTOR --right FORCING --variable X [--initial-time TIME --initial-state VECTOR]",
        ode_coeff_linear("euler"))
    define("ode_linear", "ode_linear COEFFICIENT_VECTOR --right FORCING --variable X [--initial-time TIME --initial-state VECTOR]",
        ode_coeff_linear("linear"))

    define("ode_laplace", "ode_laplace COEFFICIENT_VECTOR --right FORCING --variable T --variable S --initial-time 0 --initial-state VECTOR", function(pos, opts)
        local vs = vlist(opts)
        local o = ode_initial_opts(opts)
        local r = opt1(opts, "right")
        local forcing = r ~= nil and ex(r) or E.num(0)
        return OD.laplace_solve(ex(pos[1]), forcing, vs[1] or "t", vs[2] or "s", o)
    end)

    define("ode_system", "ode_system MATRIX --variable T [--initial-time TIME --initial-state VECTOR]", function(pos, opts)
        local vs = vlist(opts)
        return OD.system(ex(pos[1]), vs[1] or "t", ode_initial_opts(opts))
    end)

    define("ode_reduce", "ode_reduce RHS --variable X --variable Y --variable VELOCITY [--initial-time TIME --initial-state VECTOR]", function(pos, opts)
        local vs = vlist(opts)
        return OD.reduce(ex(pos[1]), vs[1] or "x", vs[2] or "y", vs[3] or "v", ode_initial_opts(opts))
    end)

    define("ode_curve", "ode_curve M --right N --variable X --variable Y [--domain real|complex] [--initial-time TIME --initial-state VECTOR]", function(pos, opts)
        local vs = vlist(opts)
        local o = ode_initial_opts(opts)
        o.x = vs[1] or "x"
        o.y = vs[2] or "y"
        local ix = opt1(opts, "initial-x")
        if ix ~= nil then o.initial_x = val(ix) end
        local iy = opt1(opts, "initial-y")
        if iy ~= nil then o.initial_y = val(iy) end
        return OD.curve(ex(pos[1]), ex(req(opts, "right")), o.x, o.y, o)
    end)

    -- 为一阶 M + N*y' = 0 形式的命令生成 handler（--right 为 N）。
    -- @param fnname string cas.ode 模块中的函数名
    -- @return function handler(pos, opts), 返回解记录
    local function ode_rhs_pair(fnname)
        return function(pos, opts)
            local vs = vlist(opts)
            local o = ode_initial_opts(opts)
            return OD[fnname](ex(pos[1]), ex(req(opts, "right")), vs[1] or "x", vs[2] or "y", o)
        end
    end

    define("ode_linear_first_order", "ode_linear_first_order P --right Q --variable X [--domain real|complex] [--initial-time TIME --initial-state VECTOR]", function(pos, opts)
        local vs = vlist(opts)
        return OD.linear_first_order(ex(pos[1]), ex(req(opts, "right")), vs[1] or "x", ode_initial_opts(opts))
    end)

    define("ode_variation", "ode_variation Y1 --right Y2 --third FORCING --variable X [--domain real|complex] [--initial-time TIME --initial-state VECTOR]", function(pos, opts)
        local vs = vlist(opts)
        return OD.variation(ex(pos[1]), ex(req(opts, "right")), ex(req(opts, "third")), vs[1] or "x", ode_initial_opts(opts))
    end)

    define("ode_separable", "ode_separable RHS --variable X --variable Y [--domain real|complex] [--initial-time TIME --initial-state VECTOR]", function(pos, opts)
        local vs = vlist(opts)
        return OD.separable(ex(pos[1]), vs[1] or "x", vs[2] or "y", ode_initial_opts(opts))
    end)

    define("ode_homogeneous", "ode_homogeneous RHS --variable X --variable Y [--domain real|complex] [--initial-time TIME --initial-state VECTOR]", function(pos, opts)
        local vs = vlist(opts)
        return OD.homogeneous(ex(pos[1]), vs[1] or "x", vs[2] or "y", ode_initial_opts(opts))
    end)

    define("ode_bernoulli", "ode_bernoulli P --right Q --variable X --variable Y --exponent INT64 [--domain real|complex] [--initial-time TIME --initial-state VECTOR]", function(pos, opts)
        local vs = vlist(opts)
        local expo = intopt(opts, "exponent")
        if expo == nil then error("missing --exponent") end
        return OD.bernoulli(ex(pos[1]), ex(req(opts, "right")), vs[1] or "x", vs[2] or "y", expo, ode_initial_opts(opts))
    end)

    define("ode_exact", "ode_exact M --right N --variable X --variable Y [--domain real|complex] [--initial-time TIME --initial-state VECTOR]",
        ode_rhs_pair("exact"))
    define("ode_integrating_factor", "ode_integrating_factor M --right N --variable X --variable Y [--domain real|complex]",
        ode_rhs_pair("integrating_factor"))

    define("ode_classify_first_order", "ode_classify_first_order RHS --variable X --variable Y [--domain real|complex]", function(pos, opts)
        local vs = vlist(opts)
        return OD.classify_first_order(ex(pos[1]), vs[1] or "x", vs[2] or "y", ode_initial_opts(opts))
    end)

    define("ode_recognize_first_order", "ode_recognize_first_order RHS --strategy separable|linear|homogeneous|bernoulli --variable X --variable Y [--domain real|complex]", function(pos, opts)
        local vs = vlist(opts)
        local strategy = req(opts, "strategy")
        return OD.recognize_first_order(ex(pos[1]), vs[1] or "x", vs[2] or "y", strategy, ode_initial_opts(opts))
    end)

    define("ode_recognize_exact", "ode_recognize_exact M --right N --variable X --variable Y [--domain real|complex]",
        ode_rhs_pair("recognize_exact"))

    define("ode_classify_higher_order", "ode_classify_higher_order COEFFICIENT_VECTOR --variable X", function(pos, opts)
        local vs = vlist(opts)
        return OD.classify_higher_order(ex(pos[1]), vs[1] or "x")
    end)

    define("ode_recognize_higher_order", "ode_recognize_higher_order COEFFICIENT_VECTOR --strategy constant|euler --variable X", function(pos, opts)
        local vs = vlist(opts)
        return OD.recognize_higher_order(ex(pos[1]), vs[1] or "x", req(opts, "strategy"))
    end)

    define("ode_kovacic", "ode_kovacic COEFFICIENT_VECTOR_OR_R --variable X [--p EXPR] [--initial-time TIME --initial-state VECTOR] [--conditions true]", function(pos, opts)
        local vs = vlist(opts)
        local o = ode_initial_opts(opts)
        local p = opt1(opts, "p")
        if p ~= nil then o.p = ex(p) end
        local c = opt1(opts, "conditions")
        if c ~= nil then o.conditions = (c == "true" or c == "1") end
        return OD.kovacic(ex(pos[1]), vs[1] or "x", o)
    end)

    define("ode_ivp", "ode_ivp RHS_VECTOR --variable T --variable Y ... --method NAME CONTROLS", function(pos, opts)
        local vs = vlist(opts)
        if #vs < 2 then error("ode_ivp requires --variable T then at least one --variable Y") end
        local o = {}
        o.method = opt1(opts, "method", "rk4")
        put_num(o, opts, "initial_time", { "initial-time", "initial_time" })
        put_expr(o, opts, "initial_state", { "initial-state", "initial_state" })
        put_expr(o, opts, "times", { "times" })
        put_num(o, opts, "step", { "step" })
        put_num(o, opts, "atol", { "atol" })
        put_num(o, opts, "rtol", { "rtol" })
        put_int(o, opts, "max_steps", { "max-steps", "max_steps" })
        put_int(o, opts, "max_newton", { "max-newton", "max_newton" })
        put_num(o, opts, "min_step", { "min-step", "min_step" })
        put_num(o, opts, "max_step", { "max-step", "max_step" })
        put_num(o, opts, "safety", { "safety" })
        return OD.ivp(ex(pos[1]), vs, o)
    end)

    -- ------------------------------------------------------------------ 多项式系统 / 集合 / 参数不等式
    local PS = require("cas.polysys")

    define("polynomial_system", "polynomial_system EQUATION_VECTOR --variable X ... [--domain real|complex] [--method buchberger|f4|rur|parametric] [--representation rur|parametric] [--parameter T] [--max-pairs N] [--max-basis N] [--max-degree N] [--max-steps N] [--split true|false]", function(pos, opts)
        local vs = vlist(opts)
        local o = { domain = opt1(opts, "domain", "real") }
        put_str(o, opts, "method", { "method" })
        put_str(o, opts, "representation", { "representation" })
        put_str(o, opts, "parameter", { "parameter" })
        put_int(o, opts, "max_pairs", { "max-pairs", "max_pairs", "pair-limit", "pair_limit" })
        put_int(o, opts, "max_basis", { "max-basis", "max_basis", "basis-limit", "basis_limit" })
        put_int(o, opts, "max_degree", { "max-degree", "max_degree", "degree-limit", "degree_limit" })
        put_int(o, opts, "max_steps", { "max-steps", "max_steps", "nf-limit", "nf_limit" })
        if boolopt(opts, "parametric") then o.parametric = true end
        local sp = opt1(opts, "split")
        if sp ~= nil then o.split = (sp == "true" or sp == "1") end
        return PS.polynomial_system(ex(pos[1]), vs, o)
    end)

    define("parametric_system", "parametric_system EQUATION_VECTOR --variable X ... [--domain real|complex] [--parameter T]", function(pos, opts)
        local vs = vlist(opts)
        local o = { domain = opt1(opts, "domain", "real") }
        put_str(o, opts, "parameter", { "parameter" })
        return PS.parametric_system(ex(pos[1]), vs, o)
    end)

    define("groebner_basis", "groebner_basis EQUATION_VECTOR --variable X ... [--method buchberger|f4] [--max-pairs N] [--max-basis N] [--max-degree N] [--max-steps N]", function(pos, opts)
        local vs = vlist(opts)
        local o = {}
        put_str(o, opts, "method", { "method" })
        put_int(o, opts, "max_pairs", { "max-pairs", "max_pairs", "pair-limit", "pair_limit" })
        put_int(o, opts, "max_basis", { "max-basis", "max_basis", "basis-limit", "basis_limit" })
        put_int(o, opts, "max_degree", { "max-degree", "max_degree", "degree-limit", "degree_limit" })
        put_int(o, opts, "max_steps", { "max-steps", "max_steps", "nf-limit", "nf_limit" })
        return PS.groebner_basis(ex(pos[1]), vs, o)
    end)

    define("rur", "rur EQUATION_VECTOR --variable X ... [--parameter T] [--max-pairs N]", function(pos, opts)
        local vs = vlist(opts)
        local o = {}
        put_str(o, opts, "parameter", { "parameter" })
        put_int(o, opts, "max_pairs", { "max-pairs", "max_pairs", "pair-limit", "pair_limit" })
        put_int(o, opts, "max_basis", { "max-basis", "max_basis", "basis-limit", "basis_limit" })
        return PS.rur(ex(pos[1]), vs, o)
    end)

    define("substitution_polynomial", "substitution_polynomial EXPR --variable X", function(pos, opts)
        local vs = vlist(opts)
        local x = vs[1]
        if not x then error("missing --variable") end
        return PS.substitution_polynomial(ex(pos[1]), x)
    end)

    define("factor_transcendental", "factor_transcendental EXPR --variable X", function(pos, opts)
        local vs = vlist(opts)
        local x = vs[1]
        if not x then error("missing --variable") end
        return PS.factor_transcendental(ex(pos[1]), x)
    end)

    define("intersection_multiplicity", "intersection_multiplicity 'vector(F,G)' --variable X --variable Y --right 'vector(X0,Y0)'", function(pos, opts)
        local vs = vlist(opts)
        if #vs < 2 then error("intersection_multiplicity needs two --variable X Y") end
        return PS.intersection_multiplicity(ex(pos[1]), vs[1], vs[2], ex(req(opts, "right")))
    end)

    local PA = require("cas.parametric")

    define("parametric_inequality", "parametric_inequality EXPR --variable X --relation gt|ge|lt|le [--parameter NAME ...]", function(pos, opts)
        local vs = vlist(opts)
        local x = vs[1]
        if not x then error("missing --variable") end
        local relation = req(opts, "relation")
        local params = plist(opts, "parameter")
        return PA.parametric_inequality(ex(pos[1]), x, relation, params)
    end)

    local SETS = require("cas.sets")

    define("set_normalize", "set_normalize SET", function(pos)
        return SETS.normalize(ex(pos[1]))
    end)
    -- 为二元集合运算生成 handler: 左侧取位置参数, 右侧取 --right。
    -- @param fnname string cas.sets 中的函数名
    -- @param label string 注册到 CLI 的子命令名
    -- @return nil (通过 define 完成注册)
    local function set_binop(fnname, label)
        define(label, label .. " SET --right SET", function(pos, opts)
            return SETS[fnname](ex(pos[1]), ex(req(opts, "right")))
        end)
    end
    set_binop("union", "set_union")
    set_binop("intersection", "set_intersection")
    set_binop("difference", "set_difference")
    set_binop("symmetric_difference", "set_symmetric_difference")

    define("set_complement", "set_complement SET", function(pos)
        return SETS.complement(ex(pos[1]))
    end)
    define("set_contains", "set_contains SET --right ELEMENT", function(pos, opts)
        return SETS.contains(ex(pos[1]), ex(req(opts, "right")))
    end)
    define("set_subset", "set_subset SET --right SET", function(pos, opts)
        return SETS.subset(ex(pos[1]), ex(req(opts, "right")))
    end)
    define("set_empty", "set_empty SET", function(pos)
        return SETS.is_empty(ex(pos[1]))
    end)
    define("set_entire_line", "set_entire_line SET", function(pos)
        return SETS.is_entire_line(ex(pos[1]))
    end)

    -- ------------------------------------------------------------------ 编码 / 解码
    local CODEC = require("cas.codec")

    define("encode", "encode EXPR", function(pos)
        local e = ex(pos[1])
        return CODEC.encode(e)
    end)

    define("decode", "decode GRAPH", function(pos)
        local text = pos[1]
        if text == "-" then
            text = api.read_stdin()
        end
        return CODEC.decode(text)
    end)

    -- ------------------------------------------------------------------ 微积分/微分几何
    local C2 = require("cas.calculus")

    define("continuity_at", "continuity_at EXPR --variable X --right POINT", function(pos, opts)
        local vs = vlist(opts)
        local x = vs[1]
        if not x then error("missing --variable") end
        -- 传原始字符串给 continuity_at: 内部保留有理式分母以识别可去间断点
        return C2.continuity_at(pos[1], x, ex(req(opts, "right")))
    end)

    define("asymptotes", "asymptotes EXPR --variable X", function(pos, opts)
        local vs = vlist(opts)
        local x = vs[1]
        if not x then error("missing --variable") end
        return C2.asymptotes(ex(pos[1]), x)
    end)

    define("preimages", "preimages EXPR --right TARGET --variable X --domain real|complex", function(pos, opts)
        local vs = vlist(opts)
        local x = vs[1]
        if not x then error("missing --variable") end
        local target = ex(req(opts, "right"))
        local domain = opt1(opts, "domain", "real")
        return C2.preimages(ex(pos[1]), target, x, { domain = domain })
    end)

    define("inverse_derivative", "inverse_derivative EXPR --right TARGET --variable X", function(pos, opts)
        local vs = vlist(opts)
        local x = vs[1]
        if not x then error("missing --variable") end
        return C2.inverse_derivative(ex(pos[1]), x, ex(req(opts, "right")))
    end)

    define("implicit_differentiate", "implicit_differentiate EXPR_OR_VECTOR --variable X --variable Y ...", function(pos, opts)
        local vs = vlist(opts)
        if #vs < 2 then error("implicit_differentiate requires --variable X --variable Y") end
        local deps = {}
        for i = 2, #vs do deps[#deps + 1] = vs[i] end
        return C2.implicit_differentiate(ex(pos[1]), vs[1], deps)
    end)

    define("total_differential", "total_differential EXPR [--variable X ...]", function(pos, opts)
        local vs = vlist(opts)
        return C2.total_differential(ex(pos[1]), #vs > 0 and vs or nil)
    end)

    define("jacobian", "jacobian VECTOR --variable X ...", function(pos, opts)
        return C2.jacobian(ex(pos[1]), vlist(opts))
    end)

    define("hessian", "hessian EXPR --variable X ...", function(pos, opts)
        return C2.hessian(ex(pos[1]), vlist(opts))
    end)

    define("divergence", "divergence VECTOR --variable X ...", function(pos, opts)
        return C2.divergence(ex(pos[1]), vlist(opts))
    end)

    define("curl", "curl VECTOR --variable X ...", function(pos, opts)
        return C2.curl(ex(pos[1]), vlist(opts))
    end)

    define("laplacian", "laplacian EXPR --variable X ...", function(pos, opts)
        return C2.laplacian(ex(pos[1]), vlist(opts))
    end)

    define("directional_derivative", "directional_derivative EXPR --right DIRECTION --variable X ... [--order N]", function(pos, opts)
        local order = intopt(opts, "order", 1)
        return C2.directional_derivative(ex(pos[1]), vlist(opts), ex(req(opts, "right")), { order = order })
    end)

    define("find_extrema", "find_extrema EXPR --variable X ...", function(pos, opts)
        local vs = vlist(opts)
        return C2.find_extrema(ex(pos[1]), #vs > 0 and vs or nil, {})
    end)

    define("lagrange_candidates", "lagrange_candidates OBJECTIVE --right CONSTRAINT_VECTOR --variable X ...", function(pos, opts)
        return C2.lagrange_candidates(ex(pos[1]), ex(req(opts, "right")), vlist(opts))
    end)

    define("inflection_candidates", "inflection_candidates EXPR --variable X", function(pos, opts)
        local vs = vlist(opts)
        local x = vs[1]
        if not x then error("missing --variable") end
        return C2.inflection_candidates(ex(pos[1]), x)
    end)

    define("inflection_points", "inflection_points EXPR --variable X", function(pos, opts)
        local vs = vlist(opts)
        local x = vs[1]
        if not x then error("missing --variable") end
        return C2.inflection_points(ex(pos[1]), x)
    end)

    define("curvature", "curvature EXPR --variable X [--at POINT]", function(pos, opts)
        local vs = vlist(opts)
        local x = vs[1]
        if not x then error("missing --variable") end
        local pt = opt1(opts, "at") or opt1(opts, "right")
        return C2.curvature(ex(pos[1]), x, pt and ex(pt) or nil)
    end)

    define("curvature_parametric", "curvature_parametric X_OF_T --right Y_OF_T --variable T [--at POINT]", function(pos, opts)
        local vs = vlist(opts)
        local t = vs[1] or "t"
        local pt = opt1(opts, "at")
        return C2.curvature_parametric(ex(pos[1]), ex(req(opts, "right")), t, pt and ex(pt) or nil)
    end)

    define("arc_length", "arc_length EXPR --integration-domain 'vector(X,LOWER,UPPER)'", function(pos, opts)
        local x, lo, hi = single_domain(pos, opts)
        return C2.arc_length(ex(pos[1]), x, lo, hi)
    end)

    define("volume_of_revolution", "volume_of_revolution EXPR --integration-domain 'vector(X,LOWER,UPPER)'", function(pos, opts)
        local x, lo, hi = single_domain(pos, opts)
        return C2.volume_of_revolution(ex(pos[1]), x, lo, hi)
    end)

    define("surface_area_of_revolution", "surface_area_of_revolution EXPR --integration-domain 'vector(X,LOWER,UPPER)' --axis independent|dependent", function(pos, opts)
        local x, lo, hi = single_domain(pos, opts)
        local axis = opt1(opts, "axis")
        return C2.surface_area_of_revolution(ex(pos[1]), x, lo, hi, axis)
    end)

    -- ------------------------------------------------------------------ 多元积分与向量分析
    local MV = require("cas.multivar")

    define("integrate_multiple", "integrate_multiple EXPR [--integration-domain 'vector(X,LOWER,UPPER)' ...]", function(pos, opts)
        local ds = domains_of(opts)
        if #ds == 0 then error("missing --integration-domain") end
        local vars = {}
        for i, d in ipairs(ds) do
            local v = dom_parts(d)
            vars[i] = v
        end
        return MV.integrate_multiple(ex(pos[1]), vars, ds)
    end)

    -- 为曲线积分命令生成 handler（取最后一个 --integration-domain 作为参数区间）。
    -- @param fnname string cas.multivar 中的函数名
    -- @return function handler(pos, opts), 返回积分结果记录
    local function curve_integral_handler(fnname)
        return function(pos, opts)
            local ds = domains_of(opts)
            if #ds == 0 then error("missing --integration-domain 'vector(t,lower,upper)'") end
            local param, lo, hi = dom_parts(ds[#ds])
            local coords = vlist(opts)
            local o = nil
            if #coords > 0 then o = { coordinates = coords } end
            return MV[fnname](ex(pos[1]), ex(req(opts, "right")), param, lo, hi, o)
        end
    end
    define("curve_integral_scalar", "curve_integral_scalar FIELD --right PARAMETRIZATION --variable X --variable Y [--variable Z] --integration-domain DOMAIN",
        curve_integral_handler("curve_integral_scalar"))
    define("curve_integral_vector", "curve_integral_vector FIELD --right PARAMETRIZATION --variable X --variable Y [--variable Z] --integration-domain DOMAIN",
        curve_integral_handler("curve_integral_vector"))

    -- 为曲面积分/Stokes 命令生成 handler（需要两个 --integration-domain: 先外后内）。
    -- @param fnname string cas.multivar 中的函数名
    -- @return function handler(pos, opts), 返回积分/定理验证记录
    local function surface_integral_handler(fnname)
        return function(pos, opts)
            local ds = domains_of(opts)
            if #ds ~= 2 then error("surface command requires two --integration-domain (OUTER then INNER)") end
            local coords = vlist(opts)
            return MV[fnname](ex(pos[1]), ex(req(opts, "right")), coords, { ds[1], ds[2] })
        end
    end
    define("surface_integral_scalar", "surface_integral_scalar FIELD --right PARAMETRIZATION --variable X --variable Y --variable Z --integration-domain OUTER --integration-domain INNER",
        surface_integral_handler("surface_integral_scalar"))
    define("surface_integral_vector", "surface_integral_vector FIELD --right PARAMETRIZATION --variable X --variable Y --variable Z --integration-domain OUTER --integration-domain INNER",
        surface_integral_handler("surface_integral_vector"))
    define("stokes_theorem", "stokes_theorem FIELD --right PARAMETRIZATION --variable X --variable Y --variable Z --integration-domain OUTER --integration-domain INNER",
        surface_integral_handler("stokes_theorem"))

    define("greens_theorem", "greens_theorem FIELD --variable X --variable Y --integration-domain OUTER --integration-domain INNER", function(pos, opts)
        local vs = vlist(opts)
        local ds = domains_of(opts)
        if #ds ~= 2 then error("greens_theorem requires two --integration-domain (OUTER then INNER)") end
        return MV.greens_theorem(ex(pos[1]), { vs[1] or "x", vs[2] or "y" }, { ds[1], ds[2] })
    end)

    define("greens_theorem_area", "greens_theorem_area PARAMETRIZATION --integration-domain 'vector(T,LOWER,UPPER)'", function(pos, opts)
        local ds = domains_of(opts)
        if #ds == 0 then error("missing --integration-domain 'vector(t,lower,upper)'") end
        local t, lo, hi = dom_parts(ds[#ds])
        return MV.greens_theorem_area(ex(pos[1]), t, lo, hi)
    end)

    define("divergence_theorem", "divergence_theorem FIELD --variable X --variable Y --variable Z --integration-domain OUTER --integration-domain MIDDLE --integration-domain INNER", function(pos, opts)
        local vs = vlist(opts)
        local ds = domains_of(opts)
        if #ds ~= 3 then error("divergence_theorem requires three --integration-domain (in coordinate order)") end
        local vars = { vs[1] or "x", vs[2] or "y", vs[3] or "z" }
        return MV.divergence_theorem(ex(pos[1]), vars, ds)
    end)

    -- ------------------------------------------------------------------ 复数与复分析
    local CA = require("cas.complex_analysis")

    -- 为单参数复分析命令生成 handler（仅取位置参数）。
    -- @param fnname string cas.complex_analysis 中的函数名
    -- @return function handler(pos), 返回运算结果
    local function ca_unary(fnname)
        return function(pos)
            return CA[fnname](ex(pos[1]))
        end
    end
    define("real_part", "real_part EXPR", ca_unary("real_part"))
    define("imag_part", "imag_part EXPR", ca_unary("imag_part"))
    define("conjugate", "conjugate EXPR", ca_unary("conjugate"))
    define("modulus", "modulus EXPR", ca_unary("modulus"))
    define("argument", "argument EXPR", ca_unary("argument"))

    -- 为二元复分析命令生成 handler（左侧位置参数, 右侧 --right）。
    -- @param fnname string cas.complex_analysis 中的函数名
    -- @return function handler(pos, opts), 返回运算结果
    local function ca_binary(fnname)
        return function(pos, opts)
            return CA[fnname](ex(pos[1]), ex(req(opts, "right")))
        end
    end
    define("complex_add", "complex_add LEFT --right RIGHT", ca_binary("complex_add"))
    define("complex_subtract", "complex_subtract LEFT --right RIGHT", ca_binary("complex_subtract"))
    define("complex_multiply", "complex_multiply LEFT --right RIGHT", ca_binary("complex_multiply"))
    define("complex_divide", "complex_divide LEFT --right RIGHT", ca_binary("complex_divide"))

    define("polar_form", "polar_form MODULUS --right ARGUMENT", function(pos, opts)
        return CA.polar_form(ex(pos[1]), ex(req(opts, "right")))
    end)

    define("nth_roots", "nth_roots EXPR --order N", function(pos, opts)
        return CA.nth_roots(ex(pos[1]), to_int(req(opts, "order"), "order"))
    end)

    define("quadratic_roots", "quadratic_roots A --right B --third C", function(pos, opts)
        return CA.quadratic_roots(ex(pos[1]), ex(req(opts, "right")), ex(req(opts, "third")))
    end)

    define("circle_locus", "circle_locus CENTER --right RADIUS --variable Z", function(pos, opts)
        local vs = vlist(opts)
        return CA.circle_locus(ex(pos[1]), ex(req(opts, "right")), vs[1] or "z")
    end)

    define("perpendicular_bisector_locus", "perpendicular_bisector_locus POINT --right POINT --variable Z", function(pos, opts)
        local vs = vlist(opts)
        return CA.perpendicular_bisector_locus(ex(pos[1]), ex(req(opts, "right")), vs[1] or "z")
    end)

    define("residue", "residue EXPR --right CENTER --variable Z", function(pos, opts)
        local vs = vlist(opts)
        return CA.residue(ex(pos[1]), vs[1] or "z", ex(req(opts, "right")))
    end)

    define("cauchy_integral", "cauchy_integral EXPR --right CENTER --variable Z --order N", function(pos, opts)
        local vs = vlist(opts)
        return CA.cauchy_integral(ex(pos[1]), vs[1] or "z", ex(req(opts, "right")), to_int(req(opts, "order"), "order"))
    end)

    define("is_analytic", "is_analytic EXPR --variable Z", function(pos, opts)
        local vs = vlist(opts)
        local z = vs[1]
        if not z then error("missing --variable") end
        return CA.is_analytic(ex(pos[1]), z)
    end)

    -- ------------------------------------------------------------------ 向量与几何
    local GEO = require("cas.geometry")

    -- 为二元几何命令生成 handler（左侧位置参数, 右侧 --right）。
    -- @param fnname string cas.geometry 中的函数名
    -- @return function handler(pos, opts), 返回几何结果
    local function geo_binary(fnname)
        return function(pos, opts)
            return GEO[fnname](ex(pos[1]), ex(req(opts, "right")))
        end
    end
    -- 为三元几何命令生成 handler（依次取位置参数、--right、--third）。
    -- @param fnname string cas.geometry 中的函数名
    -- @return function handler(pos, opts), 返回几何结果
    local function geo_ternary(fnname)
        return function(pos, opts)
            return GEO[fnname](ex(pos[1]), ex(req(opts, "right")), ex(req(opts, "third")))
        end
    end

    define("dot", "dot VECTOR --right VECTOR", geo_binary("dot"))
    define("cross", "cross VECTOR --right VECTOR", geo_binary("cross"))
    define("project", "project VECTOR --right VECTOR", geo_binary("project"))
    define("scalar_project", "scalar_project VECTOR --right VECTOR", geo_binary("scalar_project"))
    define("mixed", "mixed VECTOR --right VECTOR --third VECTOR", geo_ternary("mixed"))
    define("angle", "angle VECTOR --right VECTOR", geo_binary("angle"))
    define("line_from_points", "line_from_points POINT --right POINT", geo_binary("line_from_points"))
    define("plane_from_points", "plane_from_points POINT --right POINT --third POINT", geo_ternary("plane_from_points"))
    define("line_plane_intersection", "line_plane_intersection LINE --right PLANE", geo_binary("line_plane_intersection"))
    define("point_plane_distance", "point_plane_distance POINT --right PLANE", geo_binary("point_plane_distance"))
    define("skew_lines_distance", "skew_lines_distance LINE --right LINE", geo_binary("skew_lines_distance"))
    define("dihedral_angle", "dihedral_angle PLANE --right PLANE", geo_binary("dihedral_angle"))

    define("lie_derivative", "lie_derivative EXPR --right FIELD --variable X ... [--order N]", function(pos, opts)
        return GEO.lie_derivative(ex(pos[1]), ex(req(opts, "right")), vlist(opts), intopt(opts, "order", 1))
    end)

    define("exterior_derivative", "exterior_derivative COEFFICIENTS --variable X ... [--order DEGREE]", function(pos, opts)
        return GEO.exterior_derivative(ex(pos[1]), vlist(opts), intopt(opts, "order", 0))
    end)

    -- 为曲面法向/切平面命令生成 handler（位置参数为曲面方程, --right 为切点）。
    -- @param fnname string cas.geometry 中的函数名
    -- @return function handler(pos, opts), 返回向量/平面结果
    local function geo_surface(fnname)
        return function(pos, opts)
            local vs = vlist(opts)
            local pt = ex(req(opts, "right"))
            return GEO[fnname](ex(pos[1]), pt, vs)
        end
    end
    define("surface_normal", "surface_normal EXPR --right POINT --variable X --variable Y --variable Z", geo_surface("surface_normal"))
    define("tangent_plane", "tangent_plane EXPR --right POINT --variable X --variable Y --variable Z", geo_surface("tangent_plane"))

    -- ------------------------------------------------------------------ 张量
    local T = require("cas.tensor")

    -- 收集张量归约选项（axis / axes / keepdims）。
    -- @param opts table 选项表
    -- @return table|nil 至少给出一个归约选项时返回选项表, 否则返回 nil（表示全归约）
    local function red_opts(opts)
        local o = {}
        local has = false
        local a = opt1(opts, "axis")
        if a ~= nil then o.axis = to_int(a, "axis"); has = true end
        local ax = opt1(opts, "axes")
        if ax ~= nil then o.axes = ex(ax); has = true end
        local kd = opt1(opts, "keepdims")
        if kd ~= nil then o.keepdims = boolopt(opts, "keepdims"); has = true end
        if has then return o end
        return nil
    end

    define("tensor_from_flat", "tensor_from_flat VECTOR --shape VECTOR", function(pos, opts)
        return T.tensor_from_flat(ex(pos[1]), ex(req(opts, "shape")))
    end)
    define("tensor_shape", "tensor_shape TENSOR", function(pos)
        return T.tensor_shape(ex(pos[1]))
    end)
    define("tensor_elements", "tensor_elements TENSOR", function(pos)
        return T.tensor_elements(ex(pos[1]))
    end)
    define("tensor_at", "tensor_at TENSOR --indices VECTOR", function(pos, opts)
        return T.tensor_at(ex(pos[1]), ex(req(opts, "indices")))
    end)
    define("tensor_reshape", "tensor_reshape TENSOR --shape VECTOR", function(pos, opts)
        return T.tensor_reshape(ex(pos[1]), ex(req(opts, "shape")))
    end)
    define("tensor_permute", "tensor_permute TENSOR --axes VECTOR", function(pos, opts)
        return T.tensor_permute(ex(pos[1]), ex(req(opts, "axes")))
    end)
    define("tensor_slice", "tensor_slice TENSOR --begin VECTOR --end VECTOR", function(pos, opts)
        return T.tensor_slice(ex(pos[1]), ex(req(opts, "begin")), ex(req(opts, "end")))
    end)
    define("tensor_contract", "tensor_contract LEFT --right RIGHT --left-axes VECTOR --right-axes VECTOR", function(pos, opts)
        return T.tensor_contract(ex(pos[1]), ex(req(opts, "right")), ex(req(opts, "left-axes")), ex(req(opts, "right-axes")))
    end)
    define("tensor_mode_product", "tensor_mode_product TENSOR --right MATRIX --axis INTEGER", function(pos, opts)
        return T.tensor_mode_product(ex(pos[1]), ex(req(opts, "right")), to_int(req(opts, "axis"), "axis"))
    end)
    define("tensor_elementwise", "tensor_elementwise LEFT --right RIGHT --operation add|subtract|multiply|divide|power", function(pos, opts)
        return T.tensor_elementwise(ex(pos[1]), ex(req(opts, "right")), opt1(opts, "operation", "add"))
    end)
    define("tensor_scale", "tensor_scale TENSOR --right SCALAR", function(pos, opts)
        return T.tensor_scale(ex(pos[1]), ex(req(opts, "right")))
    end)
    define("tensor_sum_axis", "tensor_sum_axis TENSOR (--axis N | --axes VECTOR) [--keepdims true|false]", function(pos, opts)
        local t = ex(pos[1])
        local ax = opt1(opts, "axis")
        local axes = opt1(opts, "axes")
        local kd = opt1(opts, "keepdims")
        local axes_arg
        if ax ~= nil then
            if axes ~= nil then error("use either --axis or --axes, not both") end
            axes_arg = to_int(ax, "axis")
        elseif axes ~= nil then
            axes_arg = ex(axes)
        else
            axes_arg = nil
        end
        local kd_val = nil
        if kd ~= nil then kd_val = boolopt(opts, "keepdims") end
        return T.tensor_sum_axis(t, axes_arg, kd_val)
    end)

    -- 为带 axis/axes/keepdims 选项的张量归约命令生成 handler。
    -- @param fnname string cas.tensor 中的函数名
    -- @return function handler(pos, opts), 返回归约结果
    local function tensor_reduce(fnname)
        return function(pos, opts)
            return T[fnname](ex(pos[1]), red_opts(opts))
        end
    end
    define("tensor_norm", "tensor_norm TENSOR [--axis N | --axes VECTOR] [--keepdims true|false]", tensor_reduce("tensor_norm"))
    define("tensor_sum", "tensor_sum TENSOR [--axis N | --axes VECTOR] [--keepdims true|false]", tensor_reduce("tensor_sum"))
    define("tensor_minimum", "tensor_minimum TENSOR [--axis N | --axes VECTOR] [--keepdims true|false]", tensor_reduce("tensor_minimum"))
    define("tensor_maximum", "tensor_maximum TENSOR [--axis N | --axes VECTOR] [--keepdims true|false]", tensor_reduce("tensor_maximum"))

    -- ------------------------------------------------------------------ 稀疏矩阵
    local SP = require("cas.sparse")

    define("sparse_from_dense", "sparse_from_dense MATRIX [--epsilon VALUE]", function(pos, opts)
        local eps = opt1(opts, "epsilon")
        return SP.sparse_from_dense(ex(pos[1]), eps ~= nil and val(eps) or nil)
    end)
    define("sparse_from_triplets", "sparse_from_triplets TRIPLETS --rows N --columns N", function(pos, opts)
        return SP.sparse_from_triplets(ex(pos[1]), to_int(req(opts, "rows"), "rows"), to_int(req(opts, "columns"), "columns"))
    end)
    define("sparse_to_dense", "sparse_to_dense MATRIX", function(pos)
        return SP.sparse_to_dense(ex(pos[1]))
    end)
    define("sparse_diagonal", "sparse_diagonal MATRIX", function(pos)
        return SP.sparse_diagonal(ex(pos[1]))
    end)
    define("sparse_element", "sparse_element MATRIX --row N --column N", function(pos, opts)
        return SP.sparse_element(ex(pos[1]), to_int(req(opts, "row"), "row"), to_int(req(opts, "column"), "column"))
    end)
    define("sparse_transpose", "sparse_transpose MATRIX", function(pos)
        return SP.sparse_transpose(ex(pos[1]))
    end)
    define("sparse_norm", "sparse_norm MATRIX", function(pos)
        return SP.sparse_norm(ex(pos[1]))
    end)
    define("sparse_scale", "sparse_scale MATRIX --scalar VALUE", function(pos, opts)
        return SP.sparse_scale(ex(pos[1]), val(req(opts, "scalar")))
    end)
    -- 为二元稀疏矩阵命令生成 handler（左侧矩阵, --right 为另一矩阵）。
    -- @param fnname string cas.sparse 中的函数名
    -- @return function handler(pos, opts), 返回稀疏矩阵结果
    local function sparse_binop(fnname)
        return function(pos, opts)
            return SP[fnname](ex(pos[1]), ex(req(opts, "right")))
        end
    end
    define("sparse_add", "sparse_add MATRIX --right MATRIX", sparse_binop("sparse_add"))
    define("sparse_subtract", "sparse_subtract MATRIX --right MATRIX", sparse_binop("sparse_subtract"))
    define("sparse_product", "sparse_product MATRIX --right MATRIX", sparse_binop("sparse_product"))
    define("sparse_multiply", "sparse_multiply MATRIX --right VECTOR_OR_MATRIX", sparse_binop("sparse_multiply"))
    define("sparse_solve", "sparse_solve MATRIX --right VECTOR_OR_MATRIX --method lu|cholesky|qr", function(pos, opts)
        return SP.sparse_solve(ex(pos[1]), ex(req(opts, "right")), opt1(opts, "method", "lu"))
    end)
    define("sparse_lu", "sparse_lu MATRIX", function(pos)
        return SP.sparse_lu(ex(pos[1]))
    end)
    define("sparse_qr", "sparse_qr MATRIX", function(pos)
        return SP.sparse_qr(ex(pos[1]))
    end)
    define("sparse_rank", "sparse_rank MATRIX", function(pos)
        return SP.sparse_rank(ex(pos[1]))
    end)
    define("sparse_stored_count", "sparse_stored_count MATRIX", function(pos)
        return SP.sparse_stored_count(ex(pos[1]))
    end)
    define("sparse_nonzero_count", "sparse_nonzero_count MATRIX", function(pos)
        return SP.sparse_nonzero_count(ex(pos[1]))
    end)
    define("sparse_svd", "sparse_svd MATRIX --maximum-sweeps N", function(pos, opts)
        return SP.sparse_svd(ex(pos[1]), intopt(opts, "maximum-sweeps", 60))
    end)
    define("sparse_diagnostics", "sparse_diagnostics MATRIX --maximum-sweeps N --tolerance T", function(pos, opts)
        return SP.sparse_diagnostics(ex(pos[1]), intopt(opts, "maximum-sweeps", 60), val(opt1(opts, "tolerance")))
    end)
    define("sparse_same_structure", "sparse_same_structure MATRIX --right MATRIX", function(pos, opts)
        return SP.sparse_same_structure(ex(pos[1]), ex(req(opts, "right")))
    end)
    define("sparse_hash", "sparse_hash MATRIX", function(pos)
        return SP.sparse_hash(ex(pos[1]))
    end)

    -- 为迭代求解器命令生成 handler, 收集容差/迭代上限/预条件子等通用选项。
    -- @param fnname string cas.sparse 中的函数名（sparse_iterative 或 sparse_operator）
    -- @return function handler(pos, opts), 返回迭代解法记录
    local function sparse_iterative_handler(fnname)
        return function(pos, opts)
            local o = {}
            local method = opt1(opts, "method")
            if method == nil then error("missing --method (cg|bicgstab|gmres|minres|lsqr|lsmr)") end
            o.method = method
            put_str(o, opts, "preconditioner", { "preconditioner" })
            put_num(o, opts, "absolute_tolerance", { "absolute-tolerance", "absolute_tolerance" })
            put_num(o, opts, "atol", { "atol" })
            put_num(o, opts, "relative_tolerance", { "relative-tolerance", "relative_tolerance" })
            put_num(o, opts, "rtol", { "rtol" })
            put_int(o, opts, "maximum_iterations", { "maximum-iterations", "maximum_iterations", "max-iterations" })
            put_int(o, opts, "restart", { "restart" })
            put_num(o, opts, "drop_tolerance", { "drop-tolerance", "drop_tolerance" })
            put_int(o, opts, "maximum_fill", { "maximum-fill", "maximum_fill" })
            put_expr(o, opts, "initial", { "initial" })
            return SP[fnname](ex(pos[1]), ex(req(opts, "right")), o)
        end
    end
    define("sparse_iterative", "sparse_iterative MATRIX --right VECTOR --method cg|bicgstab|gmres|minres|lsqr|lsmr [options]",
        sparse_iterative_handler("sparse_iterative"))
    define("sparse_operator", "sparse_operator MATRIX --right VECTOR --method cg|bicgstab|gmres|minres|lsqr|lsmr [options]",
        sparse_iterative_handler("sparse_operator"))

    -- ------------------------------------------------------------------ 数值积分 / 求根 / FFT
    local Q = require("cas.quadrature")

    -- 收集数值积分选项, 默认方法为 gauss_kronrod。
    -- @param opts table 选项表
    -- @return table 传给 cas.quadrature.quadrature 的选项表
    local function quadrature_opts(opts)
        local o = { method = opt1(opts, "method", "gauss_kronrod") }
        put_expr(o, opts, "lower", { "lower" })
        put_expr(o, opts, "upper", { "upper" })
        put_int(o, opts, "panels", { "panels" })
        put_int(o, opts, "order", { "order" })
        put_num(o, opts, "atol", { "atol" })
        put_num(o, opts, "rtol", { "rtol" })
        put_int(o, opts, "max_depth", { "max-depth", "max_depth" })
        put_int(o, opts, "max_levels", { "max-levels", "max_levels" })
        put_int(o, opts, "max_evaluations", { "max-evaluations", "max_evaluations" })
        put_expr(o, opts, "breakpoints", { "breakpoints" })
        put_int(o, opts, "precision", { "precision" })
        return o
    end

    define("quadrature", "quadrature EXPR --variable X --method NAME --max-evaluations COUNT CONTROLS", function(pos, opts)
        local vs = vlist(opts)
        return Q.quadrature(ex(pos[1]), vs[1] or "x", quadrature_opts(opts))
    end)

    -- 收集求根选项; include_controls 为真时额外透传 lower/upper/initial 等控制量。
    -- @param opts table 选项表
    -- @param include_controls boolean 是否包含区间/初值/导数等控制选项
    -- @return table 传给 cas.quadrature 求根函数的选项表
    local function root_opts(opts, include_controls)
        local o = {}
        put_num(o, opts, "atol", { "atol" })
        put_num(o, opts, "ftol", { "ftol" })
        put_num(o, opts, "residual_tolerance", { "residual-tolerance", "residual_tolerance" })
        put_num(o, opts, "step_atol", { "step-atol", "step_atol" })
        put_num(o, opts, "step_rtol", { "step-rtol", "step_rtol" })
        put_num(o, opts, "relative_residual", {})
        put_str(o, opts, "step_tolerance", { "step-tolerance", "step_tolerance" })
        put_num(o, opts, "minimum_derivative", { "min-derivative", "minimum-derivative", "minimum_derivative" })
        put_num(o, opts, "minimum_step", { "min-step", "minimum-step", "minimum_step" })
        put_int(o, opts, "max_iterations", { "max-iterations", "maximum-iterations", "max_iterations" })
        put_num(o, opts, "derivative_step", { "derivative-step", "derivative_step" })
        put_int(o, opts, "precision", { "precision" })
        local relres = opt1(opts, "relative-residual")
        if relres ~= nil then o.relative_residual = boolopt(opts, "relative-residual") end
        if include_controls then
            put_expr(o, opts, "lower", { "lower" })
            put_expr(o, opts, "upper", { "upper" })
            put_expr(o, opts, "initial", { "initial" })
            put_expr(o, opts, "second_initial", { "second-initial", "second_initial" })
            put_expr(o, opts, "derivative", { "derivative" })
        end
        return o
    end

    define("numeric_root", "numeric_root EXPR --variable X --method bisection|newton|secant CONTROLS", function(pos, opts)
        local vs = vlist(opts)
        local o = root_opts(opts, true)
        o.method = opt1(opts, "method", "bisection")
        return Q.numeric_root(ex(pos[1]), vs[1] or "x", o)
    end)

    define("numeric_roots", "numeric_roots EXPR --variable X CONTROLS [--initial X] [--max-roots N] [--derivative-step H]", function(pos, opts)
        local vs = vlist(opts)
        local o = root_opts(opts, false)
        put_expr(o, opts, "initial", { "initial" })
        put_expr(o, opts, "derivative", { "derivative" })
        put_int(o, opts, "max_roots", { "max-roots", "max_roots", "maximum-roots" })
        return Q.numeric_roots(ex(pos[1]), vs[1] or "x", o)
    end)

    define("isolate_roots", "isolate_roots EXPR --variable X --lower A --upper B --min-width W --max-depth N [--max-intervals N]", function(pos, opts)
        local vs = vlist(opts)
        local o = {}
        put_expr(o, opts, "lower", { "lower" })
        put_expr(o, opts, "upper", { "upper" })
        put_num(o, opts, "min_width", { "min-width", "min_width" })
        put_int(o, opts, "max_depth", { "max-depth", "max_depth" })
        put_int(o, opts, "max_intervals", { "max-intervals", "max_intervals" })
        return Q.isolate_roots(ex(pos[1]), vs[1] or "x", o)
    end)

    define("search_roots", "search_roots EXPR --variable X --lower A --upper B --min-width W --max-depth N CONTROLS", function(pos, opts)
        local vs = vlist(opts)
        local o = root_opts(opts, false)
        put_expr(o, opts, "lower", { "lower" })
        put_expr(o, opts, "upper", { "upper" })
        put_num(o, opts, "min_width", { "min-width", "min_width" })
        put_int(o, opts, "max_depth", { "max-depth", "max_depth" })
        put_int(o, opts, "max_intervals", { "max-intervals", "max_intervals" })
        put_int(o, opts, "max_roots", { "max-roots", "max_roots", "maximum-roots" })
        put_expr(o, opts, "derivative", { "derivative" })
        -- 传原始字符串给 search_roots: 内部保留有理式分母以识别极点/可去间断点
        return Q.search_roots(pos[1], vs[1] or "x", o)
    end)

    define("fft", "fft VECTOR [--algorithm auto|radix4]", function(pos, opts)
        return Q.fft(ex(pos[1]), { algorithm = opt1(opts, "algorithm", "auto") })
    end)
    define("inverse_fft", "inverse_fft VECTOR [--algorithm auto|radix4]", function(pos, opts)
        return Q.inverse_fft(ex(pos[1]), { algorithm = opt1(opts, "algorithm", "auto") })
    end)
    define("fft_pad", "fft_pad VECTOR", function(pos)
        return Q.fft_pad(ex(pos[1]))
    end)

    -- ------------------------------------------------------------------ 插值
    local IP = require("cas.interp")

    define("interpolate", "interpolate VALUES --nodes VECTOR --query VECTOR --method linear|lagrange|spline|pchip|akima", function(pos, opts)
        local o = {}
        local method = opt1(opts, "method")
        if method == nil then error("missing --method (linear|lagrange|spline|pchip|akima)") end
        o.method = method
        put_str(o, opts, "boundary", { "boundary" })
        put_num(o, opts, "derivative_left", { "derivative-left", "derivative_left" })
        put_num(o, opts, "derivative_right", { "derivative-right", "derivative_right" })
        put_num(o, opts, "periodic_tolerance", { "periodic-tolerance", "periodic_tolerance" })
        put_num(o, opts, "akima_tolerance", { "akima-tolerance", "akima_tolerance" })
        put_int(o, opts, "precision", { "precision" })
        return IP.interpolate(ex(pos[1]), ex(req(opts, "nodes")), ex(req(opts, "query")), o)
    end)

    define("interpolate_grid", "interpolate_grid MATRIX --x-nodes VECTOR --y-nodes VECTOR --query-x VECTOR --query-y VECTOR --method bilinear|bicubic", function(pos, opts)
        local o = {}
        local method = opt1(opts, "method")
        if method == nil then error("missing --method (bilinear|bicubic)") end
        o.method = method
        put_int(o, opts, "precision", { "precision" })
        return IP.interpolate_grid(ex(pos[1]), ex(req(opts, "x-nodes")), ex(req(opts, "y-nodes")),
            ex(req(opts, "query-x")), ex(req(opts, "query-y")), o)
    end)

    -- ------------------------------------------------------------------ 数值优化
    local OPT = require("cas.optimize")

    -- 收集优化命令通用选项（迭代上限、阻尼、容差、上下界、雅可比等）。
    -- @param opts table 选项表
    -- @return table 传给 cas.optimize 各算法的选项表
    local function optimization_opts(opts)
        local o = {}
        put_expr(o, opts, "jacobian", { "jacobian" })
        put_int(o, opts, "max_iterations", { "max-iterations", "max_iterations" })
        put_int(o, opts, "max_trials", { "max-trials", "max_trials" })
        put_int(o, opts, "history", { "history" })
        put_num(o, opts, "damping", { "damping" })
        put_num(o, opts, "atol", { "atol", "absolute-tolerance", "absolute_tolerance" })
        put_num(o, opts, "rtol", { "rtol", "relative-tolerance", "relative_tolerance" })
        put_expr(o, opts, "lower", { "lower" })
        put_expr(o, opts, "upper", { "upper" })
        return o
    end

    define("newton_system", "newton_system VECTOR --variable X ... --initial VECTOR CONTROLS [--jacobian MATRIX]", function(pos, opts)
        return OPT.newton_system(ex(pos[1]), vlist(opts), ex(req(opts, "initial")), optimization_opts(opts))
    end)

    define("broyden", "broyden VECTOR --variable X ... --initial VECTOR CONTROLS", function(pos, opts)
        return OPT.broyden(ex(pos[1]), vlist(opts), ex(req(opts, "initial")), optimization_opts(opts))
    end)

    define("levenberg_marquardt", "levenberg_marquardt VECTOR --variable X ... --initial VECTOR CONTROLS --max-trials N --damping D", function(pos, opts)
        return OPT.levenberg_marquardt(ex(pos[1]), vlist(opts), ex(req(opts, "initial")), optimization_opts(opts))
    end)

    define("lbfgs", "lbfgs SCALAR --variable X ... --initial VECTOR --gradient VECTOR CONTROLS --max-trials N --history N", function(pos, opts)
        return OPT.lbfgs(ex(pos[1]), vlist(opts), ex(req(opts, "initial")), ex(req(opts, "gradient")), optimization_opts(opts))
    end)

    define("gradient_descent", "gradient_descent SCALAR --variable X ... --initial VECTOR --gradient VECTOR CONTROLS --max-trials N", function(pos, opts)
        return OPT.gradient_descent(ex(pos[1]), vlist(opts), ex(req(opts, "initial")), ex(req(opts, "gradient")), optimization_opts(opts))
    end)

    -- ------------------------------------------------------------------ 统计 / 分布 / 随机
    local ST = require("cas.stats")

    define("statistics", "statistics VECTOR --method NAME [--paired VECTOR] [--probability P]", function(pos, opts)
        local o = {}
        o.method = req(opts, "method")
        put_expr(o, opts, "paired", { "paired" })
        put_num(o, opts, "probability", { "probability" })
        return ST.statistics(ex(pos[1]), o)
    end)

    define("statistics_matrix", "statistics_matrix MATRIX --method NAME", function(pos, opts)
        return ST.statistics_matrix(ex(pos[1]), req(opts, "method"))
    end)

    define("histogram", "histogram VECTOR --bins COUNT", function(pos, opts)
        return ST.histogram(ex(pos[1]), to_int(req(opts, "bins"), "bins"))
    end)

    define("distribution", "distribution PARAMETERS_VECTOR --family NAME --operation density|cdf|quantile", function(pos, opts)
        local o = {}
        o.family = req(opts, "family")
        put_str(o, opts, "operation", { "operation" })
        put_expr(o, opts, "argument", { "argument" })
        put_int(o, opts, "count", { "count" })
        put_int(o, opts, "trials", { "trials" })
        put_int(o, opts, "max_iterations", { "max-iterations", "max_iterations" })
        return ST.distribution(ex(pos[1]), o)
    end)

    define("random", "random PARAMETERS_VECTOR --family NAME --seed UNSIGNED [--trials COUNT]", function(pos, opts)
        local o = {}
        o.family = req(opts, "family")
        -- seed 保持十进制字符串, 避免 >2^53 时 double 丢失精度
        o.seed = opt1(opts, "seed", "0")
        put_int(o, opts, "trials", { "trials" })
        put_int(o, opts, "jump", { "jump" })
        put_int(o, opts, "long_jump", { "long-jump", "long_jump" })
        return ST.random(ex(pos[1]), o)
    end)

    define("random_vector", "random_vector 'vector(LOWER,UPPER)' --count COUNT --seed UNSIGNED", function(pos, opts)
        return ST.random_vector(ex(pos[1]), to_int(req(opts, "count"), "count"), opt1(opts, "seed", "0"))
    end)

    define("random_words", "random_words 'vector()' --count COUNT --seed UNSIGNED", function(pos, opts)
        return ST.random_words(to_int(req(opts, "count"), "count"), opt1(opts, "seed", "0"))
    end)

    define("random_words_str", "random_words_str --count COUNT --seed UNSIGNED  (精确无符号 64 位十进制串, 每行一个)", function(pos, opts)
        local arr = ST.random_words_str(to_int(req(opts, "count"), "count"), opt1(opts, "seed", "0"))
        return table.concat(arr, "\n")
    end)

    define("random_integer", "random_integer 'vector()' --lower INT --upper INT --seed UNSIGNED", function(pos, opts)
        return ST.random_integer(req(opts, "lower"), req(opts, "upper"), opt1(opts, "seed", "0"))
    end)

    define("random_shuffle", "random_shuffle VECTOR --seed UNSIGNED", function(pos, opts)
        return ST.random_shuffle(ex(pos[1]), opt1(opts, "seed", "0"))
    end)

    define("random_choice", "random_choice VECTOR --seed UNSIGNED", function(pos, opts)
        return ST.random_choice(ex(pos[1]), opt1(opts, "seed", "0"))
    end)

    -- ------------------------------------------------------------------ 单位
    local UN = require("cas.units")

    define("unit_factor", "unit_factor FROM_UNIT --right TO_UNIT", function(pos, opts)
        return UN.unit_factor(pos[1], req(opts, "right"))
    end)

    -- ------------------------------------------------------------------ 数值线性代数 (double)
    local HP = require("cas.linalg_hp")

    -- 收集高精度/数值线性代数选项（精度、扫描次数、迭代上限及 reduced/vectors/symmetric 开关）。
    -- @param opts table 选项表
    -- @return table 传给 cas.linalg_hp 的选项表
    local function hp_opts(opts)
        local o = {}
        put_int(o, opts, "precision", { "precision" })
        put_int(o, opts, "max_sweeps", { "max-sweeps", "max_sweeps" })
        put_int(o, opts, "max_iterations", { "max-iterations", "max_iterations" })
        local red = opt1(opts, "reduced")
        if red ~= nil then o.reduced = (red == "true" or red == "1") end
        local vec = opt1(opts, "vectors")
        if vec ~= nil then o.vectors = not (vec == "false" or vec == "0") end
        local sym = opt1(opts, "symmetric")
        if sym ~= nil then o.symmetric = (sym == "true" or sym == "1") end
        return o
    end

    define("hp_qr", "hp_qr MATRIX [--precision DIGITS] [--reduced true|false]", function(pos, opts)
        return HP.qr(ex(pos[1]), hp_opts(opts))
    end)

    define("hp_svd", "hp_svd MATRIX [--precision DIGITS] [--max-sweeps N]", function(pos, opts)
        return HP.svd(ex(pos[1]), hp_opts(opts))
    end)

    define("hp_eigen", "hp_eigen MATRIX [--precision DIGITS] [--vectors true|false] [--symmetric true|false] [--max-iterations N]", function(pos, opts)
        return HP.eigen(ex(pos[1]), hp_opts(opts))
    end)

    define("hp_eigenvalues", "hp_eigenvalues MATRIX [--precision DIGITS] [--symmetric true|false]", function(pos, opts)
        return HP.eigenvalues(ex(pos[1]), hp_opts(opts))
    end)

    define("hp_lu", "hp_lu MATRIX [--precision DIGITS]", function(pos, opts)
        return HP.lu(ex(pos[1]), hp_opts(opts))
    end)

    define("hp_solve_linear", "hp_solve_linear MATRIX --right VECTOR_OR_MATRIX [--precision DIGITS]", function(pos, opts)
        return HP.solve_linear(ex(pos[1]), ex(req(opts, "right")), hp_opts(opts))
    end)

    -- ------------------------------------------------------------------ 假设 / 条件系统
    local AS = require("cas.assumptions")

    -- 合并 --condition 与 --conditions 两类可重复选项, 保持出现顺序。
    -- @param opts table 选项表
    -- @return string[] 条件表达式字符串列表
    local function cond_opts(opts)
        local out = {}
        for _, v in ipairs(optall(opts, "condition")) do out[#out + 1] = v end
        for _, v in ipairs(optall(opts, "conditions")) do out[#out + 1] = v end
        return out
    end

    define("assuming", "assuming CONDITIONS EXPR | assuming EXPR --condition COND ...", function(pos, opts)
        local conds = cond_opts(opts)
        local expr_src
        if #conds > 0 then
            expr_src = pos[1]
        else
            if pos[1] ~= nil then conds[#conds + 1] = pos[1] end
            expr_src = pos[2]
        end
        if expr_src == nil then error("missing expression; usage: assuming CONDITIONS EXPR") end
        if #conds == 0 then error("missing assumptions; usage: assuming CONDITIONS EXPR") end
        return AS.with(conds, function()
            return E.simplify(E.parse(expr_src))
        end)
    end)

    define("conditional", "conditional VALUE --condition COND [--condition COND ...]", function(pos, opts)
        local conds = cond_opts(opts)
        if pos[2] ~= nil then conds[#conds + 1] = pos[2] end
        if #conds == 0 then error("missing --condition") end
        return AS.conditional(ex(pos[1]), conds)
    end)

    define("sign_of", "sign_of EXPR [CONDITIONS] [--condition COND ...]", function(pos, opts)
        local conds = cond_opts(opts)
        if pos[2] ~= nil then conds[#conds + 1] = pos[2] end
        local function f()
            local s = AS.sign_of(ex(pos[1]))
            if s == nil then return "unknown" end
            return tostring(s)
        end
        if #conds > 0 then return AS.with(conds, f) end
        return f()
    end)

    define("holds", "holds PREDICATE [CONDITIONS] [--condition COND ...]", function(pos, opts)
        local conds = cond_opts(opts)
        if pos[2] ~= nil then conds[#conds + 1] = pos[2] end
        local function f()
            local h = AS.holds(pos[1])
            if h == nil then return "unknown" end
            return tostring(h)
        end
        if #conds > 0 then return AS.with(conds, f) end
        return f()
    end)
end

register({
    define = add,
    opt1 = opt1,
    optall = optall,
    to_int = to_int,
    var_name = var_name,
    to_expr_node = to_expr_node,
    E = E,
    out = out,
    read_stdin = read_stdin,
    assert_pos = assert_pos,
})

------------------------------------------------------------------------------
-- 帮助、版本与主入口
------------------------------------------------------------------------------

-- help: 输出指定命令用法或全局帮助与命令列表（pos, opts -> nil）
add("help", "help [COMMAND]", function(pos)
    local cmd = pos[1]
    if cmd and usage_text[cmd] then
        out(usage_text[cmd])
        return nil
    end
    out("符号计算机代数系统 (Lua 5.4 重写版)")
    out("用法: cas_cli <command> <expression> [options]   (用 - 从标准输入读取表达式)")
    local names = {}
    for name in pairs(usage_text) do names[#names + 1] = name end
    table.sort(names)
    out("命令: " .. table.concat(names, ", "))
    out("示例:")
    out("  cas_cli simplify 'x/x'")
    out("  cas_cli diff 'sin(x)^2' x")
    out("  cas_cli integrate 'x^2' x 0 1")
    out("  cas_cli limit 'sin(x)/x' x 0")
    out("  cas_cli solve 'x^2=1' x")
    out("  cas_cli series 'exp(x)' x 5")
    out("  cas_cli eval 'sqrt(2)' --precision 15")
    return nil
end)

-- version: 输出版本号（无 -> nil）
add("version", "version", function()
    out("0.4.0")
    return nil
end)

-- 命令行主入口：解析参数、执行匹配的命令并输出结果
-- @param argv 完整参数数组，argv[1] 为命令名 (string[])
-- @return 进程退出码，0 表示成功，1 表示无命令、未知命令或执行出错 (integer)
local function main(argv)
    if #argv == 0 then
        handlers.help({}, {})
        return 1
    end
    local cmd = argv[1]
    local fn = handlers[cmd]
    if not fn then
        io.stderr:write("unknown command '" .. tostring(cmd) .. "'; try 'cas_cli help'\n")
        return 1
    end
    local pos, opts = split_args(argv, 2)
    local ok, res = pcall(fn, pos, opts)
    if not ok then
        io.stderr:write("Error: " .. tostring(res) .. "\n")
        return 1
    end
    if res ~= nil then
        if type(res) == "table" and res.k then
            out(E.tostring(res))
        else
            out(res)
        end
    end
    return 0
end

cli.main = main
cli.handlers = handlers
-- 嵌入式工具入口按命令名查询用法说明，额外导出命令到用法文本的映射表。
cli.usage_text = usage_text
return cli
