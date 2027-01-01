-- cas.units: 单位换算 (对应参考 src/units/units.cpp)
--
-- 导出函数签名:
--
-- unit_factor(from_unit, to_unit) -> num 节点 (精确有理数)
--     from_unit, to_unit: 单位名字符串或符号节点, 可为复合单位表达式:
--       名字 [^ 带符号整数] ( '*' | '/' 名字 [^...] | '(' 表达式 ')' )*
--     from_unit 表示 1 个该单位, 返回 "1 from_unit 等于多少 to_unit" 的换算因子
--     (= scale(from) / scale(to)); 维度不同抛错 "Domain: unit conversion requires equal dimensions",
--     未注册单位抛错 "UnknownName: unit is not declared", 非法名字/表达式抛错 "InvalidArgument: ..."。
--
-- 内置单位 (与参考 builtin 表一致):
--   1 (无量纲), m, km, cm, mm, kg, g, s, min, h, A, K, mol, cd,
--   N, Pa, J, C, F, H
-- 例: unit_factor("km","m") -> 1000; unit_factor("cm","m") -> 1/100;
--     unit_factor("h","min") -> 60; unit_factor("g","kg") -> 1/1000;
--     unit_factor("km/h","m/s") -> 5/18.

local E = require("cas.expr")
local N = require("cas.numbers")
local R = N.R

local M = {}

------------------------------------------------------------------------------
-- 常量与内置单位
------------------------------------------------------------------------------

-- 内置单位定义: dims 为基本量 {m=长度, kg=质量, s=时间, A=电流, K=温度, mol=物质的量, cd=发光强度}
local PREDEFINED = {
    { "1",  "1",     {} },
    { "m",  "1",     { m = 1 } },
    { "km", "1000",  { m = 1 } },
    { "cm", "0.01",  { m = 1 } },
    { "mm", "0.001", { m = 1 } },
    { "kg", "1",     { kg = 1 } },
    { "g",  "0.001", { kg = 1 } },
    { "s",  "1",     { s = 1 } },
    { "min","60",    { s = 1 } },
    { "h",  "3600",  { s = 1 } },
    { "A",  "1",     { A = 1 } },
    { "K",  "1",     { K = 1 } },
    { "mol","1",     { mol = 1 } },
    { "cd", "1",     { cd = 1 } },
    { "N",  "1",     { m = 1, kg = 1, s = -2 } },
    { "Pa", "1",     { m = -1, kg = 1, s = -2 } },
    { "J",  "1",     { m = 2, kg = 1, s = -2 } },
    { "C",  "1",     { s = 1, A = 1 } },
    { "F",  "1",     { m = -2, kg = -1, s = 4, A = 2 } },
    { "H",  "1",     { m = 2, kg = 1, s = -2, A = -2 } },
}

-- 将 predef 表展开为按名称索引的运行时表，每次复制维度以免共享可变表（无 -> 无）
local BUILTIN = {}
for _, entry in ipairs(PREDEFINED) do
    local dims = {}
    for k, v in pairs(entry[3]) do dims[k] = v end
    BUILTIN[entry[1]] = { dim = dims, scale = R.from_string(entry[2]) }
end

------------------------------------------------------------------------------
-- 维度工具
------------------------------------------------------------------------------

-- 浅复制量纲表（d: table -> table）
local function dim_copy(d)
    local out = {}
    for k, v in pairs(d) do out[k] = v end
    return out
end

-- 合并两个量纲，dividing 为真时对 b 取负指数，并删去指数归零的基本量（a, b: table, dividing: boolean -> table）
local function dim_combine(a, b, dividing)
    local out = dim_copy(a)
    for k, v in pairs(b) do
        local e = (out[k] or 0) + (dividing and -v or v)
        if e == 0 then out[k] = nil else out[k] = e end
    end
    return out
end

-- 对量纲各指数同乘 e，丢弃指数为零的项（d: table, e: integer -> table）
local function dim_pow(d, e)
    local out = {}
    for k, v in pairs(d) do
        local ne = v * e
        if ne ~= 0 then out[k] = ne end
    end
    return out
end

-- 生成量纲的规范字符串键，按键名排序以保证等价量纲得到同一结果（d: table -> string）
local function dim_key(d)
    local keys = {}
    for k in pairs(d) do keys[#keys + 1] = k end
    table.sort(keys)
    local parts = {}
    for i, k in ipairs(keys) do parts[i] = k .. "^" .. tostring(d[k]) end
    return table.concat(parts, ",")
end

-- 按名称查找内置单位并返回其副本，非法或未知名称直接抛错（name: string -> table）
local function resolve(name)
    if type(name) ~= "string" or name == "" then
        error("InvalidArgument: unit name is empty")
    end
    if not name:match("^[%w_]+$") then
        error("InvalidArgument: unit name is invalid: " .. name)
    end
    local b = BUILTIN[name]
    if not b then
        error("UnknownName: unit is not declared: " .. name)
    end
    return { dim = dim_copy(b.dim), scale = b.scale }
end

------------------------------------------------------------------------------
-- 单位表达式解析
------------------------------------------------------------------------------

-- 解析单位表达式，支持名字、整数指数、乘除与括号嵌套
-- @param text 单位表达式文本，如 "km/h"、"m^2/s" (string)
-- @return `{ dim = 量纲表, scale = 精确有理数 }`，表示该表达式相对基本单位的换算比例 (table)
local function parse_unit(text)
    if type(text) ~= "string" then error("InvalidArgument: unit must be a string") end
    local pos = 1
    local n = #text
    local product

    -- 解析单个因子：括号表达式或 `名字[^整数]`（无 -> table）
    local function factor()
        if pos <= n and text:sub(pos, pos) == "(" then
            pos = pos + 1
            local v = product()
            if pos > n or text:sub(pos, pos) ~= ")" then
                error("InvalidArgument: unclosed unit expression")
            end
            pos = pos + 1
            return v
        end
        local rest = text:sub(pos)
        local name = rest:match("^[%w_]+")
        if not name then
            error("InvalidArgument: expected unit name at position " .. tostring(pos))
        end
        pos = pos + #name
        local def = resolve(name)
        -- 单位指数同时作用于量纲与换算比例；负指数由 R.pow 精确求倒数。
        if pos <= n and text:sub(pos, pos) == "^" then
            pos = pos + 1
            local erest = text:sub(pos)
            local expstr = erest:match("^[+-]?%d+")
            if not expstr then
                error("InvalidArgument: expected integer unit exponent")
            end
            pos = pos + #expstr
            local e = math.tointeger(tonumber(expstr))
            if not e then error("InvalidArgument: invalid unit exponent") end
            def = { dim = dim_pow(def.dim, e), scale = R.pow(def.scale, e) }
        end
        return def
    end

    -- 解析由 '*'、'/' 连接的因子链，同级从左到右计算（无 -> table）
    product = function()
        local v = factor()
        while pos <= n do
            local ch = text:sub(pos, pos)
            -- 乘法正向累加比例，除法减去量纲指数并相除比例，保持同一左结合链。
            if ch == "*" then
                pos = pos + 1
                local r = factor()
                v = { dim = dim_combine(v.dim, r.dim, false), scale = R.mul(v.scale, r.scale) }
            elseif ch == "/" then
                pos = pos + 1
                local r = factor()
                v = { dim = dim_combine(v.dim, r.dim, true), scale = R.div(v.scale, r.scale) }
            else
                break
            end
        end
        return v
    end

    local result = product()
    if pos <= n then
        error("InvalidArgument: invalid unit expression at position " .. tostring(pos))
    end
    return result
end

-- 将单位参数统一为字符串，接受字符串或 sym 节点（v: string|node -> string）
local function text_arg(v)
    if type(v) == "string" then return v end
    if type(v) == "table" and v.k == "sym" then return v.name end
    error("InvalidArgument: unit must be a string")
end

------------------------------------------------------------------------------
-- 导出
------------------------------------------------------------------------------

-- 计算从 from_unit 到 to_unit 的换算因子，要求两者量纲相同
-- @param from_unit 源单位名称、复合表达式或 sym 节点 (string|node)
-- @param to_unit 目标单位名称、复合表达式或 sym 节点 (string|node)
-- @return 换算因子，为精确理数 num 节点 (node)
function M.unit_factor(from_unit, to_unit)
    local from = parse_unit(text_arg(from_unit))
    local to = parse_unit(text_arg(to_unit))
    if dim_key(from.dim) ~= dim_key(to.dim) then
        error("Domain: unit conversion requires equal dimensions")
    end
    return E.num(R.div(from.scale, to.scale))
end

return M
