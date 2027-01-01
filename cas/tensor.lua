-- cas.tensor: 张量运算（非退化 shape 用递归嵌套 vector 表示；含零长度轴用显式 shape 表示；也接受 matrix 输入）
--
-- 节点表示约定（本模块所有函数通用）:
--   * 0 阶（标量）: 普通表达式节点（num/float/sym/...）。仅 tensor_shape / reduction 接受 0 阶输入。
--   * 1 阶: vector(e1,...,en)                      （shape = {n}）
--   * 2 阶: vector(vector(...), vector(...))        （shape = {行, 列}）；也接受 matrix(rows,cols,...)
--   * k 阶: 递归嵌套 vector，每层子向量长度相同；元素行优先排列（最后一轴变化最快）。
--   输出统一为张量节点（即使输入是 matrix 或参考实现返回 matrix）。
--   轴编号与下标均为 0 起始（与参考 CLI 一致）。
--   零长度轴（任一 dim == 0，总元素数为 0）: 用显式节点
--       tensor(vector(d1,...,dk))        即 call("tensor", { vector(shape) })
--     表示；这是 parser 中 tensor(shape, e1,...) 构造器在 shape 之积为 0 时的规范形式。
--     所有含零轴的 shape（{0}、{2,0,3}、{0,3} 等）都保留完整 dims，不再折叠；
--     与 0 阶标量（tensor_shape 返回空向量 vector()）和普通空 vector（其 shape 视为 {0}）可区分。
--     tensor_from_flat / reshape / permute / slice / contract / mode_product / elementwise / scale /
--     各类归约等全部函数均接受并输出该表示。E.tostring 输出 `tensor(vector(...))`，可被 E.parse 往返解析。
--   非零 shape 仍完全使用上述嵌套 vector 表示（与旧版本兼容）。维度超出时抛错；
--   标量算术用 E.add/E.sub/E.mul/E.div/E.pow，结果保持精确/化简形式。
--
-- 导出函数（参数/返回均为 AST 节点，另注明者除外）:
--   tensor_from_flat(values, shape)
--       values: 扁平 vector 节点（或 Lua 数组 / 任意张量，将被展平）；shape: vector 节点或 Lua 整数数组（非负）。
--       返回按 shape 重排的嵌套 vector 张量；元素个数必须等于 shape 之积，shape 至少 1 维。
--   tensor_shape(t) -> vector(d1,...,dk) 节点（matrix 输入视为 {rows,cols}；标量返回空向量 vector()）
--   tensor_elements(t) -> 扁平 vector 节点（行优先全部元素）
--   tensor_at(t, indices) -> 单个元素节点；indices: vector 节点或 Lua 整数数组（长度=rank，0 起始）
--   tensor_reshape(t, shape) -> 嵌套 vector 张量（元素总数须一致）
--   tensor_permute(t, axes) -> 张量；axes: 长度=rank 的 0 起始置换，out[i_0..] 的第 k 轴 = 输入第 axes[k] 轴
--   tensor_slice(t, begin_vec, end_vec) -> 张量；每轴半开区间 [begin, end)，要求 0<=begin<=end<=dim
--   tensor_contract(a, b, left_axes, right_axes) -> 张量
--       left_axes/right_axes: 等长 0 起始轴列表（vector 节点或 Lua 数组），逐对缩并（对应维必须相等）。
--       结果形状 = (a 未缩并轴, 依原序) ++ (b 未缩并轴, 依原序)。若缩并后无自由轴，按参考实现返回 shape {1}
--       的单元素 vector。两轴列表为空时即外积/直积（a 形状 ++ b 形状）。
--   tensor_mode_product(t, matrix, axis) -> 张量
--       matrix: matrix 节点或 2 阶嵌套 vector（r x c，c 必须等于 t 的 shape[axis]）；
--       out[..., row, ...] = sum_j matrix[row,j] * t[..., j, ...]；结果的第 axis 维变为 r。
--   tensor_elementwise(a, b, op) -> 张量 或 标量
--       op: "add"|"subtract"|"multiply"|"divide"|"power"（另接受同义: plus/+、sub/-、mul/*、div//、pow/^）。
--       任一操作数为标量节点时对该标量广播；两张量按 NumPy 规则右对齐广播（维相等或其中一方为 1）。
--   tensor_scale(t, scalar) -> 张量（各元素乘以标量）
--   tensor_sum_axis(t, axes, keepdims) -> 张量 或 标量
--       axes: nil=全部轴；整数单轴；vector 节点或 Lua 数组的轴列表；也可能是选项表 {axis=,axes=,keepdims=}。
--       keepdims 默认 false。缩并全部轴且 keepdims=false 时返回标量节点；否则返回嵌套 vector 张量
--       （keepdims=true 时被约轴保留为长度 1）。空轴列表返回原张量。
--   tensor_norm(t, opts?)    -> 标量 或 张量；Frobenius 范数 sqrt(sum x^2)，按约轴取每根纤维的 2-范数
--   tensor_sum(t, opts?)     -> 标量 或 张量；求和
--   tensor_minimum(t, opts?) -> 标量 或 张量；逐纤维最小；符号不可比较时返回 min(...) 未求值 call
--   tensor_maximum(t, opts?) -> 标量 或 张量；逐纤维最大；同上返回 max(...)
--       opts: nil | 整数单轴 | 轴列表(vector/Lua 数组) | 选项表 {axis=, axes=, keepdims=}（与 CLI --axis/--axes/--keepdims 对应）。
--       opts 为 nil 表示约去全部轴（结果为标量；若 opts.keepdims=true 则为全 1 形状张量）。
--       空纤维: sum/norm 给 0；min/max 无定义抛错（与参考一致）。
--
-- 错误通过 error("cas.tensor: ...") 抛出。

local E = require("cas.expr")
local N = require("cas.numbers")
local R = N.R

------------------------------------------------------------------------------
-- 常量与基础工具
------------------------------------------------------------------------------

local T = {}

-- 抛出带模块前缀的错误（msg: string -> 不返回）
local function fail(msg) error("cas.tensor: " .. msg, 2) end

-- 判断值是否为带字符串种类标记的表达式节点（x: any -> boolean）
local function is_node(x) return type(x) == "table" and type(x.k) == "string" end

-- 判断是否为显式 tensor(shape, ...) 调用节点（x: any -> boolean）
-- 零轴张量的规范形式正是 call("tensor", { vector(shape) })。
local function is_tensor_call(x)
  return type(x) == "table" and x.k == "call" and x.name == "tensor"
end

-- 判断是否为张量节点，即 vector、matrix 或显式 tensor 调用（x: any -> boolean）
local function is_compound(x)
  return type(x) == "table" and (x.k == "vector" or x.k == "matrix" or is_tensor_call(x))
end

-- 将标量输入归一化为表达式节点，并拒绝张量节点
-- @param x 标量节点、Lua number 或表达式字符串 (any)
-- @param who 调用方名称，用于拼装错误信息 (string)
-- @return 标量表达式节点 (node)
local function coerce_scalar(x, who)
  if is_node(x) then
    if is_compound(x) then
      local kind = is_tensor_call(x) and "tensor" or x.k
      fail(who .. ": expected a scalar, got " .. kind)
    end
    return x
  end
  if type(x) == "number" then return E.num(x) end
  if type(x) == "string" then return E.parse(x) end
  fail(who .. ": expected a scalar expression")
end

-- 将 Lua number 或整数 num 节点解析为 Lua 整数
-- @param x 待转换值 (number|node)
-- @param what 参数名，用于错误信息 (string)
-- @return 整数值 (integer)
local function as_int(x, what)
  if type(x) == "number" then
    local v = math.tointeger(x)
    if v == nil then fail(what .. " must be an integer, got " .. tostring(x)) end
    return v
  end
  if type(x) == "table" and x.k == "num" and R.is_int(x.r) then
    local v = N.I.to_int(R.num(x.r))
    if v == nil then fail(what .. " is out of range") end
    return v
  end
  fail(what .. " must be an integer (Lua number or integer num node)")
end

-- 将单值、vector 节点或 Lua 数组统一解析为整数数组
-- @param v 整数、num 节点、vector 节点或 Lua 数组 (any)
-- @param what 参数名，用于错误信息 (string)
-- @param allow_single 是否允许单值输入；当前分支均接受单值，保留参数以兼容调用约定 (boolean)
-- @return 0 起始语义由调用方解释的整数数组 (integer[])
local function int_list(v, what, allow_single)
  if type(v) == "number" then
    if not allow_single then
      -- 仍容忍单值: 用于 axes/indices 等单元素情形
    end
    return { as_int(v, what) }
  end
  if type(v) == "table" and v.k == "vector" then
    local out = {}
    for i = 1, #v.items do out[i] = as_int(v.items[i], what) end
    return out
  end
  if type(v) == "table" and v.k == "num" then
    return { as_int(v, what) }
  end
  if type(v) == "table" and v.k == nil then
    local out = {}
    for i = 1, #v do out[i] = as_int(v[i], what) end
    return out
  end
  fail(what .. ": expected an integer vector or array")
end

-- 逐项解析 Lua 数组为整数数组（t -> integer[]）
local function int_table(t, what)
  local out = {}
  for i = 1, #t do out[i] = as_int(t[i], what) end
  return out
end

-- 解析并校验张量形状，至少一维且各维非负（shape -> integer[]）
local function parse_shape(shape)
  local dims = int_list(shape, "shape", true)
  if #dims == 0 then fail("tensor shape requires at least one dimension") end
  for i = 1, #dims do
    if dims[i] < 0 then fail("tensor dimensions must be nonnegative") end
  end
  return dims
end

-- 计算各维乘积；遇到零维立即返回 0，避免做无谓乘法（dims -> integer）
local function dims_product(dims)
  local p = 1
  for i = 1, #dims do
    if dims[i] == 0 then return 0 end
    p = p * dims[i]
  end
  return p
end

------------------------------------------------------------------------------
-- 解析与构造
------------------------------------------------------------------------------

-- 把张量节点解析为统一的 `{ dims, flat }` 内部表示
-- @param x 张量节点，可为嵌套 vector、matrix 或 tensor(shape, ...) (node)
-- @param who 调用方名称，用于错误信息 (string|nil)
-- @return `{ dims = integer[], flat = node[] }`，flat 按行优先展平 (table)
local function parse_tensor(x, who)
  if type(x) ~= "table" or type(x.k) ~= "string" then
    fail((who or "tensor") .. ": expected a tensor node (nested vector or matrix)")
  end
  if x.k == "matrix" then
    local r, c, items = x.rows, x.cols, x.items
    if type(r) ~= "number" or type(c) ~= "number" or r < 0 or c < 0 then
      fail((who or "tensor") .. ": invalid matrix dimensions")
    end
    if type(items) ~= "table" or #items ~= r * c then
      fail((who or "tensor") .. ": matrix entry count does not match dimensions")
    end
    local flat = {}
    for i = 1, #items do flat[i] = items[i] end
    return { dims = { r, c }, flat = flat }
  end
  if x.k ~= "vector" and not is_tensor_call(x) then
    fail((who or "tensor") .. ": expected a tensor (nested vector or matrix), got " .. tostring(x.k))
  end
  if is_tensor_call(x) then
    -- 显式形式: tensor(shape, e1, e2, ...)
    local args = x.args
    if type(args) ~= "table" or #args < 1 then
      fail((who or "tensor") .. ": tensor(shape,...) requires a shape argument")
    end
    local dims = parse_shape(args[1])
    local flat = {}
    for i = 2, #args do
      local it = args[i]
      if is_compound(it) then
        fail((who or "tensor") .. ": tensor elements must be scalars")
      end
      flat[#flat + 1] = it
    end
    local expected = dims_product(dims)
    if #flat ~= expected then
      fail((who or "tensor") .. ": tensor element count " .. #flat .. " does not match shape product " .. expected)
    end
    return { dims = dims, flat = flat }
  end
  -- 递归解析嵌套 vector，返回形状与行优先展平的元素列表（v: node -> integer[], node[]）
  local function parse(v)
    local items = v.items
    local n = #items
    if n == 0 then return { 0 }, {} end
    local has_compound, has_scalar = false, false
    for i = 1, n do
      local it = items[i]
      if it.k == "vector" or it.k == "matrix" then has_compound = true else has_scalar = true end
    end
    -- 同一层混用标量与子张量会造成不规则形状，直接拒绝。
    if has_compound and has_scalar then
      fail((who or "tensor") .. ": ragged nested vector (mixed scalars and sub-tensors)")
    end
    if has_scalar then
      local flat = {}
      for i = 1, n do flat[i] = items[i] end
      return { n }, flat
    end
    local subdims, flat = nil, {}
    for i = 1, n do
      local d, f = parse(items[i])
      if subdims == nil then
        subdims = d
      else
        if #d ~= #subdims then fail((who or "tensor") .. ": ragged tensor (sub-vectors have different rank)") end
        for j = 1, #d do
          if d[j] ~= subdims[j] then
            fail((who or "tensor") .. ": ragged tensor (sub-vectors have different shapes)")
          end
        end
      end
      for k = 1, #f do flat[#flat + 1] = f[k] end
    end
    local dims = { n }
    for j = 1, #subdims do dims[#dims + 1] = subdims[j] end
    return dims, flat
  end
  local dims, flat = parse(x)
  return { dims = dims, flat = flat }
end

-- 由维度与行优先元素列表构造规范张量节点
-- @param dims 形状，至少一维且各维非负 (integer[])
-- @param flat 行优先元素列表，长度须等于形状乘积 (node[])
-- @return 非零形状为嵌套 vector，含零轴时为显式 tensor(vector(dims)) (node)
local function from_flat(dims, flat)
  -- 零元素形状无法由嵌套 vector 表达完整维度，改用显式 tensor 节点保留 shape。
  if dims_product(dims) == 0 then
    if #flat ~= 0 then
      fail("internal: non-empty element data for zero-size tensor shape")
    end
    local shape_items = {}
    for i = 1, #dims do shape_items[i] = E.num(dims[i]) end
    return E.call("tensor", E.vector(shape_items))
  end
  -- 逐层构造 vector，并返回下一个尚未消费的 flat 下标（level, pos -> node, integer）
  local function build(level, pos)
    local n = dims[level]
    local items = {}
    if level == #dims then
      for i = 1, n do
        items[i] = flat[pos]
        pos = pos + 1
      end
      return E.vector(items), pos
    end
    for i = 1, n do
      local child
      child, pos = build(level + 1, pos)
      items[i] = child
    end
    return E.vector(items), pos
  end
  local node = build(1, 1)
  return node
end

-- 将行优先线性下标解码为 0 起始多维坐标（idx, dims -> integer[]）
local function decode(idx, dims)
  local out = {}
  -- 从最后一轴反向取余，保证最后一轴变化最快。
  for i = #dims, 1, -1 do
    out[i] = idx % dims[i]
    idx = idx // dims[i]
  end
  return out
end

-- 将 0 起始多维坐标编码为行优先线性下标（multi, dims -> integer）
local function encode(multi, dims)
  local off = 0
  for i = 1, #dims do off = off * dims[i] + multi[i] end
  return off
end

------------------------------------------------------------------------------
-- 结构与访问
------------------------------------------------------------------------------

-- 由扁平元素列表与形状构造张量
-- @param values 扁平 vector、张量节点或 Lua 数组 (node|table)
-- @param shape 目标形状，vector 节点、Lua 整数数组或单值 (node|integer[])
-- @return 对应形状的张量节点 (node)
function T.tensor_from_flat(values, shape)
  local dims = parse_shape(shape)
  local flat
  if is_compound(values) then
    flat = parse_tensor(values, "tensor_from_flat values").flat
  elseif type(values) == "table" and values.k == nil then
    flat = {}
    for i = 1, #values do flat[i] = coerce_scalar(values[i], "tensor_from_flat values") end
  else
    fail("tensor_from_flat: values must be a flat vector or array")
  end
  if #flat ~= dims_product(dims) then
    fail("tensor_from_flat: element count " .. #flat .. " does not match shape product " .. dims_product(dims))
  end
  return from_flat(dims, flat)
end

-- 查询张量形状；matrix 视为 `{rows, cols}`，标量返回空向量
-- @param t 张量、matrix 或标量节点 (node)
-- @return 形状向量节点 (node)
function T.tensor_shape(t)
  if type(t) ~= "table" or type(t.k) ~= "string" then fail("tensor_shape: expected a tensor") end
  if not is_compound(t) then
    -- 标量: 空形状
    local out = {}
    return E.vector(out)
  end
  local Tt = parse_tensor(t, "tensor_shape")
  local out = {}
  for i = 1, #Tt.dims do out[i] = E.num(Tt.dims[i]) end
  return E.vector(out)
end

-- 按行优先顺序取出张量的全部元素
-- @param t 张量或 matrix 节点 (node)
-- @return 扁平元素向量节点 (node)
function T.tensor_elements(t)
  local Tt = parse_tensor(t, "tensor_elements")
  local out = {}
  for i = 1, #Tt.flat do out[i] = Tt.flat[i] end
  return E.vector(out)
end

-- 按 0 起始多维下标读取张量中的单个元素
-- @param t 张量或 matrix 节点 (node)
-- @param indices 长度等于 rank 的 0 起始下标，vector 节点或 Lua 数组 (node|integer[])
-- @return 对应位置的元素节点 (node)
function T.tensor_at(t, indices)
  local Tt = parse_tensor(t, "tensor_at")
  local idx = int_list(indices, "indices", true)
  if #idx ~= #Tt.dims then
    fail("tensor_at: tensor index rank mismatch (got " .. #idx .. ", expected " .. #Tt.dims .. ")")
  end
  local multi = {}
  for i = 1, #idx do
    if idx[i] < 0 or idx[i] >= Tt.dims[i] then fail("tensor_at: tensor index out of range") end
    multi[i] = idx[i]
  end
  return Tt.flat[encode(multi, Tt.dims) + 1]
end

-- 在元素总数不变的前提下重排张量形状
-- @param t 张量节点 (node)
-- @param shape 新形状，至少一维 (node|integer[])
-- @return 重排后的张量节点 (node)
function T.tensor_reshape(t, shape)
  local Tt = parse_tensor(t, "tensor_reshape")
  local dims = parse_shape(shape)
  if dims_product(dims) ~= #Tt.flat then
    fail("tensor_reshape: tensor reshape size mismatch (" .. #Tt.flat .. " vs " .. dims_product(dims) .. ")")
  end
  return from_flat(dims, Tt.flat)
end

-- 按给定轴置换重排张量，输出第 k 轴来自输入第 axes[k] 轴
-- @param t 张量节点 (node)
-- @param axes 长度等于 rank 的 0 起始轴置换 (node|integer[])
-- @return 置换后的张量节点 (node)
function T.tensor_permute(t, axes)
  local Tt = parse_tensor(t, "tensor_permute")
  local dims = Tt.dims
  local rank = #dims
  local ax = int_list(axes, "tensor_permute axes")
  if #ax ~= rank then fail("tensor_permute: tensor permutation rank mismatch") end
  local seen, out_dims = {}, {}
  for k = 1, rank do
    if ax[k] < 0 or ax[k] >= rank or seen[ax[k]] then
      fail("tensor_permute: invalid tensor permutation")
    end
    seen[ax[k]] = true
    out_dims[k] = dims[ax[k] + 1]
  end
  local total = dims_product(out_dims)
  local out = {}
  -- 输出坐标中第 k 轴分量回填到输入第 axes[k] 轴，再按输入布局取元素。
  for lin = 0, total - 1 do
    local om = decode(lin, out_dims)
    local im = {}
    for k = 1, rank do im[ax[k] + 1] = om[k] end
    out[lin + 1] = Tt.flat[encode(im, dims) + 1]
  end
  return from_flat(out_dims, out)
end

-- 对每轴取半开区间 `[begin, end)` 的切片
-- @param t 张量节点 (node)
-- @param begin_vec 各轴起始下标，vector 节点或 Lua 数组 (node|integer[])
-- @param end_vec 各轴结束下标（不含），vector 节点或 Lua 数组 (node|integer[])
-- @return 切片后的张量节点 (node)
function T.tensor_slice(t, begin_vec, end_vec)
  local Tt = parse_tensor(t, "tensor_slice")
  local dims = Tt.dims
  local rank = #dims
  local b = int_list(begin_vec, "tensor_slice begin")
  local e = int_list(end_vec, "tensor_slice end")
  if #b ~= rank or #e ~= rank then fail("tensor_slice: tensor slice rank mismatch") end
  local out_dims = {}
  for i = 1, rank do
    if b[i] < 0 or e[i] > dims[i] or b[i] > e[i] then fail("tensor_slice: invalid tensor slice range") end
    out_dims[i] = e[i] - b[i]
  end
  local total = dims_product(out_dims)
  local out = {}
  -- 输出相对坐标整体平移 begin 后，即得到输入中的绝对坐标。
  for lin = 0, total - 1 do
    local om = decode(lin, out_dims)
    local im = {}
    for i = 1, rank do im[i] = om[i] + b[i] end
    out[lin + 1] = Tt.flat[encode(im, dims) + 1]
  end
  return from_flat(out_dims, out)
end

-- 对两张量的指定轴逐对缩并；轴列表为空时退化为外积
-- @param a 左张量节点 (node)
-- @param b 右张量节点 (node)
-- @param left_axes a 的待缩并轴，0 起始且不重复 (node|integer[])
-- @param right_axes b 的待缩并轴，与 left_axes 等长 (node|integer[])
-- @return 缩并结果张量；无自由轴时返回形状 `{1}` 的单元素张量 (node)
function T.tensor_contract(a, b, left_axes, right_axes)
  local A = parse_tensor(a, "tensor_contract left")
  local B = parse_tensor(b, "tensor_contract right")
  local la = int_list(left_axes, "tensor_contract left-axes")
  local ra = int_list(right_axes, "tensor_contract right-axes")
  if #la ~= #ra then fail("tensor_contract: contraction axis count mismatch") end
  local rankA, rankB = #A.dims, #B.dims
  local usedA, usedB = {}, {}
  local contracted = {}
  for i = 1, #la do
    local x, y = la[i], ra[i]
    if x < 0 or x >= rankA or y < 0 or y >= rankB or usedA[x] or usedB[y]
      or A.dims[x + 1] ~= B.dims[y + 1] then
      fail("tensor_contract: invalid tensor contraction axes")
    end
    usedA[x], usedB[y] = true, true
    contracted[i] = A.dims[x + 1]
  end
  local freeA, freeB, out_dims = {}, {}, {}
  for i = 0, rankA - 1 do
    if not usedA[i] then freeA[#freeA + 1] = i; out_dims[#out_dims + 1] = A.dims[i + 1] end
  end
  for i = 0, rankB - 1 do
    if not usedB[i] then freeB[#freeB + 1] = i; out_dims[#out_dims + 1] = B.dims[i + 1] end
  end
  if #out_dims == 0 then out_dims = { 1 } end
  local size = dims_product(out_dims)
  local terms = dims_product(contracted)  -- 空列表 -> 1
  local out = {}
  for lin = 0, size - 1 do
    local om = decode(lin, out_dims)
    local ai, bi = {}, {}
    -- 输出坐标前半段对应 a 的自由轴，后半段对应 b 的自由轴。
    for t = 1, #freeA do ai[freeA[t] + 1] = om[t] end
    for t = 1, #freeB do bi[freeB[t] + 1] = om[#freeA + t] end
    local acc = E.num(0)
    for c = 0, terms - 1 do
      local cm = decode(c, contracted)
      -- 同一组缩并坐标同时写入 a、b 的对应轴，保证逐项配对。
      for t = 1, #la do
        ai[la[t] + 1] = cm[t]
        bi[ra[t] + 1] = cm[t]
      end
      local av = A.flat[encode(ai, A.dims) + 1]
      local bv = B.flat[encode(bi, B.dims) + 1]
      acc = E.add(acc, E.mul(av, bv))
    end
    out[lin + 1] = acc
  end
  return from_flat(out_dims, out)
end

-- 沿指定轴做张量与矩阵的模态积，结果该轴长度变为矩阵行数
-- @param t 张量节点 (node)
-- @param matrix r x c 的 matrix 或二阶张量，要求 c 等于 t 的第 axis 维 (node)
-- @param axis 0 起始的待乘积轴 (integer|node)
-- @return 模态积结果张量 (node)
function T.tensor_mode_product(t, matrix, axis)
  local Tt = parse_tensor(t, "tensor_mode_product")
  local M = parse_tensor(matrix, "tensor_mode_product matrix")
  if #M.dims ~= 2 then fail("tensor_mode_product: right operand must be a matrix (rank 2)") end
  local dims = Tt.dims
  local rank = #dims
  local ax = as_int(axis, "tensor_mode_product axis")
  if ax < 0 or ax >= rank then fail("tensor_mode_product: tensor mode axis out of range") end
  local cols = M.dims[2]
  if cols ~= dims[ax + 1] then fail("tensor_mode_product: incompatible tensor mode product") end
  local rows = M.dims[1]
  local out_dims = {}
  for i = 1, rank do out_dims[i] = dims[i] end
  out_dims[ax + 1] = rows
  local size = dims_product(out_dims)
  local out = {}
  for lin = 0, size - 1 do
    local om = decode(lin, out_dims)
    local r = om[ax + 1]
    local acc = E.num(0)
    -- 复用 om 暂存缩并下标 j，算完当前输出坐标后恢复第 axis 轴的 row 坐标。
    for j = 0, cols - 1 do
      om[ax + 1] = j
      local tv = Tt.flat[encode(om, dims) + 1]
      local mv = M.flat[r * cols + j + 1]
      acc = E.add(acc, E.mul(mv, tv))
    end
    om[ax + 1] = r
    out[lin + 1] = acc
  end
  return from_flat(out_dims, out)
end

------------------------------------------------------------------------------
-- 逐元素与缩放
------------------------------------------------------------------------------

-- 支持的逐元素运算名及同义写法到核心运算的映射
local ELEMENTWISE = {
  add = E.add, plus = E.add, ["+"] = E.add,
  subtract = E.sub, sub = E.sub, minus = E.sub, ["-"] = E.sub,
  multiply = E.mul, mul = E.mul, ["*"] = E.mul,
  divide = E.div, div = E.div, ["/"] = E.div,
  power = E.pow, pow = E.pow, ["^"] = E.pow,
}

-- 逐元素施加二元运算；标量广播，两张量按 NumPy 规则右对齐广播
-- @param a 左操作数，标量或张量节点 (node)
-- @param b 右操作数，标量或张量节点 (node)
-- @param op 运算名或同义符号，如 "add"、"+"、"multiply"、"*" (string|node)
-- @return 同形状张量节点；两侧均为标量时返回标量节点 (node)
function T.tensor_elementwise(a, b, op)
  local name = type(op) == "string" and op or (type(op) == "table" and op.k == "sym" and op.name or nil)
  local fn = name and ELEMENTWISE[name]
  if not fn then fail("tensor_elementwise: unknown operation '" .. tostring(op) .. "'") end
  local sa, sb = not is_compound(a), not is_compound(b)
  if sa and sb then
    return fn(coerce_scalar(a, "tensor_elementwise"), coerce_scalar(b, "tensor_elementwise"))
  end
  -- 除法前显式拦截零分母，避免核心化简把除以零静默处理（x, y -> x, y 或抛错）
  local function divide_ok(x, y)
    if name == "divide" or name == "div" or name == "/" then
      if (y.k == "num" and R.is_zero(y.r)) or (y.k == "float" and y.v == 0) then
        fail("tensor_elementwise: division by zero")
      end
    end
    return x, y
  end
  if sa then
    local A = coerce_scalar(a, "tensor_elementwise")
    local B = parse_tensor(b, "tensor_elementwise")
    local out = {}
    for i = 1, #B.flat do
      local x, y = divide_ok(A, B.flat[i])
      out[i] = fn(x, y)
    end
    return from_flat(B.dims, out)
  end
  if sb then
    local A = parse_tensor(a, "tensor_elementwise")
    local B = coerce_scalar(b, "tensor_elementwise")
    local out = {}
    for i = 1, #A.flat do
      local x, y = divide_ok(A.flat[i], B)
      out[i] = fn(x, y)
    end
    return from_flat(A.dims, out)
  end
  local A = parse_tensor(a, "tensor_elementwise")
  local B = parse_tensor(b, "tensor_elementwise")
  local ra, rb = #A.dims, #B.dims
  local r = math.max(ra, rb)
  local out_dims = {}
  -- 右对齐广播：高维侧不足的轴补 1，其维与另一侧相等或为 1 时取非 1的一方。
  for k = 1, r do
    local da = k <= r - ra and 1 or A.dims[k - (r - ra)]
    local db = k <= r - rb and 1 or B.dims[k - (r - rb)]
    if da == db then
      out_dims[k] = da
    elseif da == 1 then
      out_dims[k] = db
    elseif db == 1 then
      out_dims[k] = da
    else
      fail("tensor_elementwise: tensor elementwise shape mismatch")
    end
  end
  local size = dims_product(out_dims)
  local out = {}
  for lin = 0, size - 1 do
    local om = decode(lin, out_dims)
    local aoff, boff = 0, 0
    -- 广播轴长度为 1 时固定取 0 号元素，从而把输出坐标映射回各操作数偏移。
    for t = 1, ra do
      local c = om[r - ra + t]
      aoff = aoff * A.dims[t] + (A.dims[t] == 1 and 0 or c)
    end
    for t = 1, rb do
      local c = om[r - rb + t]
      boff = boff * B.dims[t] + (B.dims[t] == 1 and 0 or c)
    end
    local x, y = divide_ok(A.flat[aoff + 1], B.flat[boff + 1])
    out[lin + 1] = fn(x, y)
  end
  return from_flat(out_dims, out)
end

-- 将张量每个元素乘以同一标量
-- @param t 张量节点 (node)
-- @param scalar 标量节点、Lua number 或表达式字符串 (any)
-- @return 缩放后的张量节点 (node)
function T.tensor_scale(t, scalar)
  if is_compound(scalar) then fail("tensor_scale: scale factor must be a scalar") end
  local c = coerce_scalar(scalar, "tensor_scale")
  local Tt = parse_tensor(t, "tensor_scale")
  local out = {}
  for i = 1, #Tt.flat do out[i] = E.mul(Tt.flat[i], c) end
  return from_flat(Tt.dims, out)
end

------------------------------------------------------------------------------
-- 归约
------------------------------------------------------------------------------

-- 解析归约选项，统一处理单轴、轴列表与选项表三种形式
-- @param opts nil、整数单轴、num/vector 节点、轴数组或 `{axis=, axes=, keepdims=}` 表 (any)
-- @param what 调用方名称，用于错误信息 (string)
-- @return 轴列表（nil 表示全部轴），以及是否保留被约轴 (integer[]|nil, boolean)
local function parse_reduce_opts(opts, what)
  if opts == nil then return nil, false end
  if type(opts) == "number" then return { as_int(opts, what .. " axis") }, false end
  if type(opts) == "table" and opts.k == "vector" then return int_list(opts, what .. " axes"), false end
  if type(opts) == "table" and opts.k == "num" then return { as_int(opts, what .. " axis") }, false end
  if type(opts) == "table" and opts.k == nil then
    local axes
    if opts.axis ~= nil then
      axes = { as_int(opts.axis, what .. " axis") }
      if opts.axes ~= nil then fail(what .. ": specify either axis or axes, not both") end
    elseif opts.axes ~= nil then
      axes = int_list(opts.axes, what .. " axes")
    elseif opts[1] ~= nil then
      axes = int_list(opts, what .. " axes")
    else
      axes = nil
    end
    local kd = opts.keepdims
    if kd == nil then kd = false end
    if kd ~= true and kd ~= false then
      if kd == "true" then kd = true elseif kd == "false" then kd = false
      else fail(what .. ": keepdims requires true or false") end
    end
    return axes, kd
  end
  fail(what .. ": invalid reduction options")
end

-- 归约核心：按轴集合逐根纤维执行 sum/norm/min/max
-- @param tnode 张量节点；标量视为 0 阶张量 (node)
-- @param operation 归约种类，"sum"|"norm"|"minimum"|"maximum" (string)
-- @param axes 0 起始待约轴列表；nil 表示约去全部轴 (integer[]|nil)
-- @param keepdims 是否把被约轴保留为长度 1 (boolean)
-- @param what 调用方名称，用于错误信息 (string)
-- @return 约去全部轴且不保留维度时为标量节点，否则为张量节点 (node)
local function reduce_core(tnode, operation, axes, keepdims, what)
  local Tt
  if type(tnode) == "table" and type(tnode.k) == "string" and not is_compound(tnode) then
    -- 标量作为 0 阶张量
    if axes ~= nil and #axes > 0 then fail(what .. ": reduction axis out of range for scalar") end
    return tnode
  end
  Tt = parse_tensor(tnode, what)
  local dims, flat = Tt.dims, Tt.flat
  local rank = #dims
  local reduced = {}
  local red_axes, red_dims = {}, {}
  if axes == nil then
    for i = 1, rank do reduced[i] = true; red_axes[#red_axes + 1] = i; red_dims[#red_dims + 1] = dims[i] end
  else
    for i = 1, #axes do
      local a = axes[i] + 1
      if a < 1 or a > rank then fail(what .. ": tensor reduction axis out of range") end
      if reduced[a] then fail(what .. ": duplicate tensor reduction axis") end
      reduced[a] = true
      red_axes[#red_axes + 1] = a
      red_dims[#red_dims + 1] = dims[a]
    end
  end
  if #red_axes == 0 then
    local copy = {}
    for i = 1, #flat do copy[i] = flat[i] end
    return from_flat(dims, copy)
  end
  -- 预计算每轴 stride，之后由基准偏移加各被约轴坐标乘 stride 定位纤维元素。
  local stride = {}
  local s = 1
  for i = rank, 1, -1 do stride[i] = s; s = s * dims[i] end
  local terms = dims_product(red_dims)
  -- 计算以 base_off 为首元素的一根纤维的归约值（base_off: integer -> node）
  local function reduce_fiber(base_off)
    if operation == "sum" then
      local acc = E.num(0)
      for c = 0, terms - 1 do
        local off = base_off
        if terms > 1 then
          local cm = decode(c, red_dims)
          for t = 1, #red_axes do off = off + cm[t] * stride[red_axes[t]] end
        end
        acc = E.add(acc, flat[off + 1])
      end
      return acc
    elseif operation == "norm" then
      local acc = E.num(0)
      for c = 0, terms - 1 do
        local off = base_off
        if terms > 1 then
          local cm = decode(c, red_dims)
          for t = 1, #red_axes do off = off + cm[t] * stride[red_axes[t]] end
        end
        local x = flat[off + 1]
        acc = E.add(acc, E.mul(x, x))
      end
      return E.sqrt(acc)
    elseif operation == "minimum" or operation == "maximum" then
      if terms == 0 then fail(what .. ": empty tensor has no extremum") end
      local vals = {}
      for c = 0, terms - 1 do
        local off = base_off
        if terms > 1 then
          local cm = decode(c, red_dims)
          for t = 1, #red_axes do off = off + cm[t] * stride[red_axes[t]] end
        end
        vals[c + 1] = flat[off + 1]
      end
      return E.call(operation == "minimum" and "min" or "max", vals)
    end
    fail(what .. ": invalid tensor reduction")
  end
  if #red_axes == rank then
    local value = reduce_fiber(0)
    if not keepdims then return value end
    local ones = {}
    for i = 1, rank do ones[i] = 1 end
    return from_flat(ones, { value })
  end
  local out_dims, out_keep = {}, {}
  -- 预计算输出形状：保留维度时被约轴写成 1，否则只保留未约轴。
  local nonred_dims = {}
  for i = 1, rank do
    if reduced[i] then
      if keepdims then out_dims[#out_dims + 1] = 1 end
      out_keep[i] = 0
    else
      out_dims[#out_dims + 1] = dims[i]
    end
  end
  local out_rank = #out_dims
  local size = dims_product(out_dims)
  local out = {}
  for lin = 0, size - 1 do
    local om = decode(lin, out_dims)
    local base = 0
    local oi = 0
    for i = 1, rank do
      if not reduced[i] then
        oi = oi + 1
        -- keepdims 时 out_dims 与输入轴一一对应；否则输出只含未约轴
        local coord = keepdims and om[i] or om[oi]
        base = base + coord * stride[i]
      end
    end
    out[lin + 1] = reduce_fiber(base)
  end
  return from_flat(out_dims, out)
end

-- 沿一个或多个轴求和，兼容 `(t, axes, keepdims)` 与选项表两种调用方式
-- @param t 张量或标量节点 (node)
-- @param axes 轴列表、单轴、选项表；nil/false 表示全部轴 (any)
-- @param keepdims 是否保留被约轴；nil 时采用选项表中的值 (boolean|nil)
-- @return 求和结果，全约且不保留维度时为标量节点 (node)
function T.tensor_sum_axis(t, axes, keepdims)
  local ax, kd = nil, keepdims
  if type(axes) == "table" and axes.k == nil and (axes.axis ~= nil or axes.axes ~= nil or axes.keepdims ~= nil or axes[1] == nil) then
    local kd0
    ax, kd0 = parse_reduce_opts(axes, "tensor_sum_axis")
    if keepdims == nil then kd = kd0 end
  elseif axes == nil or axes == false then
    ax = nil
  else
    ax = int_list(axes, "tensor_sum_axis axes")
  end
  if kd == nil then kd = false end
  if kd ~= true and kd ~= false then fail("tensor_sum_axis: keepdims requires true or false") end
  return reduce_core(t, "sum", ax, kd, "tensor_sum_axis")
end

-- 归约函数的统一入口，解析选项后委托 reduce_core
-- @param t 张量或标量节点 (node)
-- @param operation 归约种类 (string)
-- @param opts 归约选项，形式同 parse_reduce_opts (any)
-- @param what 调用方名称，用于错误信息 (string)
-- @return 归约结果节点 (node)
local function reduce_unary(t, operation, opts, what)
  local ax, kd = parse_reduce_opts(opts, what)
  return reduce_core(t, operation, ax, kd, what)
end

-- 按轴计算 Frobenius 范数 sqrt(sum x^2)
-- @param t 张量或标量节点 (node)
-- @param opts 归约选项，nil 表示全部轴 (any)
-- @return 范数结果，标量或张量节点 (node)
function T.tensor_norm(t, opts) return reduce_unary(t, "norm", opts, "tensor_norm") end

-- 按轴求和
-- @param t 张量或标量节点 (node)
-- @param opts 归约选项，nil 表示全部轴 (any)
-- @return 求和结果，标量或张量节点 (node)
function T.tensor_sum(t, opts) return reduce_unary(t, "sum", opts, "tensor_sum") end

-- 按轴逐纤维取最小值；符号不可比较时保留为 min(...) 调用
-- @param t 张量或标量节点 (node)
-- @param opts 归约选项，nil 表示全部轴 (any)
-- @return 最小值结果，标量或张量节点 (node)
function T.tensor_minimum(t, opts) return reduce_unary(t, "minimum", opts, "tensor_minimum") end

-- 按轴逐纤维取最大值；符号不可比较时保留为 max(...) 调用
-- @param t 张量或标量节点 (node)
-- @param opts 归约选项，nil 表示全部轴 (any)
-- @return 最大值结果，标量或张量节点 (node)
function T.tensor_maximum(t, opts) return reduce_unary(t, "maximum", opts, "tensor_maximum") end

return T
