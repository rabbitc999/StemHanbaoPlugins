-- cas.linalg_hp: 数值线性代数 (基于 cas.float 的 double 浮点封装)
--
-- 定位: 与 lua/cas/sparse.lua / matrix.lua 的数值分解使用同一 Lua double (约 15-17 位有效数字);
--   本模块以 FLOAT (cas.float) 封装标量并提供 QR/SVD/特征值/LU/求解的节点化接口。
--   opts.precision 保留为有效位数选项 (整数 1..17, 默认 15), 仅影响显示/容差, 不提供更高精度。
--
-- 节点表示约定 (输出的 AST 节点):
--   * 十进制标量: call("decimal", { sym("<十进制串>") })
--       例: call("decimal", sym("0.333333..."))。E.tostring 输出为 decimal(0.333...)。
--       这是普通 call 节点, 不引入新节点类型 (未修改 node.lua / format.lua);
--       float.from(node) 可从 num / float / decimal 节点还原数值。
--     E.format 打印为 decimal(<十进制串>); 如需纯数值可读取 sym 的名字 (FLOAT.tostring / FLOAT.to_number)。
--   * 矩阵: matrix(rows, cols, items) 节点 (行优先, items 为 decimal/complex 节点)。
--   * 向量: vector(items) 节点。
--   * 复数特征值: call("complex", { decimal_re, decimal_im }) (与 cas.complex_analysis 约定一致);
--       实特征值直接为 decimal 节点。
--   * 迭代次数: 整数 num 节点 (E.num(n))。
--
-- 导出 API (HP = require("cas.linalg_hp")):
--   HP.qr(A, opts?) -> call("qr", Q, R)
--       Householder 正交三角分解, A = Q*R。
--       默认 Q 为 m x m 正交阵, R 为 m x n 上三角 (下三角部分精确为 0);
--       opts.reduced = true 时返回约化形式: Q 为 m x k, R 为 k x n, k = min(m, n)。
--       算法: Householder 反射, 逐列显式置零对角下方元素; double 算术。
--   HP.svd(A, opts?) -> call("svd", U, sigma, Vt, sweeps)
--       U: m x k, sigma: vector(k) (降序奇异值), Vt: k x n, k = min(m, n);
--       A = U * diag(sigma) * Vt; sweeps 为发生旋转的扫描轮数 (整数 num)。
--       算法: 单边 Jacobi (Hestenes), 对 B = A 或 A^T 的列做正交旋转直到各列近似两两正交;
--       收敛判据 |gamma| <= 10^-(precision-4) * (alpha + beta) (相对精度)。
--       零奇异值 (列范数为 0) 的处理与 sparse.sparse_svd 一致: 非宽矩阵 U 对应列为零,
--       Vt 保留正交行; 宽矩阵 U 保留正交列, Vt 对应行为零 (重构仍成立, 但不补全正交基)。
--   HP.eigen(A, opts?) -> call("eigen", values, ...)
--       实方阵特征值; 自动检测对称性 (精确比较 A[i][j] == A[j][i], 也可用 opts.symmetric
--       强制 true/false)。
--       - 对称矩阵: 循环 Jacobi 特征值/特征向量, 特征值升序。
--           opts.vectors ~= false (默认 true): call("eigen", values, vectors, sweeps)
--               values: vector(n) 升序实特征值 (decimal); vectors: n x n 矩阵, 第 j 列为
--               属于 values[j] 的正交归一模特征向量; A = V*diag(values)*V^T。
--           opts.vectors == false: call("eigen", values, sweeps) (不累加特征向量)。
--       - 一般实矩阵: 先 Householder 相似约化为上 Hessenberg, 再做带位移的显式 QR 迭代
--           (Wilkinson 单移位; 末端 2x2 为共轭复根时用显式实双移位 (H-sI)^2+y^2 I;
--            每 15 次迭代用一次确定性例外移位);
--           最终按 1x1 / 2x2 对角块提取特征值, 实根为 decimal,
--           复共轭对为 complex(re, im) 节点 (im 带符号, 成对出现)。
--           call("eigen", values, iterations); values 按 (实部升序, 虚部升序) 排序。
--           一般 (非对称) 矩阵只计算特征值, 不计算特征向量 (见下“限制”)。
--   HP.eigenvalues(A, opts?) -> vector 节点 (仅特征值, 排序/表示同 HP.eigen 的 values)
--   HP.symmetric_eigen(A, opts?) / HP.general_eigen(A, opts?): 强制对称/一般分支 (其余同 HP.eigen)
--   HP.lu(A, opts?) -> call("lu", P, L, U)
--       方阵部分主元 LU 分解: P*A = L*U; P 置换矩阵, L 单位下三角, U 上三角。
--       奇异矩阵不抛错 (零主元列乘子为 0, U 对角相应为 0)。
--   HP.solve_linear(A, b, opts?) -> vector (b 为向量) 或 matrix (b 为 n x w 矩阵)
--       部分主元 LU 求解 A*x = b; 奇异抛错。b 可为 vector 节点 / n x w matrix 节点 / Lua 行列表。
--   HP.as_float_matrix(A) -> rows, m, n   -- AST matrix 节点或 Lua 行列表 -> double 二维数组
--   HP.as_float_vector(b) -> vals, n      -- AST vector 节点或 Lua 列表 -> double 一维数组
--   HP.dec_node(x) / HP.vec_node(vals) / HP.mat_node(rows, m, n)  -- 构造输出节点
--
-- 输入 A: AST matrix 节点 (元素为 num/float/decimal 节点, 精确有理数会转成 double),
--   或 Lua 行列表 rows[i][j] (每项可为 number / string / 节点)。
-- opts 公共字段:
--   precision        有效十进制位数, 整数 1..17, 默认 15 (double 上限)
--   max_sweeps       SVD / 对称 Jacobi 最大扫描轮数 (正整数, 默认 100); 超过抛错
--   max_iterations   一般实矩阵 QR 迭代最大次数 (正整数, 默认 500); 超过抛错
--   vectors          (eigen, 对称分支) 是否计算特征向量, 默认 true
--   symmetric        (eigen) true/false 强制分支; 缺省自动检测
--   reduced          (qr) 是否返回约化 QR, 默认 false (完整 QR)
-- 所有 opts 可为 nil。算法确定性 (固定扫描/移位次序, 无随机数)。
--
-- 限制与说明:
--   * 仅实矩阵 (无复数输入矩阵/厄米特矩阵); 一般实矩阵的特征向量暂不支持 (仅特征值),
--     非对称矩阵的复特征值以 complex(re, im) 成对输出; 特征值对病态/亏损矩阵的精度受条件数限制。
--   * 除了 “对称矩阵 Jacobi” 与 “一般矩阵 QR 迭代” 两条路径外, 不做任何符号计算;
--     输入中的符号表达式会由 float.from 抛错。
--   * 使用 double 运算, 典型后向误差 ~ 10^-12 * ||A|| 量级 (受 double 精度与条件数限制)。
--   * 零奇异值不补全正交基 (同 sparse); 秩亏矩阵的 U/Vt 对应零行/列可能不满足正交性,
--     但 U*diag(sigma)*Vt = A 仍成立。
local E = require("cas.expr")
local Nd = require("cas.node")
local FLOAT = require("cas.float")

local HP = {}

local TWO = FLOAT.from_number(2)

-- 抛出带模块前缀的错误（msg 字符串 -> 不返回；调用层为第 2 层）
local function fail(msg)
  error("cas.linalg_hp: " .. msg, 2)
end

------------------------------------------------------------------------------
-- 选项与精度上下文
------------------------------------------------------------------------------

-- 读取并校验 opts.precision
-- @param opts table|nil 选项表
-- @return integer 有效位数（默认 FLOAT.DEFAULT_PRECISION）
local function read_precision(opts)
  local p = FLOAT.DEFAULT_PRECISION
  if opts ~= nil then
    if type(opts) ~= "table" then fail("opts must be a table or nil") end
    if opts.precision ~= nil then p = opts.precision end
  end
  if type(p) ~= "number" or p ~= math.floor(p) or p < FLOAT.MIN_PRECISION or p > FLOAT.MAX_PRECISION then
    fail("opts.precision must be an integer in [" .. FLOAT.MIN_PRECISION .. "," .. FLOAT.MAX_PRECISION .. "]")
  end
  return p
end

-- 在指定精度上下文中执行 fn: 进入时设置精度, 无论成败都恢复原精度
-- @param opts table|nil 选项表（读 opts.precision）
-- @param fn function 计算函数, 接收精度 p
-- @return ... fn 的全部返回值
local function with_precision(opts, fn)
  local p = read_precision(opts)
  local saved = FLOAT.get_precision()
  FLOAT.set_precision(p)
  -- 用 pcall 包住, 保证抛错时也能把全局精度还原
  local res = table.pack(pcall(fn, p))
  FLOAT.set_precision(saved)
  if not res[1] then error(res[2], 0) end
  return table.unpack(res, 2, res.n)
end

-- 读取正整数选项, 缺省时返回默认值
-- @param opts table 选项表
-- @param key string 选项名
-- @param default integer 缺省值
-- @return integer 选项值
local function opt_pos_int(opts, key, default)
  local v = opts[key]
  if v == nil then return default end
  if type(v) ~= "number" or v ~= math.floor(v) or v <= 0 then
    fail("opts." .. key .. " must be a positive integer")
  end
  return v
end

------------------------------------------------------------------------------
-- 输入解析 / 输出构造
------------------------------------------------------------------------------

-- AST matrix 节点或 Lua 行列表 -> double 二维数组 rows, m, n
-- @param A 节点|表 矩阵输入
-- @param who string|nil 报错前缀（默认 "matrix"）
-- @return 表, integer, integer double 二维数组, 行数, 列数
local function as_float_matrix(A, who)
  who = who or "matrix"
  if type(A) ~= "table" then
    fail(who .. ": expected a matrix node or Lua row table, got " .. type(A))
  end
  if A.k == "matrix" then
    local m, n = A.rows, A.cols
    if type(m) ~= "number" or type(n) ~= "number" or m < 0 or n < 0
      or m ~= math.floor(m) or n ~= math.floor(n) then
      fail(who .. ": invalid matrix dimensions")
    end
    local items = A.items
    if type(items) ~= "table" or #items ~= m * n then
      fail(who .. ": matrix entry count does not match dimensions " .. m .. "x" .. n)
    end
    local rows = {}
    local idx = 0
    for i = 1, m do
      local row = {}
      for j = 1, n do
        idx = idx + 1
        local ok, v = pcall(FLOAT.from, items[idx])
        if not ok then fail(who .. ": entry (" .. i .. "," .. j .. ") is not a real numeric value") end
        row[j] = v
      end
      rows[i] = row
    end
    return rows, m, n
  end
  if A.k ~= nil then
    fail(who .. ": expected a matrix node or Lua row table, got node kind " .. tostring(A.k))
  end
  local m = #A
  if m == 0 then return {}, 0, 0 end
  if type(A[1]) ~= "table" or A[1].m ~= nil then
    fail(who .. ": expected a Lua 2-D row table (rows[i][j])")
  end
  local n = #A[1]
  local rows = {}
  for i = 1, m do
    local r = A[i]
    if type(r) ~= "table" or #r ~= n then
      fail(who .. ": rows must have equal length")
    end
    local row = {}
    for j = 1, n do
      local ok, v = pcall(FLOAT.from, r[j])
      if not ok then fail(who .. ": entry (" .. i .. "," .. j .. ") is not a real numeric value") end
      row[j] = v
    end
    rows[i] = row
  end
  return rows, m, n
end

-- AST vector 节点或 Lua 列表 -> double 一维数组 vals, n
-- @param b 节点|表 向量输入
-- @param who string|nil 报错前缀（默认 "vector"）
-- @return 表, integer double 一维数组, 长度
local function as_float_vector(b, who)
  who = who or "vector"
  if type(b) ~= "table" then
    fail(who .. ": expected a vector node or Lua list, got " .. type(b))
  end
  local vals = {}
  if b.k == "vector" then
    for i = 1, #b.items do
      local ok, v = pcall(FLOAT.from, b.items[i])
      if not ok then fail(who .. ": entry " .. i .. " is not a real numeric value") end
      vals[i] = v
    end
    return vals, #b.items
  end
  if b.k == "matrix" then
    fail(who .. ": expected a vector, got a matrix")
  end
  if b.k ~= nil then
    fail(who .. ": expected a vector node or Lua list, got node kind " .. tostring(b.k))
  end
  for i = 1, #b do
    local ok, v = pcall(FLOAT.from, b[i])
    if not ok then fail(who .. ": entry " .. i .. " is not a real numeric value") end
    vals[i] = v
  end
  return vals, #b
end

-- 把 double 标量包装成 decimal 节点（double -> call("decimal", sym(...))）
local function dec_node(x)
  return Nd.call_raw("decimal", { Nd.sym(FLOAT.tostring(x)) })
end

-- 构造复数节点 complex(re, im)（两个 double -> call 节点）
local function complex_node(re, im)
  return Nd.call_raw("complex", { dec_node(re), dec_node(im) })
end

-- double 数组转 vector 节点（每项为 decimal）（数组 -> vector 节点）
local function vec_node(vals)
  local items = {}
  for i = 1, #vals do items[i] = dec_node(vals[i]) end
  return Nd.vector(items)
end

-- double 二维数组转 m x n matrix 节点（行优先铺平）（rows, m, n -> matrix 节点）
local function mat_node(rows, m, n)
  local items = {}
  local idx = 0
  for i = 1, m do
    local r = rows[i]
    for j = 1, n do
      idx = idx + 1
      items[idx] = dec_node(r[j])
    end
  end
  return Nd.matrix(m, n, items)
end

HP.as_float_matrix = as_float_matrix
HP.as_float_vector = as_float_vector
HP.dec_node = dec_node
HP.vec_node = vec_node
HP.mat_node = mat_node

------------------------------------------------------------------------------
-- double 矩阵辅助运算
------------------------------------------------------------------------------

-- m x n 零矩阵（m, n -> double 二维数组）
local function zero_matrix(m, n)
  local M = {}
  for i = 1, m do
    local row = {}
    for j = 1, n do row[j] = FLOAT.ZERO end
    M[i] = row
  end
  return M
end

-- n 阶单位矩阵（n -> double 二维数组）
local function identity(n)
  local M = zero_matrix(n, n)
  for i = 1, n do M[i][i] = FLOAT.ONE end
  return M
end

-- 深拷贝 m x n 子块（A, m, n -> 新二维数组）
local function copy_matrix(A, m, n)
  local M = {}
  for i = 1, m do
    local row = {}
    local src = A[i]
    for j = 1, n do row[j] = src[j] end
    M[i] = row
  end
  return M
end

-- 转置 m x n 矩阵（A, m, n -> n x m 的新二维数组）
local function transpose(A, m, n)
  local T = {}
  for j = 1, n do
    local row = {}
    for i = 1, m do row[i] = A[i][j] end
    T[j] = row
  end
  return T
end

-- A (m x k) * B (k x n) -> C (m x n)
-- @param A 表 m x k double 矩阵
-- @param B 表 k x n double 矩阵
-- @param m integer, k integer, n integer 维度
-- @return 表 m x n 乘积矩阵
local function matmul(A, B, m, k, n)
  local C = {}
  for i = 1, m do
    local ai = A[i]
    local row = {}
    for j = 1, n do
      local s = FLOAT.ZERO
      for t = 1, k do
        local x = ai[t]
        if not FLOAT.is_zero(x) then
          local y = B[t][j]
          if not FLOAT.is_zero(y) then
            s = FLOAT.add(s, FLOAT.mul(x, y))
          end
        end
      end
      row[j] = s
    end
    C[i] = row
  end
  return C
end

------------------------------------------------------------------------------
-- Householder QR (完整/约化) 与通用 Householder QR
------------------------------------------------------------------------------

-- 对 m x n 矩阵 A 做 Householder QR: 返回 Q (m x m), R (m x n)
-- @param A 表 m x n double 矩阵
-- @param m integer, n integer 维度
-- @return 表, 表 Q（正交, m x m）, R（上三角, m x n）
local function householder_qr(A, m, n)
  local R = copy_matrix(A, m, n)
  local refs = {}
  local kmax = math.min(m, n)
  for k = 1, kmax do
    -- 列 k 的行 k..m 的范数; 取 alpha 与 x1 反号, 避免 v 首位相减时发生抵消
    local s = FLOAT.ZERO
    for i = k, m do
      local v = R[i][k]
      if not FLOAT.is_zero(v) then s = FLOAT.add(s, FLOAT.mul(v, v)) end
    end
    local normx = FLOAT.sqrt(s)
    if not FLOAT.is_zero(normx) then
      local x1 = R[k][k]
      local alpha
      if FLOAT.sign(x1) >= 0 then alpha = FLOAT.neg(normx) else alpha = normx end
      local v = {}
      for i = 1, m do v[i] = FLOAT.ZERO end
      v[k] = FLOAT.sub(x1, alpha)
      for i = k + 1, m do v[i] = R[i][k] end
      local vn2 = FLOAT.ZERO
      for i = k, m do
        if not FLOAT.is_zero(v[i]) then vn2 = FLOAT.add(vn2, FLOAT.mul(v[i], v[i])) end
      end
      if not FLOAT.is_zero(vn2) then
        -- R <- (I - 2 v v^T / vn2) R, 仅列 k..n 受影响
        -- 逐列更新 R 的列 k..n; 只作用于行 k..m 以保留前导零结构
        for j = k, n do
          local dot = FLOAT.ZERO
          for i = k, m do
            local h = R[i][j]
            if not FLOAT.is_zero(h) and not FLOAT.is_zero(v[i]) then
              dot = FLOAT.add(dot, FLOAT.mul(v[i], h))
            end
          end
          if not FLOAT.is_zero(dot) then
            local f = FLOAT.div(FLOAT.mul(TWO, dot), vn2)
            for i = k, m do
              if not FLOAT.is_zero(v[i]) then
                R[i][j] = FLOAT.sub(R[i][j], FLOAT.mul(f, v[i]))
              end
            end
          end
        end
        for i = k + 1, m do R[i][k] = FLOAT.ZERO end
        refs[#refs + 1] = { k = k, v = v, n2 = vn2 }
      end
    else
      for i = k + 1, m do R[i][k] = FLOAT.ZERO end
    end
  end
  -- Q = H_1 H_2 ... H_r: 从单位阵出发按逆序左乘各反射
  local Q = identity(m)
  for idx = #refs, 1, -1 do
    local ref = refs[idx]
    local k, v, vn2 = ref.k, ref.v, ref.n2
    for j = 1, m do
      local dot = FLOAT.ZERO
      for i = k, m do
        if not FLOAT.is_zero(v[i]) then
          local qv = Q[i][j]
          if not FLOAT.is_zero(qv) then dot = FLOAT.add(dot, FLOAT.mul(v[i], qv)) end
        end
      end
      if not FLOAT.is_zero(dot) then
        local f = FLOAT.div(FLOAT.mul(TWO, dot), vn2)
        for i = k, m do
          if not FLOAT.is_zero(v[i]) then
            Q[i][j] = FLOAT.sub(Q[i][j], FLOAT.mul(f, v[i]))
          end
        end
      end
    end
  end
  return Q, R
end

-- HP.qr(A, opts?) -> call("qr", Q, R)
-- @param A 节点|表 m x n 矩阵
-- @param opts table|nil { reduced, precision }
-- @return 节点 call("qr", Q, R); 默认 Q 为 m x m, R 为 m x n, reduced 时为 m x k / k x n
function HP.qr(A, opts)
  opts = opts or {}
  return with_precision(opts, function(p)
    local rows, m, n = as_float_matrix(A, "qr")
    if m == 0 or n == 0 then
      local Q = identity(m)
      local R = zero_matrix(m, n)
      return Nd.call_raw("qr", { mat_node(Q, m, m), mat_node(R, m, n) })
    end
    local Q, R = householder_qr(rows, m, n)
    -- 从完整 Q/R 中裁出左上角 r x r 块（reduced 时 r = min(m,n)）
    local r = m
    if opts.reduced then r = math.min(m, n) end
    local Qout = zero_matrix(m, r)
    for i = 1, m do for j = 1, r do Qout[i][j] = Q[i][j] end end
    local Rout = zero_matrix(r, n)
    for i = 1, r do for j = 1, n do Rout[i][j] = R[i][j] end end
    return Nd.call_raw("qr", { mat_node(Qout, m, r), mat_node(Rout, r, n) })
  end)
end

------------------------------------------------------------------------------
-- 单边 Jacobi SVD
------------------------------------------------------------------------------

-- 输入 rows (m x n double); 返回 U (m x k), sigma (数组, 降序), Vt (k x n), sweeps
-- 做法: 单边 Jacobi, 对 k 个列向量两两做正交旋转直至各列近似正交
-- @param rows 表 m x n double 矩阵
-- @param m integer, n integer,p integer 维度与有效位数
-- @param max_sweeps integer 最大扫描轮数
-- @return 表, 表, 表, integer U, sigma, Vt, sweeps
local function svd_core(rows, m, n, p, max_sweeps)
  local k = math.min(m, n)
  if k == 0 then return {}, {}, {}, 0 end
  local wide = m < n
  local plen = math.max(m, n)
  -- B[j] 为长度 plen 的向量: 非宽时取 A 的第 j 列; 宽时取 A 的第 j 行 (即 A^T 的列)
  local B = {}
  if wide then
    for j = 1, k do
      local col = {}
      for t = 1, n do col[t] = rows[j][t] end
      B[j] = col
    end
  else
    for j = 1, k do
      local col = {}
      for t = 1, m do col[t] = rows[t][j] end
      B[j] = col
    end
  end
  -- V: k x k 矩阵 (列 j 为右奇异向量 v_j); 旋转时 V <- V J
  local V = identity(k)
  local tol = FLOAT.pow10(-(p - 4))
  local sweeps = 0
  while true do
    local changed = false
    for i = 1, k - 1 do
      for j = i + 1, k do
        local x, y = B[i], B[j]
        local alpha, beta, gamma = FLOAT.ZERO, FLOAT.ZERO, FLOAT.ZERO
        for t = 1, plen do
          local xt, yt = x[t], y[t]
          if not FLOAT.is_zero(xt) then
            alpha = FLOAT.add(alpha, FLOAT.mul(xt, xt))
            if not FLOAT.is_zero(yt) then gamma = FLOAT.add(gamma, FLOAT.mul(xt, yt)) end
          end
          if not FLOAT.is_zero(yt) then
            beta = FLOAT.add(beta, FLOAT.mul(yt, yt))
          end
        end
        if not FLOAT.is_zero(gamma) and not (FLOAT.is_zero(alpha) and FLOAT.is_zero(beta)) then
          local ab = FLOAT.add(alpha, beta)
          -- 相对判据: 内积相对列范数足够小即认为已正交
          if FLOAT.cmp(FLOAT.abs(gamma), FLOAT.mul(tol, ab)) > 0 then
            if sweeps >= max_sweeps then
              fail("svd: sweep limit " .. max_sweeps .. " exceeded before convergence")
            end
            -- 由 zeta=(beta-alpha)/(2*gamma) 解出旋转角 t = sign(zeta)/(|zeta|+sqrt(1+zeta^2)), 数值稳定
            local zeta = FLOAT.div(FLOAT.sub(beta, alpha), FLOAT.mul(TWO, gamma))
            local sq = FLOAT.sqrt(FLOAT.add(FLOAT.ONE, FLOAT.mul(zeta, zeta)))
            local tt
            if FLOAT.sign(zeta) >= 0 then
              tt = FLOAT.div(FLOAT.ONE, FLOAT.add(zeta, sq))
            else
              tt = FLOAT.neg(FLOAT.div(FLOAT.ONE, FLOAT.sub(sq, zeta)))
            end
            local c = FLOAT.div(FLOAT.ONE, FLOAT.sqrt(FLOAT.add(FLOAT.ONE, FLOAT.mul(tt, tt))))
            local s = FLOAT.mul(c, tt)
            -- 旋转两列 B[i], B[j]
            for t = 1, plen do
              local xv, yv = x[t], y[t]
              x[t] = FLOAT.sub(FLOAT.mul(c, xv), FLOAT.mul(s, yv))
              y[t] = FLOAT.add(FLOAT.mul(s, xv), FLOAT.mul(c, yv))
            end
            -- 同样的旋转累积到 V 上（V <- V J）
            for t = 1, k do
              local vp, vq = V[t][i], V[t][j]
              V[t][i] = FLOAT.sub(FLOAT.mul(c, vp), FLOAT.mul(s, vq))
              V[t][j] = FLOAT.add(FLOAT.mul(s, vp), FLOAT.mul(c, vq))
            end

            changed = true
          end
        end
      end
    end
    if not changed then break end
    sweeps = sweeps + 1
  end
  local sigma = {}
  for j = 1, k do
    local ss = FLOAT.ZERO
    local col = B[j]
    for t = 1, plen do
      if not FLOAT.is_zero(col[t]) then ss = FLOAT.add(ss, FLOAT.mul(col[t], col[t])) end
    end
    sigma[j] = FLOAT.sqrt(ss)
  end
  local order = {}
  for j = 1, k do order[j] = j end
  -- 按奇异值降序排下标; 值相等时按下标升序, 保持结果确定
  table.sort(order, function(a, b)
    local c = FLOAT.cmp(sigma[a], sigma[b])
    if c ~= 0 then return c > 0 end
    return a < b
  end)
  local sig = {}
  for j = 1, k do sig[j] = sigma[order[j]] end
  local U = zero_matrix(m, k)
  local Vt = zero_matrix(k, n)
  if not wide then
    -- 非宽: k = n; B 的列为 A 的列; 零奇异值对应列保持为零（不补全正交基）
    for j = 1, k do
      local oi = order[j]
      local col = B[oi]
      local sv = sig[j]
      if not FLOAT.is_zero(sv) then
        for i = 1, m do U[i][j] = FLOAT.div(col[i], sv) end
      end
      for t = 1, k do Vt[j][t] = V[t][oi] end
    end
  else
    -- 宽: k = m; B 的列为 A 的行 (A^T 的列)
    for j = 1, k do
      local oi = order[j]
      for i = 1, m do U[i][j] = V[i][oi] end
      local row = B[oi]
      local sv = sig[j]
      if not FLOAT.is_zero(sv) then
        for t = 1, n do Vt[j][t] = FLOAT.div(row[t], sv) end
      end
    end
  end
  return U, sig, Vt, sweeps
end

-- HP.svd(A, opts?) -> call("svd", U, sigma, Vt, sweeps)
-- @param A 节点|表 m x n 矩阵
-- @param opts table|nil { max_sweeps, precision }
-- @return 节点 call("svd", U, sigma 向量, Vt, sweeps 整数)
function HP.svd(A, opts)
  opts = opts or {}
  return with_precision(opts, function(p)
    local rows, m, n = as_float_matrix(A, "svd")
    local max_sweeps = opt_pos_int(opts, "max_sweeps", 100)
    local U, sig, Vt, sweeps = svd_core(rows, m, n, p, max_sweeps)
    local k = math.min(m, n)
    local snodes = {}
    for i = 1, k do snodes[i] = dec_node(sig[i]) end
    return Nd.call_raw("svd", {
      mat_node(U, m, k),
      Nd.vector(snodes),
      mat_node(Vt, k, n),
      E.num(sweeps),
    })
  end)
end

------------------------------------------------------------------------------
-- 对称矩阵: 循环 Jacobi 特征值/特征向量
------------------------------------------------------------------------------

-- 精确比较判断是否对称（上三角部分即 A[i][j] == A[j][i]）（rows, n -> 布尔）
local function is_symmetric(rows, n)
  for i = 1, n do
    for j = i + 1, n do
      if FLOAT.cmp(rows[i][j], rows[j][i]) ~= 0 then return false end
    end
  end
  return true
end

-- 输入对称 rows (n x n); 返回 vals (升序数组), vecs (n x n, 列为特征向量, 或 nil), sweeps
-- 做法: 循环 Jacobi, 逐对消去非对角元; 每轮记录是否仍有旋转, 无旋转即收敛
-- @param rows 表 n x n 对称 double 矩阵
-- @param n integer, p integer 阶数与有效位数
-- @param max_sweeps integer 最大扫描轮数
-- @param want_vectors 布尔 是否累计特征向量
-- @return 表, 表|nil, integer 升序特征值, 特征向量矩阵（列为特征向量）, sweeps
local function symmetric_eigen_core(rows, n, p, max_sweeps, want_vectors)
  local A = copy_matrix(rows, n, n)
  local V
  if want_vectors then V = identity(n) end
  local tol = FLOAT.pow10(-(p - 4))
  local sweeps = 0
  while true do
    local changed = false
    for pp = 1, n - 1 do
      for q = pp + 1, n do
        local apq = A[pp][q]
        if not FLOAT.is_zero(apq) then
          local app, aqq = A[pp][pp], A[q][q]
          local skip = false
          -- 跳过阈值: 非对角元平方相对对角元乘积足够小时不再旋转, 避免无效计算
          local scale2 = FLOAT.mul(FLOAT.abs(app), FLOAT.abs(aqq))
          if not FLOAT.is_zero(scale2) then
            local thresh2 = FLOAT.mul(scale2, FLOAT.mul(tol, tol))
            if FLOAT.le(FLOAT.mul(apq, apq), thresh2) then skip = true end
          end
          if not skip then
            if sweeps >= max_sweeps then
              fail("eigen (symmetric Jacobi): sweep limit " .. max_sweeps .. " exceeded before convergence")
            end
            -- 经典 Jacobi 旋转角: t = sign(tau)/(|tau|+sqrt(1+tau^2)), c = 1/sqrt(1+t^2), s = t*c
            local tau = FLOAT.div(FLOAT.sub(aqq, app), FLOAT.mul(TWO, apq))
            local t
            if FLOAT.is_zero(tau) then
              t = FLOAT.ONE
            else
              local sq = FLOAT.sqrt(FLOAT.add(FLOAT.ONE, FLOAT.mul(tau, tau)))
              t = FLOAT.div(FLOAT.ONE, FLOAT.add(FLOAT.abs(tau), sq))
              if FLOAT.is_neg(tau) then t = FLOAT.neg(t) end
            end
            local c = FLOAT.div(FLOAT.ONE, FLOAT.sqrt(FLOAT.add(FLOAT.ONE, FLOAT.mul(t, t))))
            local s = FLOAT.mul(t, c)
            A[pp][pp] = FLOAT.sub(app, FLOAT.mul(t, apq))
            A[q][q] = FLOAT.add(aqq, FLOAT.mul(t, apq))
            A[pp][q] = FLOAT.ZERO
            A[q][pp] = FLOAT.ZERO
            -- 对称更新其余行列（同时写 A[r][pp]/A[pp][r] 以保持对称性）
            for r = 1, n do
              if r ~= pp and r ~= q then
                local arp, arq = A[r][pp], A[r][q]
                local nrp = FLOAT.sub(FLOAT.mul(c, arp), FLOAT.mul(s, arq))
                local nrq = FLOAT.add(FLOAT.mul(s, arp), FLOAT.mul(c, arq))
                A[r][pp] = nrp
                A[pp][r] = nrp
                A[r][q] = nrq
                A[q][r] = nrq
              end
            end
            if want_vectors then
              -- 特征向量按同样的旋转累积: 第 pp / q 列做 Givens 旋转
              for r = 1, n do
                local vp, vq = V[r][pp], V[r][q]
                V[r][pp] = FLOAT.sub(FLOAT.mul(c, vp), FLOAT.mul(s, vq))
                V[r][q] = FLOAT.add(FLOAT.mul(s, vp), FLOAT.mul(c, vq))
              end
            end
            changed = true
          end
        end
      end
    end
    if not changed then break end
    sweeps = sweeps + 1
  end
  local order = {}
  for i = 1, n do order[i] = i end
  -- 按特征值升序排列对角元下标（值相等时按下标稳定排序）
  table.sort(order, function(a, b)
    local c = FLOAT.cmp(A[a][a], A[b][b])
    if c ~= 0 then return c < 0 end
    return a < b
  end)
  local vals = {}
  for i = 1, n do vals[i] = A[order[i]][order[i]] end
  local vecs
  if want_vectors then
    vecs = {}
    for i = 1, n do
      vecs[i] = {}
      for j = 1, n do vecs[i][j] = V[i][order[j]] end
    end
  end
  return vals, vecs, sweeps
end

------------------------------------------------------------------------------
-- 一般实矩阵: Householder Hessenberg 约化 + 带位移的显式 QR 迭代
------------------------------------------------------------------------------

-- 就地 Householder 相似约化: H <- Q^T H Q 为上 Hessenberg
-- @param H 表 n x n double 矩阵（就地修改）
-- @param n integer 阶数
-- @return 无返回值
local function hessenberg_reduce(H, n)
  for k = 1, n - 2 do
    local s = FLOAT.ZERO
    for i = k + 1, n do
      local v = H[i][k]
      if not FLOAT.is_zero(v) then s = FLOAT.add(s, FLOAT.mul(v, v)) end
    end
    local normx = FLOAT.sqrt(s)
    if not FLOAT.is_zero(normx) then
      local x1 = H[k + 1][k]
      local alpha
      if FLOAT.sign(x1) >= 0 then alpha = FLOAT.neg(normx) else alpha = normx end
      local v = {}
      for i = 1, n do v[i] = FLOAT.ZERO end
      v[k + 1] = FLOAT.sub(x1, alpha)
      for i = k + 2, n do v[i] = H[i][k] end
      local vn2 = FLOAT.ZERO
      for i = k + 1, n do
        if not FLOAT.is_zero(v[i]) then vn2 = FLOAT.add(vn2, FLOAT.mul(v[i], v[i])) end
      end
      if not FLOAT.is_zero(vn2) then
        -- 左乘 P = I - 2 v v^T / vn2 (作用于行 k+1..n, 列 k..n)
        for j = k, n do
          local dot = FLOAT.ZERO
          for i = k + 1, n do
            if not FLOAT.is_zero(v[i]) then
              local h = H[i][j]
              if not FLOAT.is_zero(h) then dot = FLOAT.add(dot, FLOAT.mul(v[i], h)) end
            end
          end
          if not FLOAT.is_zero(dot) then
            local f = FLOAT.div(FLOAT.mul(TWO, dot), vn2)
            for i = k + 1, n do
              if not FLOAT.is_zero(v[i]) then
                H[i][j] = FLOAT.sub(H[i][j], FLOAT.mul(f, v[i]))
              end
            end
          end
        end
        -- 右乘 P (作用于列 k+1..n, 所有行)
        for i = 1, n do
          local dot = FLOAT.ZERO
          for j = k + 1, n do
            if not FLOAT.is_zero(v[j]) then
              local h = H[i][j]
              if not FLOAT.is_zero(h) then dot = FLOAT.add(dot, FLOAT.mul(h, v[j])) end
            end
          end
          if not FLOAT.is_zero(dot) then
            local f = FLOAT.div(FLOAT.mul(TWO, dot), vn2)
            for j = k + 1, n do
              if not FLOAT.is_zero(v[j]) then
                H[i][j] = FLOAT.sub(H[i][j], FLOAT.mul(f, v[j]))
              end
            end
          end
        end
        for i = k + 2, n do H[i][k] = FLOAT.ZERO end
      end
    else
      for i = k + 2, n do H[i][k] = FLOAT.ZERO end
    end
  end
end

-- 对块 B (s x s) 做一次显式位移 QR 步, 返回新块 Bnew (仍是上 Hessenberg)
-- @param B 表 s x s 当前块
-- @param s integer 块阶数
-- @param use_double 布尔 是否用双移位 (B-s0 I)^2 + y2 I
-- @param mu number|nil 单移位的位移量
-- @param s0 number|nil, y2 number|nil 双移位的中心与偏移量平方
-- @param exceptional 布尔 是否为确定性例外移位
-- @return 表 s x s 的新块
local function shifted_qr_step(B, s, use_double, mu, s0, y2, exceptional)
  local Bm
  if exceptional then
    Bm = {}
    for i = 1, s do
      local row = {}
      for j = 1, s do
        if i == j then row[j] = FLOAT.sub(B[i][j], mu) else row[j] = B[i][j] end
      end
      Bm[i] = row
    end
  elseif not use_double then
    Bm = {}
    for i = 1, s do
      local row = {}
      for j = 1, s do
        if i == j then row[j] = FLOAT.sub(B[i][j], mu) else row[j] = B[i][j] end
      end
      Bm[i] = row
    end
  else
    -- M = (B - s0 I)^2 + y2 I = B^2 - 2 s0 B + (s0^2 + y2) I
    local B2 = matmul(B, B, s, s, s)
    local c1 = FLOAT.mul(TWO, s0)
    local c0 = FLOAT.add(FLOAT.mul(s0, s0), y2)
    Bm = {}
    for i = 1, s do
      local row = {}
      for j = 1, s do
        local v = FLOAT.sub(B2[i][j], FLOAT.mul(c1, B[i][j]))
        if i == j then v = FLOAT.add(v, c0) end
        row[j] = v
      end
      Bm[i] = row
    end
  end
  local Q = householder_qr(Bm, s, s)
  local Qt = transpose(Q, s, s)
  -- Bnew = Q^T * B * Q（对原块 B 做正交相似变换）
  local T = matmul(Qt, B, s, s, s)
  return matmul(T, Q, s, s, s)
end

-- 输入实方阵 rows (n x n); 返回 entries (数组 {re=FLOAT, im=FLOAT|nil}, 排序), iterations
-- 做法: 先约化为上 Hessenberg, 再对末端不可约块做显式位移 QR 迭代缩小块阶数
-- @param rows 表 n x n double 矩阵
-- @param n integer, p integer 阶数与有效位数
-- @param max_iterations integer QR 迭代最大次数
-- @return 表, integer 特征值条目数组（排序）, 迭代次数
local function general_eigen_core(rows, n, p, max_iterations)
  if n == 0 then return {}, 0 end
  local H = copy_matrix(rows, n, n)
  hessenberg_reduce(H, n)
  local eps = FLOAT.pow10(-(p - 4))
  local normH = FLOAT.ZERO
  for i = 1, n do
    for j = 1, n do
      local v = FLOAT.abs(H[i][j])
      if FLOAT.cmp(v, normH) > 0 then normH = v end
    end
  end
  local tol_abs = FLOAT.mul(eps, normH)
  -- 判断子对角元 H[k+1][k] 是否可忽略（绝对阈值或相对相邻对角元）, 可忽略即在此处断链
  -- @param k integer 子对角元所在列
  -- @return 布尔 是否可视为零
  local function negligible(k)
    local sub = FLOAT.abs(H[k + 1][k])
    if FLOAT.is_zero(sub) then return true end
    if FLOAT.le(sub, tol_abs) then return true end
    local lim = FLOAT.mul(eps, FLOAT.add(FLOAT.abs(H[k][k]), FLOAT.abs(H[k + 1][k + 1])))
    return FLOAT.le(sub, lim)
  end
  local iterations = 0
  local m = n
  while m >= 1 do
    -- 当前末端不可约块 [l..m]
    local l = m
    local k = m - 1
    while k >= 1 do
      if negligible(k) then
        H[k + 1][k] = FLOAT.ZERO
        l = k + 1
        break
      end
      l = k
      k = k - 1
    end
    if l == m then
      m = m - 1 -- 1x1 块已收敛
    elseif l == m - 1 then
      m = m - 2 -- 2x2 块: 留待最终直接求根
    else
      iterations = iterations + 1
      if iterations > max_iterations then
        fail("eigen (general QR): iteration limit " .. max_iterations .. " exceeded before convergence")
      end
      local s = m - l + 1
      local B = {}
      for i = 1, s do
        local row = {}
        for j = 1, s do row[j] = H[l + i - 1][l + j - 1] end
        B[i] = row
      end
      local Bnew
      if iterations % 15 == 0 then
        -- 确定性例外移位 (打破停滞/循环)
        local mu = FLOAT.add(B[s][s], FLOAT.mul(FLOAT.abs(B[s][s - 1]), FLOAT.from_string("0.75")))
        Bnew = shifted_qr_step(B, s, false, mu, nil, nil, true)
      else
        local a, b = B[s - 1][s - 1], B[s - 1][s]
        local c, d = B[s][s - 1], B[s][s]
        local delta = FLOAT.div(FLOAT.sub(a, d), TWO)
        local bc = FLOAT.mul(b, c)
        local disc = FLOAT.add(FLOAT.mul(delta, delta), bc)
        if FLOAT.sign(disc) >= 0 then
          local sq = FLOAT.sqrt(disc)
          local denom
          if FLOAT.sign(delta) >= 0 then denom = FLOAT.add(delta, sq) else denom = FLOAT.sub(delta, sq) end
          local mu
          if FLOAT.is_zero(denom) then
            mu = d
          else
            mu = FLOAT.sub(d, FLOAT.div(bc, denom))
          end
          Bnew = shifted_qr_step(B, s, false, mu, nil, nil, false)
        else
          -- 双移位量: s0 = (a+d)/2, y2 = -(delta^2+bc)（共轭复根时判别式为负）
          local s0 = FLOAT.div(FLOAT.add(a, d), TWO)
          local y2 = FLOAT.neg(disc)
          Bnew = shifted_qr_step(B, s, true, nil, s0, y2, false)
        end
      end
      for i = 1, s do
        for j = 1, s do
          if i >= j + 2 then
            H[l + i - 1][l + j - 1] = FLOAT.ZERO
          else
            H[l + i - 1][l + j - 1] = Bnew[i][j]
          end
        end
      end
      -- 块左边界子对角保持为零 (块与前部已解耦)
      if l > 1 then H[l][l - 1] = FLOAT.ZERO end
    end
  end
  -- 提取对角 1x1 / 2x2 块的特征值
  local entries = {}
  local i = 1
  while i <= n do
    if i < n and not FLOAT.is_zero(H[i + 1][i]) then
      local a, b = H[i][i], H[i][i + 1]
      local c, d = H[i + 1][i], H[i + 1][i + 1]
      local mid = FLOAT.div(FLOAT.add(a, d), TWO)
      local delta = FLOAT.div(FLOAT.sub(a, d), TWO)
      local disc = FLOAT.add(FLOAT.mul(delta, delta), FLOAT.mul(b, c))
      if FLOAT.sign(disc) < 0 then
        -- 接近零的负判别式视为重实根 (避免开方放大舍入噪声)
        local scale = FLOAT.add(FLOAT.abs(FLOAT.mul(b, c)), FLOAT.mul(mid, mid))
        if FLOAT.le(FLOAT.neg(disc), FLOAT.mul(eps, scale)) then disc = FLOAT.ZERO end
      end
      if FLOAT.sign(disc) >= 0 then
        local sq = FLOAT.sqrt(disc)
        entries[#entries + 1] = { re = FLOAT.add(mid, sq) }
        entries[#entries + 1] = { re = FLOAT.sub(mid, sq) }
      else
        local im = FLOAT.sqrt(FLOAT.neg(disc))
        entries[#entries + 1] = { re = mid, im = im }
        entries[#entries + 1] = { re = mid, im = FLOAT.neg(im) }
      end
      i = i + 2
    else
      entries[#entries + 1] = { re = H[i][i] }
      i = i + 1
    end
  end
  -- 排序: 实部升序, 实部相同按虚部升序 (实数的虚部视为 0)
  table.sort(entries, function(x, y)
    local c = FLOAT.cmp(x.re, y.re)
    if c ~= 0 then return c < 0 end
    local xi = x.im or FLOAT.ZERO
    local yi = y.im or FLOAT.ZERO
    c = FLOAT.cmp(xi, yi)
    if c ~= 0 then return c < 0 end
    return false
  end)
  return entries, iterations
end

-- 把一般实矩阵的特征值条目转成 vector 节点: 虚部非零用 complex 节点, 否则用 decimal
-- @param entries 表 {re, im} 数组
-- @return 节点 vector 节点
local function general_values_node(entries)
  local items = {}
  for idx = 1, #entries do
    local e = entries[idx]
    if e.im ~= nil and not FLOAT.is_zero(e.im) then
      items[idx] = complex_node(e.re, e.im)
    else
      items[idx] = dec_node(e.re)
    end
  end
  return Nd.vector(items)
end

------------------------------------------------------------------------------
-- eigen / eigenvalues
------------------------------------------------------------------------------

-- 特征值计算内部实现（对称 / 一般两条分支共用）
-- @param A 节点|表 方阵输入
-- @param opts table|nil { symmetric, vectors, max_sweeps, max_iterations, precision }
-- @param force_sym 布尔|nil 强制对称(true)/一般(false)分支, nil 表示自动检测
-- @return 节点, 节点, 表 eigen call 节点, values 向量节点, 诊断信息表
local function eigen_impl(A, opts, force_sym)
  opts = opts or {}
  return with_precision(opts, function(p)
    local rows, m, n = as_float_matrix(A, "eigen")
    if m ~= n then
      fail("eigen requires a square matrix, got " .. m .. "x" .. n)
    end
    local sym
    if force_sym ~= nil then
      sym = force_sym
    elseif opts.symmetric ~= nil then
      sym = opts.symmetric and true or false
    else
      sym = is_symmetric(rows, n)
    end
    if sym then
      if not is_symmetric(rows, n) then
        fail("eigen: symmetric branch requires a symmetric matrix (A[i][j] == A[j][i])")
      end
      local want_vec = opts.vectors ~= false
      local max_sweeps = opt_pos_int(opts, "max_sweeps", 100)
      local vals, vecs, sweeps = symmetric_eigen_core(rows, n, p, max_sweeps, want_vec)
      local vnode = vec_node(vals)
      if want_vec then
        return Nd.call_raw("eigen", { vnode, mat_node(vecs, n, n), E.num(sweeps) }), vnode, {
          symmetric = true, vectors = true, sweeps = sweeps,
        }
      end
      return Nd.call_raw("eigen", { vnode, E.num(sweeps) }), vnode, {
        symmetric = true, vectors = false, sweeps = sweeps,
      }
    else
      local max_it = opt_pos_int(opts, "max_iterations", 500)
      local entries, iterations = general_eigen_core(rows, n, p, max_it)
      local vnode = general_values_node(entries)
      return Nd.call_raw("eigen", { vnode, E.num(iterations) }), vnode, {
        symmetric = false, vectors = false, iterations = iterations,
      }
    end
  end)
end

-- HP.eigen(A, opts?) -> call("eigen", values, vectors, sweeps) (对称, 默认)
--                     或 call("eigen", values, iterations) (一般实矩阵; 对称且 vectors=false 时同形)
-- @param A 节点|表 实方阵
-- @param opts table|nil { symmetric, vectors, max_sweeps, max_iterations, precision }
-- @return 节点 call("eigen", ...) 节点
function HP.eigen(A, opts)
  local node = eigen_impl(A, opts, nil)
  return node
end

-- 仅返回特征值向量节点（分支与排序同 HP.eigen 的 values）
-- @param A 节点|表 实方阵
-- @param opts table|nil 同 HP.eigen
-- @return 节点 vector 节点
function HP.eigenvalues(A, opts)
  local _, vnode = eigen_impl(A, opts, nil)
  return vnode
end

-- 强制走对称矩阵 Jacobi 分支（非对称矩阵会报错）
-- @param A 节点|表 对称方阵
-- @param opts table|nil 同 HP.eigen
-- @return 节点 call("eigen", ...) 节点
function HP.symmetric_eigen(A, opts)
  local node = eigen_impl(A, opts, true)
  return node
end

-- 强制走一般实矩阵 QR 迭代分支（仅特征值）
-- @param A 节点|表 实方阵
-- @param opts table|nil 同 HP.eigen
-- @return 节点 call("eigen", values, iterations) 节点
function HP.general_eigen(A, opts)
  local node = eigen_impl(A, opts, false)
  return node
end

------------------------------------------------------------------------------
-- LU 分解与线性方程组求解 (部分主元)
------------------------------------------------------------------------------

-- 部分主元 LU 分解核心
-- @param rows 表 n x n double 矩阵
-- @param n integer 阶数
-- @return 表, 表, 表, 布尔 行置换 perm（perm[i] 为 P 行 i 取的原行号）, L, U, 是否奇异
local function lu_core(rows, n)
  local L = identity(n)
  local U = copy_matrix(rows, n, n)
  local perm = {}
  for i = 1, n do perm[i] = i end
  for k = 1, n - 1 do
    -- 选列 k 中绝对值最大的行作主元（部分主元法, 控制增长因子）
    local piv, pv = k, nil
    for i = k, n do
      local v = FLOAT.abs(U[i][k])
      if pv == nil or FLOAT.cmp(v, pv) > 0 then
        pv = v
        piv = i
      end
    end
    if pv ~= nil and not FLOAT.is_zero(pv) then
      if piv ~= k then
        U[k], U[piv] = U[piv], U[k]
        perm[k], perm[piv] = perm[piv], perm[k]
        -- L 中已算出的乘子列也要同步换行, 才能保持 P*A = L*U
        for j = 1, k - 1 do
          L[k][j], L[piv][j] = L[piv][j], L[k][j]
        end
      end
      local pivot = U[k][k]
      for i = k + 1, n do
        local mult = FLOAT.div(U[i][k], pivot)
        L[i][k] = mult
        if not FLOAT.is_zero(mult) then
          for j = k, n do
            U[i][j] = FLOAT.sub(U[i][j], FLOAT.mul(mult, U[k][j]))
          end
        end
        U[i][k] = FLOAT.ZERO
      end
    end
  end
  local singular = false
  -- 零主元列不报错, 仅标记奇异（U 对角相应为 0）
  for i = 1, n do
    if FLOAT.is_zero(U[i][i]) then singular = true end
  end
  return perm, L, U, singular
end

-- HP.lu(A, opts?) -> call("lu", P, L, U), P*A = L*U
-- @param A 节点|表 方阵
-- @param opts table|nil { precision }
-- @return 节点 call("lu", P, L, U); P 为置换矩阵, L 单位下三角, U 上三角
function HP.lu(A, opts)
  opts = opts or {}
  return with_precision(opts, function()
    local rows, m, n = as_float_matrix(A, "lu")
    if m ~= n then fail("lu requires a square matrix, got " .. m .. "x" .. n) end
    local perm, L, U = lu_core(rows, n)
    -- 由行置换 perm 还原置换矩阵 P: P[i][perm[i]] = 1
    local P = zero_matrix(n, n)
    for i = 1, n do P[i][perm[i]] = FLOAT.ONE end
    return Nd.call_raw("lu", { mat_node(P, n, n), mat_node(L, n, n), mat_node(U, n, n) })
  end)
end

-- 用 LU 结果求解: 先前代 L*y = P*b, 再回代 U*x = y, 支持 w 个右端项
-- @param perm 表 行置换
-- @param L 表 n x n 单位下三角
-- @param U 表 n x n 上三角（对角须非零）
-- @param n integer 阶数
-- @param bcols 表 n x w 的右端项数组
-- @param w integer 右端项个数
-- @return 表 n x w 的解矩阵
local function lu_solve(perm, L, U, n, bcols, w)
  local y = zero_matrix(n, w)
  -- 前代: 按置换后的行号取 b 的行
  for i = 1, n do
    for c = 1, w do
      local s = bcols[perm[i]][c]
      for j = 1, i - 1 do
        local lij = L[i][j]
        if not FLOAT.is_zero(lij) then s = FLOAT.sub(s, FLOAT.mul(lij, y[j][c])) end
      end
      y[i][c] = s
    end
  end
  local x = zero_matrix(n, w)
  -- 回代: 自底向上
  for i = n, 1, -1 do
    for c = 1, w do
      local s = y[i][c]
      for j = i + 1, n do
        local uij = U[i][j]
        if not FLOAT.is_zero(uij) then s = FLOAT.sub(s, FLOAT.mul(uij, x[j][c])) end
      end
      x[i][c] = FLOAT.div(s, U[i][i])
    end
  end
  return x
end

-- HP.solve_linear(A, b, opts?) -> vector 或 matrix
-- @param A 节点|表 n x n 系数矩阵
-- @param b 节点|表 右端项: vector / Lua 列表 -> 返回 vector; n x w 矩阵 -> 返回 matrix
-- @param opts table|nil { precision }
-- @return 节点 解向量节点或解矩阵节点; A 奇异时报错
function HP.solve_linear(A, b, opts)
  opts = opts or {}
  return with_precision(opts, function()
    local rows, m, n = as_float_matrix(A, "solve_linear")
    if m ~= n then fail("solve_linear requires a square matrix, got " .. m .. "x" .. n) end
    -- 判定 b 是向量还是多右端项矩阵
    -- 判定规则: b.k == "matrix", 或 b 为 Lua 二维表（首元素是表且不是节点）
    local is_matrix_rhs = false
    if type(b) == "table" then
      if b.k == "matrix" then
        is_matrix_rhs = true
      elseif b.k == nil and b[1] ~= nil and type(b[1]) == "table" and b[1].m == nil then
        is_matrix_rhs = true
      end
    end
    local perm, L, U, singular = lu_core(rows, n)
    if singular then fail("solve_linear: matrix is singular") end
    if is_matrix_rhs then
      local brows, bm, bw = as_float_matrix(b, "solve_linear rhs")
      if bm ~= n then
        fail("solve_linear: rhs has " .. bm .. " rows, expected " .. n)
      end
      local x = lu_solve(perm, L, U, n, brows, bw)
      return mat_node(x, n, bw)
    else
      local vals, bn = as_float_vector(b, "solve_linear rhs")
      if bn ~= n then
        fail("solve_linear: rhs has length " .. bn .. ", expected " .. n)
      end
      local bcols = {}
      for i = 1, n do bcols[i] = { vals[i] } end
      local x = lu_solve(perm, L, U, n, bcols, 1)
      local out = {}
      for i = 1, n do out[i] = x[i][1] end
      return vec_node(out)
    end
  end)
end

HP.solve = HP.solve_linear

return HP
