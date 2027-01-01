-- cas.sparse: 稀疏矩阵（CSR 三元组）构造、结构运算、数值分解与迭代求解（支持复数）
--
-- 节点表示约定:
--   * 稀疏矩阵节点: call("sparse_matrix", rows, cols, triplets)
--       rows/cols: 非负整数 num 节点;
--       triplets: n x 3 的 matrix 节点，每行 (row, column, value)，行列均 0 起始，
--                 按 (row, column) 升序、位置唯一（重复三元组在构造时求和合并）。
--     由 sparse_from_dense / sparse_from_triplets 产出；其余 sparse_* 均同时接受该节点与稠密 matrix 节点
--     （稠密 matrix 输入等价于 epsilon=0 转稀疏：绝对值/模为 0 的元素被丢弃）。
--   * 稠密结果（sparse_to_dense / sparse_multiply / sparse_solve / LU/QR/SVD 因子）用 matrix 节点，
--     向量用 vector 节点，标量用 num/float 节点。
--   * 结构运算（from_dense/from_triplets/transpose/scale/add/subtract/product）保持精确/符号 E.* 化简；
--     数值运算（solve/lu/qr/svd/diagnostics/rank/iterative）用 Lua double / 复数 double，输出 float 节点
--     （rank 为整数 num）。
--   * 下标/行列号全部 0 起始（与参考 CLI 一致）。
--
-- 复数约定（支持范围）:
--   * 稀疏条目可为实数节点、符号表达式或复数节点 complex(a,b) / 含虚数单位 I 的表达式
--     （如 1+2*I、2*I）。构造（from_dense / from_triplets / dense 输入）时，凡能被
--     cas.numeric.evaluate_complex 数值求值的复数条目，统一规范化为 complex(float re, float im)；
--     若虚部为 0 则退化为 float。实符号条目（如 x、sqrt(2)）保持原样，不影响旧行为。
--   * 结构运算遇到复数值条目按复数数值计算并输出 complex(re,im)/float；实条目仍走 E.* 精确化简
--     （因此旧测试/旧输出不变）。sparse_norm: 无复数条目时为 sqrt(sum v^2)（精确/符号保持原样）；
--     含复数条目时为 Hermitian Frobenius 范数 sqrt(sum |z_ij|^2)（float）。sparse_nonzero_count /
--     value 零判定对复数按 z==0 判定。sparse_rank 对含复数条目的矩阵走数值秩（不保证精确有理数消元）。
--   * sparse_solve / sparse_lu / sparse_qr / sparse_svd / sparse_diagnostics 均支持复矩阵：
--       lu: 复部分主元 LU；cholesky: 要求 Hermitian 正定 (A=L*L^H)，实矩阵仍要求对称正定；
--       qr: 复 Householder QR（Q 列酉正交，Q*R=A）；qr 求解/伪逆用复单边 Jacobi SVD（酉旋转）。
--     输出实矩阵时仍为 float 节点（与旧输出逐位一致），复结果使用 complex(re,im) 节点。
--   * sparse_iterative / sparse_operator 复数支持:
--       gmres / bicgstab / lsqr / lsmr: 任意复方阵或复矩形矩阵（Hermitian 内积，rmatvec 为 A^H）；
--       cg: 复数输入要求矩阵为 Hermitian 正定（非 Hermitian 报错 "Hermitian positive definite"）；
--       minres: 复数输入要求矩阵为 Hermitian（否则报错 "Hermitian"）。
--     右端项可为复数 vector；复解以 complex(re,im) 节点输出（实解仍为 float）。
--     迭代残差/范数等统计量始终为实数 float。
--
-- 导出函数:
--   sparse_from_dense(m, epsilon?) -> 稀疏节点
--       m: matrix 节点（或稀疏节点，原样规范化返回）；epsilon: 非负阈值（Lua number 或节点，默认 0），
--       保留 |value| > epsilon 的条目（复数按模；epsilon=0 时丢弃所有精确零）。
--   sparse_from_triplets(triplets, rows, cols) -> 稀疏节点
--       triplets: n x 3 matrix（或 n 个 {r,c,v} 的 Lua 数组 / 嵌套 vector）；rows, cols: 非负整数（number 或 num 节点）。
--       越界坐标抛错；重复 (row,column) 的值用 E.add/复数加法合并；显式给出的零值条目仍保留（与参考一致）。
--   sparse_to_dense(s) -> matrix(rows, cols) 节点（缺失位置为精确 0）
--   sparse_diagonal(s) -> vector(min(rows,cols)) 节点
--   sparse_element(s, i, j) -> 元素节点（缺失为 0）；i,j 为 0 起始整数；越界抛错
--   sparse_transpose(s) -> 稀疏节点（列数 x 行数；复矩阵不取共轭，即转置而非共轭转置）
--   sparse_norm(s) -> 节点: 实矩阵 sqrt(sum 存储值^2)（仅存储条目）；含复条目时 sqrt(sum |z|^2)
--   sparse_scale(s, scalar) -> 稀疏节点（保持结构，全部存储值乘以标量；标量可为复数）
--   sparse_add(a, b) -> 稀疏节点（并集结构，缺失视为 0；合取位置全部保留，即使和为 0）
--   sparse_subtract(a, b) -> 稀疏节点（同上）
--   sparse_product(a, b) -> 稀疏节点（稀疏矩阵乘积；a.cols==b.rows；结构=实际参与乘加的列位置，即使抵消为 0 也保留）
--   sparse_multiply(a, right) -> vector 或 matrix 节点（稠密）；right: vector(n) 或 matrix(n, w)；
--       若 right 为稀疏节点/稀疏 call 则返回稀疏乘积节点（等价 sparse_product）。
--   sparse_solve(s, rhs, method?) -> vector 或 matrix 节点（与 rhs 形状一致，实数解 float / 复数解 complex）；method 缺省 "lu"
--       method: "lu"(默认) | "cholesky" | "qr"。
--       lu: 方阵，部分主元 LU（支持复数）；奇异抛错。cholesky: 方阵 Hermitian 正定 (A=L*L^H)；
--       非 Hermitian/非对称 或 非正定抛错。qr: 任意 m x n，最小范数最小二乘解（SVD 伪逆实现；奇异值阈值
--       max(m,n)*1e-13*sigma_max），支持复矩阵。
--   sparse_lu(s) -> call("lu", P, L, U)；P,L,U 为稠密 matrix 节点（n x n），满足 P*A = L*U（L 单位下三角）。
--       部分主元；奇异矩阵仍返回分解（零主元列对应 U 对角 0、乘子 0），不抛错。支持复数（复 U/L）。
--   sparse_qr(s) -> call("qr", Q, R)；Q 为 m x r 稠密 matrix（列酉正交），R 为 r x n 上三角，Q*R = A，
--       r = 数值秩（行范数 > max(m,n)*1e-13*maxabs 的行数）；r=0 时 Q 为 m x 1（Q[1][1]=1）、R 为 1 x n 零阵。
--       支持复矩阵（Q^H Q = I_r）。
--   sparse_rank(s) -> 整数 num 节点。实矩阵：存储值均为有理/浮点常量时用精确有理数稀疏高斯消元；
--       含符号条目时把每个不同结构键的符号条目替换为互异小有理数后做精确消元（泛型秩假设）。
--       含复数条目的矩阵：按 |value| 部分主元的数值高斯消元求秩（阈值 max(m,n)*1e-12*maxabs）。
--   sparse_stored_count(s) -> 整数 num 节点（存储条目数，含显式零）
--   sparse_nonzero_count(s) -> 整数 num 节点（存储条目中值 != 0 的个数；复数按 z!=0；符号条目保守计为非零）
--   sparse_svd(s, max_sweeps?) -> call("svd", U, sigma, Vt, sweeps)；  max_sweeps 缺省 60
--       U: m x k 稠密 matrix，sigma: vector(k)（降序奇异值，实数非负），Vt: k x n 稠密 matrix，k=min(m,n)，
--       A = U*diag(sigma)*Vt（复矩阵时 Vt = V^H，U/Vt 元素为 complex）；sweeps 为实际发生旋转的扫描轮数
--       （整数 num）。实矩阵用实数单边 Jacobi；复矩阵用酉旋转单边 Jacobi（Hermitian 内积）。max_sweeps 默认 60；
--       达到上限仍未收敛抛错。零奇异值对应的 U 列留零（不补全正交基）。
--   sparse_diagnostics(s, max_sweeps?, tolerance?) -> call("diagnostics", rank, cutoff, condition)
--       rank: 整数 num（sigma > cutoff 的个数）；cutoff: float；condition: float 或 inf(1)。
--       tolerance<=0/nil 时 cutoff = sigma_max * 1e-14 * max(m,n)（对应参考 15 位精度）；否则 cutoff=tolerance。
--       仅当所有 k 个奇异值都 > cutoff 时 condition = sigma_max/sigma_min，否则 inf(1)。支持复矩阵。
--   sparse_same_structure(a, b) -> bool 节点。rows/cols 相同、存储位置序列相同且对应值结构相同（Nd.key 相等）。
--       复数条目规范化后按 complex(float,float) 比较（complex(1,2)、1+2*I 视为同一结构）。
--   sparse_hash(s) -> 字符串（十进制无符号 64 位）。对 rows, cols, 条目数及每个 (row,col,value 结构键) 做 FNV-1a。
--   sparse_iterative(s, rhs, opts) -> call("iterative", solution, converged, iterations, initial_residual,
--                                       final_residual, termination, solution_norm, normal_residual, status)
--       rhs: vector(m) 节点（可为复数）；solution: vector(n) 实数 float 或复数 complex；
--       converged: bool；iterations: num；termination: sym("residual"|"stationary"|"iteration_limit"|
--       "breakdown"|"stagnation")；normal_residual = ||A^H (b - A x)||_2；status: num（0=收敛, 1=未收敛）。
--       opts 字段（Lua table）:
--         method: "cg"|"bicgstab"|"gmres"|"minres"|"lsqr"|"lsmr"（必填）
--         preconditioner: "none"(默认)|"jacobi"|"ilu0"|"ilut"|"ilutp"|"ssor"
--         absolute_tolerance / atol（默认 1e-12），relative_tolerance / rtol（默认 1e-8）
--         maximum_iterations / max_iterations（默认 1000），restart（默认 min(n,30)）
--         drop_tolerance（ILUT/ILUTP 默认 1e-4；相对行范数 |val| < drop*||row|| 丢弃）
--         maximum_fill（ILUT/ILUTP 每行 L/U 各最多保留列数，默认 20）
--         pivot_tolerance（ILUT/ILUTP：>0 时启用列主元，且 |pivot| < pivot_tolerance*行范数 视为小主元；默认 0，
--                           preconditioner="ilutp" 默认 1e-12）
--         pivoting（布尔；显式启用 ILUT 列主元；pivot_tolerance>0 时自动启用；ILU0 不做换列）
--         diagonal_shift（非负；主元为 0 或小于 pivot_tolerance 阈值时加到对角元，处理零主元；默认 0）
--         ssor_omega / omega（SSOR 松弛因子，默认 1.0，要求 0 < omega < 2）
--         symmetric_ilu（布尔，默认 false；MINRES + ilu0/ilut/ilutp 必须显式设为 true）
--         initial: 初始猜测 vector(n)（默认零向量；可为复数）
--       收敛判据: cg/bicgstab/gmres/minres: ||b-Ax||_2 <= atol + rtol*||b-Ax0||_2；
--                 lsqr/lsmr: ||A^H(b-Ax)||_2 <= atol + rtol*||A^H(b-Ax0)||_2（最小范数最小二乘修正）。
--       cg: Hermitian 正定（实对称正定；复数输入校验 Hermitian，非 Hermitian 抛错）；
--           任意预条件子（按参考；预条件子需为 Hermitian 正定才保证收敛）。
--       minres: 对称（复数：Hermitian，校验）。默认预条件 none/jacobi/ssor：
--           jacobi 要求全正对角（实/复对角实部正），none/jacobi 用对称缩放/相容的对称预条件；
--           ssor 要求矩阵对称/Hermitian 且对角正（M 为对称正定 SSOR 预条件），用预条件 Lanczos 求解；
--           ilu0/ilut/ilutp 需 opts.symmetric_ilu=true，且校验矩阵对称/Hermitian、无列主元、因子满足
--           U = D L^H 且 D 实正（对称正定 ILU）；否则抛错（未设 symmetric_ilu 时错误信息含
--           "MINRES supports only ..."）。
--       bicgstab/gmres 需方阵（支持复矩阵）；lsqr/lsmr 接受任意 m x n（仅支持 preconditioner none）。
--       ssor 预条件子: M = 1/(omega*(2-omega)) * (D+omega*L) * D^{-1} * (D+omega*U)（L/U 为严格下/上三角），
--           可用于 cg/bicgstab/gmres；矩阵对称/Hermitian 且 D 正时 M 对称正定，可用于 MINRES。
--       ILU 预条件子: 无换主元 ILU0 与带列主元/丢弃/填充上限/对角位移的 ILUT/ILUTP；复数同样适用。
--           列主元通过置换列实现，apply 时还原；奇异主元在未提供 diagonal_shift 时报 "zero pivot"。
--   sparse_operator(s, rhs, opts) -> 与 sparse_iterative 完全相同（按行执行 A*x / A^H*y 的算子形式，
--       复用 sparse_iterative 的实现与返回格式）。
--
-- 说明/限制: “双精度”迭代与分解结果为 float 节点（复数为 complex 节点）；其余精确运算基于 E.* 化简。
--   复数支持覆盖数值求值可处理的表达式（不支持的符号如未实现的 conjugate(...) 复数表达式保持原样，
--   数值层会报清晰的求值错误）；复矩阵的精确符号结构运算遇到无法求值的混合条目时保留 E.* 表达式。
--   复数 CG/MINRES 需 Hermitian；复 Cholesky 需 Hermitian 正定；MINRES + ILU 需 symmetric_ilu=true 且
--   预条件对称正定；ILU0 不换主元；LSQR/LSMR 仅 none；复数秩为数值秩（精确有理数路径仅实矩阵）。

local E = require("cas.expr")
local N = require("cas.numbers")
local R = N.R
local Nd = require("cas.node")

local S = {}

-- 抛出带模块前缀的错误（msg: string -> 不返回；level 2 使报错位置指向调用方）
local function fail(msg) error("cas.sparse: " .. msg, 2) end

------------------------------------------------------------------------------
-- 复数辅助（内部数值层: Lua number 表示实数, {re=,im=} 表示复数）
------------------------------------------------------------------------------

local Num = require("cas.numeric")

-- 复加法，number 视为实数、{re,im} 视为复数（a, b: number|{re,im} -> number|{re,im}）
local function cadd(a, b)
  if type(a) == "number" then
    if type(b) == "number" then return a + b end
    return { re = a + b.re, im = b.im }
  elseif type(b) == "number" then
    return { re = a.re + b, im = a.im }
  end
  return { re = a.re + b.re, im = a.im + b.im }
end

-- 复减法（a, b: number|{re,im} -> number|{re,im}）
local function csub(a, b)
  if type(a) == "number" then
    if type(b) == "number" then return a - b end
    return { re = a - b.re, im = -b.im }
  elseif type(b) == "number" then
    return { re = a.re - b, im = a.im }
  end
  return { re = a.re - b.re, im = a.im - b.im }
end

-- 复取负（a: number|{re,im} -> number|{re,im}）
local function cneg(a)
  if type(a) == "number" then return -a end
  return { re = -a.re, im = -a.im }
end

-- 复乘法，按操作数类型展开为实数乘或复数乘（a, b: number|{re,im} -> number|{re,im}）
local function cmul(a, b)
  if type(a) == "number" then
    if type(b) == "number" then return a * b end
    return { re = a * b.re, im = a * b.im }
  elseif type(b) == "number" then
    return { re = a.re * b, im = a.im * b }
  end
  return { re = a.re * b.re - a.im * b.im, im = a.re * b.im + a.im * b.re }
end

-- 复除法；除数为复数时先求 1/b = conj(b)/|b|^2 再相乘，减少除法次数（a, b: number|{re,im} -> number|{re,im}）
local function cdiv(a, b)
  if type(a) == "number" and type(b) == "number" then return a / b end
  if type(b) == "number" then
    return { re = a.re / b, im = a.im / b }
  end
  local den = b.re * b.re + b.im * b.im
  local br, bi = b.re / den, -b.im / den
  if type(a) == "number" then
    return { re = a * br, im = a * bi }
  end
  return { re = a.re * br - a.im * bi, im = a.re * bi + a.im * br }
end

-- 复共轭，实数原样返回（a: number|{re,im} -> number|{re,im}）
local function cconj(a)
  if type(a) == "number" then return a end
  return { re = a.re, im = -a.im }
end

-- 复数模 |a|（a: number|{re,im} -> number 非负实数）
local function cabs(a)
  if type(a) == "number" then return math.abs(a) end
  return math.sqrt(a.re * a.re + a.im * a.im)
end

-- 复数模平方 |a|^2，供范数与内积累加，免去逐项开方（a: number|{re,im} -> number）
local function csqabs(a)
  if type(a) == "number" then return a * a end
  return a.re * a.re + a.im * a.im
end

-- 取实部（a: number|{re,im} -> number）
local function creal(a)
  if type(a) == "number" then return a end
  return a.re
end

-- 取虚部，实数视为 0（a: number|{re,im} -> number）
local function cimag(a)
  if type(a) == "number" then return 0.0 end
  return a.im
end

-- 判断数值是否为零（a: number|{re,im} -> boolean）
local function czero(a)
  if type(a) == "number" then return a == 0 end
  return a.re == 0 and a.im == 0
end

-- 递归判断表达式节点是否含虚数单位 I 或 complex(...) 调用，用于决定是否走复数数值路径
-- @param v any 待检查的值（通常为表达式节点）
-- @return boolean 含复数标记时为 true
local function node_has_I(v)
  if type(v) ~= "table" or type(v.k) ~= "string" then return false end
  if v.k == "sym" then return v.name == "I" end
  if v.k == "call" then
    if v.name == "complex" then return true end
    local args = v.args
    if args then
      for i = 1, #args do
        if node_has_I(args[i]) then return true end
      end
    end
    return false
  end
  local ch = Nd.children(v)
  for i = 1, #ch do
    if node_has_I(ch[i]) then return true end
  end
  return false
end

-- 由实部/虚部构造结果节点：虚部为 0 退化为 float，否则 complex(float, float)
-- @param re number 实部
-- @param im number 虚部
-- @return node float 节点或 complex(...) 调用节点
local function complex_node(re, im)
  if re == 0 then re = 0.0 end
  if im == 0 then return E.float(re) end
  return E.call("complex", E.float(re), E.float(im))
end

-- 规范化稀疏条目：可数值求值的复数条目转成 complex(float, float) 或实 float，实符号条目原样保留
-- @param v node 条目值节点
-- @return node 规范化后的节点
local function normalize_value(v)
  if node_has_I(v) then
    local ok, z = pcall(Num.evaluate_complex, v)
    if ok then return complex_node(z[1], z[2]) end
  end
  return v
end

-- 结构运算的复数分流：任一操作数含复数标记时尝试数值求值，供 val_* 决定走数值还是 E.* 化简
-- @param a node 左操作数节点
-- @param b node 右操作数节点
-- @return table|nil, table|nil 两个复数值 {re, im}；不涉及复数或任一无法求值时返回 nil
local function eval_complex_pair(a, b)
  if node_has_I(a) or node_has_I(b) then
    local oka, za = pcall(Num.evaluate_complex, a)
    if not oka then return nil end
    local okb, zb = pcall(Num.evaluate_complex, b)
    if not okb then return nil end
    return za, zb
  end
  return nil
end

-- 结构运算用的值加法：涉及复数时数值相加，否则走 E.add 精确化简
-- @param a node 左操作数节点
-- @param b node 右操作数节点
-- @return node 结果节点
local function val_add(a, b)
  local za, zb = eval_complex_pair(a, b)
  if za then return complex_node(za[1] + zb[1], za[2] + zb[2]) end
  return E.add(a, b)
end

-- 结构运算用的值减法：涉及复数时数值相减，否则走 E.sub 精确化简
-- @param a node 左操作数节点
-- @param b node 右操作数节点
-- @return node 结果节点
local function val_sub(a, b)
  local za, zb = eval_complex_pair(a, b)
  if za then return complex_node(za[1] - zb[1], za[2] - zb[2]) end
  return E.sub(a, b)
end

-- 结构运算用的值乘法：涉及复数时数值相乘，否则走 E.mul 精确化简
-- @param a node 左操作数节点
-- @param b node 右操作数节点
-- @return node 结果节点
local function val_mul(a, b)
  local za, zb = eval_complex_pair(a, b)
  if za then
    return complex_node(za[1] * zb[1] - za[2] * zb[2], za[1] * zb[2] + za[2] * zb[1])
  end
  return E.mul(a, b)
end

-- 结构运算用的值取负：含复数标记时数值取负，否则走 E.neg
-- @param a node 操作数节点
-- @return node 结果节点
local function val_neg(a)
  if node_has_I(a) then
    local ok, za = pcall(Num.evaluate_complex, a)
    if ok then return complex_node(-za[1], -za[2]) end
  end
  return E.neg(a)
end

-- 把数值输入读成 Lua 数值：实数返回 number，复数或含 I 表达式返回 {re, im}，非有限值报错
-- @param x number|node 待读取的数值或节点
-- @param what string|nil 报错前缀（默认 "value"）
-- @return number|table Lua number 或 {re, im}
local function to_cval(x, what)
  local who = what or "value"
  if type(x) == "number" then
    if x ~= x or x == math.huge or x == -math.huge then
      fail(who .. ": requires finite values")
    end
    return x
  end
  if type(x) == "table" and type(x.k) == "string" then
    if x.k == "num" then
      local v = R.to_number(x.r)
      if v ~= v or v == math.huge or v == -math.huge then fail(who .. ": requires finite values") end
      return v
    elseif x.k == "float" then
      local v = x.v
      if v ~= v or v == math.huge or v == -math.huge then fail(who .. ": requires finite values") end
      return v
    end
    if node_has_I(x) then
      local ok, z = pcall(Num.evaluate_complex, x)
      if not ok then fail(who .. ": cannot evaluate complex value " .. E.tostring(x)) end
      if z[1] ~= z[1] or z[2] ~= z[2] or z[1] == math.huge or z[1] == -math.huge
        or z[2] == math.huge or z[2] == -math.huge then
        fail(who .. ": requires finite values")
      end
      if z[2] == 0 then return z[1] end
      return { re = z[1], im = z[2] }
    end
    local ok, z = pcall(Num.evaluate_complex, x)
    if ok then
      if z[1] ~= z[1] or z[2] ~= z[2] or z[1] == math.huge or z[1] == -math.huge
        or z[2] == math.huge or z[2] == -math.huge then
        fail(who .. ": requires finite values")
      end
      if z[2] == 0 then return z[1] end
      return { re = z[1], im = z[2] }
    end
    local ok2, r = pcall(Num.evaluate_number, x)
    if not ok2 or type(r) ~= "number" then
      fail(who .. ": expected a real or complex numeric value, got " .. E.tostring(x))
    end
    if r ~= r or r == math.huge or r == -math.huge then fail(who .. ": requires finite values") end
    return r
  end
  fail(who .. ": expected a number or numeric node")
end

------------------------------------------------------------------------------
-- 基础工具
------------------------------------------------------------------------------

local jacobi_svd -- 前置声明：实数单边 Jacobi SVD，定义见后面的 SVD 段落
local complex_jacobi_svd -- 前置声明：复数单边 Jacobi SVD

-- 判断值是否为表达式节点，即带字符串类型标记 k 的 table（x: any -> boolean）
local function is_node(x) return type(x) == "table" and type(x.k) == "string" end

-- 把 Lua number 或整数 num 节点转成 Lua 整数，非整数或越界报错
-- @param x number|node 输入值
-- @param what string 报错前缀
-- @return number Lua 整数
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

-- 标量节点强制转换：接受数字、字符串、标量节点，拒绝矩阵/向量/稀疏节点
-- @param x number|string|node 输入
-- @param who string 报错前缀
-- @return node 标量节点
local function coerce_scalar(x, who)
  if type(x) == "number" then return E.num(x) end
  if type(x) == "string" then return E.parse(x) end
  if is_node(x) then
    if x.k == "vector" or x.k == "matrix" then fail(who .. ": expected a scalar, got " .. x.k) end
    if x.k == "call" and x.name == "sparse_matrix" then fail(who .. ": expected a scalar, got sparse matrix") end
    return x
  end
  fail(who .. ": expected a scalar expression")
end

-- 把 number 或实数值节点转成 Lua double；无法求值或非有限值报错
-- @param x number|node 输入
-- @param what string|nil 报错前缀
-- @return number 有限的 Lua double
local function to_num(x, what)
  local v
  if type(x) == "number" then v = x
  elseif is_node(x) then
    if x.k == "num" then v = R.to_number(x.r)
    elseif x.k == "float" then v = x.v
    else
      local ok, r = pcall(function() return N.evaluate_number(x) end)
      if not ok or type(r) ~= "number" then
        fail((what or "value") .. ": expected a real numeric value, got " .. E.tostring(x))
      end
      v = r
    end
  else
    fail((what or "value") .. ": expected a number or numeric node")
  end
  if v ~= v or v == math.huge or v == -math.huge then
    fail((what or "value") .. ": requires finite real values")
  end
  return v
end

-- 把 double 转成精确有理数：先用 "%.17g" 十进制展开，再交给 R.from_string 解析
-- @param x number 有限 double
-- @return 精确有理数（R 表示）
local function double_to_rat(x)
  if x ~= x or x == math.huge or x == -math.huge then
    fail("cannot convert non-finite value to exact rational")
  end
  if x == 0 then return R.rat(0, 1) end
  local s = string.format("%.17g", x)
  -- 指数形式先手工展开成普通十进制串，因为 R.from_string 只接受定点表示
  if s:find("[eE]") then
    local mant, exp = s:match("^(.-)[eE]([+-]?%d+)$")
    exp = tonumber(exp)
    local neg = false
    if mant:sub(1, 1) == "-" then neg = true; mant = mant:sub(2) end
    local ip, fp = mant:match("^(%d*)%.?(%d*)$")
    local digits = ip .. fp
    local point = #ip + exp
    if point <= 0 then
      s = "0." .. string.rep("0", -point) .. digits
    elseif point >= #digits then
      s = digits .. string.rep("0", point - #digits)
    else
      s = digits:sub(1, point) .. "." .. digits:sub(point + 1)
    end
    if neg then s = "-" .. s end
  end
  local ok, r = pcall(R.from_string, s)
  if not ok then fail("cannot convert value to exact rational") end
  return r
end

-- 判断节点值是否为零：num 看有理数、float 看 ==0，含 I 的表达式按复数求值，无法求值视为非零
-- @param v node 条目值节点
-- @return boolean 值为零时为 true；无法求值的符号条目视为非零
local function value_is_zero(v)
  if v.k == "num" then return R.is_zero(v.r) end
  if v.k == "float" then return v.v == 0 end
  if node_has_I(v) then
    local ok, z = pcall(Num.evaluate_complex, v)
    if ok then return z[1] == 0 and z[2] == 0 end
    return false
  end
  return false
end

-- 判断节点值是否非零：能数值求值的按数值判定，无法求值的符号条目保守视为非零
-- @param v node 条目值节点
-- @return boolean 非零或无法求值的符号条目为 true
local function value_nonzero(v)
  if v.k == "num" then return not R.is_zero(v.r) end
  if v.k == "float" then return v.v ~= 0 end
  if node_has_I(v) then
    local ok, z = pcall(Num.evaluate_complex, v)
    if ok then return z[1] ~= 0 or z[2] ~= 0 end
    return true -- 无法求值的复数符号条目保守视为非零
  end
  local ok, r = pcall(function() return N.evaluate_number(v) end)
  if ok and type(r) == "number" and r == r then return r ~= 0 end
  return true -- 符号条目保守视为非零
end

-- 取节点值的模（供 epsilon 阈值筛选）：num/float 取绝对值，其余尝试复数求值
-- @param v node 条目值节点
-- @return number|nil 非负实数模；无法求值返回 nil
local function value_magnitude(v)
  if v.k == "num" then return math.abs(R.to_number(v.r)) end
  if v.k == "float" then return math.abs(v.v) end
  local ok, z = pcall(Num.evaluate_complex, v)
  if ok and type(z) == "table" and type(z[1]) == "number" then
    return math.sqrt(z[1] * z[1] + z[2] * z[2])
  end
  return nil
end

------------------------------------------------------------------------------
-- 稀疏内部表示 { rows, cols, entries = { {r=0based, c=0based, v=node}, ... } }
------------------------------------------------------------------------------

-- 校验坐标范围与节点类型，按 (r, c) 排序并合并重复位置（值相加），返回内部稀疏对象
-- @param rows number 行数（非负整数）
-- @param cols number 列数（非负整数）
-- @param entries table {r, c, v} 列表，r/c 为 0 起始整数
-- @param who string|nil 报错前缀（默认 "sparse"）
-- @return table { rows, cols, entries }，entries 按 (r, c) 升序且位置唯一
local function canonicalize(rows, cols, entries, who)
  who = who or "sparse"
  if rows < 0 or cols < 0 then fail(who .. ": invalid sparse dimensions") end
  local list = {}
  for i = 1, #entries do
    local e = entries[i]
    if e.r < 0 or e.r >= rows or e.c < 0 or e.c >= cols then
      fail(who .. ": sparse coordinate out of range")
    end
    if not is_node(e.v) then fail(who .. ": sparse entries must be expression nodes") end
    list[i] = { r = e.r, c = e.c, v = normalize_value(e.v) }
  end
  table.sort(list, function(a, b)
    if a.r ~= b.r then return a.r < b.r end
    return a.c < b.c
  end)
  local merged, n = {}, 0
  -- 排序后同一坐标必然相邻，只需与结果末项比较并累加，完成重复三元组合并
  for i = 1, #list do
    local e = list[i]
    if n > 0 and merged[n].r == e.r and merged[n].c == e.c then
      merged[n].v = E.add(merged[n].v, e.v)
    else
      n = n + 1
      merged[n] = { r = e.r, c = e.c, v = e.v }
    end
  end
  return { rows = rows, cols = cols, entries = merged }
end

-- 把三元组输入解析为 entries 列表：支持 n x 3 matrix、由三元 vector/1 x 3 matrix 组成的行列表、Lua 嵌套数组
-- @param node node|table 三元组输入
-- @param who string 报错前缀
-- @return table {r, c, v} 列表（坐标尚未做范围检查）
local function parse_triplets_node(node, who)
  local entries = {}
  if type(node) == "table" and node.k == "matrix" then
    if node.cols ~= 3 then fail(who .. ": sparse triplets require a three-column matrix") end
    local items = node.items
    for i = 0, node.rows - 1 do
      local r = as_int(items[3 * i + 1], "triplet row")
      local c = as_int(items[3 * i + 2], "triplet column")
      local v = items[3 * i + 3]
      if not is_node(v) then fail(who .. ": triplet value must be an expression node") end
      entries[#entries + 1] = { r = r, c = c, v = v }
    end
    return entries
  end
  if type(node) == "table" and node.k == "vector" then
    local items = node.items
    for i = 1, #items do
      local row = items[i]
      local triple
      if type(row) == "table" and row.k == "vector" and #row.items == 3 then
        triple = row.items
      elseif type(row) == "table" and row.k == "matrix" and row.rows == 1 and row.cols == 3 then
        triple = row.items
      elseif type(row) == "table" and row.k == nil and #row == 3 then
        triple = row
      else
        fail(who .. ": each triplet must be a 3-element vector (row, column, value)")
      end
      local v = triple[3]
      if type(v) == "number" then v = E.num(v) end
      entries[#entries + 1] = { r = as_int(triple[1], "triplet row"), c = as_int(triple[2], "triplet column"), v = v }
    end
    return entries
  end
  if type(node) == "table" and node.k == nil then
    for i = 1, #node do
      local triple = node[i]
      if type(triple) ~= "table" or #triple ~= 3 then
        fail(who .. ": each triplet must be a 3-element array {row, column, value}")
      end
      local v = triple[3]
      if type(v) == "number" then v = E.num(v) end
      entries[#entries + 1] = { r = as_int(triple[1], "triplet row"), c = as_int(triple[2], "triplet column"), v = v }
    end
    return entries
  end
  fail(who .. ": triplets must be a three-column matrix (row, column, value)")
end

-- 把内部稀疏对象转回 sparse_matrix 调用节点，三元组按 n x 3 matrix 行优先排布
-- @param sp table 内部稀疏对象
-- @return node call("sparse_matrix", rows, cols, triplets) 节点
local function snode(sp)
  local items = {}
  local idx = 0
  for i = 1, #sp.entries do
    local e = sp.entries[i]
    items[idx + 1] = E.num(e.r)
    items[idx + 2] = E.num(e.c)
    items[idx + 3] = e.v
    idx = idx + 3
  end
  local trip = E.matrix(#sp.entries, 3, items)
  return E.call("sparse_matrix", E.num(sp.rows), E.num(sp.cols), trip)
end

-- 把稠密 matrix 节点转为内部稀疏对象，按 eps 丢弃绝对值/模不大于阈值的条目
-- @param m node matrix 节点
-- @param eps number 非负阈值（0 表示只丢精确零）
-- @return table 内部稀疏对象
local function dense_to_sparse_obj(m, eps)
  if type(m) ~= "table" or m.k ~= "matrix" then fail("sparse conversion requires a matrix") end
  local rows, cols, items = m.rows, m.cols, m.items
  local entries = {}
  for i = 0, rows - 1 do
    for j = 0, cols - 1 do
      local v = items[i * cols + j + 1]
      local keep
      -- eps=0 时只丢精确零；正阈值按模比较，无法求模的符号条目保守保留
      if eps <= 0 then
        keep = not value_is_zero(v)
      else
        local mag = value_magnitude(v)
        if mag ~= nil then
          keep = mag > eps
        else
          keep = not value_is_zero(v) -- 无法数值求值的符号条目保守保留
        end
      end
      if keep then entries[#entries + 1] = { r = i, c = j, v = v } end
    end
  end
  return canonicalize(rows, cols, entries, "sparse_from_dense")
end

-- 把任意稀疏输入（sparse_matrix 调用节点或稠密 matrix 节点）解析为内部稀疏对象
-- @param x node 输入节点
-- @param who string|nil 报错前缀（默认 "sparse"）
-- @return table 内部稀疏对象
local function as_sparse(x, who)
  who = who or "sparse"
  if type(x) ~= "table" or type(x.k) ~= "string" then
    fail(who .. ": expected a sparse_matrix or matrix node")
  end
  if x.k == "matrix" then
    -- 稠密输入等价于 epsilon=0 转稀疏
    return dense_to_sparse_obj(x, 0)
  end
  if x.k == "call" and x.name == "sparse_matrix" then
    local args = x.args
    if #args ~= 3 then fail(who .. ": malformed sparse_matrix node") end
    local rows = as_int(args[1], "sparse rows")
    local cols = as_int(args[2], "sparse columns")
    local entries = parse_triplets_node(args[3], who)
    return canonicalize(rows, cols, entries, who)
  end
  fail(who .. ": expected a sparse_matrix or matrix node, got " .. tostring(x.k))
end

-- 建立存储位置查找表，键为 r*cols + c（0 起始）
-- @param sp table 内部稀疏对象
-- @return table<number, node> 位置键 -> 值节点
local function lookup_of(sp)
  local map = {}
  for i = 1, #sp.entries do
    local e = sp.entries[i]
    map[e.r * sp.cols + e.c] = e.v
  end
  return map
end

------------------------------------------------------------------------------
-- 构造 / 转换 / 结构运算
------------------------------------------------------------------------------

-- 稠密矩阵转稀疏：丢弃绝对值/模不大于 epsilon 的条目；输入已是稀疏节点时规范化后返回
-- @param m node matrix 节点或 sparse_matrix 节点
-- @param epsilon number|node|nil 非负阈值（默认 0，仅丢弃精确零）
-- @return node sparse_matrix 调用节点
function S.sparse_from_dense(m, epsilon)
  local eps = 0
  if epsilon ~= nil then
    eps = to_num(epsilon, "sparse_from_dense epsilon")
    if eps < 0 then fail("sparse_from_dense: epsilon must be nonnegative") end
  end
  if type(m) ~= "table" or m.k ~= "matrix" then
    -- 接受已是稀疏节点的输入：规范化后返回
    if type(m) == "table" and m.k == "call" and m.name == "sparse_matrix" then
      return snode(as_sparse(m, "sparse_from_dense"))
    end
    fail("sparse_from_dense: expected a matrix node")
  end
  return snode(dense_to_sparse_obj(m, eps))
end

-- 由 (row, column, value) 三元组构造稀疏矩阵，重复位置按值和合并，越界坐标报错
-- @param triplets node|table n x 3 matrix、三元 vector 列表或 Lua 嵌套数组
-- @param rows number|node 非负行数
-- @param cols number|node 非负列数
-- @return node sparse_matrix 调用节点
function S.sparse_from_triplets(triplets, rows, cols)
  local nr = as_int(rows, "sparse rows")
  local nc = as_int(cols, "sparse columns")
  local entries = parse_triplets_node(triplets, "sparse_from_triplets")
  return snode(canonicalize(nr, nc, entries, "sparse_from_triplets"))
end

-- 稀疏矩阵转稠密矩阵，缺失位置填精确 0
-- @param s node 稀疏或稠密输入
-- @return node matrix(rows, cols) 节点
function S.sparse_to_dense(s)
  local sp = as_sparse(s, "sparse_to_dense")
  local total = sp.rows * sp.cols
  local flat = {}
  for i = 1, total do flat[i] = E.num(0) end
  for i = 1, #sp.entries do
    local e = sp.entries[i]
    flat[e.r * sp.cols + e.c + 1] = e.v
  end
  return E.matrix(sp.rows, sp.cols, flat)
end

-- 取主对角线元素，长度 min(rows, cols)，缺失位置为 0
-- @param s node 稀疏或稠密输入
-- @return node vector(min(rows, cols)) 节点
function S.sparse_diagonal(s)
  local sp = as_sparse(s, "sparse_diagonal")
  local map = lookup_of(sp)
  local n = math.min(sp.rows, sp.cols)
  local out = {}
  for i = 0, n - 1 do
    out[i + 1] = map[i * sp.cols + i] or E.num(0)
  end
  return E.vector(out)
end

-- 读取单个元素，缺失为 0；行列下标 0 起始，越界报错
-- @param s node 稀疏或稠密输入
-- @param i number|node 行下标（0 起始整数）
-- @param j number|node 列下标（0 起始整数）
-- @return node 元素值节点
function S.sparse_element(s, i, j)
  local sp = as_sparse(s, "sparse_element")
  local r = as_int(i, "sparse row")
  local c = as_int(j, "sparse column")
  if r < 0 or r >= sp.rows or c < 0 or c >= sp.cols then
    fail("sparse_element: sparse coordinate out of range")
  end
  local map = lookup_of(sp)
  return map[r * sp.cols + c] or E.num(0)
end

-- 稀疏转置（交换行列，不取共轭；复矩阵得到的是转置而非共轭转置）
-- @param s node 稀疏或稠密输入
-- @return node sparse_matrix 调用节点（cols x rows）
function S.sparse_transpose(s)
  local sp = as_sparse(s, "sparse_transpose")
  local entries = {}
  for i = 1, #sp.entries do
    local e = sp.entries[i]
    entries[i] = { r = e.c, c = e.r, v = e.v }
  end
  return snode(canonicalize(sp.cols, sp.rows, entries, "sparse_transpose"))
end

-- 稀疏 Frobenius 范数：无复数条目时为 sqrt(sum v^2) 并保持精确/符号化简，含复数条目时为 sqrt(sum |z|^2)
-- @param s node 稀疏或稠密输入
-- @return node num/float 或符号根式节点
function S.sparse_norm(s)
  local sp = as_sparse(s, "sparse_norm")
  local any_complex = false
  -- 只要存在含 I 的条目就切换到 Hermitian 范数 sqrt(sum |z|^2) 口径
  for i = 1, #sp.entries do
    if node_has_I(sp.entries[i].v) then any_complex = true; break end
  end
  if any_complex then
    -- 复矩阵 Frobenius 范数: sqrt(sum |z_ij|^2)
    local acc = nil
    for i = 1, #sp.entries do
      local v = sp.entries[i].v
      local term
      local ok, z = pcall(Num.evaluate_complex, v)
      if ok and type(z) == "table" then
        local mag2 = z[1] * z[1] + z[2] * z[2]
        if mag2 ~= 0 then term = E.float(mag2) end
      elseif v.k == "num" or v.k == "float" then
        term = E.mul(v, v)
      else
        -- 符号实条目保守按其平方处理（无法混合求值）
        local okn, rn = pcall(function() return N.evaluate_number(v) end)
        if okn and type(rn) == "number" then term = E.float(rn * rn) else term = E.mul(v, v) end
      end
      if term ~= nil then
        acc = (acc == nil) and term or E.add(acc, term)
      end
    end
    if acc == nil then return E.num(0) end
    return E.sqrt(acc)
  end
  local acc = E.num(0)
  for i = 1, #sp.entries do
    local v = sp.entries[i].v
    acc = E.add(acc, E.mul(v, v))
  end
  return E.sqrt(acc)
end

-- 稀疏数值缩放：保持结构不变，所有存储值乘以标量（标量可为复数）
-- @param s node 稀疏或稠密输入
-- @param scalar number|string|node 标量
-- @return node sparse_matrix 调用节点
function S.sparse_scale(s, scalar)
  local sp = as_sparse(s, "sparse_scale")
  local c = coerce_scalar(scalar, "sparse_scale")
  local entries = {}
  for i = 1, #sp.entries do
    local e = sp.entries[i]
    entries[i] = { r = e.r, c = e.c, v = val_mul(e.v, c) }
  end
  return snode(canonicalize(sp.rows, sp.cols, entries, "sparse_scale"))
end

-- 归并两个已按 (r, c) 排序的稀疏条目表，对并集的每个位置调用 combine 生成结果值；形状不同报错
-- @param A table 左稀疏对象
-- @param B table 右稀疏对象
-- @param combine function 接收 (左条目|nil, 右条目|nil)，返回该位置的值节点
-- @param who string 报错前缀
-- @return table 规范化后的稀疏对象
local function combine_entries(A, B, combine, who)
  if A.rows ~= B.rows or A.cols ~= B.cols then
    fail(who .. ": sparse matrix shapes differ")
  end
  local out, n = {}, 0
  local i, j = 1, 1
  local ae, be = A.entries, B.entries
  -- 双指针归并：按 (r, c) 字典序取较小的一侧；坐标相等时两侧合并为同一位置
  while i <= #ae or j <= #be do
    local av, bv = ae[i], be[j]
    if bv == nil or (av ~= nil and (av.r < bv.r or (av.r == bv.r and av.c < bv.c))) then
      n = n + 1; out[n] = { r = av.r, c = av.c, v = combine(av, nil) }; i = i + 1
    elseif av == nil or (bv.r < av.r or (bv.r == av.r and bv.c < av.c)) then
      n = n + 1; out[n] = { r = bv.r, c = bv.c, v = combine(nil, bv) }; j = j + 1
    else
      n = n + 1; out[n] = { r = av.r, c = av.c, v = combine(av, bv) }; i = i + 1; j = j + 1
    end
  end
  return canonicalize(A.rows, A.cols, out, who)
end

-- 稀疏加法：并集结构，缺失视为 0；同位置用 val_add 相加（复数走数值，否则 E.add）
-- @param a node 左矩阵（稀疏或稠密）
-- @param b node 右矩阵（稀疏或稠密）
-- @return node sparse_matrix 调用节点
function S.sparse_add(a, b)
  local A = as_sparse(a, "sparse_add left")
  local B = as_sparse(b, "sparse_add right")
  return snode(combine_entries(A, B, function(x, y)
    if x == nil then return y.v end
    if y == nil then return x.v end
    return val_add(x.v, y.v)
  end, "sparse_add"))
end

-- 稀疏减法：并集结构，仅右侧存在的位置取负，同位置用 val_sub 相减
-- @param a node 左矩阵（稀疏或稠密）
-- @param b node 右矩阵（稀疏或稠密）
-- @return node sparse_matrix 调用节点
function S.sparse_subtract(a, b)
  local A = as_sparse(a, "sparse_subtract left")
  local B = as_sparse(b, "sparse_subtract right")
  return snode(combine_entries(A, B, function(x, y)
    if x == nil then return val_neg(y.v) end
    if y == nil then return x.v end
    return val_sub(x.v, y.v)
  end, "sparse_subtract"))
end

-- 稀疏矩阵乘积 A*B（要求 A.cols == B.rows）：按 A 的行累加，只保留实际参与乘加的位置（即使和抵消为 0）
-- @param a node 左矩阵（稀疏或稠密）
-- @param b node 右矩阵（稀疏或稠密）
-- @return node sparse_matrix 调用节点
function S.sparse_product(a, b)
  local A = as_sparse(a, "sparse_product left")
  local B = as_sparse(b, "sparse_product right")
  if A.cols ~= B.rows then fail("sparse_product: sparse product shapes differ") end
  -- B 按行分组：行号 -> 该行的非零条目列表，便于按 A 的非零元整行取用
  local brows = {}
  for i = 1, B.rows do brows[i] = {} end
  for i = 1, #B.entries do
    local e = B.entries[i]
    brows[e.r + 1][#brows[e.r + 1] + 1] = e
  end
  local out = {}
  local i = 1
  local total = #A.entries
  -- A 已按行排序，逐行处理：同一行的所有非零元共用累加表 acc（列 -> 部分和）
  while i <= total do
    local row = A.entries[i].r
    local acc = {}
    -- touched 记录本行实际被乘到的列，即使部分和抵消为 0 也保留在结果结构中
    local touched = {}
    while i <= total and A.entries[i].r == row do
      local ea = A.entries[i]
      local br = brows[ea.c + 1]
      for t = 1, #br do
        local eb = br[t]
        local prod = val_mul(ea.v, eb.v)
        local prev = acc[eb.c]
        if prev == nil then
          acc[eb.c] = prod
          touched[#touched + 1] = eb.c
        else
          acc[eb.c] = val_add(prev, prod)
        end
      end
      i = i + 1
    end
    -- 列号排序，保证输出条目满足规范的列有序
    table.sort(touched)
    for t = 1, #touched do
      local c = touched[t]
      out[#out + 1] = { r = row, c = c, v = acc[c] }
    end
  end
  return snode(canonicalize(A.rows, B.cols, out, "sparse_product"))
end

-- 稀疏矩阵右乘稠密向量/矩阵：每个非零元同时更新 width 个列分量，返回行优先的 flat 结果数组
-- @param sp table 内部稀疏对象
-- @param items table 右操作数的元素数组（行优先，每行 width 个）
-- @param width number 右操作数每行宽度（向量为 1）
-- @param nrows_in number 右操作数行数（保留参数，函数内未使用）
-- @return table flat 数组，长度 sp.rows * width
local function right_multiply(sp, items, width, nrows_in)
  local out = {}
  local total = sp.rows * width
  for i = 1, total do out[i] = E.num(0) end
  for i = 1, #sp.entries do
    local e = sp.entries[i]
    local v = e.v
    -- 值为 0 的存储条目对乘积没有贡献，直接跳过
    if not value_is_zero(v) then
      local base_out = e.r * width
      local base_in = e.c * width
      for col = 0, width - 1 do
        local b = items[base_in + col + 1]
        -- 右操作数元素为 0 时跳过乘加，避免产生无意义的零项
        if not value_is_zero(b) then
          local idx = base_out + col + 1
          out[idx] = val_add(out[idx], val_mul(v, b))
        end
      end
    end
  end
  return out
end

-- 稀疏矩阵乘右操作数：稀疏 right 走 sparse_product；向量/矩阵返回稠密结果；Lua 数组按向量处理
-- @param a node 左矩阵（稀疏或稠密）
-- @param right node|table vector/matrix/sparse_matrix 节点或 Lua 数组
-- @return node vector 或 matrix 节点；right 为稀疏节点时为 sparse_matrix 节点
function S.sparse_multiply(a, right)
  local sp = as_sparse(a, "sparse_multiply")
  if type(right) == "table" and right.k == "call" and right.name == "sparse_matrix" then
    return S.sparse_product(a, right)
  end
  if type(right) == "table" and right.k == nil then
    right = E.vector(right) -- Lua 数组视为向量
  end
  if type(right) ~= "table" or type(right.k) ~= "string" then
    fail("sparse_multiply: right operand must be a vector, matrix or sparse node")
  end
  if right.k == "vector" then
    local items = right.items
    if #items ~= sp.cols then fail("sparse_multiply: sparse product shapes differ") end
    local out = right_multiply(sp, items, 1, sp.rows)
    return E.vector(out)
  elseif right.k == "matrix" then
    if right.rows ~= sp.cols then fail("sparse_multiply: sparse product shapes differ") end
    local width = right.cols
    local out = right_multiply(sp, right.items, width, sp.rows)
    return E.matrix(sp.rows, width, out)
  end
  fail("sparse_multiply: right operand must be a vector or matrix node")
end

------------------------------------------------------------------------------
-- 数值线性代数辅助（实数/复数统一: Lua number 或 {re,im}）
------------------------------------------------------------------------------

-- 稀疏对象转稠密数值二维数组 A[1..rows][1..cols]（元素为 number 或 {re,im}）
-- @param sp table 内部稀疏对象
-- @param who string 报错前缀
-- @return table, boolean 稠密数组 A 与是否含复数条目
local function dense_double(sp, who)
  local A = {}
  for i = 1, sp.rows do
    local row = {}
    for j = 1, sp.cols do row[j] = 0.0 end
    A[i] = row
  end
  local any_complex = false
  for i = 1, #sp.entries do
    local e = sp.entries[i]
    local v = to_cval(e.v, who .. " entry")
    if type(v) == "table" then any_complex = true end
    A[e.r + 1][e.c + 1] = v
  end
  return A, any_complex
end

-- 稠密数组元素模的最大值 max |A_ij|
-- @param A table 稠密二维数组
-- @param m number 行数
-- @param n number 列数
-- @return number 最大模（空矩阵为 0）
local function max_abs(A, m, n)
  local mx = 0.0
  for i = 1, m do
    local row = A[i]
    for j = 1, n do
      local v = cabs(row[j])
      if v > mx then mx = v end
    end
  end
  return mx
end

-- 稠密数值二维数组转 m x n matrix 节点：实数写 float，复数写 complex，缺失视为 0
-- @param M table 二维数组（元素 number 或 {re,im}）
-- @param m number 行数
-- @param n number 列数
-- @return node matrix 节点
local function dense_matrix_node(M, m, n)
  local items = {}
  local idx = 0
  for i = 1, m do
    local row = M[i] or {}
    for j = 1, n do
      idx = idx + 1
      local v = row[j]
      if type(v) == "table" then
        items[idx] = complex_node(v.re, v.im)
      else
        if v == nil then v = 0.0 end
        if v == 0 then v = 0.0 end
        items[idx] = E.float(v)
      end
    end
  end
  return E.matrix(m, n, items)
end

-- 数值数组转 vector 节点：实数写 float，复数写 complex，缺失视为 0
-- @param v table 数值数组
-- @param n number 输出长度
-- @return node vector 节点
local function dense_vector_node(v, n)
  local items = {}
  for i = 1, n do
    local x = v[i] or 0.0
    if type(x) == "table" then
      items[i] = complex_node(x.re, x.im)
    else
      if x == 0 then x = 0.0 end
      items[i] = E.float(x)
    end
  end
  return E.vector(items)
end

-- 读取右端项并校验行数，转成二维数值数组 b[1..rows][1..width]
-- @param rhs node vector 或 matrix 节点
-- @param rows number 期望行数
-- @param who string 报错前缀
-- @return table { width, b, kind = "vector"|"matrix", cols? }，kind 保留原始形状
local function read_rhs(rhs, rows, who)
  if type(rhs) ~= "table" or type(rhs.k) ~= "string" then
    fail(who .. ": right hand side must be a vector or matrix node")
  end
  if rhs.k == "vector" then
    if #rhs.items ~= rows then fail(who .. ": right hand side has incompatible shape") end
    local b = {}
    for i = 1, rows do b[i] = { to_cval(rhs.items[i], who .. " rhs") } end
    return { width = 1, b = b, kind = "vector" }
  elseif rhs.k == "matrix" then
    if rhs.rows ~= rows then fail(who .. ": right hand side has incompatible shape") end
    local w = rhs.cols
    local b = {}
    for i = 1, rows do
      local row = {}
      for j = 1, w do
        row[j] = to_cval(rhs.items[(i - 1) * w + j], who .. " rhs")
      end
      b[i] = row
    end
    return { width = w, b = b, kind = "matrix", cols = w }
  end
  fail(who .. ": right hand side must be a vector or matrix node")
end

-- 把数值解 x（1 起始二维数组 rows x width）按右端项原始形状转回节点，实数写 float、复数写 complex
-- @param x table 解数组 x[i][j]
-- @param rows number 解长度（行数）
-- @param width number 右端项宽度（列数）
-- @param rhs table read_rhs 的返回结构（用其 kind 判断输出 vector 还是 matrix）
-- @return node vector 或 matrix 节点
local function output_rhs_solution(x, rows, width, rhs)
  -- x[i][j] 为 1 起始下标：i = 1..rows，j = 1..width
  if rhs.kind == "vector" then
    local v = {}
    for i = 1, rows do
      local val = x[i][1]
      if type(val) == "table" then
        v[i] = complex_node(val.re, val.im)
      else
        if val == 0 then val = 0.0 end
        v[i] = E.float(val)
      end
    end
    return E.vector(v)
  end
  local M = {}
  for i = 1, rows do M[i] = x[i] end
  return dense_matrix_node(M, rows, width)
end

-- 部分主元 LU 分解：P*A = L*U；主元过小或为零的列跳过消元并标记 singular（不抛错）
-- @param A table 稠密 n x n 数组（number 或 {re,im}）
-- @param n number 阶数
-- @return table { perm, L, U, singular }，perm[k] 为 U 第 k 行对应的原行号，L 为单位下三角
local function lu_factor(A, n)
  local U = {}
  local L = {}
  for i = 1, n do
    U[i] = {}
    L[i] = {}
    for j = 1, n do
      U[i][j] = A[i][j]
      L[i][j] = (i == j) and 1.0 or 0.0
    end
  end
  local perm = {}
  for i = 1, n do perm[i] = i end
  local scale = max_abs(A, n, n)
  local tol = (scale > 0) and (scale * 1e-14) or 0.0
  local singular = false
  for k = 1, n do
    local piv, best = k, cabs(U[k][k])
    for i = k + 1, n do
      local v = cabs(U[i][k])
      if v > best then best = v; piv = i end
    end
    -- 部分主元：把模最大的候选行换到第 k 行；L 只回换已算出的前 k-1 列，perm 记录行置换
    if piv ~= k then
      U[k], U[piv] = U[piv], U[k]
      for j = 1, k - 1 do L[k][j], L[piv][j] = L[piv][j], L[k][j] end
      perm[k], perm[piv] = perm[piv], perm[k]
    end
    local p = U[k][k]
    -- 主元过小或为零时跳过本列消元，只标记 singular，仍返回可用的分解因子
    if cabs(p) <= tol or czero(p) then
      singular = true
    else
      for i = k + 1, n do
        local f = cdiv(U[i][k], p)
        L[i][k] = f
        -- 乘子为零时跳过整行更新，省去无意义的运算
        if not czero(f) then
          for j = k, n do U[i][j] = csub(U[i][j], cmul(f, U[k][j])) end
        end
      end
    end
  end
  return { perm = perm, L = L, U = U, singular = singular }
end

-- 用 lu_factor 的因子解 A x = b：先按 perm 重排右端项，再前代 L y = P b、回代 U x = y
-- @param fac table lu_factor 返回的因子信息
-- @param b table 右端项二维数组 n x width（元素可为复数）
-- @param n number 阶数
-- @param width number 右端项列数
-- @return table 解 x，n x width 二维数组
local function lu_solve_with(fac, b, n, width)
  local x = {}
  for i = 1, n do
    local row = {}
    for j = 1, width do row[j] = b[fac.perm[i]][j] end
    x[i] = row
  end
  -- 前代 L y = P b （L 单位下三角）
  for i = 1, n do
    local xi = x[i]
    for k = 1, i - 1 do
      local f = fac.L[i][k]
      if not czero(f) then
        local xk = x[k]
        for j = 1, width do xi[j] = csub(xi[j], cmul(f, xk[j])) end
      end
    end
  end
  -- 回代 U x = y
  for i = n, 1, -1 do
    local xi = x[i]
    for k = i + 1, n do
      local f = fac.U[i][k]
      if not czero(f) then
        local xk = x[k]
        for j = 1, width do xi[j] = csub(xi[j], cmul(f, xk[j])) end
      end
    end
    local d = fac.U[i][i]
    if czero(d) then fail("singular sparse matrix") end
    for j = 1, width do xi[j] = cdiv(xi[j], d) end
  end
  return x
end

------------------------------------------------------------------------------
-- 直接求解
------------------------------------------------------------------------------

-- Cholesky 分解 A = L L^H（实矩阵退化为 A = L L^T）：先校验对称/Hermitian，再要求正定
-- @param A table 稠密 n x n 数组（number 或 {re,im}）
-- @param n number 阶数
-- @param any_complex boolean 是否按复数/Hermitian 口径处理
-- @return table|nil, string|nil 成功返回下三角因子 L；失败返回 nil, 错误信息
local function cholesky_factor(A, n, any_complex)
  local scale = max_abs(A, n, n)
  local symtol = (scale > 0) and (scale * 1e-12) or 0.0
  local hermitian_msg = any_complex and "Cholesky requires a Hermitian positive definite matrix"
    or "Cholesky requires a symmetric matrix"
  local pd_msg = any_complex and "Cholesky requires a Hermitian positive definite matrix"
    or "Cholesky requires a positive definite matrix"
  for i = 1, n do
    for j = 1, n do
      local diff
      if any_complex then
        diff = cabs(csub(A[i][j], cconj(A[j][i])))
      else
        diff = math.abs(A[i][j] - A[j][i])
      end
      if diff > symtol then
        return nil, hermitian_msg
      end
    end
  end
  local L = {}
  for i = 1, n do
    L[i] = {}
    for j = 1, n do L[i][j] = 0.0 end
  end
  for i = 1, n do
    for j = 1, i do
      local s = A[i][j]
      for k = 1, j - 1 do s = csub(s, cmul(L[i][k], cconj(L[j][k]))) end
      if i == j then
        local sr, sim = s, 0.0
        if type(s) == "table" then sr, sim = s.re, s.im end
        -- 对角元虚部相对实部不可忽略，说明矩阵并非 Hermitian
        if any_complex and math.abs(sim) > 1e-7 * math.max(1.0, math.abs(sr)) then
          return nil, hermitian_msg
        end
        -- 对角主元必须实正；过小主元（<= symtol^2）同样判为非正定
        if not (sr > 0.0) then return nil, pd_msg end
        if symtol > 0 and sr <= symtol * symtol then return nil, pd_msg end
        L[i][i] = math.sqrt(sr)
      else
        L[i][j] = cdiv(s, L[j][j])
      end
    end
  end
  return L
end

-- 用 Cholesky 因子 L 解 A x = b：先前代 L y = b，再回代 L^H x = y
-- @param L table n x n 下三角因子（对角为实数）
-- @param b table 右端项 n x width 二维数组（元素可为复数）
-- @param n number 阶数
-- @param width number 右端项列数
-- @return table 解 x，n x width 二维数组
local function cholesky_solve(L, b, n, width)
  local x = {}
  -- 前代 L y = b
  for i = 1, n do
    local row = {}
    for j = 1, width do
      local s = b[i][j]
      for k = 1, i - 1 do s = csub(s, cmul(L[i][k], x[k][j])) end
      row[j] = cdiv(s, L[i][i])
    end
    x[i] = row
  end
  -- L^H x = y
  for i = n, 1, -1 do
    local xi = x[i]
    for k = i + 1, n do
      local f = cconj(L[k][i])
      if not czero(f) then
        local xk = x[k]
        for j = 1, width do xi[j] = csub(xi[j], cmul(f, xk[j])) end
      end
    end
    local d = L[i][i]
    for j = 1, width do xi[j] = cdiv(xi[j], d) end
  end
  return x
end

-- 稀疏直接求解 A x = rhs：method 为 "lu"（默认，部分主元 LU）、"cholesky"（Hermitian 正定）或 "qr"（SVD 伪逆最小二乘）
-- @param s node 稀疏或稠密系数矩阵
-- @param rhs node vector(m) 或 matrix(m, w) 右端项，可为复数
-- @param method string|nil 解法名，缺省 "lu"
-- @return node vector 或 matrix 节点，形状与 rhs 一致（实数解 float，复数解 complex）
function S.sparse_solve(s, rhs, method)
  local sp = as_sparse(s, "sparse_solve")
  local alg = method or "lu"
  if type(alg) ~= "string" then fail("sparse_solve: method must be lu, cholesky or qr") end
  if alg ~= "lu" and alg ~= "cholesky" and alg ~= "qr" then
    fail("sparse direct method requires lu, cholesky or qr")
  end
  local m, n = sp.rows, sp.cols
  local r = read_rhs(rhs, m, "sparse_solve")
  local A, any_complex = dense_double(sp, "sparse_solve")
  local x
  if alg == "lu" then
    if m ~= n then fail("sparse direct solve requires a square matrix") end
    local fac = lu_factor(A, n)
    if fac.singular then fail("singular sparse matrix") end
    -- 精确零主元检查（lu_factor 的容差标记之外，补齐严格奇异）
    for k = 1, n do
      if czero(fac.U[k][k]) then fail("singular sparse matrix") end
    end
    x = lu_solve_with(fac, r.b, n, r.width)
  elseif alg == "cholesky" then
    if m ~= n then fail("sparse direct solve requires a square matrix") end
    local L, err = cholesky_factor(A, n, any_complex)
    if not L then fail(err) end
    x = cholesky_solve(L, r.b, n, r.width)
  else
    -- qr: SVD 伪逆（最小范数最小二乘解）
    x = {}
    for i = 1, n do
      local row = {}
      for j = 1, r.width do row[j] = 0.0 end
      x[i] = row
    end
    if m > 0 and n > 0 then
      local svd
      if any_complex then
        svd = complex_jacobi_svd(A, m, n, 60, true, "sparse_solve qr")
      else
        svd = jacobi_svd(A, m, n, 60, true, "sparse_solve qr")
      end
      local k = svd.k
      local smax = (k > 0) and svd.sigma[1] or 0.0
      -- 奇异值截断阈值：相对最大奇异值与矩阵规模，不超过阈值的分量不进入伪逆
      local tau = smax * math.max(m, n) * 1e-13
      if tau <= 0 then tau = 0.0 end
      -- 计算 c = U^H b (k x width)；x = V * diag(1/s) * c
      -- svd.U: m x k; svd.Vt: k x n (V = Vt^H, V[:,j] = conj(Vt[j][:]))
      for i = 1, k do
        local s = svd.sigma[i]
        if s > tau then
          local ucol = {}
          for ri = 1, m do ucol[ri] = svd.U[ri][i] end
          local vtrow = svd.Vt[i]
          local coeff = {}
          for j = 1, r.width do
            local acc = 0.0
            for ri = 1, m do acc = cadd(acc, cmul(cconj(ucol[ri]), r.b[ri][j])) end
            coeff[j] = cdiv(acc, s)
          end
          for col = 1, n do
            local vv = vtrow[col]
            if any_complex then vv = cconj(vv) end
            if not czero(vv) then
              for j = 1, r.width do
                x[col][j] = cadd(x[col][j], cmul(vv, coeff[j]))
              end
            end
          end
        end
      end
    end
  end
  return output_rhs_solution(x, n, r.width, r)
end

-- 稀疏 LU 分解：返回 call("lu", P, L, U)，满足 P*A = L*U（L 单位下三角，P 为行置换矩阵）
-- @param s node 方阵输入
-- @return node call("lu", P, L, U) 节点，P/L/U 为 n x n 稠密 matrix
function S.sparse_lu(s)
  local sp = as_sparse(s, "sparse_lu")
  if sp.rows ~= sp.cols then fail("sparse LU requires a square matrix") end
  local n = sp.rows
  local A = dense_double(sp, "sparse_lu")
  local fac = lu_factor(A, n)
  local P = {}
  -- perm[k] 是 U 第 k 行对应的原行号，故置换矩阵第 k 行在第 perm[k] 列为 1
  for i = 1, n do
    P[i] = {}
    for j = 1, n do P[i][j] = 0.0 end
    P[i][fac.perm[i]] = 1.0
  end
  return E.call("lu", dense_matrix_node(P, n, n), dense_matrix_node(fac.L, n, n), dense_matrix_node(fac.U, n, n))
end

-- 稠密 Householder QR（实数与复数统一）：A = Q R，Q 为 m x m 酉矩阵，R 为 m x n 上三角
-- @param A table 稠密 m x n 数组（number 或 {re,im}）
-- @param m number 行数
-- @param n number 列数
-- @param any_complex boolean 是否复数口径
-- @return table, table Q（m x m）与 R（m x n）二维数组
local function householder_qr(A, m, n, any_complex)
  local R = {}
  for i = 1, m do
    R[i] = {}
    for j = 1, n do R[i][j] = A[i][j] end
  end
  local refs = {}
  local kmax = math.min(m, n)
  for k = 1, kmax do
    -- 构造第 k 列的 Householder 向量 v（作用在 k..m 行）：H = I - 2 v v^H / (v^H v)
    local normx2 = 0.0
    for i = k, m do normx2 = normx2 + csqabs(R[i][k]) end
    local normx = math.sqrt(normx2)
    if normx > 0 then
      local x1 = R[k][k]
      local alpha
      if any_complex then
        -- 复数取相位 alpha = -||x|| * x1/|x1|，保证 v 首元不因相消而损失精度
        local ax = cabs(x1)
        local phase = (ax > 0) and cdiv(x1, ax) or 1.0
        alpha = cmul(-normx, phase)
      else
        -- 实数取与 x1 相反符号，同样是为了避免 x1 - alpha 相消
        alpha = (x1 >= 0) and -normx or normx
      end
      local v = {}
      v[k] = any_complex and csub(x1, alpha) or (x1 - alpha)
      for i = k + 1, m do v[i] = R[i][k] end
      local vnorm2 = 0.0
      for i = k, m do vnorm2 = vnorm2 + csqabs(v[i]) end
      if vnorm2 > 0 then
        -- R <- (I - 2 v v^H / v^H v) R
        for j = k, n do
          local s = 0.0
          for i = k, m do s = cadd(s, cmul(cconj(v[i]), R[i][j])) end
          local f = cdiv(cmul(2, s), vnorm2)
          if not czero(f) then
            for i = k, m do R[i][j] = csub(R[i][j], cmul(f, v[i])) end
          end
        end
        -- 保存反射子，供后面逆序累积出显式 Q
        refs[#refs + 1] = { k = k, v = v, n2 = vnorm2 }
      end
    end
  end
  -- Q = H_1 H_2 ... H_k I
  local Q = {}
  for i = 1, m do
    Q[i] = {}
    for j = 1, m do Q[i][j] = (i == j) and 1.0 or 0.0 end
  end
  -- 逆序回乘各反射子，因为 R 依次被 H_k ... H_1 左乘，Q 需按相反顺序累积
  for idx = #refs, 1, -1 do
    local ref = refs[idx]
    local k, v, vnorm2 = ref.k, ref.v, ref.n2
    for j = 1, m do
      local s = 0.0
      for i = k, m do s = cadd(s, cmul(cconj(v[i]), Q[i][j])) end
      local f = cdiv(cmul(2, s), vnorm2)
      if not czero(f) then
        for i = k, m do Q[i][j] = csub(Q[i][j], cmul(f, v[i])) end
      end
    end
  end
  return Q, R
end

-- 稀疏 QR 分解：返回 call("qr", Q, R)，Q 为 m x r 列酉正交，R 为 r x n 上三角，Q*R = A，r 为非零行数
-- @param s node 稀疏或稠密输入
-- @return node call("qr", Q, R)；r=0 时 Q 为 m x 1（Q[1][1]=1）、R 为 1 x n 零阵
function S.sparse_qr(s)
  local sp = as_sparse(s, "sparse_qr")
  local m, n = sp.rows, sp.cols
  local A, any_complex = dense_double(sp, "sparse_qr")
  if m == 0 or n == 0 then
    local Q = E.matrix(m, 0, {})
    local R = E.matrix(0, n, {})
    return E.call("qr", Q, R)
  end
  local Q, R = householder_qr(A, m, n, any_complex)
  local scale = max_abs(R, m, n)
  local tol = scale * math.max(m, n) * 1e-13
  -- 非零行（行范数 > tol）
  local rows_sel = {}
  for i = 1, m do
    local s = 0.0
    for j = 1, n do s = s + csqabs(R[i][j]) end
    if math.sqrt(s) > tol then rows_sel[#rows_sel + 1] = i end
  end
  local r = #rows_sel
  if r == 0 then
    -- 与参考一致: Q = m x 1 (Q[1][1]=1), R = 1 x n 零
    local items = {}
    for i = 1, m do for j = 1, 1 do items[(i - 1) + j] = E.float((i == 1) and 1.0 or 0.0) end end
    local Qz = E.matrix(m, 1, items)
    local Rz = {}
    for i = 1, n do Rz[i] = E.num(0) end
    return E.call("qr", Qz, E.matrix(1, n, Rz))
  end
  local Qm = {}
  for i = 1, m do
    local row = {}
    for j = 1, r do row[j] = Q[i][rows_sel[j]] end
    Qm[i] = row
  end
  local Rm = {}
  for j = 1, r do
    local row = {}
    for c = 1, n do row[c] = R[rows_sel[j]][c] end
    Rm[j] = row
  end
  return E.call("qr", dense_matrix_node(Qm, m, r), dense_matrix_node(Rm, r, n))
end

------------------------------------------------------------------------------
-- 单边 Jacobi SVD（double）
------------------------------------------------------------------------------

-- 实数单边 Jacobi SVD：对列两两做正交旋转，直到归一化相关度 <= 1e-15 或扫描轮数用尽
-- @param A table 稠密 m x n 数组（实数 number）
-- @param m number 行数
-- @param n number 列数
-- @param max_sweeps number 最大扫描轮数（发生旋转的轮数上限），超限抛错
-- @param want_vectors boolean 是否累积右奇异向量 V（false 时只求奇异值）
-- @param who string|nil 报错前缀（默认 "sparse SVD"）
-- @return table { sigma(降序, 长度 k), U(m x k), Vt(k x n), iterations, k }，k = min(m, n)
jacobi_svd = function(A, m, n, max_sweeps, want_vectors, who)
  who = who or "sparse SVD"
  local k = math.min(m, n)
  if k == 0 then
    return { sigma = {}, U = {}, Vt = {}, iterations = 0, k = 0 }
  end
  -- 宽矩阵（m < n）走转置路线：对 A 的行做单边正交化，最终 B 归一化给出 Vt、累积的 V 作为 U
  local wide = m < n
  local p = math.max(m, n)
  local B = {}
  for j = 1, k do
    local col = {}
    if wide then
      for t = 1, n do col[t] = A[j][t] end
    else
      for i = 1, m do col[i] = A[i][j] end
    end
    B[j] = col
  end
  local V = {}
  if want_vectors then
    for j = 1, k do
      local col = {}
      for t = 1, k do col[t] = (t == j) and 1.0 or 0.0 end
      V[j] = col
    end
  end
  local tol = 1e-15
  local iterations = 0
  while true do
    local changed = false
    for p1 = 1, k - 1 do
      for q = p1 + 1, k do
        local x, y = B[p1], B[q]
        local alpha, beta, gamma = 0.0, 0.0, 0.0
        -- 两列的模平方与内积，用于计算正交化旋转角
        for t = 1, p do
          alpha = alpha + x[t] * x[t]
          beta = beta + y[t] * y[t]
          gamma = gamma + x[t] * y[t]
        end
        -- 两列均非零时用归一化相关度判断是否已正交，足够小则跳过旋转
        if alpha > 0 and beta > 0 then
          local corr = math.abs(gamma) / math.sqrt(alpha * beta)
          if corr > tol then
            -- 每发生一次旋转记作当前扫描轮；超过上限仍未收敛即报错
            if iterations >= max_sweeps then
              fail(who .. ": sparse SVD sweep limit exceeded")
            end
            -- 解 tan(2θ) = 2γ/(β-α)；下面取 |t| <= 1 的稳定小根，避免 zeta 很大时溢出
            local zeta = (beta - alpha) / (2 * gamma)
            local tt
            if zeta >= 0 then
              tt = 1 / (zeta + math.sqrt(1 + zeta * zeta))
            else
              tt = -1 / (-zeta + math.sqrt(1 + zeta * zeta))
            end
            local c = 1 / math.sqrt(1 + tt * tt)
            local s = c * tt
            -- 对 B 的两列施加实 Givens 旋转，使两者内积归零
            for t = 1, p do
              local xv, yv = x[t], y[t]
              x[t] = c * xv - s * yv
              y[t] = s * xv + c * yv
            end
            if want_vectors then
              -- 同步旋转右奇异向量 V，维持 A = U * diag(sigma) * V^T
              local vx, vy = V[p1], V[q]
              for t = 1, k do
                local xv, yv = vx[t], vy[t]
                vx[t] = c * xv - s * yv
                vy[t] = s * xv + c * yv
              end
            end
            changed = true
          end
        end
      end
    end
    if not changed then break end
    iterations = iterations + 1
  end
  local sigma = {}
  for j = 1, k do
    local s = 0.0
    local col = B[j]
    for t = 1, p do s = s + col[t] * col[t] end
    sigma[j] = math.sqrt(s)
  end
  -- 按奇异值降序排列，相等时保持原下标以保证结果确定
  local order = {}
  for j = 1, k do order[j] = j end
  table.sort(order, function(a, b)
    if sigma[a] ~= sigma[b] then return sigma[a] > sigma[b] end
    return a < b
  end)
  local sig = {}
  for j = 1, k do sig[j] = sigma[order[j]] end
  local U, Vt = {}, {}
  for i = 1, m do
    U[i] = {}
    for j = 1, k do U[i][j] = 0.0 end
  end
  for j = 1, k do
    Vt[j] = {}
    for t = 1, n do Vt[j][t] = 0.0 end
  end
  -- m >= n：B 的列是正交化后的 A 的列，归一化得 U 的列；累积的 V 转置写入 Vt
  if not wide then
    for j = 1, k do
      local col = B[order[j]]
      local s = sig[j]
      if s > 0 then
        for i = 1, m do U[i][j] = col[i] / s end
      end
      if want_vectors then
        local vc = V[order[j]]
        for t = 1, n do Vt[j][t] = vc[t] end
      end
    end
  else
    -- m < n：B 的行归一化后作为 Vt 的列，累积的 V 直接作为 U
    for j = 1, k do
      if want_vectors then
        local vc = V[order[j]]
        for i = 1, m do U[i][j] = vc[i] end
      end
      local row = B[order[j]]
      local s = sig[j]
      if s > 0 then
        for t = 1, n do Vt[j][t] = row[t] / s end
      end
    end
  end
  return { sigma = sig, U = U, Vt = Vt, iterations = iterations, k = k }
end

-- 复数单边 Jacobi SVD（Hermitian 内积 + 酉旋转）：奇异值输出实数，U/Vt 为复数列向量
-- @param A table 稠密 m x n 数组（元素 number 或 {re,im}）
-- @param m number 行数
-- @param n number 列数
-- @param max_sweeps number 最大扫描轮数，超限抛错
-- @param want_vectors boolean 是否累积右奇异向量 V
-- @param who string|nil 报错前缀（默认 "sparse SVD"）
-- @return table { sigma(降序, 实数, 长度 k), U(m x k), Vt(k x n), iterations, k }，k = min(m, n)
complex_jacobi_svd = function(A, m, n, max_sweeps, want_vectors, who)
  who = who or "sparse SVD"
  local k = math.min(m, n)
  if k == 0 then
    return { sigma = {}, U = {}, Vt = {}, iterations = 0, k = 0 }
  end
  local wide = m < n
  local p = math.max(m, n)
  local B = {}
  for j = 1, k do
    local col = {}
    if wide then
      -- 宽矩阵转置路线：B 存 A^H 的列（A 的行取共轭），正交化后直接给出 Vt
      for t = 1, n do col[t] = cconj(A[j][t]) end
    else
      for i = 1, m do col[i] = A[i][j] end
    end
    B[j] = col
  end
  local V = {}
  if want_vectors then
    for j = 1, k do
      local col = {}
      for t = 1, k do col[t] = (t == j) and 1.0 or 0.0 end
      V[j] = col
    end
  end
  local tol = 1e-15
  local iterations = 0
  while true do
    local changed = false
    for p1 = 1, k - 1 do
      for q = p1 + 1, k do
        local x, y = B[p1], B[q]
        local alpha, beta, gamma = 0.0, 0.0, 0.0
        -- 按 Hermitian 内积累加：alpha/beta 为模平方，gamma = <x, y> 为复数
        for t = 1, p do
          alpha = alpha + csqabs(x[t])
          beta = beta + csqabs(y[t])
          gamma = cadd(gamma, cmul(cconj(x[t]), y[t]))
        end
        -- 用 |gamma| 的归一化相关度判断两列是否已正交
        if alpha > 0 and beta > 0 then
          local ag = cabs(gamma)
          local corr = ag / math.sqrt(alpha * beta)
          if corr > tol then
            -- 每发生一次旋转记作当前扫描轮；超过上限仍未收敛即报错
            if iterations >= max_sweeps then
              fail(who .. ": sparse SVD sweep limit exceeded")
            end
            -- 实旋转角由 |gamma| 用与实数情形相同的稳定公式求出，gamma 的相位另行吸收
            local zeta = (beta - alpha) / (2 * ag)
            local tt
            if zeta >= 0 then
              tt = 1 / (zeta + math.sqrt(1 + zeta * zeta))
            else
              tt = -1 / (-zeta + math.sqrt(1 + zeta * zeta))
            end
            local c = 1 / math.sqrt(1 + tt * tt)
            local s = c * tt
            -- 把 gamma 的相位吸收进旋转：u = s * gamma/|gamma|，使复内积归零
            local phase = cdiv(gamma, ag)
            local sph = cmul(s, phase)
            local sconj = cmul(s, cconj(phase))
            -- 对 B 的两列施加酉旋转：x' = c x - conj(u) y，y' = u x + c y
            for t = 1, p do
              local xv, yv = x[t], y[t]
              x[t] = csub(cmul(c, xv), cmul(sconj, yv))
              y[t] = cadd(cmul(sph, xv), cmul(c, yv))
            end
            if want_vectors then
              -- 同步旋转右奇异向量 V（酉矩阵的列），维持 A = U * diag(sigma) * V^H
              local vx, vy = V[p1], V[q]
              for t = 1, k do
                local xv, yv = vx[t], vy[t]
                vx[t] = csub(cmul(c, xv), cmul(sconj, yv))
                vy[t] = cadd(cmul(sph, xv), cmul(c, yv))
              end
            end
            changed = true
          end
        end
      end
    end
    if not changed then break end
    iterations = iterations + 1
  end
  local sigma = {}
  for j = 1, k do
    local s = 0.0
    local col = B[j]
    for t = 1, p do s = s + csqabs(col[t]) end
    sigma[j] = math.sqrt(s)
  end
  -- 按奇异值降序排列，相等时保持原下标以保证结果确定
  local order = {}
  for j = 1, k do order[j] = j end
  table.sort(order, function(a, b)
    if sigma[a] ~= sigma[b] then return sigma[a] > sigma[b] end
    return a < b
  end)
  local sig = {}
  for j = 1, k do sig[j] = sigma[order[j]] end
  local U, Vt = {}, {}
  for i = 1, m do
    U[i] = {}
    for j = 1, k do U[i][j] = 0.0 end
  end
  for j = 1, k do
    Vt[j] = {}
    for t = 1, n do Vt[j][t] = 0.0 end
  end
  -- m >= n：B 的列归一化后作为 U；累积的 V 取共轭写入 Vt（Vt = V^H）
  if not wide then
    for j = 1, k do
      local col = B[order[j]]
      local s = sig[j]
      if s > 0 then
        for i = 1, m do U[i][j] = cdiv(col[i], s) end
      end
      if want_vectors then
        local vc = V[order[j]]
        for t = 1, n do Vt[j][t] = cconj(vc[t]) end
      end
    end
  else
    -- m < n：B 的行取共轭并归一化后作为 Vt，累积的 V 直接作为 U
    for j = 1, k do
      if want_vectors then
        local vc = V[order[j]]
        for i = 1, m do U[i][j] = vc[i] end
      end
      local row = B[order[j]]
      local s = sig[j]
      if s > 0 then
        for t = 1, n do Vt[j][t] = cdiv(cconj(row[t]), s) end
      end
    end
  end
  return { sigma = sig, U = U, Vt = Vt, iterations = iterations, k = k }
end

-- 稀疏 SVD：返回 call("svd", U, sigma, Vt, sweeps)，A = U*diag(sigma)*Vt（复矩阵时 Vt = V^H）
-- @param s node 稀疏或稠密输入
-- @param max_sweeps number|node|nil 最大扫描轮数（默认 60，必须为正）
-- @return node call("svd", U, sigma, Vt, sweeps)；sigma 降序非负实数，U 为 m x k，Vt 为 k x n
function S.sparse_svd(s, max_sweeps)
  local sp = as_sparse(s, "sparse_svd")
  local sweeps = 60
  if max_sweeps ~= nil then
    sweeps = as_int(max_sweeps, "sparse_svd maximum sweeps")
    if sweeps <= 0 then fail("sparse_svd: maximum sweeps must be positive") end
  end
  local m, n = sp.rows, sp.cols
  local A, any_complex = dense_double(sp, "sparse_svd")
  local res
  if any_complex then
    res = complex_jacobi_svd(A, m, n, sweeps, true, "sparse_svd")
  else
    res = jacobi_svd(A, m, n, sweeps, true, "sparse_svd")
  end
  local k = res.k
  local U = dense_matrix_node(res.U, m, k)
  local sig = {}
  for i = 1, k do sig[i] = E.float(res.sigma[i]) end
  local Vt = dense_matrix_node(res.Vt, k, n)
  return E.call("svd", U, E.vector(sig), Vt, E.num(res.iterations))
end

-- 稀疏矩阵数值诊断：返回 call("diagnostics", rank, cutoff, condition)
-- @param s node 稀疏或稠密输入
-- @param max_sweeps number|node|nil 最大扫描轮数（默认 60）
-- @param tolerance number|node|nil 奇异值截断阈值；<=0 或 nil 时取 sigma_max*1e-14*max(m,n)
-- @return node call("diagnostics", rank, cutoff, condition)；仅满秩时条件数有限，否则为 inf(1)
function S.sparse_diagnostics(s, max_sweeps, tolerance)
  local sp = as_sparse(s, "sparse_diagnostics")
  local sweeps = 60
  if max_sweeps ~= nil then
    sweeps = as_int(max_sweeps, "sparse_diagnostics maximum sweeps")
    if sweeps <= 0 then fail("sparse_diagnostics: maximum sweeps must be positive") end
  end
  local tol = 0.0
  if tolerance ~= nil and tolerance ~= false then
    tol = to_num(tolerance, "sparse_diagnostics tolerance")
  end
  local m, n = sp.rows, sp.cols
  local A, any_complex = dense_double(sp, "sparse_diagnostics")
  local res
  if any_complex then
    res = complex_jacobi_svd(A, m, n, sweeps, false, "sparse_diagnostics")
  else
    res = jacobi_svd(A, m, n, sweeps, false, "sparse_diagnostics")
  end
  local k = res.k
  local sig = res.sigma
  local largest = (k > 0) and sig[1] or 0.0
  local cutoff = tol
  -- 未给出正阈值时按最大奇异值与矩阵规模估算截断值
  if not (cutoff > 0) then
    cutoff = largest * 1e-14 * math.max(m, n)
  end
  local rank = 0
  for i = 1, k do
    if sig[i] > cutoff then rank = rank + 1 end
  end
  local condition
  -- 仅当全部奇异值都在阈值之上时条件数有限，否则记为 inf(1)
  if k > 0 and rank == k then
    condition = E.float(largest / sig[k])
  else
    condition = E.inf(1)
  end
  return E.call("diagnostics", E.num(rank), E.float(cutoff), condition)
end

------------------------------------------------------------------------------
-- 秩 / 计数 / 比较 / 哈希
------------------------------------------------------------------------------

-- 精确有理数稀疏高斯消元求秩：按列取首个非零主元，行用稀疏表（列 -> 有理数）存储
-- @param sp table 内部稀疏对象（条目须为 num 或可精确十进制展开的 float）
-- @return number|nil 秩；存在无法转成有理数的条目时返回 nil 表示不适用
local function rational_rank(sp)
  local cols = sp.cols
  local rows = {}
  local nrows = 0
  for i = 1, #sp.entries do
    local e = sp.entries[i]
    local v = e.v
    local rat
    if v.k == "num" then rat = v.r
    elseif v.k == "float" then rat = double_to_rat(v.v)
    else return nil end
    -- 条目按 r 递增，行号增长时补空行；非零元写入稀疏行，同位置重复则相加
    if not R.is_zero(rat) then
      while nrows < e.r + 1 do nrows = nrows + 1; rows[nrows] = {} end
      local row = rows[e.r + 1]
      if row[e.c + 1] == nil then row[e.c + 1] = rat else row[e.c + 1] = R.add(row[e.c + 1], rat) end
    end
  end
  -- 上方可能有空行（e.r 递增），nrows 即最大行号+1
  local rank = 0
  for col = 1, cols do
    local piv = nil
    for i = rank + 1, nrows do
      local r = rows[i][col]
      if r ~= nil and not R.is_zero(r) then piv = i; break end
    end
    -- 该列有非零元则秩加一：把主元行换到第 rank 行，随后消去下方各行在该列的元
    if piv then
      rank = rank + 1
      if piv ~= rank then rows[rank], rows[piv] = rows[piv], rows[rank] end
      local prow = rows[rank]
      local pv = prow[col]
      for i = rank + 1, nrows do
        local row = rows[i]
        local rv = row[col]
        -- 只遍历主元行的非零列做消元，消成零的位置置 nil 保持稀疏
        if rv ~= nil and not R.is_zero(rv) then
          local factor = R.div(rv, pv)
          row[col] = nil
          for c, val in pairs(prow) do
            if c ~= col then
              local cur = row[c]
              local sub = R.mul(factor, val)
              if cur == nil then
                if not R.is_zero(sub) then row[c] = R.neg(sub) end
              else
                local nv = R.sub(cur, sub)
                if R.is_zero(nv) then row[c] = nil else row[c] = nv end
              end
            end
          end
        end
      end
    end
  end
  return rank
end

-- 数值秩：稠密化后做按列部分主元的高斯消元，主元模不超过 tol 视为零
-- @param sp table 内部稀疏对象（支持复数）
-- @return number 数值秩
local function numeric_rank(sp)
  local m, n = sp.rows, sp.cols
  local A = dense_double(sp, "sparse_rank")
  local scale = max_abs(A, m, n)
  -- 阈值随矩阵规模与最大元素缩放，避免把舍入噪声当成主元
  local tol = scale * math.max(m, n) * 1e-12
  if scale == 0 then return 0 end
  local rank = 0
  local row = 1
  for col = 1, n do
    if row > m then break end
    -- 选主元（部分主元）
    local piv, best = nil, tol
    for i = row, m do
      local v = cabs(A[i][col])
      if v > best then best = v; piv = i end
    end
    if piv then
      A[row], A[piv] = A[piv], A[row]
      local p = A[row][col]
      for i = row + 1, m do
        local f = cdiv(A[i][col], p)
        if not czero(f) then
          for j = col, n do A[i][j] = csub(A[i][j], cmul(f, A[row][j])) end
        end
      end
      rank = rank + 1
      row = row + 1
    end
  end
  return rank
end

-- 泛型秩替换：把每个不同结构键的非数值条目替换为互异的小正整数，使同一符号保持同值、不同符号互不相关
-- @param sp table 内部稀疏对象
-- @return table 替换后的稀疏对象（值为 num 节点，num/float 条目保留原数值）
local function symbolic_substitute(sp)
  local map, entries = {}, {}
  -- 从 2 开始分配互异正整数，避免与已有的 0/1 系数冲突
  local nextval = 2
  for i = 1, #sp.entries do
    local e = sp.entries[i]
    local v = e.v
    if v.k == "num" then
      entries[i] = e
    elseif v.k == "float" then
      entries[i] = { r = e.r, c = e.c, v = E.num(double_to_rat(v.v)) }
    else
      local key = Nd.key(v)
      local sub = map[key]
      if sub == nil then
        sub = E.num(nextval)
        map[key] = sub
        nextval = nextval + 1
      end
      entries[i] = { r = e.r, c = e.c, v = sub }
    end
  end
  return { rows = sp.rows, cols = sp.cols, entries = entries }
end

-- 稀疏矩阵的秩（整数 num 节点）：小规模实矩阵优先精确有理消元（含符号时先泛型替换），否则数值消元
-- @param s node 稀疏或稠密输入
-- @return node 整数 num 节点
function S.sparse_rank(s)
  local sp = as_sparse(s, "sparse_rank")
  local any_complex = false
  for i = 1, #sp.entries do
    if node_has_I(sp.entries[i].v) then any_complex = true; break end
  end
  local rk
  -- 精确路径有规模上限，复数矩阵直接走数值路径
  if (not any_complex) and #sp.entries <= 4000 and sp.rows * sp.cols <= 40000 then
    rk = rational_rank(sp)
    -- 含符号或无法精确表示的条目时，退回泛型有理替换后再做精确消元
    if rk == nil then rk = rational_rank(symbolic_substitute(sp)) end
  end
  if rk == nil then rk = numeric_rank(sp) end
  return E.num(rk)
end

-- 存储条目数（含显式存储的零）
-- @param s node 稀疏或稠密输入
-- @return node 整数 num 节点
function S.sparse_stored_count(s)
  local sp = as_sparse(s, "sparse_stored_count")
  return E.num(#sp.entries)
end

-- 非零条目数：复数按 z != 0 判定，无法求值的符号条目保守计为非零
-- @param s node 稀疏或稠密输入
-- @return node 整数 num 节点
function S.sparse_nonzero_count(s)
  local sp = as_sparse(s, "sparse_nonzero_count")
  local count = 0
  for i = 1, #sp.entries do
    if value_nonzero(sp.entries[i].v) then count = count + 1 end
  end
  return E.num(count)
end

-- 判断两个稀疏矩阵结构是否相同：rows/cols 相同、存储位置序列一致且对应值的结构键（Nd.key）相等
-- @param a node 左输入（稀疏或稠密）
-- @param b node 右输入（稀疏或稠密）
-- @return node 布尔节点
function S.sparse_same_structure(a, b)
  local A = as_sparse(a, "sparse_same_structure left")
  local B = as_sparse(b, "sparse_same_structure right")
  local ok = (A.rows == B.rows and A.cols == B.cols and #A.entries == #B.entries)
  if ok then
    for i = 1, #A.entries do
      local x, y = A.entries[i], B.entries[i]
      if x.r ~= y.r or x.c ~= y.c or Nd.key(x.v) ~= Nd.key(y.v) then ok = false; break end
    end
  end
  return E.bool(ok)
end

-- FNV-1a 单步混合：先异或再乘 64 位质数（h: 当前哈希, x: 待混入的整数 -> 新哈希）
local function fnv_mix(h, x)
  h = h ~ x
  h = h * 1099511628211
  return h
end

-- 稀疏矩阵结构哈希：对 rows、cols、条目数及每个 (r, c, 值结构键) 做 FNV-1a，输出十进制无符号 64 位字符串
-- @param s node 稀疏或稠密输入
-- @return string 十进制无符号 64 位哈希
function S.sparse_hash(s)
  local sp = as_sparse(s, "sparse_hash")
  local h = 0xcbf29ce484222325
  h = fnv_mix(h, sp.rows)
  h = fnv_mix(h, sp.cols)
  h = fnv_mix(h, #sp.entries)
  for i = 1, #sp.entries do
    local e = sp.entries[i]
    h = fnv_mix(h, e.r)
    h = fnv_mix(h, e.c)
    -- 值结构键的字节哈希
    local key = Nd.key(e.v)
    local vh = 0xcbf29ce484222325
    for k = 1, #key do
      vh = fnv_mix(vh, string.byte(key, k))
    end
    h = fnv_mix(h, vh)
  end
  return string.format("%u", h)
end

------------------------------------------------------------------------------
-- 迭代求解器（实数/复数统一；Hermitian 内积）
------------------------------------------------------------------------------

-- Hermitian 内积 a^H b = sum conj(a_i) * b_i（实数时退化为普通点积）
-- @param a table 左向量（number 或 {re,im}）
-- @param b table 右向量
-- @return number|table 内积结果（实数输入时为 number）
local function dot(a, b)
  local s = 0.0
  for i = 1, #a do s = cadd(s, cmul(cconj(a[i]), b[i])) end
  return s
end

-- 2-范数 sqrt(sum |a_i|^2)（a: 数值数组 -> number 非负实数）
local function norm2(a)
  local s = 0.0
  for i = 1, #a do s = s + csqabs(a[i]) end
  return math.sqrt(s)
end

-- 取实部：用于 Hermitian 内积等理论上为实数的量（z: number|{re,im} -> number）
local function realpart(z)
  return creal(z)
end

------------------------------------------------------------------------------
-- 预条件子（ILU / SSOR 及其 Hermitian 伴随）
------------------------------------------------------------------------------

-- 由 CSR（1 起始列号）构造 ILU 预条件子：ILU0 保持原稀疏结构，ILUT 按阈值丢弃并限制填充，ILUTP 额外做列主元
-- @param csr table 行数组 csr[i] = { {c=, v=}, ... }（1 起始列号）
-- @param n number 阶数
-- @param kind string "ilu0" 或 "ilut"（是否列主元由 opts.pivoting 决定）
-- @param opts table|nil { drop, maxfill, pivoting, pivot_tol, diag_shift }
-- @return function, table apply(r)->z 与因子信息 { Lrow, Urow, Udiag, perm, n }
local function build_ilu(csr, n, kind, opts)
  opts = opts or {}
  local drop = opts.drop or 1e-4
  local maxfill = opts.maxfill or 20
  local pivot_tol = opts.pivot_tol or 0.0
  local diag_shift = opts.diag_shift or 0.0
  local use_pivot = (kind ~= "ilu0") and (opts.pivoting == true)
  local Udiag, Urow, Lrow = {}, {}, {}
  local perm, pos = {}, {}
  for i = 1, n do perm[i] = i; pos[i] = i end
  for i = 1, n do
    local w = {}
    local rownorm2 = 0.0
    local rowi = csr[i]
    for t = 1, #rowi do
      local e = rowi[t]
      local lc = pos[e.c]
      local prev = w[lc]
      if prev == nil then w[lc] = e.v else w[lc] = cadd(prev, e.v) end
      rownorm2 = rownorm2 + csqabs(e.v)
    end
    local allowed = nil
    -- ILU0 只允许原始非零结构（allowed 为初始行模式），ILUT 允许填充元
    if kind == "ilu0" then
      allowed = {}
      for c in pairs(w) do allowed[c] = true end
    end
    local rownorm = math.sqrt(rownorm2)
    if rownorm == 0 then rownorm = 1.0 end
    for k = 1, i - 1 do
      local wk = w[k]
      if wk ~= nil and not czero(wk) then
        local uk = Udiag[k]
        if uk == nil or czero(uk) then fail("ILU factorization encountered a zero pivot") end
        local lik = cdiv(wk, uk)
        w[k] = lik
        local Ur = Urow[k]
        for t = 1, #Ur do
          local e = Ur[t]
          if e.c > k and (allowed == nil or allowed[e.c]) then
            local cur = w[e.c]
            if cur == nil then
              w[e.c] = cneg(cmul(lik, e.v))
            else
              w[e.c] = csub(cur, cmul(lik, e.v))
            end
          end
        end
      end
    end
    -- 列主元（ILUTP）: 在主元过小/为 0 时把剩余列中模最大的列换到对角位置
    if use_pivot then
      local bestc, bestv = nil, 0.0
      for c, val in pairs(w) do
        if c >= i then
          local av = cabs(val)
          if av > bestv then bestv = av; bestc = c end
        end
      end
      local diagv = w[i]
      local diagabs = (diagv ~= nil) and cabs(diagv) or 0.0
      local need_swap = (diagv == nil) or czero(diagv)
        or (pivot_tol > 0 and diagabs < pivot_tol * bestv)
      if need_swap and bestc ~= nil and bestc ~= i then
        w[i], w[bestc] = w[bestc], w[i]
        local oi, ob = perm[i], perm[bestc]
        perm[i], perm[bestc] = ob, oi
        pos[oi] = bestc
        pos[ob] = i
        -- 列 i 与 bestc 互换后，前面各行已存的 U 列号也要同步互换并重新排序
        for j = 1, i - 1 do
          local Ur = Urow[j]
          local touched = false
          for t = 1, #Ur do
            local e = Ur[t]
            if e.c == i then e.c = bestc; touched = true
            elseif e.c == bestc then e.c = i; touched = true end
          end
          if touched then
            table.sort(Ur, function(a, b) return a.c < b.c end)
          end
        end
      end
    end
    local L, U = {}, {}
    -- 当前行拆成严格下三角部分 L 与含对角的上三角部分 U
    local diag = w[i]
    -- 零/过小主元: 可选对角位移
    local small = (diag == nil) or czero(diag)
      or (pivot_tol > 0 and cabs(diag) < pivot_tol * rownorm)
    if small and diag_shift > 0 then
      if diag == nil then diag = diag_shift else diag = cadd(diag, diag_shift) end
      w[i] = diag
    end
    if diag == nil or czero(diag) then
      if kind == "ilu0" then fail("ILU0 factorization encountered a zero pivot")
      else fail("ILUT factorization encountered a zero pivot") end
    end
    if kind == "ilu0" then
      for c, val in pairs(w) do
        if val ~= nil and not czero(val) then
          if c < i then
            L[#L + 1] = { c = c, v = val }
          elseif c > i then
            U[#U + 1] = { c = c, v = val }
          end
        end
      end
      U[#U + 1] = { c = i, v = diag }
      table.sort(L, function(a, b) return a.c < b.c end)
      table.sort(U, function(a, b) return a.c < b.c end)
    else
      -- 丢弃阈值相对行范数：模小于 thr 的填入元被丢弃，L/U 候选各自按模从大到小裁剪
      local thr = drop * rownorm
      local Lcand, Ucand = {}, {}
      for c, val in pairs(w) do
        if c < i and cabs(val) >= thr and not czero(val) then
          Lcand[#Lcand + 1] = { c = c, v = val }
        elseif c > i and cabs(val) >= thr and not czero(val) then
          Ucand[#Ucand + 1] = { c = c, v = val }
        end
      end
      table.sort(Lcand, function(a, b)
        local aa, bb = cabs(a.v), cabs(b.v)
        if aa ~= bb then return aa > bb end
        return a.c < b.c
      end)
      table.sort(Ucand, function(a, b)
        local aa, bb = cabs(a.v), cabs(b.v)
        if aa ~= bb then return aa > bb end
        return a.c < b.c
      end)
      -- 每行 L/U 各最多保留 maxfill 个填入元，最后补上对角元
      for t = 1, math.min(#Lcand, maxfill) do L[#L + 1] = Lcand[t] end
      for t = 1, math.min(#Ucand, maxfill) do U[#U + 1] = Ucand[t] end
      U[#U + 1] = { c = i, v = diag }
      table.sort(L, function(a, b) return a.c < b.c end)
      table.sort(U, function(a, b) return a.c < b.c end)
    end
    Lrow[i], Urow[i], Udiag[i] = L, U, diag
  end
  -- 预条件作用 z = M^{-1} r：前代 L y = r，回代 U v = y，再按 perm 还原列置换
  -- @param r table 长度 n 的输入向量（number 或 {re,im}）
  -- @return table z，满足 M z = r
  local apply = function(r)
    local y = {}
    -- 前代：L 为单位下三角，逐行减去已求分量
    for i = 1, n do
      local s = r[i]
      local L = Lrow[i]
      for t = 1, #L do s = csub(s, cmul(L[t].v, y[L[t].c])) end
      y[i] = s
    end
    local v = {}
    -- 回代：U 含对角，逐行减去右侧已求分量后除以 Udiag
    for i = n, 1, -1 do
      local s = y[i]
      local U = Urow[i]
      for t = 1, #U do
        local e = U[t]
        if e.c > i then s = csub(s, cmul(e.v, v[e.c])) end
      end
      v[i] = cdiv(s, Udiag[i])
    end
    local z = {}
    -- 列主元通过置换列实现：v 的第 k 个分量属于原列 perm[k]，据此放回原顺序
    for k = 1, n do z[perm[k]] = v[k] end
    return z
  end
  return apply, { Lrow = Lrow, Urow = Urow, Udiag = Udiag, perm = perm, n = n }
end

-- 构造 SSOR / 对称 Gauss-Seidel 预条件子：M = 1/(omega*(2-omega)) * (D + omega*L) * D^{-1} * (D + omega*U)，0 < omega < 2
-- @param csr table CSR 行结构（1 起始列号）
-- @param n number 阶数
-- @param omega number 松弛因子（0 < omega < 2）
-- @return function, table apply(r)->z 与对角数组 d
local function build_ssor(csr, n, omega)
  local d = {}
  for i = 1, n do
    local diag = nil
    local row = csr[i]
    for t = 1, #row do
      local e = row[t]
      if e.c == i then diag = e.v end
    end
    if diag == nil or czero(diag) then fail("SSOR preconditioner has a zero diagonal entry") end
    d[i] = diag
  end
  local w = omega
  local scale = omega * (2 - omega)
  -- 预条件作用 z = M^{-1} r：前代 (D + omega L) y = r，回代 (D + omega U) z = D y，最后整体乘 scale
  -- @param r table 长度 n 的输入向量
  -- @return table 预条件作用结果 z = M^{-1} r
  local apply = function(r)
    local y = {}
    for i = 1, n do
      local s = r[i]
      local row = csr[i]
      for t = 1, #row do
        local e = row[t]
        if e.c < i then s = csub(s, cmul(w, cmul(e.v, y[e.c]))) end
      end
      y[i] = cdiv(s, d[i])
    end
    local z = {}
    -- 回代 (D + omega U) z = D y，并按 scale = omega*(2-omega) 统一缩放
    for i = n, 1, -1 do
      local s = cmul(d[i], y[i])
      local row = csr[i]
      for t = 1, #row do
        local e = row[t]
        if e.c > i then s = csub(s, cmul(w, cmul(e.v, z[e.c]))) end
      end
      z[i] = cdiv(s, d[i])
    end
    if scale ~= 1 then
      for i = 1, n do z[i] = cmul(scale, z[i]) end
    end
    return z
  end
  return apply, d
end

-- 构造 SSOR 预条件子 apply 的 Hermitian 伴随 P^H，用于右预条件 LSQR/LSMR 的 B^H = P^H A^H
-- @param csr table CSR 行结构（1 起始列号）
-- @param n number 阶数
-- @param omega number 松弛因子
-- @param d table SSOR 对角数组（build_ssor 的第二返回值）
-- @return function apply_adj(u)->z（即 P^H u）
local function build_ssor_adjoint(csr, n, omega, d)
  -- 先按列收集严格非对角元的共轭，得到 P^H 前代/回代所需的 U^H 与 L^H 稀疏结构
  local cols = {}
  for i = 1, n do cols[i] = {} end
  for j = 1, n do
    local row = csr[j]
    for t = 1, #row do
      local e = row[t]
      if e.c ~= j then
        cols[e.c][#cols[e.c] + 1] = { r = j, v = cconj(e.v) }
      end
    end
  end
  local w = omega
  local scale = omega * (2 - omega)
  -- 预条件伴随作用 z = P^H u = scale * (D + omega L)^{-H} D^H (D + omega U)^{-H} u
  -- @param u table 长度 n 的输入向量
  -- @return table 伴随作用结果 z = P^H u
  local apply_adj = function(u)
    -- (D + omega U)^H x = u  （前代，使用上三角的共轭转置）
    local x = {}
    for i = 1, n do
      local s = u[i]
      local ci = cols[i]
      for t = 1, #ci do
        local e = ci[t]
        if e.r < i then s = csub(s, cmul(w, cmul(e.v, x[e.r]))) end
      end
      x[i] = cdiv(s, cconj(d[i]))
    end
    -- y = D^H x
    local y = {}
    for i = 1, n do y[i] = cmul(cconj(d[i]), x[i]) end
    -- (D + omega L)^H z = y  （回代，使用下三角的共轭转置）
    local z = {}
    for i = n, 1, -1 do
      local s = y[i]
      local ci = cols[i]
      for t = 1, #ci do
        local e = ci[t]
        if e.r > i then s = csub(s, cmul(w, cmul(e.v, z[e.r]))) end
      end
      z[i] = cdiv(s, cconj(d[i]))
    end
    if scale ~= 1 then
      for i = 1, n do z[i] = cmul(scale, z[i]) end
    end
    return z
  end
  return apply_adj
end

-- 构造 ILU 预条件子 apply 的 Hermitian 伴随 P^H = L^{-H} U^{-H} S^H，用于右预条件 LSQR/LSMR
-- @param fact table build_ilu 返回的因子信息（Lrow/Urow/Udiag/perm/n）
-- @return function apply_adj(u)->z（即 P^H u）
local function build_ilu_adjoint(fact)
  local n = fact.n
  local UT, LT = {}, {}
  for i = 1, n do UT[i] = {}; LT[i] = {} end
  -- 转置结构：U 的严格上三角按列存为 UT（列 -> 行号），L 的严格下三角按列存为 LT，值预先取共轭
  for k = 1, n do
    local Uk = fact.Urow[k]
    for t = 1, #Uk do
      local e = Uk[t]
      if e.c > k then
        UT[e.c][#UT[e.c] + 1] = { k = k, v = cconj(e.v) }
      end
    end
    local Lk = fact.Lrow[k]
    for t = 1, #Lk do
      local e = Lk[t]
      if e.c < k then
        LT[e.c][#LT[e.c] + 1] = { k = k, v = cconj(e.v) }
      end
    end
  end
  -- 预条件伴随作用 z = P^H u：依次做 S^H、U^{-H} 前代与 L^{-H} 回代
  -- @param u table 长度 n 的输入向量
  -- @return table 伴随作用结果 z = P^H u
  local apply_adj = function(u)
    -- w = S^H u: w[k] = u[perm[k]]
    local w = {}
    for k = 1, n do w[k] = u[fact.perm[k]] end
    -- U^H t = w（下三角前代）
    local t = {}
    for i = 1, n do
      local s = w[i]
      local ui = UT[i]
      for a = 1, #ui do s = csub(s, cmul(ui[a].v, t[ui[a].k])) end
      t[i] = cdiv(s, cconj(fact.Udiag[i]))
    end
    -- L^H z = t（单位上三角回代）
    local z = {}
    for i = n, 1, -1 do
      local s = t[i]
      local li = LT[i]
      for a = 1, #li do s = csub(s, cmul(li[a].v, z[li[a].k])) end
      z[i] = s
    end
    return z
  end
  return apply_adj
end

-- 校验 CSR 矩阵为实对称或复 Hermitian：逐对比较 A_ij 与 A_ji / conj(A_ji)，缺失元素视为 0
-- @param csr table CSR 行结构（1 起始列号）
-- @param n number 阶数
-- @param complex_mode boolean true 按 Hermitian 比较，false 按实对称比较
-- @param who string 报错前缀
-- @param msg string 校验失败时的错误说明
-- @return 无返回值；不满足时抛错
local function check_hermitian_csr(csr, n, complex_mode, who, msg)
  local map = {}
  local maxa = 0.0
  for i = 1, n do
    local mrow = {}
    local row = csr[i]
    for t = 1, #row do
      local e = row[t]
      mrow[e.c] = e.v
      local a = cabs(e.v)
      if a > maxa then maxa = a end
    end
    map[i] = mrow
  end
  -- 容差随最大模缩放，只检查已存储位置对应的配对
  local tol = 1e-9 * math.max(1.0, maxa)
  for i = 1, n do
    local mi = map[i]
    for j, v in pairs(mi) do
      local w = map[j] and map[j][i]
      local diff
      if complex_mode then
        diff = cabs(csub(v, cconj(w or 0.0)))
      else
        diff = math.abs(v - (w or 0.0))
      end
      if diff > tol then fail(who .. ": " .. msg) end
    end
  end
end

-- 校验 ILU 因子可作为对称正定预条件子：无列置换、对角元实正、且 U = D L^H
-- @param fact table build_ilu 返回的因子信息
-- @param n number 阶数
-- @param who string 报错前缀
-- @return 无返回值；不满足时抛错
local function check_symmetric_ilu(fact, n, who)
  for k = 1, n do
    if fact.perm[k] ~= k then
      fail(who .. ": MINRES requires a symmetric positive definite ILU preconditioner (pivoting breaks symmetry)")
    end
  end
  local Lmap, Umap = {}, {}
  local maxd = 0.0
  for i = 1, n do
    local lm, um = {}, {}
    for t = 1, #fact.Lrow[i] do
      local e = fact.Lrow[i][t]
      lm[e.c] = e.v
    end
    for t = 1, #fact.Urow[i] do
      local e = fact.Urow[i][t]
      um[e.c] = e.v
    end
    Lmap[i], Umap[i] = lm, um
    local dmax = cabs(fact.Udiag[i])
    if dmax > maxd then maxd = dmax end
  end
  local tol = 1e-9 * math.max(1.0, maxd)
  for i = 1, n do
    local d = fact.Udiag[i]
    local dr, di = d, 0.0
    if type(d) == "table" then dr, di = d.re, d.im end
    -- 对角元必须为正实数（虚部在容差内视为 0）
    if not (dr > 0) or math.abs(di) > tol then
      fail(who .. ": MINRES requires a symmetric positive definite ILU preconditioner (non-positive pivot)")
    end
    local um = Umap[i]
    for j, uv in pairs(um) do
      if j > i then
        local lv = Lmap[j] and Lmap[j][i]
        local expect = cmul(d, cconj(lv or 0.0))
        if cabs(csub(uv, expect)) > tol then
          fail(who .. ": MINRES requires a symmetric positive definite ILU preconditioner (ILU factors are not symmetric)")
        end
      end
    end
    local lm = Lmap[i]
    for j, lv in pairs(lm) do
      local uv = Umap[j] and Umap[j][i]
      local expect = cmul(fact.Udiag[j], cconj(lv))
      if cabs(csub(uv or 0.0, expect)) > tol then
        fail(who .. ": MINRES requires a symmetric positive definite ILU preconditioner (ILU factors are not symmetric)")
      end
    end
  end
end

------------------------------------------------------------------------------
-- 迭代选项读取
------------------------------------------------------------------------------

-- 读取布尔选项：按候选键顺序取第一个非 nil 值，接受布尔、数值（非零为真）或 "true"/"1"/"yes" 等字符串
-- @param tbl table 选项表
-- @param keys table 候选键名数组（按优先级）
-- @param default boolean 全部缺省时的默认值
-- @return boolean 选中的布尔值（全部缺省时为 default）
local function read_opts_bool(tbl, keys, default)
  for i = 1, #keys do
    local k = keys[i]
    local v = tbl[k]
    if v ~= nil then
      if type(v) == "boolean" then return v end
      if type(v) == "number" then return v ~= 0 end
      if type(v) == "string" then
        local lv = v:lower()
        if lv == "true" or lv == "1" or lv == "yes" then return true end
        if lv == "false" or lv == "0" or lv == "no" then return false end
      end
      fail("sparse_iterative " .. k .. ": expected a boolean")
    end
  end
  return default
end

-- 读取数值选项：按候选键顺序取第一个非 nil 值，接受数字字符串或数值节点
-- @param tbl table 选项表
-- @param keys table 候选键名数组
-- @param default number 缺省值
-- @return number 选中的数值（全部缺省时为 default）
local function read_opts_num(tbl, keys, default)
  for i = 1, #keys do
    local k = keys[i]
    local v = tbl[k]
    if v ~= nil then
      if type(v) == "string" then
        local nv = tonumber(v)
        if nv == nil then fail("sparse_iterative " .. k .. ": expected a number") end
        return nv
      end
      return to_num(v, "sparse_iterative " .. k)
    end
  end
  return default
end

-- 读取整数选项：按候选键顺序取第一个非 nil 值，并用 as_int 校验
-- @param tbl table 选项表
-- @param keys table 候选键名数组
-- @param default number 缺省值
-- @return number 整数
local function read_opts_int(tbl, keys, default)
  for i = 1, #keys do
    local k = keys[i]
    if tbl[k] ~= nil then return as_int(tbl[k], "sparse_iterative " .. k) end
  end
  return default
end

------------------------------------------------------------------------------
-- 迭代核心（按 method 分派各迭代法）
------------------------------------------------------------------------------

-- 迭代求解核心：解析并校验选项、构建 CSR 与预条件子，按 method 分派，返回数值结果表
-- @param sp table 内部稀疏对象
-- @param rhs node vector(m) 右端项节点（可为复数）
-- @param opts table|nil 选项表（见文件头 sparse_iterative 说明）
-- @param who string 报错前缀（"sparse_iterative" 或 "sparse_operator"）
-- @return table { solution, n, converged, iterations, initial_residual, final_residual, termination, solution_norm, normal_residual, status }
local function iterative_core(sp, rhs, opts, who)
  opts = opts or {}
  local method = opts.method
  if type(method) ~= "string" then fail(who .. ": opts.method is required (cg|bicgstab|gmres|minres|lsqr|lsmr)") end
  local VALID_M = { cg = true, bicgstab = true, gmres = true, minres = true, lsqr = true, lsmr = true }
  if not VALID_M[method] then fail(who .. ": unknown iterative method '" .. tostring(method) .. "'") end
  local m, n = sp.rows, sp.cols
  -- rhs 必须为 vector(m)
  if type(rhs) ~= "table" or rhs.k ~= "vector" or #rhs.items ~= m then
    fail(who .. ": iterative vector dimension mismatch")
  end
  local b = {}
  local rhs_complex = false
  for i = 1, m do
    local z = to_cval(rhs.items[i], who .. " rhs")
    if type(z) == "table" then rhs_complex = true end
    b[i] = z
  end

  local atol = read_opts_num(opts, { "absolute_tolerance", "atol", "tolerance" }, 1e-12)
  local rtol = read_opts_num(opts, { "relative_tolerance", "rtol" }, 1e-8)
  local maxit = read_opts_int(opts, { "maximum_iterations", "max_iterations", "maxit" }, 1000)
  if maxit <= 0 then maxit = 1000 end
  local pname = opts.preconditioner or "none"
  if type(pname) ~= "string" then fail(who .. ": invalid preconditioner") end
  local VALID_P = { none = true, jacobi = true, ilu0 = true, ilut = true, ilutp = true, ssor = true }
  if not VALID_P[pname] then
    fail(who .. ": unknown iterative preconditioner")
  end
  if (method == "cg" or method == "bicgstab" or method == "gmres" or method == "minres") and m ~= n then
    fail(who .. ": iterative method " .. method .. " requires a square matrix")
  end
  local is_ls = (method == "lsqr" or method == "lsmr")
  if is_ls and pname ~= "none" and pname ~= "jacobi" and m ~= n then
    fail(who .. ": LSQR/LSMR preconditioner " .. pname .. " requires a square matrix")
  end
  local ilu_like = (pname == "ilu0" or pname == "ilut" or pname == "ilutp")
  local symmetric_ilu = read_opts_bool(opts, { "symmetric_ilu", "symmetric_preconditioner" }, false)
  if method == "minres" and ilu_like and not symmetric_ilu then
    fail(who .. ": MINRES supports only none, jacobi or ssor preconditioners (set symmetric_ilu=true for symmetric positive definite ILU0/ILUT)")
  end
  if ilu_like and m ~= n then
    fail(who .. ": ILU preconditioner requires a square matrix")
  end
  local restart = read_opts_int(opts, { "restart" }, math.min(n, 30))
  if restart <= 0 then restart = math.min(n, 30) end
  if restart <= 0 then restart = 1 end
  local drop = read_opts_num(opts, { "drop_tolerance", "drop-tolerance" }, 1e-4)
  local maxfill = read_opts_int(opts, { "maximum_fill", "maximum-fill" }, 20)
  if maxfill < 0 then maxfill = 0 end
  local default_piv = (pname == "ilutp") and 1e-12 or 0.0
  local pivot_tol = read_opts_num(opts, { "pivot_tolerance", "pivot-tolerance" }, default_piv)
  if pivot_tol < 0 then pivot_tol = 0.0 end
  local pivoting = read_opts_bool(opts, { "pivoting" }, pname == "ilutp")
  if pivot_tol > 0 then pivoting = true end
  local diag_shift = read_opts_num(opts, { "diagonal_shift", "diagonal-shift" }, 0.0)
  if diag_shift < 0 then fail(who .. ": diagonal_shift must be nonnegative") end
  local omega = read_opts_num(opts, { "ssor_omega", "omega" }, 1.0)
  if pname == "ssor" and not (omega > 0 and omega < 2) then
    fail(who .. ": SSOR omega must satisfy 0 < omega < 2")
  end

  -- CSR（1-based 行/列，跳过零值条目；复数条目保留 {re,im}）
  local csr = {}
  for i = 1, m do csr[i] = {} end
  local matrix_complex = false
  for i = 1, #sp.entries do
    local e = sp.entries[i]
    local v = to_cval(e.v, who .. " entry")
    if type(v) == "table" then matrix_complex = true end
    if not czero(v) then
      local row = csr[e.r + 1]
      row[#row + 1] = { c = e.c + 1, v = v }
    end
  end
  -- 稀疏矩阵向量乘 y = A x（按 CSR 行累加，实数/复数统一）
  -- @param x table 长度 n 的数值向量
  -- @return table 长度 m 的结果向量
  local function matvec(x)
    local y = {}
    for i = 1, m do
      local s = 0.0
      local row = csr[i]
      for t = 1, #row do
        local e = row[t]
        s = cadd(s, cmul(e.v, x[e.c]))
      end
      y[i] = s
    end
    return y
  end
  -- 共轭转置乘 x = A^H y：按行取共轭元累加到列上（实数时退化为 A^T y）
  -- @param y table 长度 m 的数值向量
  -- @return table 长度 n 的结果向量
  local function rmatvec(y)
    -- A^H y（复数时取共轭转置；实数退化为 A^T y）
    local x = {}
    for j = 1, n do x[j] = 0.0 end
    for i = 1, m do
      local yi = y[i]
      if not czero(yi) then
        local row = csr[i]
        for t = 1, #row do
          local e = row[t]
          x[e.c] = cadd(x[e.c], cmul(cconj(e.v), yi))
        end
      end
    end
    return x
  end
  -- 计算真实残差 r = b - A x（用于收敛判定，避免递推残差的舍入漂移）
  -- @param x table 长度 n 的当前解
  -- @return table 长度 m 的残差向量
  local function residual(x)
    local r = {}
    for i = 1, m do r[i] = b[i] end
    for i = 1, m do
      local s = 0.0
      local row = csr[i]
      for t = 1, #row do
        local e = row[t]
        s = cadd(s, cmul(e.v, x[e.c]))
      end
      r[i] = csub(b[i], s)
    end
    return r
  end
  local precond
  local precond_adj
  -- 预条件子作用 z = M^{-1} r（转发到当前配置的 precond 闭包）
  -- @param r table 输入向量
  -- @return table 预条件后的向量
  local function apply_precond(r)
    return precond(r)
  end
  -- 预条件伴随作用 z = M^{-H} r（仅右预条件 LSQR/LSMR 使用；其余与 precond 相同）
  -- @param r table 输入向量
  -- @return table 预条件伴随作用后的向量
  local function apply_precond_adj(r)
    return precond_adj(r)
  end

  local invdiag = {}
  local ilu_fact = nil
  local ssor_diag = nil
  if is_ls and pname == "jacobi" then
    -- 最小二乘：正规方程 A^H A 的 Jacobi（列范数平方，Hermitian 版本为实数正对角）
    local col2 = {}
    for j = 1, n do col2[j] = 0.0 end
    for i = 1, m do
      local row = csr[i]
      for t = 1, #row do
        local e = row[t]
        col2[e.c] = col2[e.c] + csqabs(e.v)
      end
    end
    for j = 1, n do
      if col2[j] == 0 then fail(who .. ": Jacobi preconditioner has a zero diagonal entry") end
    end
    -- LSQR/LSMR 的 Jacobi：按正规方程 A^H A 的对角（列模平方）逐分量相除
    -- @param r table 长度 n 的向量
    -- @return table z，z[j] = r[j] / sum_i |a_ij|^2
    precond = function(r)
      local z = {}
      for j = 1, n do z[j] = cdiv(r[j], col2[j]) end
      return z
    end
    precond_adj = precond
  elseif pname == "jacobi" then
    for i = 1, n do invdiag[i] = 0.0 end
    for i = 1, m do
      local row = csr[i]
      for t = 1, #row do
        local e = row[t]
        if e.c == i then invdiag[i] = e.v end
      end
    end
    for i = 1, n do
      if czero(invdiag[i]) then fail("Jacobi preconditioner has a zero diagonal entry") end
    end
    -- Jacobi 预条件：逐分量除以对角元 A_ii
    -- @param r table 长度 n 的向量
    -- @return table z，z[i] = r[i] / A_ii
    precond = function(r)
      local z = {}
      for i = 1, n do z[i] = cdiv(r[i], invdiag[i]) end
      return z
    end
    precond_adj = precond
  elseif ilu_like then
    if m ~= n then fail(who .. ": ILU preconditioner requires a square matrix") end
    local kind = (pname == "ilu0") and "ilu0" or "ilut"
    local apply, fact = build_ilu(csr, n, kind, {
      drop = drop, maxfill = maxfill, pivoting = pivoting,
      pivot_tol = pivot_tol, diag_shift = diag_shift,
    })
    precond = apply
    precond_adj = is_ls and build_ilu_adjoint(fact) or apply
    ilu_fact = fact
  elseif pname == "ssor" then
    local apply, d = build_ssor(csr, n, omega)
    precond = apply
    precond_adj = is_ls and build_ssor_adjoint(csr, n, omega, d) or apply
    ssor_diag = d
  else
    -- 无预条件：返回输入向量的浅拷贝，避免调用方数组被后续原地修改
    -- @param r table 输入向量
    -- @return table 与 r 等长的拷贝
    precond = function(r)
      local z = {}
      for i = 1, #r do z[i] = r[i] end
      return z
    end
    precond_adj = precond
  end

  -- 复数 Hermitian 条件 / MINRES 对称正定预条件检查
  if matrix_complex and method == "cg" then
    check_hermitian_csr(csr, n, true, who, "complex CG requires a Hermitian positive definite matrix")
  end
  if matrix_complex and method == "minres" then
    check_hermitian_csr(csr, n, true, who, "complex MINRES requires a Hermitian matrix")
  end
  if method == "minres" and (pname == "ssor" or ilu_like) then
    if not matrix_complex then
      check_hermitian_csr(csr, n, false, who,
        "MINRES with preconditioner " .. pname .. " requires a symmetric matrix")
    end
    if ilu_like then check_symmetric_ilu(ilu_fact, n, who) end
  end

  -- 判断数学上应为正实数的量：实部为正且虚部相对可忽略（容差 1e-10）
  -- @param z number|table Lua number 或 {re, im}
  -- @return boolean 实部为正且虚部在容差内时为 true
  local function positive_real(z)
    if type(z) == "number" then return z > 0 end
    return z.re > 0 and math.abs(z.im) <= 1e-10 * math.max(1.0, math.abs(z.re))
  end
  if method == "minres" and pname == "jacobi" then
    for i = 1, n do
      if not positive_real(invdiag[i]) then fail(who .. ": MINRES requires a positive Jacobi preconditioner") end
    end
  end
  if method == "minres" and pname == "ssor" then
    for i = 1, n do
      if not positive_real(ssor_diag[i]) then
        fail(who .. ": MINRES requires a positive diagonal for the SSOR preconditioner")
      end
    end
  end

  -- 初始猜测
  local x = {}
  local initial_complex = false
  if opts.initial ~= nil then
    local init = opts.initial
    if type(init) ~= "table" or init.k ~= "vector" or #init.items ~= n then
      fail(who .. ": initial guess vector dimension mismatch")
    end
    for i = 1, n do
      local z = to_cval(init.items[i], who .. " initial guess")
      if type(z) == "table" then initial_complex = true end
      x[i] = z
    end
  else
    for i = 1, n do x[i] = 0.0 end
  end

  local r0 = residual(x)
  local initial_res = norm2(r0)
  local bnorm = norm2(b)
  local iterations = 0
  local converged = false
  local termination = "iteration_limit"

  if m == 0 then
    converged = true
    termination = "residual"
    initial_res = 0.0
  elseif n == 0 then
    iterations = 0
    if initial_res <= atol then converged = true; termination = "residual" else termination = "breakdown" end
  else
    if method == "cg" then
      -- Hermitian 正定 CG（复数输入要求矩阵 Hermitian，见上方校验）
      local thresh = atol + rtol * initial_res
      if initial_res <= atol or initial_res == 0 then
        converged = true; termination = "residual"
      else
        local pv = apply_precond(r0)
        local p = {}
        for i = 1, n do p[i] = pv[i] end
        local r = {}
        for i = 1, n do r[i] = r0[i] end
        local rz = realpart(dot(r, pv))
        for it = 1, maxit do
          iterations = it
          local Ap = matvec(p)
          local pAp = realpart(dot(p, Ap))
          -- p^H A p 必须为正（A 正定）；非正或 NaN 说明无法继续迭代
          if pAp <= 0 or pAp ~= pAp then termination = "breakdown"; break end
          local alpha = cdiv(rz, pAp)
          for i = 1, n do
            x[i] = cadd(x[i], cmul(alpha, p[i]))
            r[i] = csub(r[i], cmul(alpha, Ap[i]))
          end
          -- 用显式残差判断收敛，避免递推残差的舍入漂移
          local rt = residual(x)
          if norm2(rt) <= thresh then converged = true; termination = "residual"; break end
          local z = apply_precond(r)
          local rz_new = realpart(dot(r, z))
          -- rz 为 0 或非有限时下一步的 beta 不可用，判定 breakdown
          if rz == 0 or rz_new ~= rz_new then termination = "breakdown"; break end
          local beta = rz_new / rz
          for i = 1, n do p[i] = cadd(z[i], cmul(beta, p[i])) end
          rz = rz_new
          if it == maxit then termination = "iteration_limit" end
        end
      end
    elseif method == "bicgstab" then
      local thresh = atol + rtol * initial_res
      if initial_res <= atol or initial_res == 0 then
        converged = true; termination = "residual"
      else
        local r = {}
        for i = 1, n do r[i] = r0[i] end
        local rhat = {}
        for i = 1, n do rhat[i] = r0[i] end
        local p = {}
        local v = {}
        for i = 1, n do p[i] = 0.0; v[i] = 0.0 end
        local rho = 1.0
        local alpha, omega = 1.0, 1.0
        local breakdown = false
        -- tiny 为 breakdown 判定阈值：rho、omega 或分母过小会把舍入误差急剧放大
        local tiny = 1e-300
        for it = 1, maxit do
          iterations = it
          local rho_new = dot(rhat, r)
          if cabs(rho_new) < tiny then termination = "breakdown"; breakdown = true; break end
          if it == 1 then
            for i = 1, n do p[i] = r[i] end
          else
            if cabs(omega) < tiny then termination = "breakdown"; breakdown = true; break end
            local beta = cmul(cdiv(rho_new, rho), cdiv(alpha, omega))
            for i = 1, n do p[i] = cadd(r[i], cmul(beta, csub(p[i], cmul(omega, v[i])))) end
          end
          local phat = apply_precond(p)
          local vnew = matvec(phat)
          for i = 1, n do v[i] = vnew[i] end
          local den = dot(rhat, v)
          if cabs(den) < tiny then termination = "breakdown"; breakdown = true; break end
          alpha = cdiv(rho_new, den)
          local s = {}
          for i = 1, n do s[i] = csub(r[i], cmul(alpha, v[i])) end
          if norm2(s) <= thresh then
            for i = 1, n do x[i] = cadd(x[i], cmul(alpha, phat[i])) end
            local rt = residual(x)
            if norm2(rt) <= thresh then converged = true; termination = "residual"; break end
            for i = 1, n do s[i] = rt[i]; r[i] = rt[i] end
          end
          local shat = apply_precond(s)
          local t = matvec(shat)
          local tt = realpart(dot(t, t))
          if tt < tiny then termination = "breakdown"; breakdown = true; break end
          omega = cdiv(dot(t, s), tt)
          for i = 1, n do
            x[i] = cadd(x[i], cadd(cmul(alpha, phat[i]), cmul(omega, shat[i])))
          end
          for i = 1, n do r[i] = csub(s[i], cmul(omega, t[i])) end
          if cabs(omega) < tiny then termination = "breakdown"; breakdown = true; break end
          local rt = residual(x)
          if norm2(rt) <= thresh then converged = true; termination = "residual"; break end
          rho = rho_new
          if it == maxit then termination = "iteration_limit" end
        end
        if not converged and not breakdown then termination = "iteration_limit" end
      end
    elseif method == "gmres" then
      local thresh = atol + rtol * initial_res
      local tiny = 1e-300
      if initial_res <= atol or initial_res == 0 then
        converged = true; termination = "residual"
      else
        local cycles = 0
        while not converged and iterations < maxit do
          cycles = cycles + 1
          if cycles > 100000 then break end
          local rt = residual(x)
          local rpre = apply_precond(rt)
          local beta = norm2(rpre)
          if beta == 0 then converged = true; termination = "residual"; break end
          local mcycle = math.min(restart, maxit - iterations, n)
          if mcycle <= 0 then break end
          local V = {}
          local v1 = {}
          for i = 1, n do v1[i] = cdiv(rpre[i], beta) end
          V[1] = v1
          local H = {}
          for i = 1, mcycle + 1 do
            H[i] = {}
            for j = 1, mcycle do H[i][j] = 0.0 end
          end
          local cs, sn, g = {}, {}, {}
          for i = 1, mcycle + 1 do g[i] = 0.0 end
          g[1] = beta
          local jdone = 0
          local happy = false
          local small_est = false
          for j = 1, mcycle do
            iterations = iterations + 1
            jdone = j
            local w = apply_precond(matvec(V[j]))
            -- MGS 两遍（Hermitian 内积）：二次正交化补偿舍入误差，保持 V 的列正交
            for pass = 1, 2 do
              for i = 1, j do
                local hij = dot(w, V[i])
                H[i][j] = cadd(H[i][j], hij)
                local vi = V[i]
                for t = 1, n do w[t] = csub(w[t], cmul(hij, vi[t])) end
              end
            end
            local wnorm = norm2(w)
            H[j + 1][j] = wnorm
            if wnorm > tiny then
              local vn = {}
              for t = 1, n do vn[t] = cdiv(w[t], wnorm) end
              V[j + 1] = vn
            else
              happy = true
            end
            -- 应用之前的 Givens 旋转（复数时 G = [[c, s], [-conj(s), c]]）
            for i = 1, j - 1 do
              local h1, h2 = H[i][j], H[i + 1][j]
              local t1 = cadd(cmul(cs[i], h1), cmul(sn[i], h2))
              local t2 = cadd(cmul(cneg(cconj(sn[i])), h1), cmul(cs[i], h2))
              H[i][j] = t1
              H[i + 1][j] = t2
            end
            local a = H[j][j]
            local b2 = H[j + 1][j]
            -- 全为实数时用实 Givens；出现复数时用酉 Givens（c 为实数，s 吸收相位）
            local both_real = (type(a) == "number" and type(b2) == "number")
            local rho
            if both_real then
              rho = math.sqrt(a * a + b2 * b2)
              if rho == 0 then
                cs[j], sn[j] = 1.0, 0.0
              else
                cs[j], sn[j] = a / rho, b2 / rho
              end
            else
              local aa, bb = cabs(a), cabs(b2)
              rho = math.sqrt(aa * aa + bb * bb)
              if rho == 0 then
                cs[j], sn[j] = 1.0, 0.0
              elseif aa == 0 then
                cs[j] = 0.0
                sn[j] = cdiv(b2, bb)
              else
                cs[j] = aa / rho
                sn[j] = cdiv(cmul(aa, cconj(b2)), cmul(rho, cconj(a)))
              end
            end
            if both_real then
              H[j][j] = rho
            else
              H[j][j] = cadd(cmul(cs[j], a), cmul(sn[j], b2))
            end
            H[j + 1][j] = 0.0
            local g1 = g[j]
            g[j] = cmul(cs[j], g1)
            g[j + 1] = cmul(cneg(cconj(sn[j])), g1)
            -- 剩余分量已达阈值（或 happy breakdown、迭代用尽）时提前结束本 cycle，转入回代
            if cabs(g[j + 1]) <= thresh or happy or iterations >= maxit then
              small_est = cabs(g[j + 1]) <= thresh
              break
            end
          end
          -- 回代 H[1..jdone][1..jdone] y = g[1..jdone]
          local yv = {}
          local sing = false
          for i = jdone, 1, -1 do
            local s = g[i]
            for k = i + 1, jdone do s = csub(s, cmul(H[i][k], yv[k])) end
            local d = H[i][i]
            -- 上三角对角元过小时视为奇异，放弃本次最小二乘更新
            if cabs(d) < tiny then sing = true; break end
            yv[i] = cdiv(s, d)
          end
          if not sing then
            for i = 1, jdone do
              local coef = yv[i]
              local vi = V[i]
              if not czero(coef) then
                for t = 1, n do x[t] = cadd(x[t], cmul(coef, vi[t])) end
              end
            end
          end
          local rnew = residual(x)
          local rn = norm2(rnew)
          if rn <= thresh then converged = true; termination = "residual"; break end
          if sing or (happy and not small_est) then termination = "breakdown"; break end
          if iterations >= maxit then termination = "iteration_limit"; break end
        end
        if not converged and termination == "iteration_limit" then
          -- 已是 iteration_limit 时保持不变
        elseif not converged and termination ~= "breakdown" then
          termination = "iteration_limit"
        end
      end
    elseif method == "minres" then
      local use_plain = (not matrix_complex) and (not rhs_complex) and (not initial_complex)
        and (pname == "none" or pname == "jacobi")
      if use_plain then
      -- 实数矩阵 + none/jacobi: 原有对称 Jacobi 缩放路径 A_s = D^-1/2 A D^-1/2（保持旧行为）
      local scale = nil
      if pname == "jacobi" then
        scale = {}
        for i = 1, n do scale[i] = 1 / math.sqrt(invdiag[i]) end
      end
      local operator, rhs_eff, x_work, to_x
      if scale then
        -- 缩放后的算子 A_s v = S A (S v)，其中 S = D^{-1/2} 即 scale
        -- @param v table 长度 n 的向量
        -- @return table 长度 n 的向量
        operator = function(v)
          local tmp = {}
          for i = 1, n do tmp[i] = scale[i] * v[i] end
          local y = matvec(tmp)
          local out = {}
          for i = 1, n do out[i] = scale[i] * y[i] end
          return out
        end
        rhs_eff = {}
        for i = 1, n do rhs_eff[i] = scale[i] * b[i] end
        x_work = {}
        for i = 1, n do x_work[i] = x[i] / scale[i] end
        -- 把缩放坐标下的解 y 还原到原坐标 x = S y（S = scale = D^{-1/2}）
        -- @param y table 长度 n 的缩放坐标解
        to_x = function(y)
          for i = 1, n do x[i] = scale[i] * y[i] end
        end
      else
        operator = matvec
        rhs_eff = b
        x_work = {}
        for i = 1, n do x_work[i] = x[i] end
        -- 无缩放时直接把迭代解写回 x
        -- @param y table 长度 n 的解向量
        to_x = function(y)
          for i = 1, n do x[i] = y[i] end
        end
      end
      local thresh = atol + rtol * initial_res
      if initial_res <= atol or initial_res == 0 then
        converged = true; termination = "residual"
      else
        local Ax = operator(x_work)
        local r2 = {}
        for i = 1, n do r2[i] = rhs_eff[i] - Ax[i] end
        local r1 = {}
        for i = 1, n do r1[i] = r2[i] end
        local beta = norm2(r2)
        local oldb, dbar, epsln = 0.0, 0.0, 0.0
        local phibar = beta
        local cs, sn = -1.0, 0.0
        local w, w2 = {}, {}
        for i = 1, n do w[i] = 0.0; w2[i] = 0.0 end
        local tiny = 2.220446049250313e-16
        local done = false
        for it = 1, maxit do
          iterations = it
          local s = 1.0 / beta
          local v = {}
          for i = 1, n do v[i] = s * r2[i] end
          local y = operator(v)
          if it >= 2 then
            local f = beta / oldb
            for i = 1, n do y[i] = y[i] - f * r1[i] end
          end
          local alfa = dot(v, y)
          local f2 = alfa / beta
          for i = 1, n do y[i] = y[i] - f2 * r2[i] end
          r1 = r2
          r2 = y
          oldb = beta
          beta = norm2(r2)
          local oldeps = epsln
          local delta = cs * dbar + sn * alfa
          local gbar = sn * dbar - cs * alfa
          epsln = sn * beta
          dbar = -cs * beta
          local gamma = math.sqrt(gbar * gbar + beta * beta)
          if gamma < tiny then gamma = tiny end
          cs = gbar / gamma
          sn = beta / gamma
          local phi = cs * phibar
          phibar = sn * phibar
          local neww = {}
          local xnew = {}
          for i = 1, n do
            neww[i] = (v[i] - oldeps * w2[i] - delta * w[i]) / gamma
            xnew[i] = x_work[i] + phi * neww[i]
          end
          x_work = xnew
          w2 = w
          w = neww
          -- 用原系统真残差判定收敛
          local xs = {}
          if scale then
            for i = 1, n do xs[i] = scale[i] * x_work[i] end
          else
            xs = x_work
          end
          local rt = residual(xs)
          if norm2(rt) <= thresh then converged = true; termination = "residual"; done = true; break end
          if beta == 0 or beta ~= beta then termination = "breakdown"; done = true; break end
          if it == maxit then termination = "iteration_limit" end
        end
        if not done and not converged then
          if termination ~= "breakdown" then termination = "iteration_limit" end
        end
        to_x(x_work)
      end
      else
        -- 通用对称正定预条件 MINRES（复数 Hermitian / ssor / 对称正定 ILU / 复右端项）
        -- 预条件 Lanczos: y = M^{-1} r, beta = sqrt(r^H M^{-1} r)
        local thresh = atol + rtol * initial_res
        if initial_res <= atol or initial_res == 0 then
          converged = true; termination = "residual"
        else
          local r1 = residual(x)
          local ypre = apply_precond(r1)
          local betasq = realpart(dot(r1, ypre))
          local beta = (betasq > 0) and math.sqrt(betasq) or 0.0
          if beta <= 0 then
            termination = "breakdown"
          else
            local r2 = r1
            local oldb, dbar, epsln = 0.0, 0.0, 0.0
            local phibar = beta
            local cs, sn = -1.0, 0.0
            local w, w2 = {}, {}
            for i = 1, n do w[i] = 0.0; w2[i] = 0.0 end
            local tiny = 2.220446049250313e-16
            local done = false
            for it = 1, maxit do
              iterations = it
              local s = 1.0 / beta
              local v = {}
              for i = 1, n do v[i] = cmul(s, ypre[i]) end
              local yv = matvec(v)
              if it >= 2 then
                local f = beta / oldb
                for i = 1, n do yv[i] = csub(yv[i], cmul(f, r1[i])) end
              end
              local alfa = realpart(dot(v, yv))
              local f2 = alfa / beta
              for i = 1, n do yv[i] = csub(yv[i], cmul(f2, r2[i])) end
              r1 = r2
              r2 = yv
              ypre = apply_precond(r2)
              oldb = beta
              local b2 = realpart(dot(r2, ypre))
              beta = (b2 > 0) and math.sqrt(b2) or 0.0
              local oldeps = epsln
              local delta = cs * dbar + sn * alfa
              local gbar = sn * dbar - cs * alfa
              epsln = sn * beta
              dbar = -cs * beta
              local gamma = math.sqrt(gbar * gbar + beta * beta)
              if gamma < tiny then gamma = tiny end
              cs = gbar / gamma
              sn = beta / gamma
              local phi = cs * phibar
              phibar = sn * phibar
              local neww = {}
              for i = 1, n do
                local num = csub(csub(v[i], cmul(oldeps, w2[i])), cmul(delta, w[i]))
                neww[i] = cdiv(num, gamma)
              end
              for i = 1, n do x[i] = cadd(x[i], cmul(phi, neww[i])) end
              w2 = w
              w = neww
              local rt = residual(x)
              if norm2(rt) <= thresh then converged = true; termination = "residual"; done = true; break end
              if beta == 0 or beta ~= beta then termination = "breakdown"; done = true; break end
              if it == maxit then termination = "iteration_limit" end
            end
            if not done and not converged then
              if termination ~= "breakdown" then termination = "iteration_limit" end
            end
          end
        end
      end
    elseif method == "lsqr" or method == "lsmr" then
      -- Golub-Kahan 双对角化（LSQR / LSMR 共用迭代路径）
      local nr0 = norm2(rmatvec(r0)) -- 初始法方程残差 ||A^H r0||，作为收敛判据的基准
      if nr0 <= atol then
        converged = true; termination = "residual"
        iterations = 0
      else
        -- 右预条件 LSQR/LSMR：B = A P，x = P y（P 为预条件子，none 时退化为 B = A）
        -- 双对角化作用于 B：B v = A (P v)，B^H u = P^H (A^H u)；解仍以 x 空间增量维护。
        local r = residual(x)
        local beta = norm2(r)
        local u = {}
        if beta > 0 then
          for i = 1, m do u[i] = cdiv(r[i], beta) end
        else
          for i = 1, m do u[i] = 0.0 end
        end
        local v = apply_precond_adj(rmatvec(u))
        local alpha = norm2(v)
        if alpha > 0 then
          for i = 1, n do v[i] = cdiv(v[i], alpha) end
        end
        -- wx = P w（x 空间搜索方向）；Pv = P v（当前右预条件向量）
        local wx = apply_precond(v)
        local Pv = apply_precond(v)
        local phibar = beta
        local rhobar = alpha
        local breakdown = false
        local tiny = 1e-300
        local thresh_n = atol + rtol * nr0
        for it = 1, maxit do
          iterations = it
          -- u = A (P v) - alpha u = B v - alpha u
          local Av = matvec(Pv)
          for i = 1, m do u[i] = csub(Av[i], cmul(alpha, u[i])) end
          beta = norm2(u)
          if beta > 0 then
            for i = 1, m do u[i] = cdiv(u[i], beta) end
          end
          -- v = P^H A^H u - beta v = B^H u - beta v
          local Atu = rmatvec(u)
          local w = apply_precond_adj(Atu)
          for i = 1, n do v[i] = csub(w[i], cmul(beta, v[i])) end
          alpha = norm2(v)
          if alpha > 0 then
            for i = 1, n do v[i] = cdiv(v[i], alpha) end
          end
          Pv = apply_precond(v)
          local rho = math.sqrt(rhobar * rhobar + beta * beta)
          if rho == 0 then termination = "breakdown"; breakdown = true; break end
          local c = rhobar / rho
          local s = beta / rho
          local theta = s * alpha
          rhobar = -c * alpha
          local phi = c * phibar
          phibar = s * phibar
          local f = phi / rho
          for i = 1, n do x[i] = cadd(x[i], cmul(f, wx[i])) end
          local g = theta / rho
          for i = 1, n do wx[i] = csub(Pv[i], cmul(g, wx[i])) end
          local rt = residual(x)
          local nr = norm2(rmatvec(rt))
          if nr <= thresh_n then converged = true; termination = "residual"; break end
          if alpha == 0 and beta == 0 then
            -- 精确不变子空间: 检查残差
            if norm2(rt) <= atol + rtol * bnorm then converged = true; termination = "residual" else termination = "breakdown" end
            break
          end
          if it == maxit then termination = "iteration_limit" end
        end
        if not converged and not breakdown and termination ~= "iteration_limit" then
          termination = "iteration_limit"
        end
      end
      -- 欠定系统 + 非正交右预条件：右预条件不保持 x 的 2-范数最小性；
      -- 若已得到相容解，用无预条件 CG 解 (A A^H) y = b 并令 x = A^H y 恢复最小范数解。
      if converged and m < n and pname ~= "none" then
        local r_fin = residual(x)
        if norm2(r_fin) <= atol + rtol * bnorm + 1e-12 * math.max(1.0, bnorm) then
          local y = {}
          local rc = {}
          local pc = {}
          for i = 1, m do y[i] = 0.0; rc[i] = b[i]; pc[i] = b[i] end
          local rho_c = realpart(dot(rc, pc))
          local ok_min = true
          if rho_c <= 0 then ok_min = (m == 0 or norm2(rc) <= atol) end
          if ok_min then
            for _ = 1, math.max(1, 2 * m + 5) do
              if norm2(rc) <= atol + rtol * bnorm then break end
              -- 法方程算子 (A A^H) p = A (A^H p)
              local Ap = matvec(rmatvec(pc))
              local pAp = realpart(dot(pc, Ap))
              if pAp <= 0 or pAp ~= pAp then ok_min = false; break end
              local al = cdiv(rho_c, pAp)
              local rc_new = {}
              for i = 1, m do
                y[i] = cadd(y[i], cmul(al, pc[i]))
                rc_new[i] = csub(rc[i], cmul(al, Ap[i]))
              end
              local rho_new = realpart(dot(rc_new, rc_new))
              if rho_new <= 1e-300 then rc = rc_new; break end
              local be = rho_new / rho_c
              for i = 1, m do pc[i] = cadd(rc_new[i], cmul(be, pc[i])) end
              rc = rc_new
              rho_c = rho_new
            end
          end
          if ok_min then
            local x_min = rmatvec(y)
            local r_min = residual(x_min)
            if norm2(r_min) <= atol + rtol * bnorm + 1e-9 * math.max(1.0, bnorm) then
              x = x_min
            end
          end
        end
      end
    end
  end

  -- 最终统计
  local rt = residual(x)
  local final_res = norm2(rt)
  local normal_res = norm2(rmatvec(rt))
  local sol_norm = norm2(x)
  -- 收敛统一记为 residual；未识别的终止原因归为 iteration_limit
  if converged then termination = "residual" end
  if termination ~= "residual" and termination ~= "iteration_limit" and termination ~= "breakdown"
    and termination ~= "stagnation" and termination ~= "stationary" and termination ~= "precision_limit" then
    termination = "iteration_limit"
  end
  local status = converged and 0 or 1
  return {
    solution = x,
    n = n,
    converged = converged,
    iterations = iterations,
    initial_residual = initial_res,
    final_residual = final_res,
    termination = termination,
    solution_norm = sol_norm,
    normal_residual = normal_res,
    status = status,
  }
end

------------------------------------------------------------------------------
-- 迭代结果节点转换与导出
------------------------------------------------------------------------------

-- 把 iterative_core 的数值结果表转成 call("iterative", ...) 节点（实数写 float，复数写 complex）
-- @param res table iterative_core 返回的结果表
-- @return node call("iterative", solution, converged, iterations, initial_residual, final_residual, termination, solution_norm, normal_residual, status)
local function iterative_node(res)
  local sol = {}
  for i = 1, res.n do
    local v = res.solution[i] or 0.0
    if type(v) == "table" then
      sol[i] = complex_node(v.re, v.im)
    else
      if v == 0 then v = 0.0 end
      sol[i] = E.float(v)
    end
  end
  return E.call("iterative",
    E.vector(sol),
    E.bool(res.converged),
    E.num(res.iterations),
    E.float(res.initial_residual),
    E.float(res.final_residual),
    E.sym(res.termination),
    E.float(res.solution_norm),
    E.float(res.normal_residual),
    E.num(res.status))
end

-- 稀疏迭代求解：返回 call("iterative", ...) 节点；支持的 method、预条件子与返回格式见文件头说明
-- @param s node 稀疏或稠密系数矩阵
-- @param rhs node vector(m) 右端项（可为复数）
-- @param opts table 选项表，至少含 method（cg|bicgstab|gmres|minres|lsqr|lsmr）
-- @return node call("iterative", solution, converged, iterations, initial_residual, final_residual, termination, solution_norm, normal_residual, status)
function S.sparse_iterative(s, rhs, opts)
  local sp = as_sparse(s, "sparse_iterative")
  local res = iterative_core(sp, rhs, opts, "sparse_iterative")
  return iterative_node(res)
end

-- 算子形式的迭代求解入口：与 sparse_iterative 等价，按行执行 A x / A^H y，复用其实现与返回格式
-- @param s node 稀疏或稠密系数矩阵
-- @param rhs node vector(m) 右端项（可为复数）
-- @param opts table 选项表（同 sparse_iterative）
-- @return node call("iterative", ...) 节点
function S.sparse_operator(s, rhs, opts)
  local sp = as_sparse(s, "sparse_operator")
  local res = iterative_core(sp, rhs, opts, "sparse_operator")
  return iterative_node(res)
end

return S
