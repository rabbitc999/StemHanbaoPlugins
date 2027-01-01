# cas 用法

理科人设与工具箱的符号运算命令，结果保留精确符号，不会把 `1/3` 变成小数。常用运算直接填 `expr`、`var` 等友好参数，一次也可用 `exprs` 数组算多个表达式；其余两百多个命令用 `op` 填命令名，`args` 传位置参数，`options` 传选项。不确定命令名或参数时先用 `op=help` 查看。

## 调用方式

常用运算：

```json
{"action":"invoke","name":"cas","arguments":{"op":"diff","expr":"sin(x)^2","var":"x"}}
{"action":"invoke","name":"cas","arguments":{"op":"integrate","expr":"x^2","var":"x","lower":"0","upper":"1"}}
{"action":"invoke","name":"cas","arguments":{"op":"solve","expr":"x^2 = 1","var":"x"}}
```

一次算多个表达式（`exprs` 数组，共用同一 `op` 与参数）：

```json
{"action":"invoke","name":"cas","arguments":{"op":"diff","exprs":["sin(x)^2","x^3"],"var":"x"}}
```

完整命令：

```json
{"action":"invoke","name":"cas","arguments":{"op":"det","args":["matrix(2,2,1,2,3,4)"]}}
{"action":"invoke","name":"cas","arguments":{"op":"laplace","args":["t^2"],"options":{"variable":["t","s"]}}}
{"action":"invoke","name":"cas","arguments":{"op":"help"}}
{"action":"invoke","name":"cas","arguments":{"op":"help","args":["ode_constant_coefficients"]}}
```

## 参数

- `op` 必填：**常用运算**取 `simplify`、`expand`、`factor`、`diff`、`integrate`、`limit`、`series`、`solve`、`roots`、`sum`、`evalf`、`latex`、`truth`；**完整命令**取任意 CAS 命令名，如 `det`、`inv`、`laplace`、`ode_constant_coefficients`、`groebner_basis`、`rur`、`statistics`；取 `help` 列出全部命令，配合 `args` 查某命令的用法。
- `expr`：常用运算的单个数学表达式、等式或不等式，例如 `x^2-1`、`sin(x)/x`、`x^2 = 1`、`x^2 + y^2 = 1`；通用命令可改用 `args`；一次算多个时改用 `exprs`（也可以直接把数组传给 `expr`）。语法用 `+ - * / ^`，常量 `pi`、`e`、`I`，函数 `sqrt`、`sin`、`cos`、`tan`、`ln`、`log(x, base)`、`exp`、`abs`，也支持 `vector(...)`、`matrix(...)`、`finite_set(...)`、`interval(lo,hi,lo_closed,hi_closed)`、`infinity(1)`。上限 2000 字符。
- `exprs` 可选：常用运算一次计算多个表达式时的字符串数组，例如 `["sin(x)^2","x^3"]`，共用 `op` 与其他参数；每项上限 2000 字符、总长上限 8000 字符、最多 32 个；通用命令与 `help` 不支持批量。
- `var` 可选：主变量名，默认 `x`；`factor` 给定它时按该变量分解。
- `lower`、`upper` 可选：`integrate` 的定积分上下限，或 `sum` 的求和上下限；两者必须同时给出。无穷写 `inf` 或 `-inf`。
- `point` 可选：`limit` 的趋近点，必填，如 `0`、`inf`、`-inf`、`pi/2`；`series` 的展开中心，默认 `0`。
- `order` 可选：`series` 的展开阶数，默认 6，范围 1 到 30。
- `precision` 可选：`evalf` 的有效数字位数，默认 10，范围 1 到 15。
- `at` 可选：`diff` 的代入点，给了就返回该点的导数值。
- `side` 可选：`limit` 的方向，取 `both`、`left`、`right`，默认 `both`。
- `domain` 可选：`solve`、`roots` 的求解域，取 `real`、`complex`，默认 `real`。
- `args` 可选：通用命令的位置参数数组，字符串按顺序传给命令，例如 `det` 传 `["matrix(2,2,1,2,3,4)"]`、`laplace` 传 `["t^2"]`；总长度上限 8000 字符。
- `options` 可选：通用命令的选项表，键名不带 `--`，值是字符串或数字；可重复选项用字符串数组，例如 `{"variable":["x","y"]}`、`{"precision":"15"}`、`{"conditions":"true"}`。

## 常用运算表

| op | 作用 | 示例与典型结果 |
| --- | --- | --- |
| `simplify` | 解析并化简；约分收起时可能带成立条件 | `x/x + (x^2-1)/(x-1)` 得到 `conditional(x + 2, nonzero(x), ...)` |
| `expand` | 展开括号与整数幂 | `(x+1)^3` 得到 `x^3 + 3*x^2 + 3*x + 1` |
| `factor` | 在有理数范围因式分解 | `x^3-1` 得到 `(x - 1)*(x^2 + x + 1)` |
| `diff` | 求导，可配 `at` 求某点导数 | `sin(x)^2` 得到 `2*cos(x)*sin(x)`；`x^3` 配 `at=2` 得到 `12` |
| `integrate` | 不定积分；给了 `lower`、`upper` 算定积分 | `x^2` 得到 `1/3*x^3`；`0` 到 `1` 得到 `1/3` |
| `limit` | 单侧或双侧极限 | `sin(x)/x` 在 `0` 处得到 `1`；`(2*x+1)/(x+3)` 在 `inf` 处得到 `2` |
| `series` | 在 0 或指定 `point` 处展开 | `sin(x)` 阶数 6 得到 `1/120*x^5 - 1/6*x^3 + x` |
| `solve` | 解方程，返回解的向量；无解为 `vector()` | `x^2 = 1` 在实数域得到 `vector(-1,1)`；`domain=complex` 可给复解 |
| `roots` | 多项式的根与重数，升序返回 | `x^3-x` 得到 `vector(-1,0,1)` |
| `sum` | 求和，上下限可为表达式或符号 | `i` 从 `1` 到 `100` 得到 `5050` |
| `evalf` | 求数值近似，保留指定有效数字 | `sqrt(2)` 精度 10 得到 `1.414213562` |
| `latex` | 转成 LaTeX 公式文本，不带外层 `$` | `1/(x+1)` 得到 `\frac{1}{x + 1}` |
| `truth` | 判断等式或不等式的真假 | `sin(x)^2 + cos(x)^2 = 1` 得到 `true`；判不了得到 `undetermined` |

## 完整能力

除常用运算外，还支持两百多个命令，按类别列在下面；完整清单与每个命令的参数格式用 `op=help` 查询（例如 `{"op":"help","args":["rur"]}`）。以下示例演示通用命令的调用方式。

- 代数与多项式：`factor_trig`、`substitution_polynomial`、`factor_transcendental`、`intersection_multiplicity`。
- 级数补充：`asymptotic_series`、`laurent_series`、`series_coefficient`、`differentiate_series`、`integrate_series`、`inverse_series`、`add_series`、`multiply_series`、`compose_series`、`revert_series`、`compare_scales`、`convergence_radius`、`convergence_test`、`lim_sup`、`lim_inf`。
- 方程与不等式：`inequality`（`options` 给 `variable` 与 `relation`，取 `gt`、`ge`、`lt`、`le`）、`parametric_inequality`、`conditional`、`assuming`、`sign_of`、`holds`。
- 矩阵与线性代数：`det`、`inv`、`rank`、`rref`、`nullspace`、`transpose`、`trace`、`adjoint`、`matmul`、`solve_left`、`identity`、`diagonal`、`matrix_power`、`eigenvalues`、`charpoly`、`elementwise`、`hp_qr`、`hp_svd`、`hp_eigen`、`hp_eigenvalues`、`hp_lu`、`hp_solve_linear`。
- 积分变换：`laplace`、`inverse_laplace`、`fourier`、`inverse_fourier`、`z_transform`、`transform_conditions`、`convolve`、`fourier_series`（选项 `variable` 可重复；布尔选项写 `"true"` 或 `"false"`）。
- 常微分方程：`ode_constant_coefficients`、`ode_euler`、`ode_linear`、`ode_laplace`、`ode_system`、`ode_reduce`、`ode_curve`、`ode_linear_first_order`、`ode_variation`、`ode_separable`、`ode_homogeneous`、`ode_bernoulli`、`ode_exact`、`ode_integrating_factor`、`ode_classify_first_order`、`ode_recognize_first_order`、`ode_recognize_exact`、`ode_classify_higher_order`、`ode_recognize_higher_order`、`ode_kovacic`、`ode_ivp`。
- 多项式系统：`polynomial_system`、`parametric_system`、`groebner_basis`、`rur`、`substitution_polynomial`、`factor_transcendental`、`intersection_multiplicity`。
- 集合与编码：`set_normalize`、`set_union`、`set_intersection`、`set_difference`、`set_symmetric_difference`、`set_complement`、`set_contains`、`set_subset`、`set_empty`、`set_entire_line`、`encode`、`decode`。
- 高等微积分与多元积分：`continuity_at`、`asymptotes`、`preimages`、`inverse_derivative`、`implicit_differentiate`、`total_differential`、`jacobian`、`hessian`、`divergence`、`curl`、`laplacian`、`directional_derivative`、`find_extrema`、`lagrange_candidates`、`inflection_candidates`、`inflection_points`、`curvature`、`curvature_parametric`、`arc_length`、`volume_of_revolution`、`surface_area_of_revolution`、`integrate_multiple`、`curve_integral_scalar`、`curve_integral_vector`、`surface_integral_scalar`、`surface_integral_vector`、`stokes_theorem`、`greens_theorem`、`greens_theorem_area`、`divergence_theorem`。
- 复分析：`real_part`、`imag_part`、`conjugate`、`modulus`、`argument`、`complex_add`、`complex_subtract`、`complex_multiply`、`complex_divide`、`polar_form`、`nth_roots`、`quadratic_roots`、`circle_locus`、`perpendicular_bisector_locus`、`residue`、`cauchy_integral`、`is_analytic`。
- 几何与张量：`dot`、`cross`、`project`、`scalar_project`、`mixed`、`angle`、`line_from_points`、`plane_from_points`、`line_plane_intersection`、`point_plane_distance`、`skew_lines_distance`、`dihedral_angle`、`lie_derivative`、`exterior_derivative`、`surface_normal`、`tangent_plane`、`tensor_from_flat`、`tensor_shape`、`tensor_elements`、`tensor_at`、`tensor_reshape`、`tensor_permute`、`tensor_slice`、`tensor_contract`、`tensor_mode_product`、`tensor_elementwise`、`tensor_scale`、`tensor_sum_axis`、`tensor_norm`、`tensor_sum`、`tensor_minimum`、`tensor_maximum`。
- 稀疏矩阵：`sparse_from_dense`、`sparse_from_triplets`、`sparse_to_dense`、`sparse_diagonal`、`sparse_element`、`sparse_transpose`、`sparse_norm`、`sparse_scale`、`sparse_add`、`sparse_subtract`、`sparse_product`、`sparse_multiply`、`sparse_solve`、`sparse_lu`、`sparse_qr`、`sparse_rank`、`sparse_stored_count`、`sparse_nonzero_count`、`sparse_svd`、`sparse_diagnostics`、`sparse_same_structure`、`sparse_hash`、`sparse_iterative`、`sparse_operator`。
- 数值、插值、优化与统计：`quadrature`、`numeric_root`、`numeric_roots`、`isolate_roots`、`search_roots`、`fft`、`inverse_fft`、`fft_pad`、`interpolate`、`interpolate_grid`、`newton_system`、`broyden`、`levenberg_marquardt`、`lbfgs`、`gradient_descent`、`statistics`、`statistics_matrix`、`histogram`、`distribution`、`random`、`random_vector`、`random_words`、`random_words_str`、`random_integer`、`random_shuffle`、`random_choice`、`unit_factor`。

通用命令调用示例：

```json
{"op":"det","args":["matrix(2,2,1,2,3,4)"]}
{"op":"laplace","args":["t^2"],"options":{"variable":["t","s"]}}
{"op":"ode_constant_coefficients","args":["vector(1,0,1)"],"options":{"variable":["x"]}}
{"op":"rur","args":["vector(x^2+y^2-1,x-y)"],"options":{"variable":["x","y"]}}
{"op":"matrix_power","args":["matrix(2,2,1,1,1,0)"],"options":{"exponent":"5"}}
{"op":"inequality","args":["x^2<1"],"options":{"variable":"x","relation":"lt"}}
```

注意不少通用命令要求用 `options` 提供必需选项（例如 `dot` 要 `right`、`statistics` 要 `method`、`integrate_multiple` 要 `integration-domain`）；报错提示缺少某个选项时，先 `op=help` 查该命令的准确格式再补齐。

## 写参数的口径

- 表达式里的乘法可以省略乘号写 `2x`，但推荐明确写 `2*x`；乘方用 `^`，不要写 `**`。
- 解方程把等号写进 `expr`，例如 `x^2 = 1` 或 `x^2 - 1`；求根 `roots` 只写表达式，不带等号。
- `solve`、`limit`、`integrate` 等一次只解一个变量，多变量时用 `var` 指出对谁求；通用命令的多变量用 `options.variable` 数组。
- 角度按弧度制，例如 `sin(pi/2)` 得到 `1`。
- 无穷点或无穷限写 `inf`、`-inf`，工具内部会转成表达式语法接受的无穷常量。
- 矩阵写作 `matrix(行,列,元素...)`，向量写作 `vector(元素...)`，集合写作 `finite_set(...)`。

## 结果解读

- 返回 `ok=true` 时 `result` 是文本形式的表达式，例如 `vector(-1,1)`、`conditional(x + 2, nonzero(x))`、`1/3*x^3`。
- 传 `exprs` 批量计算时，返回里是 `results` 数组而不是单个 `result`，长度与输入一致；每项 `ok=true` 时含 `result`（数学表达式还带 `latex`），失败项 `ok=false` 并带 `error`。顶层 `ok=true` 表示本次调用本身有效，逐项看 `ok`；单项失败不影响其他项，成功的项直接用，不要因为一项失败重算整批。
- 结果是数学表达式（包括多项式、分式、向量、矩阵、带条件表达式等）时，返回里还会附带 `latex` 字段，是同一结果的 LaTeX 形式，可直接放进 `$...$` 或 `$$...$$` 向用户展示公式；它和 `result` 表达同一个结论，不要重算或改写。`truth` 的布尔判断、`help` 的命令列表、`latex` 运算本身等非数学结果不带 `latex` 字段。
- 回复用户时按数学写法整理，不要原样照搬内部文本形式；需要公式排版时优先用 `latex` 字段。
- 结果里仍有 `integral(...)`、`limit(...)`、`solve_unevaluated(...)` 等未求值形式时，表示当前能力算不出闭式结果，要如实说明，并可按需要改用 `evalf` 给数值近似。
- `conditional(值, 条件...)` 表示该等式只在条件成立时成立，例如约分时约掉了可能为零的因子；转告用户时说明前提条件。
- 表达式里出现 `I` 表示虚数单位，`infinity(1)`、`infinity(-1)` 分别表示正负无穷。
- 返回 `ok=false` 时按 `error` 修正参数后重新调用；括号不配对、函数名拼错、未知 `op`、缺少选项或上下限都会返回明确说明。不要改用文字猜结果。
- 返回结果超过 4000 字符会被截断并以省略号结尾；遇到这种情况说明输入过于庞大，请缩小题目后再调用。
