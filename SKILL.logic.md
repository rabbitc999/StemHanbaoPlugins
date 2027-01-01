# logic 用法

理科人设与工具箱的逻辑推演命令，用来做命题逻辑与谓词逻辑的真值判定、化简、最小化、归结证明、自然演绎证明检查与合一。所有结果由真实推演得到，不靠口头推演。

## 调用方式

真值表与等值判定：

```json
{"action":"invoke","name":"logic","arguments":{"op":"truth","expr":"(P → Q) ∧ (Q → R) → (P → R)"}}
{"action":"invoke","name":"logic","arguments":{"op":"equiv","expr":"¬(P ∧ Q)","other":"¬P ∨ ¬Q"}}
```

化简与最小化：

```json
{"action":"invoke","name":"logic","arguments":{"op":"simplify","expr":"¬∀x (∃y P(x, y) → ∀z Q(x, z))"}}
{"action":"invoke","name":"logic","arguments":{"op":"minimize","expr":"(A ∧ B) ∨ (A ∧ ¬B) ∨ (¬A ∧ B)"}}
```

归结反驳证明（前提数组 + 待证结论）：

```json
{"action":"invoke","name":"logic","arguments":{"op":"prove","premises":["P → Q","Q → R","P"],"conclusion":"R"}}
```

自然演绎证明检查（按行给出规则、公式与行号引用）：

```json
{"action":"invoke","name":"logic","arguments":{"op":"check","proof":[{"rule":"premise","formula":"P → Q"},{"rule":"premise","formula":"Q → R"},{"rule":"assume","formula":"P"},{"rule":"imp-e","formula":"Q","refs":"1,3"},{"rule":"imp-e","formula":"R","refs":"2,4"},{"rule":"imp-i","formula":"P → R","refs":"3-5"}]}}
```

合一与帮助：

```json
{"action":"invoke","name":"logic","arguments":{"op":"unify","expr":"P(x, f(y))","other":"P(g(z), f(z))"}}
{"action":"invoke","name":"logic","arguments":{"op":"help"}}
```

## 公式语法

- 联结词：否定 `¬`、`~`、`!`；合取 `∧`、`&`；析取 `∨`、`|`；蕴含 `→`、`->`；等价 `↔`、`<->`。
- 量词：全称 `∀`、`forall`；存在 `∃`、`exists`。量词辖域延伸到最右端，例如 `∀x P(x) → Q(x)` 读作 `∀x (P(x) → Q(x))`，只想约束 `P(x)` 时写 `(∀x P(x)) → Q(x)`。
- 原子命题写 `P`、`Q`；谓词写 `P(x)`、`Loves(x, y)`；带量词绑定的名是变量，其余小写名是常量，大写名可作谓词或常量。
- 真值表、等值判定与最小化只支持命题公式，不能含量词或带参数的谓词。

## 参数与结果

- `op` 必填，取 `truth`、`equiv`、`simplify`、`minimize`、`prove`、`check`、`unify`、`help`。
- `expr`：主公式，`truth`、`simplify`、`minimize` 必填；`equiv` 与 `unify` 填第一个公式；`prove` 在没有 `premises` 时作单条前提。
- `other`：第二个公式，`equiv` 与 `unify` 必填。
- `premises`：`prove` 的前提公式数组，最多 32 条，总长上限 8000 字符；`conclusion` 是待证结论。
- `proof`：`check` 的证明行数组，每行含 `rule`、`formula`，可选 `refs` 与 `comment`；规则取 `premise`、`assume`、`reit`、`and-i`、`and-e1`、`and-e2`、`or-i1`、`or-i2`、`or-e`、`imp-e`、`imp-i`、`not-e`、`not-i`、`raa`、`bot-e`、`iff-i`、`iff-e1`、`iff-e2`、`dni`、`dn`、`all-i`、`all-e`、`ex-i`、`ex-e`；`refs` 写 `1,3`、`3-5` 或 `1 | 4-5 | 6-7`，最多 200 行。
- 公式上限 2000 字符；真值表最多 8 个命题变量。
- 返回 `ok=true` 时：`result` 是结论摘要，另按运算附带结构化字段——`truth` 带 `vars`、`tautology`、`contradiction`、`satisfiable`、`model`、`table`；`equiv` 带 `equivalent`、`counterexample`；`simplify` 带 `steps`、`clauses`、`prenex`；`minimize` 带 `vars`、`minterms`、`implicants`、`equivalent`；`prove` 带 `proved`、`proof`、`clauses`、`step_count`；`check` 带 `conclusion`、`proof`、`line_count`；`unify` 带 `unifiable`、`mgu`、`instance`。
- `prove` 返回 `proved=false` 只表示在步数上限内没有找到反驳，不等于结论为假；应检查公式写法或补充前提，也可以换用 `check` 逐行检查证明。
- `simplify` 对谓词公式返回前束范式，`clauses` 给 Skolem 化后的子句集；对命题公式返回 CNF 与子句集。
- 返回 `ok=false` 时按 `error` 修正输入后重新调用，不要改用文字猜结论。证明检查报错会带行号与规则名。
