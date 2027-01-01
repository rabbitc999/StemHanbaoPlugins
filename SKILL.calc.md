# calc 用法

理科人设与工具箱的数值求值命令，可以一次只算一个，也可以传数组一次算多个。

## 调用方式

单个表达式：

```json
{"action":"invoke","name":"calc","arguments":{"expr":"(1+2)^3 + math.sqrt(16)"}}
```

多个表达式（`exprs` 数组，共用一次调用）：

```json
{"action":"invoke","name":"calc","arguments":{"exprs":["(1+2)^3","math.sqrt(16)","10 % 3"]}}
```

## 参数与边界

- `expr` 是单个 Lua 数学表达式，不要写语句或赋值，也不要带等号或题目原文；一步能算出的式子才用 calc。
- `exprs` 是表达式字符串数组，一次提交多个式子（也可以直接把数组传给 `expr`）；`expr` 与 `exprs` 二选一。
- 支持常见数学函数，例如 `math.sqrt`、`math.sin`、`math.floor`、`math.max`。
- 单个表达式上限 2000 字符，一批总长上限 8000 字符、最多 32 个，超限会返回 `ok=false` 与说明。

## 结果解读

- 返回 `ok=true` 时：单个表达式直接取 `result`；批量时取 `results` 数组，长度与输入一致，每项 `ok=true` 取 `result`，失败项 `ok=false` 并带 `error`。
- 批量里个别失败不影响其他项，成功的项直接用，不要因为一项失败重算整批。
- 返回 `ok=false` 时按 `error` 修正参数后重新调用，不要改用文字猜结果。
