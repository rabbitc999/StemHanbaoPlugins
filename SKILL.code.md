# code 用法

理科人设与工具箱的脚本验证命令，执行一段完整的 Lua 5.4 脚本，适合循环、递归、枚举与模拟题。

## 调用方式

```json
{"action":"invoke","name":"code","arguments":{"code":"local alive = {}\nfor i = 0, 9 do alive[#alive+1] = i end\nresult = alive"}}
```

## 参数与边界

- `code` 是完整的 Lua 5.4 脚本，必须把最终答案赋给全局变量 `result`，也兼容 `answer`。
- 可以用 `log(...)` 或 `print(...)` 收集中间过程，最多保留 32 条。
- 返回 `ok=true` 与 `result`；表会转成简短文本，例如 `[2, 6]`。
- 只开放纯计算所需的 math、string、table、utf8 与基础函数，禁用文件读写、网络、进程、动态加载和全部 host_* 宿主能力。
- 脚本长度上限 8000 字符，执行受宿主指令预算约束，死循环会被中断。
- 脚本写错了会返回 `ok=false` 与具体 error。按报错修正代码后重新调用，不要改用文字猜一个答案。
