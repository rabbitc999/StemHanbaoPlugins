#!/usr/bin/env python3
"""calculator 插件专项测试：表达式求值、脚本验证、符号运算、逻辑推演与沙箱隔离。

复用宿主注入的同一份 JSON / strings 公共库，在桌面 Lua 5.4 解释器里
直接加载仓库根的 main.lua，断言工具信封与沙箱边界。
"""

from __future__ import annotations

import json
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PLUGIN_DIR = ROOT
TOOLS = ROOT / "tools"
JSON_LIB = TOOLS / "lua/plugin_json_lib.lua"
STRINGS_LIB = TOOLS / "lua/plugin_strings_lib.lua"
MODULE_LIB = TOOLS / "lua/plugin_module_loader.lua"


def find_lua54() -> Path:
    """定位 Lua 5.4 解释器：环境变量 LUA54 → PATH → 相邻工作区构建产物。"""
    import os
    import shutil

    env = os.environ.get("LUA54", "").strip()
    if env and Path(env).is_file():
        return Path(env)
    for name in ("lua54", "lua54.exe", "lua5.4"):
        found = shutil.which(name)
        if found:
            return Path(found)
    for sibling in sorted(ROOT.parent.iterdir()):
        if not sibling.is_dir():
            continue
        for name in ("lua54.exe", "lua54"):
            candidate = sibling / "android-lua/target/release" / name
            if candidate.is_file():
                return candidate
    raise SystemExit("未找到 lua54：设置 LUA54 环境变量或把它放进 PATH")


LUA_EXE = find_lua54()

HARNESS = r"""
local plugin_dir, json_lib, strings_lib, module_lib = ...
dofile(json_lib)
dofile(strings_lib)
function host_read_asset(rel)
  local f = io.open(plugin_dir .. '/' .. rel, 'r')
  if not f then return nil end
  local s = f:read('*a'); f:close(); return s
end
-- 用 App 注入的同一份模块加载器覆盖 require，包内 modules/ 与 cas/ 模块才可加载。
dofile(module_lib)
-- 设置桩：默认空串即按各开关默认值（全开）；主程序会另起一趟带关闭项验证开关生效
local settings = {}
local raw_settings = os.getenv('CALC_SETTINGS')
local settings_file = os.getenv('CALC_SETTINGS_FILE')
if settings_file and settings_file ~= '' then
  local f = io.open(settings_file, 'r')
  if f then raw_settings = f:read('*a'); f:close() end
end
if raw_settings and raw_settings ~= '' then
  for k, v in pairs(json.decode(raw_settings)) do settings[k] = tostring(v) end
end
function host_setting(k) return settings[k] or '' end
-- 宿主真实环境里有这些能力，下面必须证明模型脚本拿不到。
function host_http(req) return '{"ok":false,"error":"should not be called"}' end
function host_secret_get(k) return 'sk-should-not-leak' end
dofile(plugin_dir .. '/main.lua')
print('SPECS', specs())
print('SPEC', spec())
print('PROMPT', on_prompt())
local cases = {}
for line in io.lines() do cases[#cases + 1] = line end
for _, line in ipairs(cases) do
  local req = json.decode(line)
  print('CASE', req.id, handle_tool(req.name, json.encode(req.args)))
end
"""


def build_cases() -> list[dict]:
    """返回覆盖计算、验证与沙箱隔离的用例集合。"""
    return [
        {"id": "expr_int", "name": "calc", "args": {"expr": "(1+2)^3 + math.sqrt(16)"}},
        {"id": "expr_neg", "name": "calc", "args": {"expr": "10 / 4 - 3"}},
        {"id": "expr_missing", "name": "calc", "args": {}},
        {"id": "expr_long", "name": "calc", "args": {"expr": "1+" * 1200 + "1"}},
        {
            "id": "exprs_batch",
            "name": "calc",
            "args": {"exprs": ["(1+2)^3", "math.sqrt(16)", "10 % 3"]},
        },
        {"id": "exprs_array_expr", "name": "calc", "args": {"expr": ["1+1", "2*3"]}},
        {"id": "exprs_partial", "name": "calc", "args": {"exprs": ["1+1", "1+"]}},
        {"id": "exprs_bad_item", "name": "calc", "args": {"exprs": [1, "2"]}},
        {
            "id": "josephus",
            "name": "code",
            "args": {
                "code": (
                    "local alive = {}\n"
                    "for i = 0, 9 do alive[#alive+1] = i end\n"
                    "local idx = 1\n"
                    "while #alive > 1 do\n"
                    "  idx = ((idx + 2) % #alive) + 1\n"
                    "  log('out: ' .. alive[idx])\n"
                    "  table.remove(alive, idx)\n"
                    "  if idx > #alive then idx = 1 end\n"
                    "end\n"
                    "result = alive[1]"
                )
            },
        },
        {"id": "array", "name": "code", "args": {"code": "result = {1, 2, 3}"}},
        {"id": "dict", "name": "code", "args": {"code": "result = {a=1, b=2}"}},
        {
            "id": "log",
            "name": "code",
            "args": {"code": "log('step', 1)\nresult = 42"},
        },
        {"id": "syntax", "name": "code", "args": {"code": "result = ("}},
        {"id": "runtime", "name": "code", "args": {"code": "error('boom')"}},
        {"id": "no_result", "name": "code", "args": {"code": "local x = 1"}},
        {"id": "missing_code", "name": "code", "args": {}},
        {"id": "unknown_tool", "name": "secret_tool", "args": {}},
        {
            "id": "sandbox",
            "name": "code",
            "args": {
                "code": (
                    "result = {"
                    "load = load and 1 or 0, "
                    "dofile = dofile and 1 or 0, "
                    "os = os and 1 or 0, "
                    "io = io and 1 or 0, "
                    "host_http = host_http and 1 or 0, "
                    "host_secret_get = host_secret_get and 1 or 0, "
                    "json = json and 1 or 0}"
                )
            },
        },
        # ---- 符号运算工具 ----
        {
            "id": "cas_simplify",
            "name": "cas",
            "args": {"op": "simplify", "expr": "x/x + (x^2-1)/(x-1)"},
        },
        {
            "id": "cas_expand",
            "name": "cas",
            "args": {"op": "expand", "expr": "(x+1)^3"},
        },
        {"id": "cas_factor", "name": "cas", "args": {"op": "factor", "expr": "x^3-1"}},
        {
            "id": "cas_diff",
            "name": "cas",
            "args": {"op": "diff", "expr": "sin(x)^2", "var": "x"},
        },
        {
            "id": "cas_diff_at",
            "name": "cas",
            "args": {"op": "diff", "expr": "x^3", "var": "x", "at": "2"},
        },
        {
            "id": "cas_integrate",
            "name": "cas",
            "args": {"op": "integrate", "expr": "x^2", "var": "x"},
        },
        {
            "id": "cas_integrate_def",
            "name": "cas",
            "args": {
                "op": "integrate",
                "expr": "x^2",
                "var": "x",
                "lower": "0",
                "upper": "1",
            },
        },
        {
            "id": "cas_limit",
            "name": "cas",
            "args": {"op": "limit", "expr": "sin(x)/x", "var": "x", "point": "0"},
        },
        {
            "id": "cas_limit_inf",
            "name": "cas",
            "args": {
                "op": "limit",
                "expr": "(2*x+1)/(x+3)",
                "var": "x",
                "point": "inf",
            },
        },
        {
            "id": "cas_series",
            "name": "cas",
            "args": {"op": "series", "expr": "sin(x)", "var": "x", "order": 6},
        },
        {
            "id": "cas_solve",
            "name": "cas",
            "args": {"op": "solve", "expr": "x^2 = 1", "var": "x"},
        },
        {
            "id": "cas_roots",
            "name": "cas",
            "args": {"op": "roots", "expr": "x^3-x", "var": "x"},
        },
        {
            "id": "cas_sum",
            "name": "cas",
            "args": {
                "op": "sum",
                "expr": "i",
                "var": "i",
                "lower": "1",
                "upper": "100",
            },
        },
        {
            "id": "cas_evalf",
            "name": "cas",
            "args": {"op": "evalf", "expr": "sqrt(2)", "precision": 10},
        },
        {"id": "cas_latex", "name": "cas", "args": {"op": "latex", "expr": "1/(x+1)"}},
        {
            "id": "cas_truth",
            "name": "cas",
            "args": {"op": "truth", "expr": "sin(x)^2+cos(x)^2=1"},
        },
        {
            "id": "cas_bad_expr",
            "name": "cas",
            "args": {"op": "simplify", "expr": "x^^2"},
        },
        {
            "id": "cas_unknown_op",
            "name": "cas",
            "args": {"op": "teleport", "expr": "x"},
        },
        {
            "id": "cas_missing_point",
            "name": "cas",
            "args": {"op": "limit", "expr": "1/x", "var": "x"},
        },
        {
            "id": "cas_missing_bounds",
            "name": "cas",
            "args": {"op": "integrate", "expr": "x", "var": "x", "lower": "0"},
        },
        {"id": "cas_missing_expr", "name": "cas", "args": {"op": "simplify"}},
        {
            "id": "cas_bad_var",
            "name": "cas",
            "args": {"op": "diff", "expr": "x^2", "var": "1x"},
        },
        # ---- 批量：同一 op 与参数作用于多个表达式 ----
        {
            "id": "cas_batch_diff",
            "name": "cas",
            "args": {"op": "diff", "exprs": ["sin(x)^2", "x^3"], "var": "x"},
        },
        {
            "id": "cas_batch_expand_expr",
            "name": "cas",
            "args": {"op": "expand", "expr": ["(x+1)^2", "(x+1)^3"]},
        },
        {
            "id": "cas_batch_partial",
            "name": "cas",
            "args": {"op": "simplify", "exprs": ["x^2", "x^^2"]},
        },
        {
            "id": "cas_batch_unsupported",
            "name": "cas",
            "args": {"op": "det", "exprs": ["matrix(2,2,1,2,3,4)"]},
        },
        {
            "id": "cas_batch_help_unsupported",
            "name": "cas",
            "args": {"op": "help", "exprs": ["rur"]},
        },
        # ---- 完整 CAS 命令：通用 args / options 分派 ----
        {"id": "cas_help", "name": "cas", "args": {"op": "help"}},
        {
            "id": "cas_help_topic",
            "name": "cas",
            "args": {"op": "help", "args": ["rur"]},
        },
        {
            "id": "cas_det",
            "name": "cas",
            "args": {"op": "det", "args": ["matrix(2,2,1,2,3,4)"]},
        },
        {
            "id": "cas_laplace",
            "name": "cas",
            "args": {
                "op": "laplace",
                "args": ["t^2"],
                "options": {"variable": ["t", "s"]},
            },
        },
        {
            "id": "cas_ode",
            "name": "cas",
            "args": {
                "op": "ode_constant_coefficients",
                "args": ["vector(1,0,1)"],
                "options": {"variable": ["x"]},
            },
        },
        {
            "id": "cas_rur",
            "name": "cas",
            "args": {
                "op": "rur",
                "args": ["vector(x^2+y^2-1,x-y)"],
                "options": {"variable": ["x", "y"]},
            },
        },
        {
            "id": "cas_matrix_power",
            "name": "cas",
            "args": {
                "op": "matrix_power",
                "args": ["matrix(2,2,1,1,1,0)"],
                "options": {"exponent": "5"},
            },
        },
        {
            "id": "cas_inequality",
            "name": "cas",
            "args": {
                "op": "inequality",
                "args": ["x^2<1"],
                "options": {"variable": "x", "relation": "lt"},
            },
        },
        {
            "id": "cas_missing_option",
            "name": "cas",
            "args": {"op": "dot", "args": ["vector(1,2,3)"]},
        },
        # ---- 逻辑推演工具 ----
        {
            "id": "logic_truth_taut",
            "name": "logic",
            "args": {"op": "truth", "expr": "P → (Q → P)"},
        },
        {
            "id": "logic_truth_contra",
            "name": "logic",
            "args": {"op": "truth", "expr": "P ∧ ¬P"},
        },
        {
            "id": "logic_truth_sat",
            "name": "logic",
            "args": {"op": "truth", "expr": "P ∧ Q"},
        },
        {
            "id": "logic_truth_parse",
            "name": "logic",
            "args": {"op": "truth", "expr": "P ∧"},
        },
        {
            "id": "logic_truth_quant",
            "name": "logic",
            "args": {"op": "truth", "expr": "∀x P(x)"},
        },
        {
            "id": "logic_equiv_yes",
            "name": "logic",
            "args": {"op": "equiv", "expr": "¬(P ∧ Q)", "other": "¬P ∨ ¬Q"},
        },
        {
            "id": "logic_equiv_no",
            "name": "logic",
            "args": {"op": "equiv", "expr": "P → Q", "other": "Q → P"},
        },
        {
            "id": "logic_simplify_prop",
            "name": "logic",
            "args": {"op": "simplify", "expr": "(P → Q) ∧ (Q → R)"},
        },
        {
            "id": "logic_simplify_fol",
            "name": "logic",
            "args": {"op": "simplify", "expr": "¬∀x (∃y P(x, y) → ∀z Q(x, z))"},
        },
        {
            "id": "logic_minimize",
            "name": "logic",
            "args": {"op": "minimize", "expr": "(A ∧ B) ∨ (A ∧ ¬B) ∨ (¬A ∧ B)"},
        },
        {
            "id": "logic_prove_prop",
            "name": "logic",
            "args": {
                "op": "prove",
                "premises": ["P → Q", "Q → R", "P"],
                "conclusion": "R",
            },
        },
        {
            "id": "logic_prove_fol",
            "name": "logic",
            "args": {
                "op": "prove",
                "premises": ["∀x (Man(x) → Mortal(x))", "Man(Socrates)"],
                "conclusion": "Mortal(Socrates)",
            },
        },
        {
            "id": "logic_prove_fail",
            "name": "logic",
            "args": {"op": "prove", "premises": ["P"], "conclusion": "Q"},
        },
        {
            "id": "logic_check_ok",
            "name": "logic",
            "args": {
                "op": "check",
                "proof": [
                    {"rule": "premise", "formula": "P → Q"},
                    {"rule": "premise", "formula": "Q → R"},
                    {"rule": "assume", "formula": "P"},
                    {"rule": "imp-e", "formula": "Q", "refs": "1,3"},
                    {"rule": "imp-e", "formula": "R", "refs": "2,4"},
                    {"rule": "imp-i", "formula": "P → R", "refs": "3-5"},
                ],
            },
        },
        {
            "id": "logic_check_bad",
            "name": "logic",
            "args": {
                "op": "check",
                "proof": [
                    {"rule": "premise", "formula": "P → Q"},
                    {"rule": "imp-e", "formula": "Q", "refs": "1"},
                ],
            },
        },
        {
            "id": "logic_unify_ok",
            "name": "logic",
            "args": {"op": "unify", "expr": "P(x, f(y))", "other": "P(g(z), f(z))"},
        },
        {
            "id": "logic_unify_fail",
            "name": "logic",
            "args": {"op": "unify", "expr": "P(x, x)", "other": "P(f(y), y)"},
        },
        {"id": "logic_help", "name": "logic", "args": {"op": "help"}},
        {"id": "logic_unknown_op", "name": "logic", "args": {"op": "teleport"}},
        {"id": "logic_missing_expr", "name": "logic", "args": {"op": "truth"}},
    ]


def main() -> int:
    """跑全部用例，全部符合预期返回 0。"""
    if not LUA_EXE.is_file():
        print(f"缺少 Lua 解释器：{LUA_EXE}", file=sys.stderr)
        return 2
    cases = build_cases()
    with tempfile.TemporaryDirectory() as tmp:
        harness = Path(tmp) / "harness.lua"
        harness.write_text(HARNESS, encoding="utf-8")
        payload = "\n".join(json.dumps(c, ensure_ascii=False) for c in cases) + "\n"
        proc = subprocess.run(
            [
                str(LUA_EXE),
                str(harness),
                str(PLUGIN_DIR),
                str(JSON_LIB),
                str(STRINGS_LIB),
                str(MODULE_LIB),
            ],
            input=payload,
            capture_output=True,
            text=True,
            encoding="utf-8",
        )
        if proc.returncode != 0:
            print(proc.stdout, proc.stderr, file=sys.stderr)
            return 1
        results: dict[str, dict] = {}
        specs_out: list[str] = []
        prompt_out: dict = {}
        for line in proc.stdout.splitlines():
            head, sep, rest = line.partition("\t")
            if not sep:
                head, sep, rest = line.partition(" ")
            if head == "SPECS":
                specs_out = [s["name"] for s in json.loads(rest)]
            elif head == "SPEC":
                assert json.loads(rest)["name"] == "calc", "spec() 应兼容 calc"
            elif head == "PROMPT":
                prompt_out = json.loads(rest)
            elif head == "CASE":
                cid, sep2, raw = rest.partition("\t")
                if not sep2:
                    cid, _, raw = rest.partition(" ")
                results[cid] = json.loads(raw)

    assert specs_out == [
        "calc",
        "code",
        "cas",
        "logic",
    ], f"specs 不匹配: {specs_out}"
    # 理工科人设默认关闭：不开启时 on_prompt 不注入任何片段，也不顺带注入 SKILL。
    assert prompt_out == {"inject_skill": False, "fragment": ""}, f"默认不应注入人设: {prompt_out}"
    assert results["expr_int"]["ok"] and results["expr_int"]["result"] == 31
    assert results["expr_neg"]["ok"] and results["expr_neg"]["result"] == -0.5
    assert (
        not results["expr_missing"]["ok"] and "expr" in results["expr_missing"]["error"]
    )
    assert not results["expr_long"]["ok"]
    # ---- calc 批量：exprs 数组或 expr 传数组，返回等长 results ----
    batch = results["exprs_batch"]
    assert batch["ok"] and [item["result"] for item in batch["results"]] == [27, 4, 1]
    assert [item["result"] for item in results["exprs_array_expr"]["results"]] == [2, 6]
    partial = results["exprs_partial"]
    assert partial["ok"] and len(partial["results"]) == 2
    assert partial["results"][0]["ok"] and partial["results"][0]["result"] == 2
    assert (
        not partial["results"][1]["ok"] and "语法错误" in partial["results"][1]["error"]
    )
    assert (
        not results["exprs_bad_item"]["ok"]
        and "exprs" in results["exprs_bad_item"]["error"]
    )
    assert results["josephus"]["ok"] and results["josephus"]["result"] == 4
    assert len(results["josephus"]["logs"]) == 9
    assert results["array"]["result"] == "[1, 2, 3]"
    assert results["dict"]["result"] == "{a=1, b=2}"
    assert (
        results["log"]["ok"]
        and results["log"]["result"] == 42
        and results["log"]["logs"] == ["step 1"]
    )
    assert not results["syntax"]["ok"] and "语法错误" in results["syntax"]["error"]
    assert not results["runtime"]["ok"] and "运行错误" in results["runtime"]["error"]
    assert not results["no_result"]["ok"] and "result" in results["no_result"]["error"]
    assert (
        not results["missing_code"]["ok"] and "code" in results["missing_code"]["error"]
    )
    assert not results["unknown_tool"]["ok"]
    assert results["sandbox"]["ok"]
    assert (
        results["sandbox"]["result"]
        == "{dofile=0, host_http=0, host_secret_get=0, io=0, json=0, load=0, os=0}"
    )
    # ---- 符号运算工具断言 ----
    assert results["cas_simplify"]["ok"]
    assert "conditional(x + 2" in results["cas_simplify"]["result"]
    assert results["cas_expand"]["result"] == "x^3 + 3*x^2 + 3*x + 1"
    assert results["cas_expand"]["latex"] == "x^{3} + 3 \\cdot x^{2} + 3 \\cdot x + 1"
    assert results["cas_factor"]["result"] == "(x - 1)*(x^2 + x + 1)"
    assert results["cas_factor"]["latex"] == (
        "\\left(x - 1\\right) \\cdot \\left(x^{2} + x + 1\\right)"
    )
    assert results["cas_diff"]["result"] == "2*cos(x)*sin(x)"
    assert results["cas_diff_at"]["result"] == "12"
    assert results["cas_integrate"]["result"] == "1/3*x^3"
    assert results["cas_integrate_def"]["result"] == "1/3"
    assert results["cas_integrate_def"]["latex"] == "\\frac{1}{3}"
    assert results["cas_limit"]["result"] == "1"
    assert results["cas_limit_inf"]["result"] == "2"
    assert results["cas_series"]["result"] == "1/120*x^5 - 1/6*x^3 + x"
    assert results["cas_solve"]["result"] == "vector(-1,1)"
    assert results["cas_solve"]["latex"] == "\\begin{pmatrix} -1 \\\\ 1 \\end{pmatrix}"
    assert results["cas_roots"]["result"] == "vector(-1,0,1)"
    assert results["cas_sum"]["result"] == "5050"
    assert results["cas_evalf"]["result"] == "1.414213562"
    assert results["cas_latex"]["result"] == "\\frac{1}{x + 1}"
    assert results["cas_truth"]["result"] == "true"
    assert (
        not results["cas_bad_expr"]["ok"]
        and "parse error" in results["cas_bad_expr"]["error"]
    )
    assert "cas/" not in results["cas_bad_expr"]["error"]
    assert (
        not results["cas_unknown_op"]["ok"]
        and "help" in results["cas_unknown_op"]["error"]
    )
    assert (
        not results["cas_missing_point"]["ok"]
        and "point" in results["cas_missing_point"]["error"]
    )
    assert (
        not results["cas_missing_bounds"]["ok"]
        and "lower" in results["cas_missing_bounds"]["error"]
    )
    assert (
        not results["cas_missing_expr"]["ok"]
        and "expr" in results["cas_missing_expr"]["error"]
    )
    assert (
        not results["cas_bad_var"]["ok"] and "变量名" in results["cas_bad_var"]["error"]
    )
    # 批量：同一 op 与参数逐项计算，单项失败不拖累其他项
    batch_diff = results["cas_batch_diff"]
    assert batch_diff["ok"] and len(batch_diff["results"]) == 2
    assert (
        batch_diff["results"][0]["ok"]
        and batch_diff["results"][0]["result"] == "2*cos(x)*sin(x)"
    )
    assert batch_diff["results"][0]["latex"] == "2 \\cdot \\cos(x) \\cdot \\sin(x)"
    assert batch_diff["results"][1]["result"] == "3*x^2"
    assert "latex" in batch_diff["results"][1]
    batch_expand = results["cas_batch_expand_expr"]
    assert batch_expand["ok"] and [
        item["result"] for item in batch_expand["results"]
    ] == [
        "x^2 + 2*x + 1",
        "x^3 + 3*x^2 + 3*x + 1",
    ]
    batch_partial = results["cas_batch_partial"]
    assert batch_partial["ok"]
    assert (
        batch_partial["results"][0]["ok"]
        and batch_partial["results"][0]["result"] == "x^2"
    )
    assert not batch_partial["results"][1]["ok"]
    assert "parse error" in batch_partial["results"][1]["error"]
    assert "cas/" not in batch_partial["results"][1]["error"]
    assert (
        not results["cas_batch_unsupported"]["ok"]
        and "常用运算" in results["cas_batch_unsupported"]["error"]
    )
    assert (
        not results["cas_batch_help_unsupported"]["ok"]
        and "常用运算" in results["cas_batch_help_unsupported"]["error"]
    )
    # 完整命令：help、通用 args/options 与错误清洗
    assert results["cas_help"]["ok"] and "rur" in results["cas_help"]["result"]
    assert (
        results["cas_help_topic"]["ok"]
        and "rur " in results["cas_help_topic"]["result"]
    )
    assert results["cas_det"]["result"] == "-2"
    assert results["cas_det"]["latex"] == "-2"
    assert results["cas_laplace"]["result"] == "2/s^3"
    assert results["cas_laplace"]["latex"] == "\\frac{2}{s^{3}}"
    assert results["cas_ode"]["result"].startswith("linear_family(")
    assert "latex" in results["cas_ode"]
    assert results["cas_rur"]["result"].startswith("rur(")
    assert results["cas_matrix_power"]["result"] == "matrix(2,2,8,5,5,3)"
    assert results["cas_matrix_power"]["latex"] == (
        "\\begin{pmatrix} 8 & 5 \\\\ 5 & 3 \\end{pmatrix}"
    )
    assert results["cas_inequality"]["result"] == "interval_union(interval(-1,1,0,0))"
    assert "latex" in results["cas_inequality"]
    assert "latex" not in results["cas_truth"]
    assert (
        not results["cas_missing_option"]["ok"]
        and "missing --right" in results["cas_missing_option"]["error"]
        and "cas/" not in results["cas_missing_option"]["error"]
    )
    # ---- 逻辑推演工具断言 ----
    truth_taut = results["logic_truth_taut"]
    assert truth_taut["ok"] and truth_taut["result"] == "重言式（永真）"
    assert truth_taut["tautology"] and truth_taut["satisfiable"]
    assert truth_taut["vars"] == ["P", "Q"]
    assert "P | Q | 值" in truth_taut["table"]
    truth_contra = results["logic_truth_contra"]
    assert truth_contra["ok"] and truth_contra["result"] == "矛盾式（永假）"
    assert truth_contra["contradiction"] and not truth_contra["satisfiable"]
    truth_sat = results["logic_truth_sat"]
    assert truth_sat["ok"] and truth_sat["result"].startswith("可满足式")
    assert truth_sat["model"] == "P=true, Q=true"
    assert not results["logic_truth_parse"]["ok"]
    assert "公式解析失败" in results["logic_truth_parse"]["error"]
    assert "logic/" not in results["logic_truth_parse"]["error"]
    assert (
        not results["logic_truth_quant"]["ok"]
        and "命题公式" in results["logic_truth_quant"]["error"]
    )
    equiv_yes = results["logic_equiv_yes"]
    assert equiv_yes["ok"] and equiv_yes["result"] == "等价" and equiv_yes["equivalent"]
    equiv_no = results["logic_equiv_no"]
    assert equiv_no["ok"] and not equiv_no["equivalent"]
    assert equiv_no["counterexample"] == "P=false, Q=true"
    simplify_prop = results["logic_simplify_prop"]
    assert simplify_prop["ok"]
    assert simplify_prop["result"] == "(¬P ∨ Q) ∧ (¬Q ∨ R)"
    assert simplify_prop["clauses"] == "¬P ∨ Q\n¬Q ∨ R"
    assert any("NNF" in step for step in simplify_prop["steps"])
    simplify_fol = results["logic_simplify_fol"]
    assert simplify_fol["ok"]
    assert simplify_fol["prenex"].startswith("∃x1 ∀y2 ∃z3")
    assert simplify_fol["clauses"] == "P(c4, y2)\n¬Q(c4, sk5(y2))"
    assert any("Skolem 化" in step for step in simplify_fol["steps"])
    minimize = results["logic_minimize"]
    assert minimize["ok"] and minimize["equivalent"]
    assert minimize["result"] in ("A ∨ B", "B ∨ A")
    assert minimize["minterms"] == [1, 2, 3]
    prove_prop = results["logic_prove_prop"]
    assert prove_prop["ok"] and prove_prop["proved"]
    assert "□" in prove_prop["proof"] and "归结" in prove_prop["proof"]
    assert "¬P ∨ Q" in prove_prop["clauses"]
    prove_fol = results["logic_prove_fol"]
    assert prove_fol["ok"] and prove_fol["proved"]
    assert "σ = {x1 ↦ Socrates}" in prove_fol["proof"]
    prove_fail = results["logic_prove_fail"]
    assert prove_fail["ok"] and not prove_fail["proved"]
    assert "未找到反驳" in prove_fail["result"]
    check_ok = results["logic_check_ok"]
    assert check_ok["ok"] and check_ok["conclusion"] == "P → R"
    assert check_ok["line_count"] == 6 and "imp-i" in check_ok["proof"]
    check_bad = results["logic_check_bad"]
    assert not check_bad["ok"]
    assert "第 2 行" in check_bad["error"] and "imp-e" in check_bad["error"]
    assert "logic/" not in check_bad["error"]
    unify_ok = results["logic_unify_ok"]
    assert unify_ok["ok"] and unify_ok["unifiable"]
    assert unify_ok["mgu"] == "{x ↦ g(z), y ↦ z}"
    assert unify_ok["instance"] == "P(g(z), f(z))"
    unify_fail = results["logic_unify_fail"]
    assert unify_fail["ok"] and not unify_fail["unifiable"]
    assert "不可合一" in unify_fail["result"]
    assert results["logic_help"]["ok"] and "check" in results["logic_help"]["result"]
    assert (
        not results["logic_unknown_op"]["ok"]
        and "未知逻辑运算" in results["logic_unknown_op"]["error"]
    )
    assert (
        not results["logic_missing_expr"]["ok"]
        and "expr" in results["logic_missing_expr"]["error"]
    )
    # ---- 功能开关：关闭 calc / cas 后不注册对应工具，直接调用要提示去设置里开启 ----
    import os

    env = dict(os.environ)
    env.pop("CALC_SETTINGS", None)
    off_tmp = tempfile.TemporaryDirectory()
    off_settings = Path(off_tmp.name) / "settings.json"
    off_settings.write_text(
        json.dumps(
            {
                "enable_calc": "false",
                "enable_cas": "false",
                "persona_enabled": "true",
                "persona_style": "理工女",
            },
            ensure_ascii=False,
        ),
        encoding="utf-8",
    )
    env["CALC_SETTINGS_FILE"] = str(off_settings)
    off_cases = [
        {"id": "calc_off", "name": "calc", "args": {"expr": "1+1"}},
        {"id": "code_on", "name": "code", "args": {"code": "result = 7"}},
    ]
    off_payload = "\n".join(json.dumps(c, ensure_ascii=False) for c in off_cases) + "\n"
    off_harness = Path(off_tmp.name) / "harness.lua"
    off_harness.write_text(HARNESS, encoding="utf-8")
    off = subprocess.run(
        [
            str(LUA_EXE),
            str(off_harness),
            str(PLUGIN_DIR),
            str(JSON_LIB),
            str(STRINGS_LIB),
            str(MODULE_LIB),
        ],
        input=off_payload,
        capture_output=True,
        text=True,
        encoding="utf-8",
        env=env,
    )
    if off.returncode != 0:
        print(off.stdout, off.stderr, file=sys.stderr)
        return 1
    off_specs: list[str] = []
    off_results: dict[str, dict] = {}
    off_prompt: dict = {}
    for line in off.stdout.splitlines():
        head, sep, rest = line.partition("\t")
        if not sep:
            head, sep, rest = line.partition(" ")
        if head == "SPECS":
            off_specs = [item["name"] for item in json.loads(rest)]
        elif head == "PROMPT":
            off_prompt = json.loads(rest)
        elif head == "CASE":
            cid, sep2, raw = rest.partition("\t")
            if not sep2:
                cid, _, raw = rest.partition(" ")
            off_results[cid] = json.loads(raw)
    assert off_specs == ["code", "logic"], f"关闭 calc/cas 后 specs 不匹配: {off_specs}"
    assert off_results["code_on"]["ok"] and off_results["code_on"]["result"] == 7
    assert not off_results["calc_off"]["ok"]
    assert "关闭" in off_results["calc_off"]["error"]
    # 开启理工科人设后注入对应风格文案，且不额外要求注入 SKILL。
    assert off_prompt["inject_skill"] is False
    assert "理工科人设" in off_prompt["fragment"] and "理工女" in off_prompt["fragment"]
    assert "温和冷静" in off_prompt["fragment"]
    print(f"VIBE_LANG_TEST_OK\t{len(cases)} cases")
    return 0


if __name__ == "__main__":
    sys.exit(main())
