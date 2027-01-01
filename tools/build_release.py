#!/usr/bin/env python3
"""构建可直接导入 Hanbao 的 release 插件 zip。

与 Hanbao 内置插件的 release 口径一致：
- 入口 main.lua 用 Lua 5.4 的 luac54 编成 main.luac，manifest.entry 同步改写；
- web/*.ts 经 tsc 编译后，本地 JS/CSS 全部内联进单文件 web/index.html，并注入画布动作桥；
- 外链脚本、外链样式与 iframe / object / embed 一律拒绝，与 Android CanvasProtocol 同源校验。

产物写到 dist/StemHanbaoPlugins-<version>.zip，zip 内文件直接位于根目录，
可从 Hanbao 插件页的本地 zip 导入直接安装，也可由 Hanbao 构建期按附加仓库链接拉取。

用法：
    python tools/build_release.py
    python tools/build_release.py --luac /path/to/luac54
    LUAC_STAGE=/writable/dir python tools/build_release.py
"""

from __future__ import annotations

import argparse
import os
import re
import shutil
import subprocess
import sys
import tomllib
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
STAGE = ROOT / ".tmp-build" / "release"
DIST = ROOT / "dist"
BYTECODE_MAGIC = b"\x1bLuaT"
MAX_HTML_BYTES = 512 * 1024
EXCLUDE = frozenset({"tools", "dist", ".git", ".tmp-build", ".gitignore", "LICENSE", "README-dev.md"})
SCRIPT_TAG = re.compile(r"(?is)<script\b([^>]*)>(.*?)</script>")
LINK_TAG = re.compile(r"(?is)<link\b([^>]*)>")
ATTR_SRC = re.compile(r"""(?i)\bsrc\s*=\s*["']([^"']+)["']""")
ATTR_HREF = re.compile(r"""(?i)\bhref\s*=\s*["']([^"']+)["']""")

# 画布 JS 到宿主动作的串行桥，与 Hanbao tools/build_plugins.py 保持同一份实现。
CANVAS_BRIDGE_JS = r"""/* companion-canvas-bridge:v1 */
(function () {
  var queue = [];
  var pending = false;
  var timer = null;
  var handler = null;
  var lastKey = '';
  var lastAt = 0;
  var ACK_TIMEOUT_MS = 4000;
  var DEDUPE_MS = 300;
  function b64url(text) {
    var bytes = new TextEncoder().encode(text);
    var bin = '';
    for (var i = 0; i < bytes.length; i++) bin += String.fromCharCode(bytes[i]);
    return btoa(bin).replace(/\+/g, '-').replace(/\//g, '_').replace(/=+$/, '');
  }
  function flush() {
    if (pending || queue.length === 0) return;
    var args = queue.shift();
    pending = true;
    try {
      location.href = 'canvas://action?d=' + b64url(JSON.stringify(args));
    } catch (e) {
      pending = false;
    }
    clearTimeout(timer);
    timer = setTimeout(function () { pending = false; flush(); }, ACK_TIMEOUT_MS);
  }
  window.CompanionCanvas = {
    send: function (args) {
      if (!args || typeof args !== 'object') return;
      var now = Date.now();
      var key = JSON.stringify(args);
      if (key === lastKey && now - lastAt < DEDUPE_MS) return;
      lastKey = key;
      lastAt = now;
      queue.push(args);
      if (queue.length > 6) queue.shift();
      flush();
    },
    close: function () { location.href = 'canvas://close'; },
    onState: function (fn) { handler = fn; }
  };
  window.onState = function (next) {
    pending = false;
    clearTimeout(timer);
    try { if (handler) handler(next); } finally { flush(); }
  };
})();
"""


def find_luac(explicit: str | None) -> Path:
    """查找 luac54：显式路径 → 环境变量 → PATH → 相邻工作区构建产物。"""
    for candidate in (
        explicit,
        os.environ.get("LUAC54", ""),
        os.environ.get("LUAC", ""),
    ):
        if candidate and Path(candidate).is_file():
            return Path(candidate)
    for name in ("luac54", "luac54.exe"):
        found = shutil.which(name)
        if found:
            return Path(found)
    for sibling in sorted(ROOT.parent.iterdir()):
        if not sibling.is_dir():
            continue
        for name in ("luac54.exe", "luac54"):
            candidate = sibling / "android-lua/target/release" / name
            if candidate.is_file():
                return candidate
    raise SystemExit("未找到 luac54（Lua 5.4）：设置 LUAC54 环境变量或把它放进 PATH")


def find_tsc() -> str | None:
    """查找 TypeScript 编译器：TSC 环境变量 → PATH。"""
    env = os.environ.get("TSC", "")
    if env and Path(env).is_file():
        return env
    return shutil.which("tsc")


def safe_local_ref(web: Path, ref: str) -> Path:
    """把 HTML 里的相对资源引用限制在 web/ 目录内，拒绝外链、绝对路径与越界。"""
    ref = ref.strip()
    if not ref or "://" in ref or ref.startswith("//") or ref.startswith("/") or "\\" in ref:
        raise SystemExit(f"HTML 画布不允许外链或绝对路径资源: {ref}")
    parts = ref.split("/")
    if ".." in parts or "." in parts:
        raise SystemExit(f"HTML 画布资源路径越界: {ref}")
    target = (web.joinpath(*parts)).resolve()
    if not str(target).startswith(str(web.resolve()) + os.sep):
        raise SystemExit(f"HTML 画布资源路径越界: {ref}")
    if not target.is_file():
        raise SystemExit(f"HTML 画布引用的本地资源不存在: {ref}")
    return target


def has_external_refs(html: str) -> bool:
    """仅检查 script / link 标签自身属性，避免误判内联 JS 里的字符串常量。"""
    return any(ATTR_SRC.search(m.group(1)) for m in SCRIPT_TAG.finditer(html)) or any(
        ATTR_HREF.search(m.group(1)) for m in LINK_TAG.finditer(html)
    )


def bundle_webview(plugin: Path, tsc: str | None) -> None:
    """把 web/ 下的 TS 编译并内联为单文件 index.html，注入画布桥。"""
    web = plugin / "web"
    if not (web / "index.html").is_file():
        return
    ts_files = sorted(p for p in web.rglob("*.ts") if not p.name.endswith(".d.ts"))
    if ts_files:
        if not tsc:
            raise SystemExit("存在 TypeScript 源但未找到 tsc：安装 TypeScript 或设置 TSC 环境变量")
        for ts in ts_files:
            proc = subprocess.run(
                [tsc, "--target", "ES2020", "--module", "es2020", "--lib", "ES2020,DOM",
                 "--skipLibCheck", str(ts)],
                capture_output=True, text=True, encoding="utf-8", errors="replace",
            )
            if proc.returncode != 0 or not ts.with_suffix(".js").is_file():
                raise SystemExit(f"tsc 编译失败 {ts}:\n{(proc.stderr or proc.stdout).strip()}")
            ts.unlink()

    def inline_script(match: re.Match[str]) -> str:
        attrs, body = match.group(1), match.group(2)
        src = ATTR_SRC.search(attrs)
        if src:
            text = safe_local_ref(web, src.group(1)).read_text(encoding="utf-8")
            clean_attrs = ATTR_SRC.sub("", attrs).strip()
            prefix = " " + clean_attrs if clean_attrs else ""
            return f"<script{prefix}>{text}</script>"
        return match.group(0)

    def inline_link(match: re.Match[str]) -> str:
        attrs = match.group(1)
        href = ATTR_HREF.search(attrs)
        if not href:
            return "" if "stylesheet" in attrs.lower() else match.group(0)
        return f"<style>{safe_local_ref(web, href.group(1)).read_text(encoding='utf-8')}</style>"

    html = (web / "index.html").read_text(encoding="utf-8")
    html = SCRIPT_TAG.sub(inline_script, html)
    html = LINK_TAG.sub(inline_link, html)
    if "companion-canvas-bridge:v1" not in html:
        bridge = f"<script>{CANVAS_BRIDGE_JS}</script>"
        first_script = html.find("<script")
        if first_script >= 0:
            html = html[:first_script] + bridge + html[first_script:]
        elif "</body>" in html.lower():
            html = re.sub(r"</body>", bridge + "</body>", html, count=1, flags=re.IGNORECASE)
        else:
            html += bridge
    if has_external_refs(html):
        raise SystemExit("HTML 画布仍含外链 script 或样式")
    if len(html.strip().encode("utf-8")) > MAX_HTML_BYTES:
        raise SystemExit(f"HTML 画布超过 {MAX_HTML_BYTES} 字节上限")
    (web / "index.html").write_text(html, encoding="utf-8")
    for aux in web.iterdir():
        if aux.name != "index.html" and aux.is_file():
            aux.unlink()
    print(f"[build_release] 单文件画布 web/index.html ({len(html.encode('utf-8'))} bytes)")


def find_writable_stage(luac: Path, lua_file: Path) -> Path:
    """探测 luac54 实际可写的暂存目录，绕开部分沙箱对原生进程写仓库目录的限制。"""
    import tempfile

    candidates = [
        os.environ.get("LUAC_STAGE", ""),
        str(ROOT / ".tmp-build" / "luac"),
        tempfile.gettempdir(),
    ]
    for raw in candidates:
        if not raw:
            continue
        directory = Path(raw)
        try:
            directory.mkdir(parents=True, exist_ok=True)
        except OSError:
            continue
        probe = directory / ".luac-write-probe"
        try:
            proc = subprocess.run(
                [str(luac), "-o", str(probe), str(lua_file)], capture_output=True
            )
            if proc.returncode == 0 and probe.is_file():
                probe.unlink()
                return directory
        except OSError:
            pass
    raise SystemExit("luac54 无法写入暂存目录，请设置 LUAC_STAGE 指向可写目录")


def compile_entry(luac: Path, lua_file: Path, out_file: Path) -> None:
    """用 luac54 编译入口，校验 Lua 5.4 字节码签名后再落到暂存目录。"""
    staging = find_writable_stage(luac, lua_file)
    staged = staging / "main.luac"
    if staged.exists():
        staged.unlink()
    proc = subprocess.run([str(luac), "-o", str(staged), str(lua_file)], capture_output=True)
    if proc.returncode != 0 or not staged.is_file():
        detail = (proc.stderr or proc.stdout or b"").decode("utf-8", errors="replace").strip()
        raise SystemExit(f"luac 编译失败 {lua_file}:\n{detail}")
    blob = staged.read_bytes()
    if not blob.startswith(BYTECODE_MAGIC):
        raise SystemExit(f"编译产物不是 Lua 5.4 字节码（前 5 字节 {blob[:5]!r}）")
    shutil.copyfile(staged, out_file)
    staged.unlink()


def write_manifest_entry(path: Path, entry: str) -> None:
    """仅替换 manifest.toml 顶层 entry 行，保留原排版与注释。"""
    text = path.read_text(encoding="utf-8")
    replaced, count = re.subn(
        r'(?m)^entry\s*=\s*(?:"[^"]*"|\'[^\']*\')\s*(?:#.*)?$',
        f'entry = "{entry}"',
        text,
        count=1,
    )
    if not count:
        raise SystemExit("manifest.toml 缺少顶层 entry 字段")
    path.write_text(replaced, encoding="utf-8")


def collect_sources(stage: Path) -> None:
    """把插件交付文件复制到暂存目录，排除仓库自身工具与构建产物。"""
    for item in ROOT.iterdir():
        name = item.name
        if name in EXCLUDE or name.startswith(".") or name.endswith((".luac", ".part")):
            continue
        if item.is_dir():
            shutil.copytree(item, stage / name)
        elif item.is_file():
            shutil.copy2(item, stage / name)


def verify(stage: Path, entry: str) -> None:
    """校验 release 目录形态与 Hanbao 内置插件一致，避免打出坏包。"""
    if (stage / "main.lua").is_file():
        raise SystemExit("release 目录残留 main.lua")
    bytecode = stage / entry
    if not bytecode.is_file() or not bytecode.read_bytes().startswith(BYTECODE_MAGIC):
        raise SystemExit(f"缺少有效入口字节码 {entry}")
    for aux in (stage / "web").glob("*"):
        if aux.name != "index.html":
            raise SystemExit(f"web/ 残留未内联资源 {aux.name}")
    html = (stage / "web/index.html").read_text(encoding="utf-8")
    if has_external_refs(html) or "companion-canvas-bridge:v1" not in html:
        raise SystemExit("web/index.html 未正确内联或缺少画布动作桥")


def main() -> int:
    """解析参数，构建 release zip 并输出到 dist/。"""
    parser = argparse.ArgumentParser(description="构建 StemCompanion 可导入插件 zip")
    parser.add_argument("--luac", default=None, help="显式指定 luac54 路径")
    args = parser.parse_args()
    manifest = tomllib.loads((ROOT / "manifest.toml").read_text(encoding="utf-8"))
    version = manifest.get("version", "0.0.0")
    luac = find_luac(args.luac)
    tsc = find_tsc()
    staging = ROOT / ".tmp-build"
    if staging.exists():
        shutil.rmtree(staging)
    if STAGE.exists():
        shutil.rmtree(STAGE)
    STAGE.mkdir(parents=True, exist_ok=True)
    collect_sources(STAGE)
    bundle_webview(STAGE, tsc)
    lua_file = STAGE / "main.lua"
    if not lua_file.is_file():
        raise SystemExit("缺少入口源码 main.lua")
    out_file = STAGE / "main.luac"
    compile_entry(luac, lua_file, out_file)
    lua_file.unlink()
    write_manifest_entry(STAGE / "manifest.toml", "main.luac")
    verify(STAGE, "main.luac")
    DIST.mkdir(parents=True, exist_ok=True)
    zip_path = DIST / f"StemHanbaoPlugins-{version}.zip"
    if zip_path.exists():
        zip_path.unlink()
    with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED) as archive:
        for item in sorted(STAGE.rglob("*")):
            if item.is_file():
                archive.write(item, item.relative_to(STAGE).as_posix())
    print(f"[build_release] 已产出 {zip_path}（{zip_path.stat().st_size} bytes）")
    return 0


if __name__ == "__main__":
    sys.exit(main())
