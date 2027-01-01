// 理科人设与工具箱画布：数值、符号、逻辑与脚本四个 Tab 卡片，输入区提供符号与函数候选。
// 通过 CompanionCanvas 桥直连分发 run 动作，结果经 window.onState 回填 toolbox_state。

/** 画布结果里的附加字段行。 */
interface FieldRow {
  key: string;
  value: string;
}

/** 一次工具计算的结果摘要。 */
interface LastResult {
  tool: string;
  ok: boolean;
  error?: string;
  text?: string;
  latex?: string;
  logs?: string[];
  fields?: FieldRow[];
}

/** 宿主回传的画布状态。 */
interface ToolboxState {
  enabled?: Record<string, boolean>;
  notice?: string;
  last?: LastResult;
}

/** 宿主注入的 CompanionCanvas 串行桥。 */
interface Bridge {
  send(args: Record<string, unknown>): void;
  close(): void;
  onState(fn: (next: unknown) => void): void;
}

var bridge = (window as unknown as { CompanionCanvas: Bridge }).CompanionCanvas;

/** 功能名到中文标题的映射。 */
var TOOL_NAMES: Record<string, string> = {
  calc: '数值计算',
  cas: '符号运算',
  logic: '逻辑推演',
  code: '脚本验证',
};

/** 当前激活的 Tab。 */
var activeTab = 'calc';

/** 按 id 取页面节点。 */
function el(id: string): HTMLElement {
  return document.getElementById(id) as HTMLElement;
}

/** 转义文本中的 HTML 特殊字符，供拼接 innerHTML 前使用。 */
function esc(s: unknown): string {
  return String(s == null ? '' : s)
    .replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;')
    .replace(/"/g, '&quot;').replace(/'/g, '&#39;');
}

/** 取输入框的文本并去掉首尾空白。 */
function inputValue(id: string): string {
  var node = document.getElementById(id) as HTMLInputElement | HTMLTextAreaElement | HTMLSelectElement | null;
  return node ? String(node.value || '').trim() : '';
}

/** 切换顶部 Tab，并同步按钮选中态与面板显隐。 */
function switchTab(next: string): void {
  activeTab = next;
  (document.querySelectorAll('.tab') as NodeListOf<HTMLButtonElement>).forEach(function (btn) {
    var on = btn.getAttribute('data-tab') === next;
    btn.classList.toggle('active', on);
    btn.setAttribute('aria-selected', on ? 'true' : 'false');
  });
  (document.querySelectorAll('.panel') as NodeListOf<HTMLElement>).forEach(function (panel) {
    var key = (panel.id || '').replace('panel-', '');
    panel.hidden = key !== next;
  });
  // 切到符号或逻辑时，参数显隐跟随当前 op。
  if (next === 'cas') syncOpFields('cas');
  if (next === 'logic') syncOpFields('logic');
}

/** 按当前下拉框的 op 值显示或隐藏对应参数字段。 */
function syncOpFields(prefix: string): void {
  var op = inputValue(prefix + '-op');
  var panel = el('panel-' + prefix);
  (panel.querySelectorAll('[data-ops]') as NodeListOf<HTMLElement>).forEach(function (field) {
    var ops = (field.getAttribute('data-ops') || '').split(/\s+/);
    field.hidden = ops.indexOf(op) < 0;
  });
}

/** 更新功能开关：关闭的工具 Tab 置灰禁用，当前 Tab 被关闭时切到第一个可用项。 */
function applyEnabled(enabled: Record<string, boolean> | undefined): void {
  if (!enabled) return;
  var firstEnabled = '';
  (document.querySelectorAll('.tab') as NodeListOf<HTMLButtonElement>).forEach(function (btn) {
    var key = btn.getAttribute('data-tab') || '';
    var on = enabled[key] !== false;
    btn.disabled = !on;
    if (on && !firstEnabled) firstEnabled = key;
  });
  var activeBtn = document.getElementById('tab-' + activeTab) as HTMLButtonElement | null;
  if (activeBtn && activeBtn.disabled && firstEnabled) switchTab(firstEnabled);
}

/** 在指定输入框的光标处插入文本，并保持焦点便于连续输入。 */
function insertAtCursor(field: HTMLInputElement | HTMLTextAreaElement, text: string): void {
  var start = typeof field.selectionStart === 'number' ? field.selectionStart : field.value.length;
  var end = typeof field.selectionEnd === 'number' ? field.selectionEnd : field.value.length;
  field.value = field.value.slice(0, start) + text + field.value.slice(end);
  var pos = start + text.length;
  field.focus();
  try { field.setSelectionRange(pos, pos); } catch (e) { /* 输入类型不支持选区时忽略 */ }
}

/** 删除输入框光标前一个字符。 */
function backspaceAtCursor(field: HTMLInputElement | HTMLTextAreaElement): void {
  var start = typeof field.selectionStart === 'number' ? field.selectionStart : field.value.length;
  var end = typeof field.selectionEnd === 'number' ? field.selectionEnd : field.value.length;
  if (start === end && start > 0) start -= 1;
  field.value = field.value.slice(0, start) + field.value.slice(end);
  field.focus();
  try { field.setSelectionRange(start, start); } catch (e) { /* 输入类型不支持选区时忽略 */ }
}

/** 每个面板最后一次聚焦的文本输入框，键盘插入优先落在这里。 */
var lastFieldByPanel: Record<string, HTMLInputElement | HTMLTextAreaElement> = {};

/** 找到面板里应接收符号输入的输入框。 */
function padTarget(panelId: string): HTMLInputElement | HTMLTextAreaElement | null {
  var saved = lastFieldByPanel[panelId];
  if (saved && document.body.contains(saved) && !(saved as HTMLInputElement).disabled) return saved;
  var panel = document.getElementById(panelId);
  if (!panel) return null;
  return panel.querySelector('textarea, input[type=text]') as HTMLInputElement | HTMLTextAreaElement | null;
}

/** 渲染一次计算结果到对应工具的结果卡片。 */
function renderResult(last: LastResult): void {
  var box = document.getElementById('result-' + last.tool);
  if (!box) return;
  box.hidden = false;
  var name = TOOL_NAMES[last.tool] || last.tool;
  if (last.ok === false) {
    box.innerHTML = '<div class="result-head bad">' + esc(name) + ' · 出错了</div>' +
      '<div class="result-error">' + esc(last.error || '计算失败') + '</div>';
    return;
  }
  var html = '<div class="result-head">' + esc(name) + ' · 结果</div>';
  html += '<pre class="result-text">' + esc(last.text || '') + '</pre>';
  if (last.latex) {
    html += '<div class="result-latex">LaTeX：<code>' + esc(last.latex) + '</code></div>';
  }
  if (last.logs && last.logs.length) {
    html += '<div class="logs"><div class="logs-title">日志（' + last.logs.length + ' 条）</div>' +
      last.logs.map(function (line) { return '<div class="log-line">' + esc(line) + '</div>'; }).join('') +
      '</div>';
  }
  if (last.fields && last.fields.length) {
    html += '<details class="fields"><summary>更多信息</summary><dl>' +
      last.fields.map(function (f) {
        return '<dt>' + esc(f.key) + '</dt><dd>' + esc(f.value) + '</dd>';
      }).join('') +
      '</dl></details>';
  }
  box.innerHTML = html;
}

/** 接收宿主推送的画布状态：更新开关、提示与上次结果。 */
function render(next: unknown): void {
  var obj = next as { toolbox_state?: ToolboxState } | null;
  var state = obj && obj.toolbox_state;
  if (!state) return;
  applyEnabled(state.enabled);
  var notice = el('notice');
  if (state.notice) {
    notice.textContent = state.notice;
    notice.hidden = false;
  } else {
    notice.hidden = true;
  }
  if (state.last) renderResult(state.last);
}

// ---- 提交动作 ----

(document.getElementById('form-calc') as HTMLFormElement).addEventListener('submit', function (e) {
  e.preventDefault();
  var expr = inputValue('calc-expr');
  if (!expr) { alert('请先输入要计算的表达式。'); return; }
  bridge.send({ action: 'run', tool: 'calc', params: { expr: expr } });
});

(document.getElementById('form-cas') as HTMLFormElement).addEventListener('submit', function (e) {
  e.preventDefault();
  var op = inputValue('cas-op');
  var expr = inputValue('cas-expr');
  if (!expr) { alert('请先输入表达式。'); return; }
  var params: Record<string, unknown> = { op: op, expr: expr };
  var varValue = inputValue('cas-var');
  if (varValue) params.var = varValue;
  // 只带当前运算用得到的附加参数，避免无关字段干扰校验。
  if (op === 'integrate' || op === 'sum') {
    var lower = inputValue('cas-lower');
    var upper = inputValue('cas-upper');
    if (lower) params.lower = lower;
    if (upper) params.upper = upper;
  }
  if (op === 'limit' || op === 'series') {
    var point = inputValue('cas-point');
    if (point) params.point = point;
  }
  if (op === 'series') {
    var order = inputValue('cas-order');
    if (order) params.order = order;
  }
  if (op === 'evalf') {
    var precision = inputValue('cas-precision');
    if (precision) params.precision = precision;
  }
  if (op === 'solve' || op === 'roots') {
    params.domain = inputValue('cas-domain');
  }
  bridge.send({ action: 'run', tool: 'cas', params: params });
});

(document.getElementById('form-logic') as HTMLFormElement).addEventListener('submit', function (e) {
  e.preventDefault();
  var op = inputValue('logic-op');
  var params: Record<string, unknown> = { op: op };
  var expr = inputValue('logic-expr');
  if (op !== 'check' && op !== 'help') {
    if (!expr) { alert('请先输入公式。'); return; }
    params.expr = expr;
  } else if (expr) {
    params.expr = expr;
  }
  var other = inputValue('logic-other');
  if (other) params.other = other;
  if (op === 'prove') {
    var premises = inputValue('logic-premises');
    if (premises) {
      params.premises = premises.split('\n').map(function (line) { return line.trim(); })
        .filter(function (line) { return line !== ''; });
    }
    if (!params.premises && !expr) { alert('请填写前提或主公式。'); return; }
    var conclusion = inputValue('logic-conclusion');
    if (!conclusion) { alert('请填写待证结论。'); return; }
    params.conclusion = conclusion;
  }
  if (op === 'equiv' && !other) { alert('等价判定需要第二个公式。'); return; }
  if (op === 'unify' && !other) { alert('合一需要第二个公式。'); return; }
  if (op === 'check') {
    var rawLines = inputValue('logic-proof').split('\n').map(function (line) { return line.trim(); })
      .filter(function (line) { return line !== ''; });
    if (!rawLines.length) { alert('请填写证明行。'); return; }
    var proof: Array<Record<string, string>> = [];
    for (var i = 0; i < rawLines.length; i++) {
      var parts = rawLines[i].split('|').map(function (s) { return s.trim(); });
      if (parts.length < 2 || !parts[0] || !parts[1]) {
        alert('第 ' + (i + 1) + ' 行格式不对，应为：规则 | 公式 | 引用。');
        return;
      }
      var row: Record<string, string> = { rule: parts[0], formula: parts[1] };
      if (parts[2]) row.refs = parts[2];
      proof.push(row);
    }
    params.proof = proof;
  }
  bridge.send({ action: 'run', tool: 'logic', params: params });
});

(document.getElementById('form-code') as HTMLFormElement).addEventListener('submit', function (e) {
  e.preventDefault();
  var codeNode = document.getElementById('code-src') as HTMLTextAreaElement;
  var code = codeNode.value;
  if (!code.trim()) { alert('请先写一段脚本。'); return; }
  bridge.send({ action: 'run', tool: 'code', params: { code: code } });
});

// ---- 交互绑定 ----

(document.querySelectorAll('.tab') as NodeListOf<HTMLButtonElement>).forEach(function (btn) {
  btn.addEventListener('click', function () {
    if (btn.disabled) return;
    switchTab(btn.getAttribute('data-tab') || 'calc');
  });
});

// 下拉框切换时同步参数字段显隐。
['cas', 'logic'].forEach(function (prefix) {
  var sel = document.getElementById(prefix + '-op') as HTMLSelectElement | null;
  if (sel) sel.addEventListener('change', function () { syncOpFields(prefix); });
});

// 记录每个面板最后聚焦的输入框，供符号键盘插入。
(document.querySelectorAll('textarea, input[type=text]') as NodeListOf<HTMLInputElement | HTMLTextAreaElement>).forEach(function (field) {
  field.addEventListener('focus', function () {
    var panel = field.closest('.panel');
    if (panel) lastFieldByPanel[panel.id] = field;
  });
  // 组合键提交：桌面端 Ctrl / Cmd + Enter 触发所在表单。
  field.addEventListener('keydown', function (e) {
    var ke = e as KeyboardEvent;
    if ((ke.ctrlKey || ke.metaKey) && ke.key === 'Enter') {
      var form = field.closest('form') as HTMLFormElement | null;
      if (!form) return;
      if (typeof form.requestSubmit === 'function') form.requestSubmit();
      else form.dispatchEvent(new Event('submit', { bubbles: true, cancelable: true }));
    }
  });
});

// 符号与函数候选键盘：点击按钮把对应文本插入光标处。
(document.querySelectorAll('.pad') as NodeListOf<HTMLElement>).forEach(function (pad) {
  pad.addEventListener('click', function (e) {
    var btn = (e.target as HTMLElement).closest('button') as HTMLButtonElement | null;
    if (!btn) return;
    var panelId = pad.getAttribute('data-panel') || '';
    var field = padTarget(panelId);
    if (!field) return;
    var act = btn.getAttribute('data-act');
    if (act === 'back') backspaceAtCursor(field);
    else if (act === 'clear') { field.value = ''; field.focus(); }
    else {
      var text = btn.getAttribute('data-insert');
      if (text != null) insertAtCursor(field, text);
    }
  });
});

el('exit').addEventListener('click', function () {
  bridge.close();
});

bridge.onState(render);
