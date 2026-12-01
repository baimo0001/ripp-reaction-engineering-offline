"""Build a self-contained browser view of a reply that the assistant has displayed."""

from base64 import b64encode
from hashlib import sha256
from html import escape
from pathlib import Path
import re
from tempfile import mkdtemp

ASSETS = Path(__file__).resolve().with_name('公式资源')

RENDER = r'''
const status = document.getElementById("render-status");
let failed = 0;
const options = {
  output: "mathml",
  strict: "ignore",
  trust: false,
  maxSize: 25,
  maxExpand: 500,
  delimiters: [
    {left: "$$", right: "$$", display: true},
    {left: "\\[", right: "\\]", display: true},
    {left: "\\(", right: "\\)", display: false},
    {left: "$", right: "$", display: false}
  ],
  errorCallback: () => { failed += 1; }
};
if (typeof renderMathInElement === "function") {
  const sections = ["question", "reply", "pending-draft", "diagnostics"];
  for (const id of sections) {
    const section = document.getElementById(id);
    if (!section) continue;
    renderMathInElement(section, options);
    for (const math of section.querySelectorAll("math[display=block]")) {
      math.parentElement.classList.add("formula-block");
    }
  }
  const rendered = document.querySelectorAll(sections.map(id => "#" + id + " math").join(", ")).length;
  const counts = rendered ? rendered + " 处公式已排版。" : "";
  status.textContent = counts + (failed ? failed + " 处公式保留原式。" :
    rendered ? "" : "本页没有识别到可排版的公式。");
} else {
  status.textContent = "公式组件未载入，页面显示原文。";
}
'''

EXPLICIT_MATH = re.compile(
    r'(?<!\\)\$\$[\s\S]+?(?<!\\)\$\$|\\\[[\s\S]+?\\\]|\\\([\s\S]+?\\\)'
    r'|(?<![\\$])\$(?!\$)[^\n$]+?(?<!\\)\$(?!\$)'
    r'|\\begin\{(?P<env>align\*?|aligned|alignat\*?|equation\*?|gather\*?|gathered|multline\*?)\}'
    r'[\s\S]+?\\end\{(?P=env)\}'
)
TEX_ARGUMENTS = {
    **dict.fromkeys(('frac','dfrac','tfrac','binom'), 2),
    **dict.fromkeys(('sqrt','text','mathrm','mathbf','operatorname','overline','hat','dot'), 1),
}
BARE_TEX = re.compile(r'(?<!\\)\\('+'|'.join(TEX_ARGUMENTS)+r')(?![A-Za-z])')
TEX_MARKS = re.compile(r'\\.|[{}\[\]]')
BOLD = re.compile(r'\*\*([^\n*]+)\*\*')
HEADING = re.compile(r'^(?:#{1,6}\s+(.+)|((?:结论|推导|复核)))$')
TABLE_RULE = re.compile(r'^:?-{3,}:?$')
MODEL_LOG = re.compile(
    r'^(?:.+ 推导草稿。已开启思考模式|送入模型的资料|重新推导，首稿待核对|已用满 \d+ token'
    r'|完整题干(?:需要更多上下文|超过 \d+ token)|整题占满单次窗口|正在推导第 \d+ 小问'
    r'|系统内存压力过高|此稿仍待核对|Ollama (?:返回错误|调用中断)|模型推导草稿，选式'
    r'|\[(?:R-[A-Z-]+|[A-Z][\d.-]+|\d{3})\].* \| )')

STYLE = '''
:root {
  font: 17px/1.75 -apple-system, BlinkMacSystemFont, sans-serif;
  color: #18252b;
  background: #f1f5f4;
  color-scheme: light;
}
body { margin: 0; }
main { width: min(54rem, calc(100% - 2rem)); margin: clamp(1rem, 5vw, 3rem) auto; }
h1 { font-size: 1.55rem; line-height: 1.25; margin: 0 0 1.15rem; }
h2, h3 { font-size: 1.12rem; line-height: 1.35; margin: 1rem 0 .25rem; }
.paper { box-sizing: border-box; background: white; border: 1px solid #cddad7; border-radius: .7rem;
         padding: clamp(1rem, 3vw, 2rem); }
.question { color: #253b39; border-left: .2rem solid #3a8373; padding: 0 .85rem;
            white-space: pre-wrap; overflow-wrap: anywhere; margin: 0 0 1.3rem; }
#reply, #pending-draft, #diagnostics, pre { white-space: pre-wrap; overflow-wrap: anywhere; }
.table-wrap { max-width: 100%; overflow-x: auto; margin-block: .4rem; white-space: normal; }
table { border-collapse: collapse; width: 100%; font-variant-numeric: tabular-nums; }
th, td { border: 1px solid #d6e0dd; padding: .2rem .5rem; text-align: right; white-space: nowrap; }
th:first-child, td:first-child { text-align: left; }
th { background: #f1f5f4; }
.formula-block, .katex-display { display: block; max-width: 100%; overflow: auto; margin-block: .5rem; }
.formula-block math, .katex-display math { margin: 0 auto; }
.notice { background: #f9f2df; padding: .55rem .85rem; margin: 0 0 1rem; border-radius: .25rem; }
#render-status, summary { color: #4c625e; font-size: .88rem; }
details { border-top: 1px solid #cddad7; padding-top: .85rem; margin-top: 1.25rem; }
summary { cursor: pointer; }
pre { font: .85rem/1.6 ui-monospace, monospace; }
@media print { :root { background: white; } main { width: 100%; margin: 0; }
               .paper { border: 0; padding: 0; } details { display: none; } }
'''


def argument_end(text, offset, opening='{', closing='}'):
    while offset<len(text) and text[offset] in ' \t':
        offset += 1
    if text[offset:offset+1]!=opening:
        return None
    depth = 0
    for mark in TEX_MARKS.finditer(text,offset):
        if mark[0]==opening:
            depth += 1
        elif mark[0]==closing:
            depth -= 1
            if not depth:
                return mark.end()
    return None


def wrap_bare_tex(text):
    segments = []
    offset = 0
    for command in BARE_TEX.finditer(text):
        if command.start()<offset:
            continue
        end = command.end()
        if command[1]=='sqrt' and text[end:end+1]=='[':
            end = argument_end(text,end,'[',']') or end
        for _ in range(TEX_ARGUMENTS[command[1]]):
            end = argument_end(text,end)
            if end is None:
                break
        if end is None:
            continue
        while text[end:end+1] in ('^','_'):
            attached = argument_end(text,end+1)
            if attached is None:
                break
            end = attached
        segments.extend((text[offset:command.start()],r'\(',text[command.start():end],r'\)'))
        offset = end
    segments.append(text[offset:])
    return ''.join(segments)


def prepare_math(text):
    segments = []
    offset = 0
    for match in EXPLICIT_MATH.finditer(text):
        segments.append(wrap_bare_tex(text[offset:match.start()]))
        segments.append(r'\['+match[0]+r'\]' if match['env'] else match[0])
        offset = match.end()
    segments.append(wrap_bare_tex(text[offset:]))
    return ''.join(segments)


def table_cells(line):
    text = line.strip()
    if text.startswith('|') and text.endswith('|'):
        return [value.strip() for value in re.split(r'(?<!\\)\|',text[1:-1])]
    return []


def inline_markup(text):
    return BOLD.sub(r'<strong>\1</strong>',escape(text))


def render_content(text):
    lines = prepare_math(text).strip().splitlines()
    blocks = []
    i = 0
    while i<len(lines):
        heading = HEADING.fullmatch(lines[i].strip())
        header = table_cells(lines[i])
        rules = table_cells(lines[i+1]) if i+1<len(lines) else []
        if len(header)>1 and len(rules)==len(header) and all(TABLE_RULE.fullmatch(rule) for rule in rules):
            i += 2
            rows = []
            while i<len(lines) and len(cells := table_cells(lines[i]))==len(header):
                rows.append('<tr>'+''.join(f'<td>{inline_markup(cell)}</td>' for cell in cells)+'</tr>')
                i += 1
            columns = ''.join(f'<th scope="col">{inline_markup(cell)}</th>' for cell in header)
            blocks.append(f'<div class="table-wrap"><table><thead><tr>{columns}</tr></thead>'
                          f'<tbody>{"".join(rows)}</tbody></table></div>')
            continue
        if heading:
            label = inline_markup(heading[1] or heading[2])
            blocks.append(f'<h2>{label}</h2>')
        else:
            blocks.append(inline_markup(lines[i]))
        i += 1
    return '\n'.join(blocks)


def write_formula_preview(question, answer, path=None, *, pending_draft=''):
    if path is None:
        path = Path(mkdtemp(prefix='reaction-formulas-')) / '反应工程答卷.html'
    scripts = [(ASSETS / name).read_text(encoding='utf-8').split('//# sourceMappingURL=')[0]
               for name in ('katex.min.js', 'auto-render.min.js')]
    scripts.append(RENDER)
    if any('</script' in script.lower() for script in scripts):
        raise ValueError('公式渲染资源异常')
    allowed = ' '.join("'sha256-" + b64encode(sha256(script.encode()).digest()).decode() + "'" for script in scripts)
    policy = f"default-src 'none'; script-src {allowed}; style-src 'unsafe-inline'; base-uri 'none'; form-action 'none'"
    tagged = '\n'.join(f'<script>{script}</script>' for script in scripts)
    safe_answer = escape(answer)
    notice = pending = logs = ''
    body, protocol = [], []
    for line in answer.splitlines():
        (protocol if MODEL_LOG.match(line) else body).append(line)
    formatted_answer = '\n'.join(body).strip()
    if pending_draft:
        notice = ('<p class="notice">本次草稿待核对。可展开草稿查看已有步骤，'
                  '并对照运行与校核记录定位问题。</p>')
        pending = ('<details><summary>展开待核对的推导步骤</summary>'
                   f'<div id="pending-draft">{render_content(pending_draft)}</div></details>')
    elif '此稿仍待核对' in answer:
        notice = '<p class="notice">这次推导未完成或未通过校核。下方列出助手给出的检查信息。</p>'
    if protocol and (formatted_answer or pending_draft):
        formatted_log = render_content('\n'.join(protocol))
        logs = ('<details><summary>运行与校核记录</summary>'
                f'<div id="diagnostics">{formatted_log}</div></details>')
    elif not formatted_answer:
        formatted_answer = answer
    page = f'''<!doctype html>
<html lang="zh-CN">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="{policy}">
<title>反应工程答卷</title>
<style>{STYLE}</style>
</head>
<body>
<main class="paper">
  <h1>反应工程答卷</h1>
  <section class="question" id="question" aria-label="题目">{render_content(question)}</section>
  {notice}
  <div id="reply">{render_content(formatted_answer)}</div>
  {pending}
  {logs}
  <div id="render-status" role="status"></div>
  <details><summary>查看原始答卷</summary><pre>{safe_answer}</pre></details>
</main>
{tagged}
</body>
</html>
'''
    path.write_text(page, encoding='utf-8')
    return path
