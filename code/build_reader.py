"""Build a local HTML reader; equations use MathJax when online."""
from pathlib import Path
import base64
import html
import os
import re
import sys

if os.environ.get('BRYAN_EXTRA_PYTHONPATH'):
    sys.path.insert(0, os.environ['BRYAN_EXTRA_PYTHONPATH'])
import markdown

ROOT = Path(__file__).resolve().parents[1]


def render(path):
    source = path.read_text(encoding='utf-8')
    equations = []
    def protect(match):
        equations.append(match.group())
        return f'MATHPLACEHOLDER{len(equations)-1}END'
    source = re.sub(r'\\\[[\s\S]*?\\\]|\\\([\s\S]*?\\\)', protect, source)
    result = markdown.markdown(source, extensions=['tables', 'fenced_code', 'toc'])
    for i, equation in enumerate(equations):
        result = result.replace(f'MATHPLACEHOLDER{i}END', html.escape(equation))
    def embed(match):
        image = ROOT / match.group(1)
        payload = base64.b64encode(image.read_bytes()).decode('ascii')
        return f'src="data:image/png;base64,{payload}"'
    result = re.sub(r'src="(figures/[^"]+\.png)"', embed, result)
    return result.replace('href="appendix_seventh_order.md"', 'href="#appendix"')


if __name__ == '__main__':
    body = render(ROOT / 'results_discussion.md')
    appendix = render(ROOT / 'appendix_seventh_order.md')
    template = '''<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Bryan · Gaussian VI diagnostic results</title>
<style>
:root { color-scheme: light; --ink:#233047; --muted:#667085; --line:#dde3ec; }
* { box-sizing: border-box; }
body { margin:0; background:#f7f8fb; color:var(--ink); font:18px/1.72 Georgia,serif; }
nav { padding:16px 24px; background:#fff; border-bottom:1px solid var(--line); font:14px/1.6 system-ui,sans-serif; }
nav div { max-width:1120px; margin:auto; display:flex; flex-wrap:wrap; gap:8px 24px; }
a { color:#245bb3; text-underline-offset:3px; }
main { max-width:1120px; margin:30px auto 70px; padding:50px 64px; background:white; border:1px solid var(--line); }
.eyebrow { text-transform:uppercase; letter-spacing:.11em; font:12px/1.5 system-ui,sans-serif; color:var(--muted); }
.reading-note { font:14px/1.6 system-ui,sans-serif; color:var(--muted); border-left:3px solid #aebed8; padding-left:14px; margin:24px 0 40px; }
h1,h2,h3 { font-family:system-ui,sans-serif; line-height:1.23; letter-spacing:-.02em; }
h1 { font-size:37px; margin:16px 0 26px; }
h2 { font-size:25px; margin:52px 0 18px; }
h3 { font-size:21px; margin-top:32px; }
p { margin:18px 0; }
img { display:block; width:100%; height:auto; margin:32px auto 16px; }
p:has(>em:only-child) { color:var(--muted); font:14px/1.55 system-ui,sans-serif; margin:8px 0 28px; }
table { width:100%; border-collapse:collapse; display:block; overflow-x:auto; font:14px/1.55 system-ui,sans-serif; margin:25px 0; }
th,td { border-bottom:1px solid var(--line); text-align:left; padding:12px 14px; min-width:100px; }
th { background:#edf2f9; font-weight:650; }
tr:nth-child(even) td { background:#fafbfd; }
code,pre { font-family:Consolas,monospace; font-size:.86em; }
pre { overflow-x:auto; background:#f3f5f8; padding:20px; }
section#appendix { border-top:2px solid var(--line); margin-top:70px; padding-top:40px; }
section#appendix h1 { font-size:30px; }
mjx-container[display="true"] { overflow-x:auto; overflow-y:hidden; padding:8px 0; }
p:has(>mjx-container[display="true"]) { max-width:100%; overflow-x:auto; }
@media(max-width:720px) { body{font-size:16px} main{margin:0;border:0;padding:30px 20px} h1{font-size:28px} h2{font-size:22px} th,td{padding:9px} p{overflow-wrap:anywhere} mjx-container:not([display="true"]){display:inline-block;max-width:100%;overflow-x:auto;overflow-y:hidden;vertical-align:middle;padding:2px 0} }
@media print { body{background:white;font-size:11pt} nav,.reading-note{display:none} main{margin:0;padding:0;border:0;max-width:none} h2{break-after:avoid} img,table{break-inside:avoid} a{color:inherit} }
</style>
<script>
window.MathJax={tex:{inlineMath:[['\\\\(','\\\\)']],displayMath:[['\\\\[','\\\\]']]},options:{skipHtmlTags:['script','noscript','style','textarea','pre','code']}};
</script>
<script defer src="https://cdn.jsdelivr.net/npm/mathjax@3.2.2/es5/tex-chtml.js"></script>
</head><body>
<nav><div><strong>Bryan · Data mining final project</strong><a href="#results">Results &amp; discussion</a><a href="#appendix">Order derivation</a><a href="results_discussion.md">Editable draft</a><a href="README.md">Files &amp; reproduction</a></div></nav>
<main><div class="eyebrow">Revised contribution for group integration · December 5, 2026</div>
<div class="reading-note">This local reader contains the draft, appendix, and embedded figures. An internet connection loads the equation renderer; prose and figures remain available offline. Editable Markdown, analysis tables, and reproduction code are included alongside it.</div>
<section id="results">BODY</section><section id="appendix">APPENDIX</section>
</main></body></html>'''
    output = template.replace('BODY', body).replace('APPENDIX', appendix)
    (ROOT / 'index.html').write_text(output, encoding='utf-8')
    assert 'MATHPLACEHOLDER' not in output
    assert output.count('src="data:image/png;base64,') == 7
    print(f'Built index.html ({len(output):,} characters), with seven embedded figures.')
