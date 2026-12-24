# -*- coding: utf-8 -*-
"""把学习手册 Markdown 转成 A4 打印友好的自包含 HTML。

用法：python build_printable_html.py
输出：毫米波雷达跟踪算法学习手册.html
只依赖 Python 标准库。
"""

import html
import io
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, '毫米波雷达跟踪算法学习手册.md')
DST = os.path.join(HERE, '毫米波雷达跟踪算法学习手册.html')


def inline(text):
    """处理行内格式：代码、粗体、链接。"""
    out = []
    pos = 0
    pattern = re.compile(r'`([^`]+)`|\*\*([^*]+)\*\*|\[([^\]]+)\]\(([^)]+)\)')
    for m in pattern.finditer(text):
        out.append(html.escape(text[pos:m.start()]))
        if m.group(1) is not None:
            out.append('<code>' + html.escape(m.group(1)) + '</code>')
        elif m.group(2) is not None:
            out.append('<strong>' + html.escape(m.group(2)) + '</strong>')
        else:
            out.append('<a href="' + html.escape(m.group(4)) + '">' +
                       html.escape(m.group(3)) + '</a>')
        pos = m.end()
    out.append(html.escape(text[pos:]))
    return ''.join(out)


def slug(text, index):
    """生成稳定锚点：用序号保证唯一，避免中文 slug 兼容问题。"""
    return 'sec-%d' % index


def convert(md):
    lines = md.split('\n')
    body = []
    toc = []
    i = 0
    sec_index = 0
    n = len(lines)

    while i < n:
        line = lines[i]
        stripped = line.strip()

        # 代码块
        if stripped.startswith('```'):
            i += 1
            code_lines = []
            while i < n and not lines[i].strip().startswith('```'):
                code_lines.append(lines[i])
                i += 1
            i += 1
            body.append('<pre class="code">' +
                        html.escape('\n'.join(code_lines)) + '</pre>')
            continue

        # 标题
        m = re.match(r'^(#{1,6})\s+(.*)$', stripped)
        if m:
            level = len(m.group(1))
            title = m.group(2).strip()
            sec_index += 1
            anchor = slug(title, sec_index)
            if level <= 3:
                toc.append((level, title, anchor))
            cls = 'part' if level == 1 else ('chapter' if level == 2 else '')
            body.append('<h%d id="%s" class="%s">%s</h%d>' %
                        (level, anchor, cls, inline(title), level))
            i += 1
            continue

        # 水平线
        if stripped in ('---', '***', '___'):
            body.append('<hr/>')
            i += 1
            continue

        # 引用
        if stripped.startswith('>'):
            quote = []
            while i < n and lines[i].strip().startswith('>'):
                quote.append(lines[i].strip().lstrip('>').strip())
                i += 1
            body.append('<blockquote>' + inline(' '.join(quote)) +
                        '</blockquote>')
            continue

        # 表格
        if stripped.startswith('|') and i + 1 < n and \
                re.match(r'^\s*\|[\s:\-|]+\|\s*$', lines[i + 1]):
            header = [c.strip() for c in stripped.strip('|').split('|')]
            i += 2
            rows = []
            while i < n and lines[i].strip().startswith('|'):
                rows.append([c.strip() for c in
                             lines[i].strip().strip('|').split('|')])
                i += 1
            table = ['<table><thead><tr>']
            for c in header:
                table.append('<th>' + inline(c) + '</th>')
            table.append('</tr></thead><tbody>')
            for row in rows:
                table.append('<tr>')
                for c in row:
                    table.append('<td>' + inline(c) + '</td>')
                table.append('</tr>')
            table.append('</tbody></table>')
            body.append(''.join(table))
            continue

        # 无序列表
        if re.match(r'^\s*[-*+]\s+', line):
            items = []
            while i < n and re.match(r'^\s*[-*+]\s+', lines[i]):
                items.append(re.sub(r'^\s*[-*+]\s+', '', lines[i]))
                i += 1
            body.append('<ul>' + ''.join('<li>' + inline(x) + '</li>'
                                         for x in items) + '</ul>')
            continue

        # 有序列表
        if re.match(r'^\s*\d+\.\s+', line):
            items = []
            while i < n and re.match(r'^\s*\d+\.\s+', lines[i]):
                items.append(re.sub(r'^\s*\d+\.\s+', '', lines[i]))
                i += 1
            body.append('<ol>' + ''.join('<li>' + inline(x) + '</li>'
                                         for x in items) + '</ol>')
            continue

        # 空行
        if not stripped:
            i += 1
            continue

        # 普通段落：合并连续非空行
        para = [stripped]
        i += 1
        while i < n:
            nxt = lines[i].strip()
            if (not nxt or nxt.startswith(('#', '```', '>', '|')) or
                    re.match(r'^\s*[-*+\d]+\s', lines[i])):
                break
            para.append(nxt)
            i += 1
        body.append('<p>' + inline(' '.join(para)) + '</p>')

    toc_html = ['<nav class="toc"><h2>目录</h2><ol>']
    for level, title, anchor in toc:
        indent = ' style="margin-left:%dpx"' % ((level - 1) * 16)
        toc_html.append('<li%s><a href="#%s">%s</a></li>' %
                        (indent, anchor, html.escape(title)))
    toc_html.append('</ol></nav>')
    return '\n'.join(toc_html) + '\n\n' + '\n'.join(body)


CSS = r"""
@page {
  size: A4;
  margin: 20mm 18mm 18mm 18mm;
  @bottom-center { content: counter(page); font-size: 9pt; color: #666; }
}
* { box-sizing: border-box; }
body {
  font-family: "Microsoft YaHei", "SimSun", "Songti SC", serif;
  font-size: 10.5pt;
  line-height: 1.62;
  color: #111;
  max-width: 100%;
  margin: 0 auto;
}
h1.part {
  font-size: 20pt;
  page-break-before: always;
  border-bottom: 2px solid #222;
  padding-bottom: 8px;
  margin-top: 24px;
}
h2.chapter {
  font-size: 15pt;
  border-bottom: 1px solid #888;
  padding-bottom: 4px;
  margin-top: 22px;
  page-break-after: avoid;
}
h3 { font-size: 12.5pt; margin-top: 16px; page-break-after: avoid; }
h4 { font-size: 11pt; margin-top: 12px; page-break-after: avoid; }
p { margin: 7px 0; text-align: justify; }
strong { font-weight: 700; }
code {
  font-family: Consolas, "Courier New", monospace;
  font-size: 9.5pt;
  background: #f2f2f2;
  padding: 1px 3px;
  border-radius: 2px;
}
pre.code {
  font-family: Consolas, "Courier New", monospace;
  font-size: 9pt;
  line-height: 1.45;
  background: #f7f7f7;
  border: 1px solid #ccc;
  border-left: 3px solid #888;
  padding: 8px 10px;
  margin: 8px 0 12px 0;
  white-space: pre-wrap;
  word-wrap: break-word;
  page-break-inside: avoid;
}
table {
  border-collapse: collapse;
  width: 100%;
  margin: 10px 0 14px 0;
  font-size: 9.5pt;
  page-break-inside: avoid;
}
th, td {
  border: 1px solid #999;
  padding: 5px 7px;
  text-align: left;
  vertical-align: top;
}
th { background: #eee; font-weight: 700; }
ul, ol { margin: 6px 0 10px 0; padding-left: 24px; }
li { margin: 3px 0; }
blockquote {
  border-left: 3px solid #aaa;
  background: #fafafa;
  margin: 10px 0;
  padding: 6px 12px;
  color: #333;
}
hr { border: none; border-top: 1px solid #ccc; margin: 18px 0; }
nav.toc {
  page-break-after: always;
  font-size: 10pt;
}
nav.toc h2 { border-bottom: 2px solid #222; padding-bottom: 6px; }
nav.toc ol { list-style: decimal; }
nav.toc li { margin: 2px 0; }
nav.toc a { color: #111; text-decoration: none; }
a { color: #111; }
@media screen {
  body { background: #fff; padding: 24px; max-width: 900px; }
  h1.part:first-of-type { page-break-before: auto; }
}
"""


def main():
    with io.open(SRC, encoding='utf-8') as f:
        md = f.read()
    content = convert(md)
    doc = ('<!DOCTYPE html>\n<html lang="zh-CN">\n<head>\n'
           '<meta charset="utf-8"/>\n'
           '<title>毫米波雷达跟踪算法学习手册</title>\n'
           '<style>' + CSS + '</style>\n</head>\n<body>\n' +
           content + '\n</body>\n</html>\n')
    with io.open(DST, 'w', encoding='utf-8', newline='\n') as f:
        f.write(doc)
    print('written:', DST)
    print('size:', len(doc), 'chars')


if __name__ == '__main__':
    main()
