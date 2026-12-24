# -*- coding: utf-8 -*-
"""用 Edge 无头模式把打印 HTML 转成 A4 PDF。

用法：python build_pdf.py
前置：先运行 build_printable_html.py 生成 HTML。
只依赖 Python 标准库 + 系统自带的 Microsoft Edge。
"""

import os
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
HTML = HERE / '毫米波雷达跟踪算法学习手册.html'
PDF = HERE / '毫米波雷达跟踪算法学习手册.pdf'

EDGE_CANDIDATES = [
    r'C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe',
    r'C:\Program Files\Microsoft\Edge\Application\msedge.exe',
]


def find_edge():
    for p in EDGE_CANDIDATES:
        if os.path.isfile(p):
            return p
    raise RuntimeError('未找到 Microsoft Edge，无法生成 PDF')


def main():
    if not HTML.is_file():
        raise RuntimeError('HTML 不存在，请先运行 build_printable_html.py')

    edge = find_edge()
    url = HTML.as_uri()
    cmd = [
        edge,
        '--headless',
        '--disable-gpu',
        '--no-sandbox',
        '--no-pdf-header-footer',       # 去掉浏览器默认页眉页脚（URL/日期）
        '--virtual-time-budget=10000',  # 等待页面渲染完成
        '--print-to-pdf=' + str(PDF),
        url,
    ]
    print('调用 Edge 打印 PDF ...')
    subprocess.run(cmd, check=True, timeout=240,
                   stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if not PDF.is_file() or PDF.stat().st_size < 10000:
        raise RuntimeError('PDF 生成失败或文件过小')
    print('written: %s (%d bytes)' % (PDF, PDF.stat().st_size))


if __name__ == '__main__':
    main()
