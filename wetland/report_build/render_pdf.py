#!/usr/bin/env python3
"""Render a Markdown report (relative image paths) to PDF with headless Chrome. Usage: render_pdf.py IN.md OUT.pdf"""
import os, subprocess, sys, markdown
src, out = map(os.path.abspath, sys.argv[1:3])
body = markdown.markdown(open(src).read(), extensions=["tables", "sane_lists"])
title = open(src).readline().lstrip("# ").strip()
css = """
@page { size: Letter; margin: 16mm 15mm; }
body { font-family: Helvetica, Arial, sans-serif; font-size: 10pt; line-height: 1.4; color: #1a202c; }
h1 { font-size: 20pt; margin: 0 0 6pt; } h2 { font-size: 13.5pt; margin: 16pt 0 6pt; border-bottom: 1px solid #cbd5e0; padding-bottom: 2pt; }
table { border-collapse: collapse; width: 100%; margin: 6pt 0 8pt; font-size: 8.8pt; page-break-inside: avoid; }
th, td { border: 1px solid #cbd5e0; padding: 3pt 5pt; text-align: left; vertical-align: top; } th { background: #edf2f7; }
img { max-width: 100%; display: block; margin: 6pt auto 2pt; page-break-inside: avoid; }
p em:only-child { display: block; text-align: center; font-size: 8.5pt; color: #4a5568; }
code { font-size: 8.8pt; background: #f7fafc; } li { margin: 2pt 0; }
"""
html = f"<!doctype html><html><head><meta charset='utf-8'><title>{title}</title><style>{css}</style></head><body>{body}</body></html>"
tmp = os.path.join(os.path.dirname(src), ".render_tmp.html"); open(tmp, "w").write(html)
subprocess.run(["google-chrome", "--headless=new", "--no-sandbox", "--disable-gpu", "--no-pdf-header-footer",
                f"--print-to-pdf={out}", "file://" + tmp], check=True, capture_output=True)
os.remove(tmp); print(out)
