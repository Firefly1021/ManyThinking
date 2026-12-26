本目录为新增文献检索报告，不替换原模型汇编。

- main.tex：按模型类别分章，每篇经 cite 引用到文末。
- references.bib：19 篇已核实正式发表的期刊论文：单相 9 篇、两相 10 篇。
- papers.json：作者重合、种子原文、证据范围、DOI 等机器可读清单。
- 10.*.json：Crossref 原始元数据。
- FHD作者扩展检索_2021-2026.md：完整可检索阅读版。

编译：latexmk -xelatex -interaction=nonstopmode -halt-on-error -outdir=build main.tex

所有原始 PDF 保持原位。未声称已下载全部新论文全文。
