# FHD 模型 LaTeX 项目

正文以七个模型大类分章，每章按论文分别给出完整连续模型、材料闭合和原文给出的初边值条件。共 15 项期刊工作，正文通过 `\cite{...}` 引用，文末参考文献由 `references.bib` 生成。

- `main.tex`：主入口，中文 `ctexbook`，使用 XeLaTeX。
- `frontmatter.tex`：编排说明、文献范围和符号。
- `chapters/`：7 个模型章节。
- `appendices/source-notes.tex`：阅读版本、PDF 页序及转写边界。
- `references.bib`：15 条参考文献，可单独维护。
- `build/main.pdf`：编译后的阅读版（成功编译后生成）。

在本项目目录编译：

```text
latexmk -xelatex -interaction=nonstopmode -halt-on-error -file-line-error -outdir=build main.tex
```

参考文献使用 natbib 和 BibTeX，`latexmk` 自动调用 BibTeX 并完成交叉引用所需的重复编译。项目默认使用 Windows 中文字体；迁往非 Windows 环境时可将文档类中的 `fontset=windows` 改成当地可用的 ctex 字体方案，例如 `fontset=fandol`。

引用和方程的范围以源文献为准。三份本地副本为预印本，相关版本信息已写入附录和参考文献注释；未将其声称为已经与期刊终稿逐字比较。所有原始 PDF 均只读。
