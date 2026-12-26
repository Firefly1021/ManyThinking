from pathlib import Path
import re,json,hashlib
BASE=Path(__file__).parent;OLD=BASE.parent/'02_数学模型与数值方法综述';NEW=BASE.parent/'06_检索与整理程序/连续方程汇编生成资料'
def read(name):return (OLD/'chapters'/name).read_text(encoding='utf-8')
def body(s):return s[s.index('\\section{'):]
def cut(s,start,end=None):
 a=s.index(start)
 return s[:a] if end is None else s[:a]+s[s.index(end,a):]
ros=body(read('02-rosensweig.tex'))
ros=ros.replace('\\subsection{该初边值问题的能量及准平衡极限}','\\subsection{同文研究的准平衡连续模型}')
a=ros.index('\\subsection{同文研究的准平衡连续模型}')
b=ros.index('其 $\\tau\\to0$ 极限系统完整写为',a)
ros=ros[:a]+ '\\subsection{同文研究的准平衡连续模型}\n'+ros[b:]
ros=cut(ros,'\\subsection{混合模型中实际出现的辅助未知量}','\\section{Zhang--He--Yang（2025）')
ros=cut(ros,'\\subsection{连续能量及算法重构的界限}','\\section{Dong--Huang--Huang--Yang（2026）')
ros=cut(ros,'\\subsection{文章用于离散的磁势动态重构}')
ros=ros.replace('BDF2 方法所用 Rosensweig 模型','无磁化扩散的 Rosensweig 模型')
ros=ros.replace('该文后续收敛分析另考虑','该文另考虑').replace('该分支的假设比完整退磁场模型更强，其结论不自动适用于所有完整磁场耦合情形。','该分支以给定外场代替磁化与磁场的自洽求解。')
ros=ros.replace('极限初值由选取的极限数据给定；讨论收敛速率时还需要与原系统初值相容。','极限初值由选取的相容数据给定。')
ros=ros.replace('与上一节相比，最重要的是 $\\sigma=0$ 和特定能量/弱解设置，而非另添新的物理项。','本节取 $\\sigma=0$。')
(NEW/'local-single.tex').write_text(ros,encoding='utf-8')

ch=body(read('03-ch-shliomis.tex'))
ch=ch.replace('\\subsection{初边值条件和能量控制}','\\subsection{初边值条件}')
ch=cut(ch,'$0\\le\\chi(\\Phi)\\le\\chi_0$ 时，文章使用','\\section{Zhang--He--Yang（2023）')
ch=cut(ch,'\\subsection{实际用于构造格式的磁势弱方程}','\\section{Keram--Huang--He（2025）')
ch=ch.replace('磁势弱式重构的 CH--Shliomis 模型','CH--Shliomis 连续模型')
ch=ch.replace('主要变化是为数值解耦构造磁势重构。这里仍单独列出其实际方程。','这里单独列出其实际采用的连续方程。')
start=ch.index('\\subsection{作者首先提出的变密度模型}')
materials=ch.index('原文采用',start)
final=ch.index('\\subsection{实际用于能量分析的平方根密度形式}',materials)
ch=ch[:start]+'\\subsection{材料函数}\n'+ch[materials:]
ch=ch.replace('\\subsection{实际用于能量分析的平方根密度形式}','\\subsection{论文实际采用的平方根密度连续系统}')
ch=ch.replace('两套式子在原文中使用同样数据：','上述系统的初边值条件为：')
ch=cut(ch,'\\subsection{独立的改写一致性说明}')
ch+='\n本节直接保留作者实际采用的平方根密度形式，不以另一套惯性项或自行补入的质量通量替换它。\n'
ac=body(read('04-ac-shliomis.tex')).replace('\\subsection{初边值、质量守恒与能量}','\\subsection{初边值条件与相场质量约束}')
ac=cut(ac,'其能量与耗散按文中定义为')
eq=body(read('05-equilibrium.tex'))
eq=eq.replace('文章在多相格子 Boltzmann 实现中对黏性相关松弛参数采用谐和处理；由其式（34）对应的关系可记成','黏度参数按原文式（34）对应关系为')
eq=eq.replace('相场梯度为零处的法向需在数值实现中处理。','相场梯度为零处的单位法向按原文的正则化约定解释。')
sharp=body(read('06-sharp-interface.tex'))
sharp=cut(sharp,'\\subsection{BGN 几何弱式及 ALE 表述}')
sharp+='\n原文界面应力采用 $\\vct\\epsilon=2\\eta\\D(\\uu)-p\\I$；这里保留该定义及界面条件，不自行向应力跳跃补加其他磁应力项。\n'
(NEW/'local-two.tex').write_text(ch+'\n'+ac+'\n'+eq+'\n'+sharp,encoding='utf-8')

preamble=(OLD/'main.tex').read_text(encoding='utf-8').split('\\begin{document}')[0]
preamble=re.sub(r'\\title\{.*?\n\\author',r'\\title{单相与两相 FHD 连续方程汇编\\\\[5mm]\\large 逐篇列出论文实际采用的连续模型}\n\\author',preamble,flags=re.S)
preamble=preamble.replace('FHD 文献模型汇编','FHD 连续方程汇编').replace('基于本地 FHD 期刊文献整理','基于已发表期刊论文的原文模型')
main=preamble+r'''
\begin{document}
\frontmatter
\hypersetup{pageanchor=false}
\maketitle
\clearpage
\hypersetup{pageanchor=true}
\input{scope}
\tableofcontents
\mainmatter
\chapter{单相 FHD}
\input{local-single}
\input{new-single}
\chapter{两相 FHD}
\input{local-two}
\input{new-two}
\appendix
\input{sources}
\backmatter
\bibliographystyle{unsrtnat}
\bibliography{references}
\end{document}
'''
(NEW/'main.tex').write_text(main,encoding='utf-8')
scope=r'''\chapter*{范围与符号}
\addcontentsline{toc}{chapter}{范围与符号}
本汇编逐篇列出论文实际求解或作为研究对象的连续方程组，仅设单相 FHD、两相 FHD 两章。每节保留未知量、控制方程、材料本构、磁场闭合、初边值和必要的模型假设。相同连续模型仍按论文分别列出，避免把不同系数、压力或边界约定拼接在一起。

正文不介绍数值格式、求解算法、误差分析、论文贡献和算例现象。文章研究何种物理现象不作为排除依据。离散辅助变量、压力投影和网格运动方程不列为物理连续模型；确属连续本构的相场全域约束则保留。

本版已写出 17 篇已正式发表期刊工作的连续模型，其中单相 8 篇、两相 9 篇。13 篇来自已核对的本地原文，4 篇为本次取得模型全文后的扩展。新增作者文献的检索年份限定为 2021--2026 年；原本地模型来源的年份分别标出。未取得模型正文的扩展条目不以摘要推写方程，也不计入本版的模型数量。未正式发表的文章不纳入。

每节中的原文页码和方程号对应实际阅读版本。部分已正式发表的工作采用作者公开全文核对，具体版本列于附录；不把它们当作额外的未发表论文计数。完整出处统一在文末参考文献中引用。

除各节另行定义外，$\D(\uu)=\tfrac12(\nabla\uu+\nabla\uu^{\mathsf T})$，
$\Dt q=\partial_tq+\uu\cdot\nabla q$，$\Div$ 和 $\Curl$ 分别表示散度和旋度。$\uu,p$ 为流速与压力，$\mm,\hh$ 为磁化与磁场，$\ww$ 为独立微旋转。相变量、化学势、磁势及材料参数的记号按每篇分别定义。压力是否吸收了毛细或磁梯度项，也按原文明确说明。
'''
(NEW/'scope.tex').write_text(scope,encoding='utf-8')
alltex='\n'.join((NEW/f).read_text(encoding='utf-8') for f in ['local-single.tex','new-single.tex','local-two.tex','new-two.tex'])
keys=set(re.findall(r'\\cite\{([^}]+)\}',alltex))
oldbib=(OLD/'references.bib').read_text(encoding='utf-8')+'\n'+(BASE.parent/'03_作者与研究方向'/'references.bib').read_text(encoding='utf-8')
entries=re.split(r'(?=@article\{)',oldbib)
bibs=[e.strip() for e in entries if (m:=re.match(r'@article\{([^,]+),',e)) and m.group(1) in keys]
assert len(bibs)==len(keys)==17
(NEW/'references.bib').write_text('\n\n'.join(bibs)+'\n',encoding='utf-8')
manifest=json.loads((BASE.parent/'05_原始文献与提取记录/source-manifest.json').read_text(encoding='utf-8'))
mapping=dict(R07='nochetto2016',R08='nochetto2019',R16='wuxie2025',R17='zhang2025',R03='dong2026',R10='zhang2021',R14='zhang2023',R06='keram2025',R19='chen2025',R15='zhang2024',R37='hu2018',R36='yuan2024',R02='wang2026')
sources=r'''\chapter{模型转写来源}
下列索引只记录实际用于核对方程的版本，不介绍论文的算法或研究贡献。
\section*{本地原文}
'''
for m in manifest:
 if m['key'] in mapping:sources+='\\noindent\\textbf{'+m['key']+'}（\\cite{'+mapping[m['key']]+'}）：'+m['relative_path'].replace('_',r'\_')+'，'+str(m['pages'])+' 页。\\par\\smallskip\n'
sources+=r'''
\section*{扩展文献的实际阅读版本}
\begin{itemize}
\item Wu--Xie 平行磁化论文\cite{E01}：作者公开全文 arXiv:2208.05118v1，第 2.2 节、式（1）--（16），对应正式期刊论文，参考文献引用 2023 年期刊版本。
\item Wu--Xie Shliomis 论文\cite{E02}：作者公开全文 arXiv:2206.03129，第 2.2 节、式（1）--（3）。公开全文题名使用 Energy-preserving，正式期刊题名为 Energy-stable；参考文献引用正式版本。尚未逐页对照付费期刊终稿，方程转写所据版本在此明示。
\item Mao--Sun\cite{E07}：作者 Shipeng Mao 于 2025 年 4 月 25 日公开上传的期刊全文，重点核对引言式（1）--（7）及第 2.1 节；实际目标为给定磁场的简化系统。
\item Lanthaler--Weber\cite{E12}：作者公开全文 arXiv:2507.03099，文稿日期 2025/07/08，第 1 节式（1.1）--（1.9）及第 4 节式（4.1）。论文已正式在线发表，参考文献引用期刊版本；本次未逐页对照付费期刊终稿。
\end{itemize}
新下载的全文及读取记录保存在文献库的原始文献与提取记录目录；未能取得模型正文的已发表候选另存独立待核清单，不混入本书连续方程。
'''
(NEW/'sources.tex').write_text(sources,encoding='utf-8')
# Recover all formerly screened journal metadata, regardless of article's application focus.
meta=BASE.parent/'03_作者与研究方向';published=[]
for p in meta.glob('10.*.json'):
 m=json.loads(p.read_text(encoding='utf-8'))
 if m['DOI'].lower()=='10.1016/j.cma.2026.119323':continue
 if m['DOI'].lower() in {'10.4208/nmtma.oa-2022-0163','10.1016/j.cnsns.2023.107330','10.1007/s42967-023-00347-w','10.1137/25m1772769'}:continue
 published.append({'title':m['title'][0],'doi':m['DOI'],'reason':'已核实正式发表；尚未取得足够模型正文，未将摘要转换为连续方程。'})
(NEW/'待取得模型正文.json').write_text(json.dumps(published,ensure_ascii=False,indent=2),encoding='utf-8')
(NEW/'README.md').write_text('本项目是连续方程汇编，不是文献内容综述。\n\n- 正文：单相 FHD 8 篇、两相 FHD 9 篇，合计 17 篇已发表期刊工作。\n- 每篇写出实际连续方程、本构及初边值，引用位于文末。\n- 不介绍数值格式、求解算法、论文贡献或算例现象。\n- 4 篇新增全文的实际版本在 sources.tex 中逐项标明。\n- 待取得模型正文.json 保留其余已发表候选，不因应用主题排除，也不伪造方程。\n- 原始论文 PDF 未修改。\n\n编译：latexmk -xelatex -interaction=nonstopmode -halt-on-error -outdir=build main.tex\n',encoding='utf-8')
print(json.dumps({'model_papers':len(keys),'single_phase':len(re.findall(r'\\section\{',(NEW/'local-single.tex').read_text(encoding='utf-8')+(NEW/'new-single.tex').read_text(encoding='utf-8'))),'two_phase':len(re.findall(r'\\section\{',(NEW/'local-two.tex').read_text(encoding='utf-8')+(NEW/'new-two.tex').read_text(encoding='utf-8'))),'pending_full_model_text':len(published)},ensure_ascii=False))
