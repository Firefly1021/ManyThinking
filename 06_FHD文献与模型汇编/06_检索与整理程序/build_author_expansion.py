import json,re,pathlib,hashlib,datetime,zipfile
BASE=pathlib.Path(__file__).parent
ROOT=BASE.parent/'03_作者与研究方向'
# Each note is a research-screening assessment, not a reconstruction of unread equations.
rows=[]
def add(key,doi,group,seed,overlap,topic,assessment,limit,url='',status='confirmed'):
    m=json.loads((ROOT/(doi.replace('/','_')+'.json')).read_text(encoding='utf-8'))
    authors=[a.get('given','')+' '+a.get('family','') for a in m.get('author',[])]
    year=(m.get('published-print') or m.get('published-online') or m['published'])['date-parts'][0][0]
    rows.append(dict(key=key,doi=doi,title=m['title'][0],authors=authors,year=year,journal=m.get('container-title',[''])[0],volume=m.get('volume',''),issue=m.get('issue',''),pages=m.get('page') or m.get('article-number',''),online=m.get('published-online',{}).get('date-parts'),group=group,seed=seed,overlap=overlap,topic=topic,assessment=assessment,limit=limit,url=url or 'https://doi.org/'+doi,status=status,metadata_source='https://api.crossref.org/works/'+doi,abstract_from_crossref=bool(m.get('abstract'))))
add('E01','10.4208/nmtma.OA-2022-0163','单相 FHD：Shliomis、平行磁化与待核分支','R16','Yongke Wu; Xiaoping Xie','磁化平行于磁场的约化模型；Maxwell–Navier–Stokes 混合有限元。','可补充一种独立的磁化闭合：先明确平行磁化假设，再比较它与包含磁化输运、松弛和旋转项的动力学模型。论文引入辅助未知量以分成可分别求解的子系统，并在相应假设下分析离散可解性和最优阶误差。','已核对出版社摘要及元数据。平行假设不自动等价于所有准平衡极限，需全文核对具体本构关系。','https://www.global-sci.com/nmtma/article/view/14442')
add('E02','10.1016/j.cnsns.2023.107330','单相 FHD：Shliomis、平行磁化与待核分支','R16','Yongke Wu; Xiaoping Xie','Shliomis 模型的能量稳定混合有限元。','与本地同作者的 Rosensweig 混合有限元论文形成直接对照。出版社引言明确针对 Shliomis 系统，通过等价重写与适当空间选择继承能量结构，适合比较磁化及磁静力学未知量的离散配对。','已核对出版社摘要/引言节选；离散唯一性、误差估计和正则性条件须以全文定理为准。参考文献采用正式期刊题名。')
add('E03','10.4208/jcm.2402-m2023-0181','单相 FHD：Shliomis、平行磁化与待核分支','R03','Xiaojing Dong; Huayi Huang; Yunqing Huang','正则化 Shliomis；一阶半隐式无条件能量稳定格式。','模型由不可压 Navier–Stokes、磁化演化和磁静力学组成。可补入正则化项对先验估计和时间离散的作用，并与该组 Rosensweig 工作比较。摘要明确给出时间半离散的严格误差分析。','当前证据为出版社摘要。不能据此将时间半离散误差结论推广为任意全离散空间格式的误差定理。','https://www.global-sci.com/JCM/article/view/12653')
add('E04','10.1007/s10444-025-10249-5','单相 FHD：Shliomis、平行磁化与待核分支','R10; R14; R15; R17','Guo-Dong Zhang; Xiaoming He; Xiaofeng Yang','Shliomis 的两类线性能量稳定有限元算法。','出版社摘要区分连续/间断混合处理与解耦连续有限元方案，并以预测校正和稳定化处理耦合项。可用来扩充单相 Shliomis 的弱形式与求解方式比较，避免只依赖两相论文反推单相模型。','已核对 Springer 论文页；两个算法的实际未知量、全局磁耦合和能量定义须逐式阅读全文。','https://link.springer.com/article/10.1007/s10444-025-10249-5')
add('E05','10.1002/zamm.202400025','单相 FHD：Shliomis、平行磁化与待核分支','R06','Aytura Keram; Pengzhan Huang','单相 FHD；二阶后向差分、外推线性化和解耦。','可补充固定时间步下二阶时间离散的对照。出版社登记摘要声称全离散方案无条件稳定，方法使用 BDF2 与非线性外推，产生依次求解的线性方程。','当前摘要未充分给出所用磁化正则化及全部边界条件；暂列单相 FHD，模型分支待全文复核，不能由题名直接判为完整 Rosensweig。')
add('E06','10.1007/s10473-026-0223-1','单相 FHD：Shliomis、平行磁化与待核分支','R06','Aytura Keram; Pengzhan Huang; Yinnian He','单相 FHD；可变时间步的线性解耦格式。','可补充非均匀时间网格的处理。出版社摘要介绍可变步长后向 Euler、显式非线性项和稳定性分析，应与二阶固定步长工作区分。','正式卷期为 2026 年，首次在线为 2025-12-22。标题和已读摘要不足以支持任意步长下的无条件能量稳定结论；条件及模型分支待全文核验。','https://link.springer.com/article/10.1007/s10473-026-0223-1')
add('E07','10.1007/s42967-023-00347-w','单相 FHD：Shliomis、平行磁化与待核分支','R12; R13','Shipeng Mao','简化不可压 FHD/Shliomis；有限元误差分析。','此条由本地 MHD 论文作者 Shipeng Mao 直接扩展得到，说明检索并非只使用原有 FHD 核心作者。研究一阶半隐式有限元的可解性、稳定性及误差，可作为模型简化与数值分析对象是否一致的检查样本。','已核对官方期刊摘要；采用简化模型，不能替代自洽磁场下完整 Rosensweig 的分析。2024-05-06 首次在线，2025 年归卷。','https://www.camc.shu.edu.cn/EN/10.1007/s42967-023-00347-w')
add('E08','10.1007/s11425-024-2393-y','含微旋转的 Rosensweig 模型','R03','Xiaojing Dong; Huayi Huang; Yunqing Huang','Rosensweig；线性能量稳定且收敛的有限元。','可与本地 2026 年同组二阶 Rosensweig 论文并列，构成模型和时间离散层次的前后关系。出版社摘要报告半隐式能量稳定构造以及利用紧性工具证明无条件收敛。','已核对 Springer 摘要与书目信息；收敛的函数空间、正则化、维数及解的唯一性范围需查全文，不将摘要表述提升为完整模型强解的普遍定理。','https://link.springer.com/article/10.1007/s11425-024-2393-y')
add('E09','10.1016/j.cnsns.2025.109271','含微旋转的 Rosensweig 模型','R06','Aytura Keram; Pengzhan Huang; Yinnian He','正则化 Rosensweig；可变步长格式的稳定与收敛。','补充微旋转、磁化和流体共同演化时的可变步长处理。可重点比较磁化扩散及其边界条件，以及辅助变量如何参与能量抵消。','已核对出版社摘要及模型节选。卷期为 2026 年，DOI 中的 2025 不是卷期年份；收敛假设不能从标题省略。')
add('E10','10.1016/j.jcp.2025.114561','两相多孔介质与 Darcy–磁化耦合','R03; R10; R14; R15; R17','Guo-Dong Zhang; Yunqing Huang; Xiaoming He; Xiaofeng Yang','Cahn–Hilliard–Darcy–磁化–磁静力学。','这是扩充模型大类的优先文献：动量层由自由流体演化转为多孔介质 Darcy 耦合。机构库摘要报告热力学一致模型及二阶、线性、完全解耦的 SAV–ZEC 方案，可新增多孔介质章节。','已核对作者机构库摘要和 Crossref。二阶、解耦、唯一可解及能量稳定均为论文报告的结论，尚未逐式审计全部求解块。','https://scholarsmine.mst.edu/math_stat_facwork/1733/')
add('E11','10.1016/j.cma.2025.118018','两相磁化动力学与准平衡极限','R06','Aytura Keram; Pengzhan Huang; Yinnian He','两相 FHD；可变时间步、一阶后向 Euler 与辅助变量。','可在现有 Cahn–Hilliard–Shliomis 章节补入非均匀时间网格样本。出版社摘要报告两个标量辅助变量、显式处理耦合非线性，以及不施加时间步限制的稳定性。','已核对出版社摘要与书目，不能把一阶可变步长稳定性等同于二阶可变 BDF2 的相同步长范围。')
add('E12','10.1137/25M1772769','两相磁化动力学与准平衡极限','R08','Franziska Weber','两相扩散界面 FHD；全局弱解和磁化准平衡极限。','模型耦合 Navier–Stokes、磁化、磁静力学与 Cahn–Hilliard，另一相可磁性也可非磁性。论文构造零松弛时间极限仍有意义的能量关系，证明全局弱解存在并严格证明趋于准平衡系统。此条能补强模型层的数学依据。','SIAM 已于 2026-09-10 在线发表；卷期日期为 2026-10-31，在线日期已在本次截止日前。尚未逐条核验弱解定理的全部假设。','https://epubs.siam.org/doi/abs/10.1137/25M1772769')
add('E13','10.1016/j.compfluid.2023.105821','磁静力闭合的两相界面模型','R36; R37','Qiang He; Weifeng Huang; Yang Hu; Decai Li','浸入界面磁势求解与相场 LBM 混合模型。','磁标势的尖锐界面跳跃与流体相场在同一算法中结合，磁应力跳跃以界面力处理。适合与本地尖锐界面论文的界面条件并列核查，特别是磁牵引如何进入应力平衡。','已核对出版社摘要及 Crossref。它采用混合界面处理，不能简单归为全部未知量均为尖锐界面的完整 sharp-interface 模型。')
add('E14','10.1016/j.matcom.2025.04.034','磁静力闭合的两相界面模型','R36; R37','Yang Hu; Qiang He; Decai Li','轴对称两相相场 LBM；保守 Allen–Cahn。','以轴对称框架联立界面、流场和磁标势，并加入相应几何源项，可补入柱坐标/轴对称模型。出版社摘要包含 Chapman–Enskog 一致性推导及数值验证。','已核对出版社摘要。文中测试的密度和黏度比范围属于算例证据，不能当作对所有参数的稳定性定理。')
add('E15','10.1063/5.0256574','磁静力闭合的两相界面模型','R36; R37','Yang Hu; Qiang He; Decai Li','保守 Allen–Cahn、速度型流动方程与带伪时间磁势；AMR。','这篇能将同一相场模型的空间实现扩展至块结构自适应网格。磁势伪时间求解与界面演化必须区分物理时间；适合检查计算磁场的方式是否改变所用连续模型。','已核对出版社通过 Crossref 登记的完整摘要和元数据。自适应效率及不稳定性抑制属于数值实验结果；未宣称一般能量稳定定理。第一作者按 Crossref 登记为 Zhenchao Guo，二级索引存在异名。')
add('E16','10.1063/5.0302541','磁静力闭合的两相界面模型','R37','Xiaodong Niu','将磁贡献写入总自由能的相场–简化 LBM。','可补充磁场通过自由能进入界面动力学的构造，与直接加入磁体力的处理作来源清楚的比较。摘要报告液滴变形、合并及实验对比；该条对能量一致的连续模型汇编比单纯算例扩展更有价值。','证据为出版社登记到 Crossref 的完整摘要；自由能耦合不自动等于已经证明离散能量衰减，完整本构和变分导数须阅读全文。')
add('E17','10.1016/j.amc.2020.125769','磁静力闭合的两相界面模型','R37','Xiaodong Niu; Decai Li','Navier–Stokes–Cahn–Hilliard 与自校正磁势；液滴合并。','补入磁偶极体力转写为磁表面力、Cahn–Hilliard 质量修正以及磁静力学自校正求解这一支模型。适合与本地 2018 年相场 LBM 比较界面磁力和质量守恒处理。','正式卷期为 2021 年，虽 DOI 含 2020，仍按卷期年份纳入。已核对出版社摘要，未把质量修正的数值效果泛化成任意网格上的严格守恒结论。')
add('E18','10.1016/j.apm.2022.12.025','磁静力闭合的两相界面模型','R37','Xiaodong Niu; Decai Li','磁场耦合分步 LBM；复杂界面和大密度比。','可补充磁势自校正与预测校正流动求解的连接方式。出版社摘要报告宏观方程的二阶一致性，以及 Rosensweig 尖峰和液滴撞壁等算例。','2023 年归卷；不能因 DOI 含 2022 另列一篇。二阶 Chapman–Enskog 一致性与网格误差定理、无条件能量稳定性分别是不同结论。')
add('E19','10.1016/j.amc.2022.127503','界面失稳、薄层与约化模型','R37','Xiaodong Niu; Decai Li','相场简化 LBM、自校正磁场和尖峰结构。','为不另外求解磁化演化方程的磁静力闭合分支补充样本。研究永磁体和不同外场下的尖峰、磁通分布及能量估计，可与保留独立磁化未知量的模型明确区分。','已核对出版社摘要及元数据；尖峰算例中的 Rosensweig instability 是现象名称，不能据此认定使用了含微旋转的 Rosensweig PDE。')
# Scope: coupled single-/two-phase FHD models, numerical methods and analysis.
for r in rows:
    r['model_branch']=r['group']
    r['group']='单相 FHD' if int(r['key'][1:])<=9 else '两相 FHD'
    if r['key']=='E10':
        r['assessment']=r['assessment'].replace('这是扩充模型大类的优先文献：','这是两相 FHD 的多孔介质分支：').replace('可新增多孔介质章节。','归入两相 FHD，注明 Darcy 耦合分支。')
    if r['key']=='E19':
        r['model_branch']='两相 FHD：磁静力闭合的相场数值方法'
manifest=json.loads((BASE.parent/'05_原始文献与提取记录/source-manifest.json').read_text(encoding='utf-8'))
bykey={m['key']:m for m in manifest}
groups=list(dict.fromkeys(r['group'] for r in rows))
assert len([r for r in rows if r['status']=='confirmed'])==19
assert len(set(r['doi'].lower() for r in rows))==19
for r in rows:
    r['seed_files']=[{'key':k,'path':bykey[k]['path'],'title':bykey[k]['title']} for k in r['seed'].split('; ')]
    assert all(not bykey[k]['excluded_book'] for k in r['seed'].split('; '))
def normal(s):return re.sub('[^a-z0-9]','',s.lower())
dupes=[(r['key'],m['key']) for r in rows for m in manifest if normal(r['title'])==normal(m['title'])]
assert not dupes,dupes
(ROOT/'papers.json').write_text(json.dumps(rows,ensure_ascii=False,indent=2),encoding='utf-8')

intro='''# FHD 作者关联扩展检索：2021–2026

检索截止：2026 年 10 月 28 日。种子目录：`D:\\CelianFile\\CelianFile\\Article\\FHD`。

本次以种子目录中非专著论文的作者为入口，筛选其他与 FHD 连续模型、磁化动力学、两相界面、磁静力闭合及相关数值分析直接相关的研究。主清单共 **19 篇新增期刊论文：单相 FHD 9 篇、两相 FHD 10 篇**，仅纳入截至检索日已核实正式发表的期刊论文。预印本、仅接收稿及正式发表状态未核实的条目均不纳入清单或参考文献。本次只整理单相和两相 FHD 耦合模型、数值方法及相应数学分析。仅侧重薄层图样、线性色散关系或特定破裂机理的文献不纳入。

## 范围、方法和证据边界

- 对原目录 44 个 PDF 的既有清单逐项复核；4 个专著文件不作为作者来源。检索也使用 MHD 等背景期刊论文作者，新增 E07 即由此得到。报告、讲义、笔记等不自动作为期刊论文作者来源。
- 采用作者姓名与 ferrofluid、ferrohydrodynamics、Shliomis、Rosensweig、two-phase、phase-field、magnetization、porous media 等组合检索，再用题名、DOI、作者机构库、出版社和 Crossref 核对。只检索到姓名相似、仅在参考文献出现作者或只有主题相近，均不足以纳入。
- 主清单每篇均与原目录期刊论文至少一位作者直接重合；不以新论文的合作者继续无限扩张。尤其区分 UMass Dartmouth 数学家 Cheng Wang 与同名工程研究者。
- 年份以正式卷期为主，同时记录能核实的首次在线日期。2026 年尚未到来的卷期，只有已经核实在线发表才进入已确认主清单。例如 E12 已于 9 月 10 日由期刊正式在线发表，因此纳入。仅有未来卷期信息而无法核实正式在线发表的条目排除。
- 这是作者关联的主题检索，不是 Scopus/Web of Science 全库的穷尽式系统综述。没有核到新条目的作者不等于没有相关成果；2022 年未形成独立正式卷期条目，不用超出范围的论文补齐年份。
- **已核验书目和摘要层相关性；并非全部新增论文均已获取和通读全文。**后面的模型归类属于筛选判断，完整方程、边界条件、能量定义、参数范围和定理假设仍应逐篇查全文。摘要中的 proof、formal derivation 和 numerical evidence 分别记录，不能互换。
- 元数据优先采用出版社记录及其提交的 Crossref 数据；原始 JSON 保存在同目录。部分出版页面读取失败，只意味着该工具路线未获取全文。

## 对模型汇编的直接扩充价值

1. **两相 FHD 的多孔介质分支：E10。**补入 CH–Darcy–磁化–磁静力学耦合，置于两相 FHD 内部，与 Navier–Stokes 分支区分。
2. **能量闭合和极限依据优先：E12。**补入两相全局弱解以及磁化松弛趋于准平衡的严格结果。
3. **磁牵引与自由能比较优先：E13、E16。**分别研究磁势界面跳跃/磁界面力，以及磁贡献嵌入总自由能的相场处理。
4. **磁化闭合对照优先：E01–E04、E08–E09。**对比平行磁化、Shliomis 与含微旋转的 Rosensweig；同模型的新算法一般放在同章，不因此另设模型大类。
5. **两相 FHD 的轴对称和磁静力闭合：E14、E19。**保留直接建立或求解流场、界面和磁场耦合系统的数值模型，不另设失稳现象或薄层约化模型章节。

## 全部新增正式期刊论文
'''
md=[intro]
for group in groups:
    md.append('\n### '+group+'\n')
    for r in [x for x in rows if x['group']==group]:
        md += [f"\n#### {r['key']} · {r['title']}\n",f"{'; '.join(r['authors'])}. *{r['journal']}* **{r['volume']}**"+(f"({r['issue']})" if r['issue'] else '')+f", {r['pages']} ({r['year']}). [DOI / 原始入口]({r['url']})。\n",f"- 作者关联：{r['overlap']}；种子：{r['seed']}。\n",f"- 模型分支：{r['model_branch']}。\n",f"- 模型/方法：{r['topic']}\n",f"- 对综述的价值：{r['assessment']}\n",f"- 证据及限制：{r['limit']}\n"]
md.append('\n## 去重和版本说明\n\n本地 R02、R03、R06、R10、R14–R17、R19、R36 等原有论文未作为新增条目重复列入。参考文献统一引用正式期刊版本，不另列预印本。DOI 年份早于卷期年份，不视为另一篇论文。已对 19 条题名与本地 44 条题名作规范化精确比较，无重复；主要种子论文另由人工核对题名/DOI关系。\n\n## 种子证据索引\n')
used=list(dict.fromkeys(k for r in rows for k in r['seed'].split('; ')))
for k in used:md.append(f"\n- {k}：[本地原文](<{pathlib.Path(bykey[k]['path']).as_posix()}>)；{bykey[k]['title']}。\n")
(ROOT/'FHD作者扩展检索_2021-2026.md').write_text(''.join(md),encoding='utf-8')

def esc(s):
    return ''.join({'&':r'\&','%':r'\%','_':r'\_','#':r'\#','$':r'\$','{':r'\{','}':r'\}'}.get(c,c) for c in s).replace('–','--').replace('—','---')
bibs=[]
for r in rows:
    fields={'author':' and '.join(r['authors']),'title':'{'+r['title']+'}','journal':r['journal'],'year':str(r['year']),'volume':r['volume'],'number':r['issue'],'pages':r['pages'].replace('-','--'),'doi':r['doi'],'url':r['url']}
    if r['status']!='confirmed':fields['note']=r['limit']
    bibs.append('@article{'+r['key']+',\n'+',\n'.join('  '+k+' = {'+esc(v)+'}' for k,v in fields.items() if v)+'\n}\n')
(ROOT/'references.bib').write_text('\n'.join(bibs),encoding='utf-8')
tex=r'''% !TEX program = xelatex
\documentclass[UTF8,11pt,oneside,openany,fontset=windows]{ctexbook}
\usepackage[a4paper,margin=25mm]{geometry}
\usepackage{booktabs,longtable,array,xcolor}
\usepackage[numbers,sort&compress]{natbib}
\usepackage[unicode,colorlinks=true,urlcolor=blue!60!black,linkcolor=blue!50!black,citecolor=green!40!black]{hyperref}
\usepackage{bookmark}
\setlength{\emergencystretch}{3em}
\setcounter{tocdepth}{1}
\title{FHD 模型文献扩展检索\\[5mm]\large 基于本地期刊作者的 2021--2026 年关联检索}
\author{模型汇编补充文献报告}
\date{检索截止：2026 年 10 月 28 日}
\begin{document}
\frontmatter
\hypersetup{pageanchor=false}
\maketitle
\clearpage
\hypersetup{pageanchor=true}
\tableofcontents
\mainmatter
\chapter*{检索范围与阅读说明}
\addcontentsline{toc}{chapter}{检索范围与阅读说明}
本次从指定 FHD 文件夹中的非专著论文作者出发，核对得到 19 篇新增期刊论文，其中单相 FHD 9 篇、两相 FHD 10 篇，全部为截至检索日已核实正式发表的期刊论文。预印本、仅接收稿及正式发表状态未核实的条目均排除。每篇均记录与原目录论文直接重合的作者，不把新合作者的全部文章扩展进来。本报告正文仅设置单相 FHD、两相 FHD 两章，范围限于耦合模型、数值方法及其数学分析。仅侧重薄层图样、线性失稳或特定破裂机理的文章不纳入。

年份以正式卷期为主，并区分首次在线时间。对于尚未到来的 2026 年卷期，须已经核实在线发表才计入主清单。参考文献仅引用正式期刊版本。原目录 44 个 PDF 中的 4 个专著文件不作为作者来源；MHD 等背景期刊论文也可作为作者入口，E07 即由此得到。

本报告的书目信息与相关性经出版社、作者机构库或出版社登记的 Crossref 数据核对，尚未通读全部新增全文。模型类别是阅读分组，不能把摘要转换为未经核对的完整 PDE，也不能把实验稳定性、形式一致性和严格能量定理相互替代。检索属于作者关联主题检索，不宣称穷尽全部成果。完整作者、卷期、DOI 统一列于文末参考文献。

两相 FHD 中优先阅读 E10（多孔介质分支）；能量闭合及极限优先 E12；磁界面力和自由能耦合优先 E13、E16；平行磁化、Shliomis 与 Rosensweig 对照优先 E01--E04、E08--E09。
'''
for group in groups:
    tex+='\n\\chapter{'+esc(group)+'}\n'
    for r in [x for x in rows if x['group']==group]:
        tex+='\n\\section{'+esc(r['key']+'：'+r['topic'])+'}\n'
        tex+='\\textbf{论文：}'+esc(r['title'])+r'\cite{'+r['key']+'}。\n\n'
        tex+='\\textbf{模型分支：}'+esc(r['model_branch'])+'。\n\n'
        tex+='\\textbf{作者关联：}'+esc(r['overlap']+'；本地种子 '+r['seed'])+'。\n\n'
        tex+='\\textbf{对模型汇编的价值：}'+esc(r['assessment'])+'\n\n'
        tex+='\\textbf{证据与限制：}'+esc(r['limit'])+'\n\n'
        tex+='\\textbf{核对入口：}\\url{'+r['url']+'}。\n'
tex+='\n\\appendix\n\\chapter{去重与本地种子索引}\n'
tex+='原目录已有论文不重复纳入新增清单。参考文献仅收录正式期刊版本。DOI 含 2020、2022、2024 或 2025 不代表卷期也必须在该年。19 篇正式期刊论文互不重复，规范化题名与本地 44 个 PDF 条目未发现精确重复。\n\n'
for k in used:tex+='\\noindent\\textbf{'+k+'}：'+esc(bykey[k]['title'])+'。\\par\\smallskip\n'
tex+='\n\\backmatter\n\\bibliographystyle{unsrtnat}\n\\bibliography{references}\n\\end{document}\n'
(ROOT/'main.tex').write_text(tex,encoding='utf-8')
(ROOT/'README.md').write_text('本目录为新增文献检索报告，不替换原模型汇编。\n\n- main.tex：按模型类别分章，每篇经 cite 引用到文末。\n- references.bib：19 篇已核实正式发表的期刊论文：单相 9 篇、两相 10 篇。\n- papers.json：作者重合、种子原文、证据范围、DOI 等机器可读清单。\n- 10.*.json：Crossref 原始元数据。\n- FHD作者扩展检索_2021-2026.md：完整可检索阅读版。\n\n编译：latexmk -xelatex -interaction=nonstopmode -halt-on-error -outdir=build main.tex\n\n所有原始 PDF 保持原位。未声称已下载全部新论文全文。\n',encoding='utf-8')
print(json.dumps({'entries':len(rows),'confirmed':19,'date_pending':0,'preprints':0,'groups':len(groups),'exact_local_title_duplicates':dupes},ensure_ascii=False))
