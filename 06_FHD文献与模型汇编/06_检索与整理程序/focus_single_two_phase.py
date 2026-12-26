from pathlib import Path
base=Path(__file__).parent
p=base/'build_author_expansion.py'
s=p.read_text(encoding='utf-8')
start=s.index("add('E20'")
end=s.index('manifest=json.loads',start)
s=s[:start]+'''# Scope: coupled single-/two-phase FHD models, numerical methods and analysis.
for r in rows:
    r['model_branch']=r['group']
    r['group']='单相 FHD' if int(r['key'][1:])<=9 else '两相 FHD'
    if r['key']=='E10':
        r['assessment']=r['assessment'].replace('这是扩充模型大类的优先文献：','这是两相 FHD 的多孔介质分支：').replace('可新增多孔介质章节。','归入两相 FHD，注明 Darcy 耦合分支。')
    if r['key']=='E19':
        r['model_branch']='两相 FHD：磁静力闭合的相场数值方法'
''' +s[end:]
s=s.replace('==23','==19')
s=s.replace('**23 篇新增期刊论文**','**19 篇新增期刊论文：单相 FHD 9 篇、两相 FHD 10 篇**')
s=s.replace('现有 15 篇核心 FHD 样本与本次主清单合计为 38 篇待逐式建模的文献池；这不是已经完成 38 篇全文模型核对的声明。','本次只整理单相和两相 FHD 耦合模型、数值方法及相应数学分析。仅侧重薄层图样、线性色散关系或特定破裂机理的文献不纳入。')
s=s.replace('1. **新增模型大类优先：E10。**补入 CH–Darcy–磁化–磁静力学的多孔介质分支，区别于自由流体 Navier–Stokes 分支。','1. **两相 FHD 的多孔介质分支：E10。**补入 CH–Darcy–磁化–磁静力学耦合，置于两相 FHD 内部，与 Navier–Stokes 分支区分。')
s=s.replace('5. **几何和约化模型扩充：E14、E21–E22。**分别补入轴对称、薄层模态方程和线性色散关系；E20、E23 主要扩充物理构型，不预先认定为独立模型。','5. **两相 FHD 的轴对称和磁静力闭合：E14、E19。**保留直接建立或求解流场、界面和磁场耦合系统的数值模型，不另设失稳现象或薄层约化模型章节。')
s=s.replace('已对 23 条题名','已对 19 条题名')
s=s.replace('核对得到 23 篇新增期刊论文','核对得到 19 篇新增期刊论文，其中单相 FHD 9 篇、两相 FHD 10 篇')
s=s.replace('本地既有 15 篇核心 FHD 文献加上本次 23 篇，形成 38 篇待逐式整理的样本池；这不表示已经完成 38 篇全文模型核对。','本报告正文仅设置单相 FHD、两相 FHD 两章，范围限于耦合模型、数值方法及其数学分析。仅侧重薄层图样、线性失稳或特定破裂机理的文章不纳入。')
s=s.replace('扩充模型大类优先阅读 E10（多孔介质）；','两相 FHD 中优先阅读 E10（多孔介质分支）；')
s=s.replace('23 篇正式期刊论文','19 篇正式期刊论文')
s=s.replace('23 篇已核实正式发表的期刊论文。','19 篇已核实正式发表的期刊论文：单相 9 篇、两相 10 篇。')
s=s.replace("'confirmed':23","'confirmed':19")
# Keep branch labels inside the two large classes, not as extra chapters.
s=s.replace("f\"- 模型/方法：{r['topic']}\\n\"", "f\"- 模型分支：{r['model_branch']}。\\n\",f\"- 模型/方法：{r['topic']}\\n\"")
s=s.replace("tex+='\\\\textbf{作者关联：}'", "tex+='\\\\textbf{模型分支：}'+esc(r['model_branch'])+'。\\n\\n'\n        tex+='\\\\textbf{作者关联：}'")
p.write_text(s,encoding='utf-8')
q=base.parent/'03_作者与研究方向'/'verify_report.py'
t=q.read_text(encoding='utf-8').replace('==23','==19')
t=t.replace("'doi','group','overlap'","'doi','group','model_branch','overlap'")
t=t.replace("date_pending=0,preprint=0,", "single_phase=sum(r['group']=='单相 FHD' for r in papers),two_phase=sum(r['group']=='两相 FHD' for r in papers),date_pending=0,preprint=0,")
t=t.replace("p.name!='10.1016_j.cma.2026.119323.json'", "(not p.name.startswith('10.') or p.stem.replace('_','/',1).lower() in included_dois)")
q.write_text(t,encoding='utf-8')
