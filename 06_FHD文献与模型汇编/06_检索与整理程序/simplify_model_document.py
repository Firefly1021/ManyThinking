from pathlib import Path
import re,json
ROOT=Path(__file__).parent.parent/'06_检索与整理程序/连续方程汇编生成资料'
_archive=ROOT.resolve().parents[2]/'90_历史档案/01_稿件版本/06_FHD文献与模型汇编/连续方程汇编'
_source=ROOT/'main.tex'
_pdf=ROOT/'build'/'main.pdf'
if not _source.exists(): _source=_archive/'FHD连续方程汇编_v1.tex'
if not _pdf.exists(): _pdf=_archive/'FHD连续方程汇编_v1.pdf'
def blocks(s):
 out=[];pos=0
 while (m:=re.search(r'\\begin\{(subequations|equation\*?|align\*?)\}',s[pos:])):
  a=pos+m.start();env=m.group(1);end='\\end{'+env+'}';b=s.index(end,a)+len(end)
  out.append(s[a:b]);pos=b
 return out
models={}
for filename in ['local-single.tex','new-single.tex','local-two.tex','new-two.tex']:
 for part in re.split(r'(?=\\section\{)',(ROOT/filename).read_text(encoding='utf-8')):
  m=re.search(r'\\cite\{([^}]+)\}',part)
  if m:models[m.group(1)]=(part,blocks(part))
def eq(key,*indices):return '\n'.join(models[key][1][i] for i in indices)+'\n'
def display(s):return '\\begin{gather}\n'+s+'\n\\end{gather}\n'
common=r'$\Omega\subset\R^d$ 为流体区域，$t\in(0,T)$ 为时间，$\nn$ 为外单位法向，$\D(\uu)=(\nabla\uu+\nabla\uu^{\mathsf T})/2$。'
flow=r'$\uu$ 为流速，$p$ 为压力，$\mm$ 为磁化，$\hh$ 为给定有效磁场。'
phase=r'$\Phi$ 为相场，$W$ 为化学势，$\Phi=1$ 为磁性相、$\Phi=0$ 为非磁性相；$\uu,p,\mm,\hh,\varphi,\ha$ 分别为流速、压力、磁化、有效磁场、磁势、给定外场。'
phase_params=r'$M$ 为迁移率，$\lambda$ 为毛细系数，$\epsilon$ 为界面尺度，$\tau$ 为磁化弛豫时间，$\beta$ 为磁化双叉积系数，$\mu$ 为磁耦合常数，$\nu(\Phi)$ 为黏度，$\chi(\Phi)$ 为磁化率，$F$ 为相场势，$f=F^{\prime}$。'
spin=r'$\uu$ 为流速，$p$ 为压力，$\vct w$ 为微旋转角速度，$\mm$ 为磁化，$\hh$ 为有效磁场，$\varphi$ 为磁势，$\ha$ 为给定外加场。'
bc_mag=r'\partial_n\varphi=(\ha-\mm)\cdot\nn,\qquad\int_\Omega\varphi\dd x=0,\qquad\Curl\ha=0,\quad\Div\ha=0.'
ic_spin=r'(\uu,\vct w,\mm)(x,0)=(\uu_0,\vct w_0,\mm_0)(x).'
ic_phase=r'(\Phi,\uu,\mm)(x,0)=(\Phi_0,\uu_0,\mm_0)(x).'
items=[]
def model(key,title,variables,equations,bc,ic,category,phase_type):
 text='\\subsection{'+title+'}\n\\cite{'+key+'}\n\n'
 text+='\\paragraph{方程组}\n'+equations+'\n'
 text+='\\paragraph{变量及参数}\n'+variables+' '+(common.replace(r'\Omega','D') if key=='E12' else common)+'\n\n'
 text+='\\paragraph{边界条件}\n'+bc+'\n'
 text+='\\paragraph{初值条件}\n'+ic+'\n'
 items.append(dict(key=key,title=title,category=category,phase=phase_type,text=text))

model('E02','磁化扩散与自洽磁场',
 r'$\uu,p,\mm,\vct H$ 分别为流速、压力、磁化和待求磁场；$\vct H_e$ 为给定磁源场。$\eta$ 为运动黏度，$\mu_0$ 为磁耦合常数，$\sigma>0$ 为磁化扩散系数，$\tau>0$ 为弛豫时间，$\chi_0$ 为磁化率，$\beta$ 为双叉积系数。',
 eq('E02',0),display(r'\uu=0,\quad(\Curl\mm)\times\nn=0,\quad\mm\cdot\nn=0,\quad\vct H\cdot\nn=0\quad\text{于 }\partial\Omega,\\\vct H_e\cdot\nn=0\quad\text{于 }\partial\Omega.'),
 display(r'(\uu,\mm)(x,0)=(\uu_0,\mm_0)(x).'),'Shliomis','single')
mao=eq('E07',0)
mao=mao[:mao.index(' &(\\uu,\\mm)|_{t=0}')]+ '\\end{align}\n\\end{subequations}\n'
model('E07','磁化扩散与给定磁场',flow+r'$\hh$ 为给定函数。$\mu$ 为运动黏度，$\mu_0$ 为磁耦合常数，$\sigma>0$ 为磁化扩散系数，$\mathcal T>0$ 为弛豫时间，$\kappa_0$ 为磁化率，$\beta=(6\mu\vartheta)^{-1}$，$\vartheta$ 为颗粒体积分数。',mao,
 display(r'\uu=0,\qquad(\Curl\mm)\times\nn=0,\qquad\mm\cdot\nn=0\quad\text{于 }\partial\Omega.'),display(r'(\uu,\mm)(x,0)=(\uu_0,\mm_0)(x).'),'Shliomis','single')
model('E01','定常平行磁化约化',r'$\uu,p,\vct H,\vct M,\vct B$ 分别为流速、压力、磁场、磁化、磁感应；$\vct H_e$ 为给定磁源场，$\vct f$ 为给定体力。$\rho$ 为密度，$\eta$ 为动力黏度，$\mu_0$ 为真空磁导率，$M_s$ 为饱和磁化强度，$\chi_0$ 为初始磁化率，$\gamma=3\chi_0/M_s$。$H=0$ 处的 Langevin 本构取连续极限。',eq('E01',0),eq('E01',1),'定常问题，无时间初值。','Shliomis','single')

model('zhang2021','Cahn--Hilliard 耦合：匹配密度与截断势',phase+phase_params+r'$\nu_w,\nu_f$ 为两相黏度，$\chi_0$ 为磁性相参考磁化率。',eq('zhang2021',0,1,2),display(r'\partial_n\Phi=\partial_nW=0,\qquad\uu=0\quad\text{于 }\partial\Omega,\\'+bc_mag),display(ic_phase),'Shliomis','two')
model('zhang2023','Cahn--Hilliard 耦合：匹配密度与四次势',phase+phase_params+r'$\nu_w,\nu_f$ 为两相黏度，$\chi_0$ 为磁性相参考磁化率。',eq('zhang2023',0,1),display(r'\partial_n\Phi=\partial_nW=0,\qquad\uu=0\quad\text{于 }\partial\Omega,\\'+bc_mag),display(ic_phase),'Shliomis','two')
model('keram2025','Cahn--Hilliard 耦合：相依赖磁化扩散',
 r'$\Phi\in[-1,1]$ 为相场，$\Phi=1$ 和 $\Phi=-1$ 分别表示磁性相和非磁性相；$w$ 为化学势，$\vct z=\mm\times\hh$。$\uu,p,\mm,\hh,\varphi,\ha$ 分别为流速、压力、磁化、有效场、磁势及给定外场。$M$ 为迁移率，$\epsilon$ 为界面尺度，$\lambda$ 为毛细系数，$\mu$ 为磁耦合常数，$\tau_0$ 为弛豫时间，$\beta$ 为双叉积系数。$\nu(\Phi),\sigma(\Phi),\chi(\Phi)$ 分别为给定黏度、磁化扩散系数和磁化率函数。',eq('keram2025',0,1),display(r'\partial_n\Phi=\partial_nw=0,\quad\uu=0,\quad\mm\cdot\nn=0,\quad(\Curl\mm)\times\nn=0\quad\text{于 }\partial\Omega,\\'+bc_mag),display(ic_phase),'Shliomis','two')
model('chen2025','Cahn--Hilliard 耦合：不同密度与平方根密度形式',phase+phase_params+r'$\rho(\Phi)$ 为密度，$s(\Phi)=\sqrt{\rho(\Phi)}$；$\rho_w,\rho_f$ 为两相密度，$\nu_w,\nu_f$ 为两相黏度，$\chi_0$ 为参考磁化率。',eq('chen2025',2,0,1),display(r'\partial_n\Phi=\partial_nW=0,\qquad\uu=0\quad\text{于 }\partial\Omega,\\'+bc_mag),display(ic_phase),'Shliomis','two')
model('zhang2024','非局部质量守恒 Allen--Cahn 耦合',phase+phase_params+r'$\overline W$ 为化学势的空间平均，$\nu_w,\nu_f$ 为两相黏度，$\chi_0$ 为参考磁化率。',eq('zhang2024',1,0,2),display(r'\partial_n\Phi=0,\qquad\uu=0\quad\text{于 }\partial\Omega,\\'+bc_mag),display(ic_phase),'Shliomis','two')

hu_bc=display(r'\uu=0\quad\text{于固壁};\qquad\text{周期方向采用周期边界},\\\nn_w\cdot\nabla\phi=-\frac4\xi\cos\theta_{\mathrm{eq}}\,\phi(1-\phi)\quad\text{于润湿壁面}.')
hu_bc+='均匀竖直场的矩形磁场域：\n'+display(r'\partial_y\psi=H_0\quad\text{于顶部和底部},\qquad\partial_x\psi=0\quad\text{于左右边界}.')
hu_bc+='磁性界面条件：\n'+display(r'H_{1,t}=H_{2,t},\qquad\mu_1H_{1,n}=\mu_2H_{2,n}.')
hu_bc+='给定永磁体磁化时的磁势边界：\n'+eq('hu2018',6)
model('hu2018','局部守恒 Allen--Cahn 与平衡磁化约化',
 r'$\phi\in[0,1]$ 为相场，$\uu,p,\psi$ 分别为流速、压力、磁势；$\vct H,\vct M,\vct B$ 分别为磁场、磁化、磁感应。$\rho,\eta,\mu$ 分别为密度、动力黏度和磁导率；$h,l$ 标记高、低密度相。$M_\phi$ 为迁移率，$\xi,\ell_I$ 为界面尺度，$\gamma$ 为表面张力，$\mu_\phi$ 为化学势，$\vct f_s,\vct f_m,\vct f_b$ 分别为毛细力、磁力和给定体力。$M_s,\chi_0$ 为饱和磁化强度和初始磁化率。$\nn_w$ 为壁面法向，$\theta_{\mathrm{eq}}$ 为接触角，$H_0$ 为给定外场参数。$\vct M_{\mathrm{all}}$ 在永磁体区取给定 $\vct M_p$，在流体区取 $\chi\vct H$，其余区域取零。',eq('hu2018',2,0,1,3,4),hu_bc,display(r'(\phi,\uu)(x,0)=(\phi_0,\uu_0)(x).')+r'$\phi_0$ 为给定初始相分布，$\uu_0$ 为给定无散初始速度；磁势由磁静力方程和磁边界确定。','Shliomis','two')
yuan_phase=eq('yuan2024',0).replace(r'\frac{\rho_1-\rho_2}{2}\phi',r'\frac{\rho_1-\rho_2}{2}\widehat\phi').replace(r'\frac{\eta_1-\eta_2}{2}\phi',r'\frac{\eta_1-\eta_2}{2}\widehat\phi').replace(r'\frac{\mu_1-\mu_2}{2}\phi',r'\frac{\mu_1-\mu_2}{2}\widehat\phi')
yuan_equations=yuan_phase+eq('yuan2024',1,2,4,5)+display(r'\Div\uu=0,\qquad\vct f_s=-\phi\nabla G,\qquad\widehat\phi=\max(-1,\min(1,\phi)).')
model('yuan2024','Cahn--Hilliard 与平衡磁化约化',
 r'$\phi\in[-1,1]$ 为相场，$G$ 为化学势，$\uu,p,\psi$ 分别为流速、压力、磁势。$\vct H,\vct M,\vct B$ 分别为磁场、磁化、磁感应。$\rho_i,\eta_i,\mu_i$ 为第 $i$ 相的密度、动力黏度、磁导率；$\widehat\phi$ 为截断相场。$M(\phi)$ 为迁移率，$U$ 为速度尺度，$c_0$ 为给定系数，$\epsilon$ 为界面厚度，$\gamma$ 为表面张力。$F(\phi)=4\phi(\phi^2-1)$，$\beta,\kappa$ 为相场系数；$M_s,\chi_0$ 为饱和磁化强度和初始磁化率。$\vct f_s,\vct f_m,\vct f_b$ 分别为毛细力、磁力、给定体力。$\theta_c$ 为接触角，$H_{n,\Gamma}$ 为给定磁势法向导数。',yuan_equations,eq('yuan2024',6),display(r'(\phi,\uu)(x,0)=(\phi_0,\uu_0)(x).')+r'$\phi_0$ 为给定初始相分布，$\uu_0$ 为给定无散初始速度；磁势由椭圆方程和磁边界确定。','Shliomis','two')
model('wang2026','尖锐界面磁化弛豫约化',
 r'$\Omega_1(t),\Omega_2(t)$ 为两相区域，$\Gamma(t)$ 为界面，$\vct X$ 为界面参数化，$\vct\nu$ 从 $\Omega_1$ 指向 $\Omega_2$，$[q]=q_1-q_2$。$\uu_i,p_i,\mm_i,\varphi_i,\hh_i$ 分别为第 $i$ 相的流速、压力、磁化、磁势、磁场。$\rho_i,\eta_i,\sigma_i$ 为该相密度、动力黏度、磁化率；$J$ 为磁化弛豫时间，$\mu$ 为磁耦合常数。$\vct\epsilon_i$ 为流体应力，$\gamma$ 为表面张力，$\kappa$ 为曲率，$\vct t$ 为外边界切向量，$\psi$ 为磁势测试函数。',eq('wang2026',1,5),eq('wang2026',3,4)+display(r'\int_\Omega\varphi\dd x=0,\qquad\Curl\ha=0,\quad\Div\ha=0.'),eq('wang2026',2),'Shliomis','two')
lw_vars=r'$\theta\in[-1,1]$ 为相场，$\theta=1$ 和 $\theta=-1$ 标记两相；$\psi$ 为化学势，$\varphi$ 为磁势。$\uu,p,\mm,\hh,\ha$ 分别为流速、压力、磁化、有效场、给定外场。$\nu(\theta),\chi(\theta)$ 为黏度和磁化率，$\nu_f,\nu_w,\chi_0$ 为参考材料参数。$\mu_0$ 为磁耦合常数，$\tau$ 为磁化弛豫时间，$\epsilon$ 为界面厚度，$\lambda$ 为毛细系数，$\kappa$ 为迁移率，$F$ 为截断双阱势。'
lw_bc=display(r'\uu=0,\quad\partial_n\theta=\partial_n\psi=0\quad\text{于 }\partial D,\\\hh=\nabla\varphi,\quad\partial_n\varphi=(\ha-\mm)\cdot\nn\quad\text{于 }\partial D,\\\int_D\varphi\dd x=0,\qquad\Curl\ha=0,\quad\Div\ha=0.')
model('E12','Cahn--Hilliard 耦合：含磁能项的化学势',lw_vars,eq('E12',1,2,3),lw_bc,display(r'(\uu,\mm,\theta)(x,0)=(\uu_0,\mm_0,\theta_0)(x).'),'Shliomis','two')
model('E12','含磁能化学势的准平衡约化',
 r'$\vct U,P,\vct M,\vct H,\Theta,\Psi$ 分别为流速、压力、磁化、磁场、相场、化学势；$\nu,\chi,F,\mu_0,\epsilon,\lambda,\kappa$ 与上一模型的材料函数及参数定义相同。',eq('E12',5),display(r'\vct U=0,\quad\partial_n\Theta=\partial_n\Psi=0\quad\text{于 }\partial D,\\(1+\chi(\Theta))\vct H\cdot\nn=\ha\cdot\nn\quad\text{于 }\partial D,\\\vct H=\nabla\varphi,\quad\int_D\varphi\dd x=0.'),display(r'(\vct U,\Theta)(x,0)=(\vct U_0,\Theta_0)(x),\qquad\vct M(x,0)=\chi(\Theta_0)\vct H(x,0).'),'Shliomis','two')

ros_params=r'$\nu$ 为运动黏度，$\nu_r$ 为旋转黏度，$c_1,c_2$ 为自旋扩散系数，$\mu_0$ 为磁耦合常数，$\kappa_0$ 为磁化率，$\mathcal T$ 为磁化弛豫时间，$j$ 为自旋惯性系数，$\sigma\ge0$ 为磁化扩散系数。'
ros_bc=display(r'\uu=0,\quad\vct w=0\quad\text{于 }\partial\Omega,\\'+bc_mag)
ros_bc+='当 $\\sigma>0$ 时，磁化边界可取\n'+eq('nochetto2016',4)+'或\n'+eq('nochetto2016',5)+'$\\gamma\\ge0$ 为边界磁化弛豫系数。当 $\\sigma=0$ 时不另设磁化边界条件。\n'
model('nochetto2016','单相：一般自旋惯性与磁化扩散',spin+ros_params,eq('nochetto2016',0),ros_bc,display(ic_spin),'Rosensweig','single')
model('nochetto2019','单相：无磁化扩散与归一自旋惯性',spin+r'$\nu,\nu_r$ 为运动黏度和旋转黏度，$c_1,c_2$ 为自旋扩散系数，$\mu_0$ 为磁耦合常数，$\tau$ 为弛豫时间，$\kappa_0$ 为磁化率；自旋惯性系数为 $1$。',eq('nochetto2019',0),display(r'\uu=0,\quad\vct w=0\quad\text{于 }\partial\Omega,\\'+bc_mag),display(ic_spin),'Rosensweig','single')
model('nochetto2019','单相：保留微旋转的准平衡约化',r'$\vct U,P,\vct W,\vct M,\vct H$ 分别为流速、压力、微旋转角速度、磁化、磁场；$\nu,\nu_r,c_1,c_2,\mu_0,\kappa_0$ 与上一模型定义相同。',eq('nochetto2019',2),display(r'\vct U=0,\quad\vct W=0,\quad\vct H\cdot\nn=(1+\kappa_0)^{-1}\ha\cdot\nn\quad\text{于 }\partial\Omega.'),display(r'(\vct U,\vct W)(x,0)=(\vct U_0,\vct W_0)(x),\qquad\vct M(x,0)=\kappa_0\vct H(x,0).'),'Rosensweig','single')
model('wuxie2025','单相：有量纲磁化扩散',r'$\uu,p,\ww,\mm,\vct H$ 分别为流速、压力、微旋转角速度、磁化、待求磁场，$\vct H_e$ 为给定磁源。$\rho$ 为密度，$\eta$ 为动力黏度，$\zeta$ 为旋转黏度，$\kappa$ 为单位质量自旋惯性，$\eta^{\prime},\lambda^{\prime}$ 为自旋黏性系数，$\mu_0$ 为真空磁导率，$\sigma>0$ 为磁化扩散系数，$\tau$ 为弛豫时间，$\chi_0$ 为磁化率。',eq('wuxie2025',0),display(r'\uu=0,\quad\ww=0,\quad\mm\cdot\nn=0,\quad(\Curl\mm)\times\nn=0,\quad\vct H\cdot\nn=0\quad\text{于 }\partial\Omega,\\\vct H_e\cdot\nn=0\quad\text{于 }\partial\Omega.'),display(r'(\uu,\ww,\mm)(x,0)=(\uu_0,\ww_0,\mm_0)(x).'),'Rosensweig','single')
model('zhang2025','单相：无磁化扩散与一般自旋惯性',spin+r'$\nu,\nu_r$ 为运动黏度和旋转黏度，$c_1,c_2$ 为自旋扩散系数，$\zeta$ 为自旋惯性系数，$\mu$ 为磁耦合常数，$\tau$ 为弛豫时间，$\chi_0$ 为磁化率。',eq('zhang2025',0),display(r'\uu=0,\quad\vct w=0\quad\text{于 }\partial\Omega,\\'+bc_mag),display(ic_spin),'Rosensweig','single')
model('dong2026','单相：双自旋扩散系数形式',spin+r'$\nu,\nu_r$ 为运动黏度和旋转黏度，$\eta_s,\eta$ 为自旋扩散系数，$\mu$ 为磁耦合常数，$\varsigma$ 为磁化弛豫时间，$\chi$ 为磁化率；自旋惯性系数为 $1$。',eq('dong2026',0)+display(r'-\Delta\varphi=\Div\mm,\qquad\Curl\ha=0,\quad\Div\ha=0.'),display(r'\uu=0,\quad\vct w=0\quad\text{于 }\partial\Omega,\\'+bc_mag),display(ic_spin),'Rosensweig','single')

header=_source.read_text(encoding='utf-8').split('\\begin{document}')[0]
header=re.sub(r'\\title\{.*?\n\\author',r'\\title{铁磁流体动力学连续模型}\n\\author',header,flags=re.S)
header=re.sub(r'\\author\{[^\n]*\}',r'\\author{}',header)
header=re.sub(r'\\date\{[^\n]*\}',r'\\date{}',header)
doc=header+r'\begin{document}'+'\n'+r'\frontmatter\hypersetup{pageanchor=false}\maketitle\clearpage\hypersetup{pageanchor=true}\tableofcontents\mainmatter'+'\n'
for category in ['Shliomis','Rosensweig']:
 doc+='\\chapter{'+category+(' 模型及其约化模型' if category=='Shliomis' else ' 模型')+'}\n'
 for phase_type,title in [('single','单相模型'),('two','两相模型')]:
  selected=[m for m in items if m['category']==category and m['phase']==phase_type]
  if selected:doc+='\\section{'+title+'}\n'+'\n'.join(m['text'] for m in selected)
doc+='\\backmatter\n\\bibliographystyle{unsrtnat}\n\\bibliography{references}\n\\end{document}\n'
(ROOT/'main.tex').write_text(doc,encoding='utf-8')
print(json.dumps({'model_forms':len(items),'references':len({m['key'] for m in items}),'chapters':['Shliomis','Rosensweig']},ensure_ascii=False))
