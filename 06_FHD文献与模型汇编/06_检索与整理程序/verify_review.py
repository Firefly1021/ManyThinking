from pathlib import Path
import hashlib, json
from fractions import Fraction

class Poly:
    """Small exact sparse-polynomial helper; no external dependencies."""
    def __init__(self, value=0):
        self.terms = value if isinstance(value,dict) else ({():Fraction(value)} if value else {})
    def __add__(self, other):
        other=other if isinstance(other,Poly) else Poly(other)
        out=self.terms.copy()
        for k,v in other.terms.items(): out[k]=out.get(k,0)+v
        return Poly({k:v for k,v in out.items() if v})
    __radd__=__add__
    def __neg__(self): return Poly({k:-v for k,v in self.terms.items()})
    def __sub__(self,other): return self+-as_poly(other)
    def __rsub__(self,other): return as_poly(other)+-self
    def __mul__(self,other):
        other=as_poly(other); out={}
        for k,v in self.terms.items():
            for l,w in other.terms.items():
                term=tuple(sorted(k+l)); out[term]=out.get(term,0)+v*w
        return Poly({k:v for k,v in out.items() if v})
    __rmul__=__mul__
    def __pow__(self,n):
        out=Poly(1)
        for _ in range(n): out=out*self
        return out
    def zero(self): return not self.terms

def as_poly(v): return v if isinstance(v,Poly) else Poly(v)
def var(name): return Poly({(name,):Fraction(1)})
def vector(prefix): return [var(prefix+str(i)) for i in range(3)]
def cross(a,b): return [a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]]
def dot(a,b): return sum(x*y for x,y in zip(a,b))

base=Path(__file__).resolve().parent
items=json.loads((base.parent/'05_原始文献与提取记录/source-manifest.json').read_text(encoding='utf-8'))
keys=['R09','R07','R08','R16','R17','R03','R10','R14','R15','R19','R06','R02','R36','R37','R28']
by_key={r['key']:r for r in items}
changed=[r['key'] for r in items if hashlib.sha256(Path(r['path']).read_bytes()).hexdigest()!=r['sha256']]
checks={}
a,b,c=map(var,['a','b','c']); half=Fraction(1,2)
checks['BDF2_identity']=((3*a-4*b+c)*a-half*(a*a-b*b+(2*a-b)**2-(2*b-c)**2+(a-2*b+c)**2)).zero()
m=vector('m'); h=vector('h'); w=vector('w')
checks['torque_pairing']=(dot(cross(m,h),w)-dot(cross(w,m),h)).zero()
checks['double_cross_dissipation']=(dot(cross(m,cross(m,h)),h)+dot(cross(m,h),cross(m,h))).zero()
rt,divru,ui=map(var,['rho_t','div_rhou','u_i'])
checks['density_inertial_rewrite_residual']=(half*rt*ui+half*divru*ui-half*(rt+divru)*ui).zero()
# Clear the positive denominator 1+lag^2 and use dc/dtheta=-sn, dsn/dtheta=cs.
lag,cs,sn=map(var,['lag','cos_theta','sin_theta'])
mv=[cs+lag*sn,sn-lag*cs,Poly(0)]
dv=[-sn+lag*cs,cs+lag*sn,Poly(0)]
hv=[cs,sn,Poly(0)]
checks['rotating_field_periodic_solution']=all((lag*d+q-(1+lag**2)*r).zero() for d,q,r in zip(dv,mv,hv))
checks['rotating_field_torque_cleared_denominator']=(cross(mv,hv)[2]-lag*(cs**2+sn**2)).zero()

link_text=['# 本地核心文献链接','', '以下 15 项与综述编号一致，链接直接指向本次核实的本地 PDF。','']
for key in keys:
    r=by_key[key]
    link_text.append(f"- **{key}** — [{r['title']}](<{Path(r['path']).as_posix()}>)；{r['pages']} 页；本地类型：{r['document_type']}。")
(base.parent/'04_文献阅读笔记/本地核心文献链接.md').write_text('\n'.join(link_text)+'\n',encoding='utf-8')
(base.parent/'04_文献阅读笔记/FHD核心文献引用路径.txt').write_text('\n'.join(f"{k}: :codex-file-citation{{path=\"{by_key[k]['path'].replace(chr(92),'/')}\" purpose=\"source\"}}" for k in keys),encoding='utf-8')
main=(base.parent/'02_数学模型与数值方法综述/FHD模型详细综述.md').read_text(encoding='utf-8')
ledger=(base.parent/'04_文献阅读笔记/文献对照与阅读依据.md').read_text(encoding='utf-8')
report=dict(date='2026-10-28',pdf_count=len(items),core_items=len(keys),core_local_preprint_copies=['R07','R08','R16'],
    book_files_excluded=[r['key'] for r in items if r['excluded_book']],
    indexed_files=sum(r['indexed_hash_matches'] is not None for r in items),
    indexed_hash_mismatches=[r['key'] for r in items if r['indexed_hash_matches'] is False],
    source_changes_since_extraction=changed,symbolic_algebra_checks=checks,
    rendered_pages=['R36:4','R19:4','R02:4','R08:3'],
    main_characters=len(main),ledger_characters=len(ledger),
    main_display_math_balanced=main.count('\\[')==main.count('\\]'),
    limitations=['代数核对不等于完整PDE定理或数值格式证明','未逐字比较三份本地预印本与期刊终稿','原PDF文本抽取可能失真，以正文页图为准'])
(base.parent/'04_文献阅读笔记/核对记录.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(report,ensure_ascii=False,indent=2))
assert not changed and not report['indexed_hash_mismatches'] and all(checks.values()) and report['main_display_math_balanced']
