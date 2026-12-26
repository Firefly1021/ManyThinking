"""Summarize independently advanced trajectories and matched time windows."""
import csv
import json
from pathlib import Path

import numpy as np
from matplotlib import rcParams
from matplotlib.figure import Figure
from matplotlib.backends.backend_agg import FigureCanvasAgg

ROOT=Path(__file__).resolve().parent
DATA=ROOT/"results"
CASES=("global","local")
PARTS=("context","history","assembly","main_solve","magnetization","surface_assembly","surface_solve","mesh")


def read(name):
    with (DATA/(name+".csv")).open(encoding="utf-8",newline="") as f:
        rows=list(csv.DictReader(f))
    return {key:np.array([float(row[key]) for row in rows]) for key in rows[0]}


def analyze():
    data={c:[read(f"{c}-{r}") for r in "abc"] for c in CASES}
    g,l=data["global"][0],data["local"][0]
    step=g["step"]
    assert all(np.array_equal(step,r["step"]) for repeats in data.values() for r in repeats)
    peak=g["vertical_speed"].max()
    # The initial continuous fast-motion interval; BDF1 is excluded.
    end=next(i for i,s in enumerate(g["vertical_speed"]) if s<peak/3)
    windows={"fast":(step>=2)&(step<=end),
             "near_peak":g["amplitude"]>=.90*g["amplitude"].max(),
             "late":step>3*len(step)/4,"all":step>=1}
    result={}
    for name,mask in windows.items():
        stage={"first":int(step[mask][0]),"last":int(step[mask][-1]),"steps_per_run":int(mask.sum())}
        for c in CASES:
            rows=data[c]
            per_run=[r["seconds"][mask].mean() for r in rows]
            info=dict(ms=1000*np.mean(per_run),each_ms=(1000*np.array(per_run)).tolist(),
                      speed_min=float(rows[0]["vertical_speed"][mask].min()),speed_max=float(rows[0]["vertical_speed"][mask].max()),
                      blocks_ms={k:1000*np.mean([r[k][mask].mean() for r in rows]) for k in PARTS})
            if c=="local":
                info.update(two_fraction=float(np.mean(l["two_moved"][mask]/l["cells"][mask])),
                            candidates=float(l["candidate_blocks"][mask].mean()),
                            candidate_ms=1000*np.mean([r["candidate_seconds"][mask].mean() for r in rows]),
                            seam_ms=1000*np.mean([r["seam_seconds"][mask].mean() for r in rows]),
                            seam_trials=int(l["seam_trial"][mask].sum()),seam_accepts=int(l["seam_accepted"][mask].sum()))
            stage[c]=info
        stage["saving"]=1-stage["local"]["ms"]/stage["global"]["ms"]
        stage["paired_savings"]=(1-np.array(stage["local"]["each_ms"])/stage["global"]["each_ms"]).tolist()
        stage["speedup"]=stage["global"]["ms"]/stage["local"]["ms"]
        result[name]=stage
    headers=[k for k in g if k.startswith("height_")]
    def difference(a,b):
        return max(float(np.max(np.abs(a[k]-b[k]))) for k in headers)
    control=read("local-same-velocity")
    result["checks"]=dict(max_height_difference=difference(l,g),global_peak=float(g["amplitude"].max()),
        local_peak=float(l["amplitude"].max()),local_vs_same_velocity_height=difference(l,control),
        same_velocity_vs_global_height=difference(control,g),min_J_local=float(l["jac_min"].min()),
        min_J_global=float(g["jac_min"].min()),min_ref_J_local=float(l["jac_ref"].min()),
        local_residual_max=float(l["residual"].max()),global_residual_max=float(g["residual"].max()),
        control_time_ms={n:1000*float(control["seconds"][mask].mean()) for n,mask in windows.items()},
        all_checks_passed=len(read("verify-all")["step"])==len(step))
    result["setup"]={}
    for c in CASES:
        meta=[json.loads((DATA/f"{c}-{r}.json").read_text(encoding="utf-8")) for r in "abc"]
        result["setup"][c]={"initial_ms":1000*np.mean([m["initial_seconds"] for m in meta]),
                            "ale_setup_ms":1000*np.mean([m["setup_seconds"] for m in meta])}
    (ROOT/"summary.json").write_text(json.dumps(result,indent=2),encoding="utf-8")
    with (ROOT/"timesteps.csv").open("w",encoding="utf-8",newline="") as out:
        fields=list(l)
        writer=csv.DictWriter(out,fieldnames=["method","repeat",*fields])
        writer.writeheader()
        for c in CASES:
            for rep,r in zip("abc",data[c]):
                for i in range(len(step)):
                    writer.writerow(dict(method=c,repeat=rep,**{k:v[i] for k,v in r.items()}))
    rcParams["font.sans-serif"]=["Microsoft YaHei","Noto Sans CJK SC","DejaVu Sans"]
    fig=Figure(figsize=(9,6.8),layout="constrained")
    FigureCanvasAgg(fig)
    axes=fig.subplots(3,1,sharex=True)
    colors={"global":"#225a86","local":"#bd5a28"}
    labels={"global":"全域 ALE","local":"固定连接局部 ALE"}
    for c in CASES:
        r=data[c][0]
        axes[0].plot(r["t"],r["vertical_speed"],color=colors[c],label=labels[c],
                     linestyle="-" if c=="global" else "--")
        ts=np.asarray([r2["seconds"] for r2 in data[c]])*1000
        axes[1].plot(r["t"],ts.mean(axis=0),color=colors[c],label=labels[c])
        axes[1].fill_between(r["t"],ts.min(axis=0),ts.max(axis=0),color=colors[c],alpha=.13)
    axes[2].plot(l["t"],100*l["two_moved"]/l["cells"],color=colors["local"])
    bands={"fast":("#d3a34a","移动最快"),"near_peak":("#a68da3","变形接近峰值"),"late":("#779a84","后期回落")}
    for ax in axes:
        for key,(color,label) in bands.items():
            t=g["t"][windows[key]]
            ax.axvspan(t[0]-.05,t[-1]+.05,color=color,alpha=.15,zorder=-4)
            if ax is axes[0]:
                ax.text(t.mean(),1.025,label,ha="center",transform=ax.get_xaxis_transform(),fontsize=9)
        ax.grid(axis="y",alpha=.22)
    axes[0].set_ylabel("界面最大竖直速度")
    axes[0].legend(frameon=False)
    axes[1].set_ylabel("完整时间步（ms）")
    axes[1].legend(frameon=False)
    axes[2].set_ylabel("两步涉及单元（%）")
    axes[2].set_xlabel("模拟时间")
    fig.savefig(ROOT/"comparison.png",dpi=170)
    return result


if __name__=="__main__":
    analyze()
