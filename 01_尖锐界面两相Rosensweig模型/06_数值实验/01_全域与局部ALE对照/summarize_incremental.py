"""Summarize the unchanged 80-step case. Input times include all solver and ALE operations."""
import csv
import json
from pathlib import Path
from statistics import mean

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "incremental-results"
MODES = ("global", "local", "incremental")
WINDOWS = {"fast": (2, 8), "peak": (12, 33), "late": (61, 80), "all": (1, 80)}
PARTS = ("seconds", "context", "history", "assembly", "main_solve", "mesh", "magnetization")


def read(name):
    with (DATA / f"{name}.csv").open(encoding="utf-8", newline="") as source:
        rows = [{k: float(v) for k, v in row.items()} for row in csv.DictReader(source)]
    assert [r["step"] for r in rows] == list(range(1, 81)), name
    return rows


def average_times(rows):
    times = {k: 1000 * mean(r[k] for r in rows) for k in PARTS}
    # History is captured before the geometry changes, inside the measured whole time step.
    times["history"] += 1000 * mean(r.get("history_capture", 0.0) for r in rows)
    return times


def plot_peak(peak):
    from matplotlib import rcParams
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    rcParams["font.sans-serif"] = ["Microsoft YaHei", "Noto Sans CJK SC", "DejaVu Sans"]
    fig = Figure(figsize=(8, 3.4), layout="constrained")
    FigureCanvasAgg(fig)
    ax = fig.subplots()
    names = ("全域弹性 ALE", "原局部 ALE", "增量局部 ALE")
    high = 0.
    for y, mode in enumerate(MODES):
        stage = peak[mode]
        geometry, total = stage["ms"]["context"], stage["ms"]["seconds"]
        times = stage["per_run_ms"]
        high = max(high, max(times))
        ax.barh(y, geometry, height=.46, color="#bb5929", label="几何数据准备" if y == 0 else None)
        ax.barh(y, total - geometry, left=geometry, height=.46, color="#477597",
                label="其余整步计算" if y == 0 else None)
        ax.errorbar(total, y, xerr=[[total - min(times)], [max(times) - total]], color="#222222",
                    fmt="|", capsize=3, linewidth=1.1)
        ax.text(geometry/2, y, f"{geometry:.0f}", ha="center", va="center", color="white", fontsize=9)
        ax.text(max(times)+10, y, f"{total:.0f} ms", va="center", fontsize=10)
    ax.set_yticks(range(3), names)
    ax.invert_yaxis()
    ax.set_xlim(0, high * 1.17)
    ax.set_xlabel("毫秒 / 完整时间步")
    ax.set_title("界面变形接近峰值（第 12–33 步）", loc="left")
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(loc="upper left", bbox_to_anchor=(0, -.24), frameon=False, ncols=2)
    fig.savefig(DATA / "peak.png", dpi=160)


def main():
    runs = {m: [read(f"{m}-{rep}") for rep in "abc"] for m in MODES}
    verification = read("verify-all")
    assert json.loads((DATA / "verify-all.json").read_text(encoding="utf-8"))["validation"]
    report = {}
    for name, (first, last) in WINDOWS.items():
        stage = {}
        for m in MODES:
            selected = [r[first - 1:last] for r in runs[m]]
            merged = [row for rep in selected for row in rep]
            stage[m] = dict(ms=average_times(merged),
                            per_run_ms=[average_times(rep)["seconds"] for rep in selected])
        before = stage["local"]["ms"]
        after = stage["incremental"]["ms"]
        stage["ms_saved_per_step"] = before["seconds"] - after["seconds"]
        stage["relative_to_previous_local"] = 1 - after["seconds"] / before["seconds"]
        stage["relative_to_global"] = 1 - after["seconds"] / stage["global"]["ms"]["seconds"]
        stage["geometry_reduction"] = 1 - after["context"] / before["context"]
        stage["paired_savings"] = [1 - a / b for a, b in zip(stage["incremental"]["per_run_ms"],
                                                              stage["local"]["per_run_ms"])]
        affected = runs["incremental"][0][first - 1:last]
        stage["geometry_counts_per_step"] = {
            k: mean(r[k] for r in affected) for k in ("updated_cells", "updated_edges", "updated_interior_edges",
                                                       "two_moved", "candidate_blocks")}
        report[name] = stage
    old = runs["local"][0]
    new = runs["incremental"][0]
    heights = [k for k in new[0] if k.startswith("height_")]
    for r, p in zip(new, old):
        assert all(r[k] == p[k] for k in ("moved", "two_moved", "seam_trial", "seam_accepted"))
        assert r["updated_cells"] == r["moved"]
    report["verification"] = dict(validated_steps=len(verification),
        max_interface_height_difference=max(abs(a[k] - b[k]) for a, b in zip(new, old) for k in heights),
        min_step_jacobian=min(r["jac_min"] for r in new),
        max_linear_residual=max(r["residual"] for r in new),
        same_movement_and_seam_counts=True)
    report["setup_ms"] = {m: 1000 * mean(json.loads((DATA / f"{m}-{r}.json").read_text(
        encoding="utf-8"))["setup_seconds"] for r in "abc") for m in MODES}
    result = DATA / "summary.json"
    result.write_text(json.dumps(report, indent=2), encoding="utf-8")
    plot_peak(report["peak"])
    with (DATA / "timesteps.csv").open("w", encoding="utf-8", newline="") as target:
        writer = csv.DictWriter(target, fieldnames=["mode", "repeat", *new[0]])
        writer.writeheader()
        for mode, repeats in runs.items():
            for rep, rows in zip("abc", repeats):
                for row in rows:
                    writer.writerow(dict(mode=mode, repeat=rep, **row))


if __name__ == "__main__":
    main()
