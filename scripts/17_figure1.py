#!/usr/bin/env python3
"""Figure 1 of the paper, from the files in results/.

A  CTCF AP by retained signal (broad + fine grid), mean of 30 trajectories, 95% band.
B  CTCF internal signals: OOPS-ZOOPS JSD and ZOOPS site fraction, same layout.
C  GABPA AP by signal (widths 10-14 pooled), mean of 10 trajectories, 95% band.
D  Adjusted partial r (published estimator) with trajectory-bootstrap 95% intervals:
   CTCF broad, CTCF fine pooled, each CTCF cell line (fine), the confirmatory test
   (K562 + GM12878, read from results/confirmatory_analysis.json), GABPA width.

Bands: percentile intervals of the mean over 10,000 trajectory resamples.
Okabe-Ito colours; OOPS/ZOOPS also differ by marker and line style.
Needs the environment-figures.yml environment (matplotlib); TrueType fonts.
"""
import argparse
import json
import sys
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent / "lib"))
import stages  # noqa: E402
FINAL = stages.load("11_final_analysis.py")

BLUE, VERMILLION, GREEN, GREY = "#0072B2", "#D55E00", "#009E73", "#D9D9D9"
INK, MUTED = "#222222", "#666666"
COHORTS = {"calu3-development": "Calu-3", "a549-encsr035oxa": "A549", "mcf7-encsr000ahd": "MCF-7"}


def trajectory_means(rows, field):
    """Per level: mean over widths within each trajectory, then over trajectories."""
    per = defaultdict(list)
    for r in rows:
        per[(float(r["signal"]), r["cohort"], int(r["sample"]))].append(float(r[field]))
    by_level = defaultdict(list)
    for (level, _, _), values in per.items():
        by_level[level].append(np.mean(values))
    return {level: np.asarray(v) for level, v in sorted(by_level.items())}


def band(series, rng, boot=10000):
    levels = np.asarray(list(series))
    mean = np.asarray([v.mean() for v in series.values()])
    low, high = [], []
    for v in series.values():
        draws = rng.choice(v, size=(boot, len(v)), replace=True).mean(axis=1)
        low.append(np.quantile(draws, .025))
        high.append(np.quantile(draws, .975))
    return levels, mean, np.asarray(low), np.asarray(high)


def draw(axis, series, rng, color, marker, style, label):
    x, m, lo, hi = band(series, rng)
    axis.fill_between(x, lo, hi, color=color, alpha=.18, linewidth=0)
    axis.plot(x, m, color=color, linestyle=style, linewidth=1.6, marker=marker, markersize=3.6, label=label)


def style_axis(axis, title, ylabel, ylim=(0, 1)):
    axis.set_title(title, loc="left", fontweight="bold", fontsize=8, color=INK)
    axis.set_ylabel(ylabel, fontsize=8, color=INK)
    axis.set_ylim(*ylim)
    axis.grid(axis="y", color="#E3E3E3", linewidth=.5)
    axis.spines[["top", "right"]].set_visible(False)
    axis.tick_params(labelsize=8, colors=INK)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--pairs", type=Path, default=ROOT / "results/final_analysis_pairs.tsv")
    p.add_argument("--analysis", type=Path, default=ROOT / "results/final_analysis.json")
    p.add_argument("--gabpa", type=Path, default=ROOT / "results/gabpa_diagnostics.json")
    p.add_argument("--confirmatory", type=Path, default=ROOT / "results/confirmatory_analysis.json")
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--bootstrap", type=int, default=10000)
    p.add_argument("--seed", type=int, default=20261121)
    args = p.parse_args()
    matplotlib.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42, "font.size": 8,
                                "font.family": "DejaVu Sans", "axes.linewidth": .6})
    rng = np.random.default_rng(args.seed)
    groups = FINAL.read_pairs(args.pairs)
    ctcf = groups["ctcf_initial"] + groups["ctcf_fine"]
    gabpa = groups["gabpa_width"]
    analysis = json.loads(args.analysis.read_text())
    gabpa_diag = json.loads(args.gabpa.read_text())["reference_at_100_percent"]
    confirmatory = json.loads(args.confirmatory.read_text())["primary"]

    fig, axes = plt.subplots(1, 4, figsize=(7.16, 2.25), gridspec_kw={"width_ratios": [1, 1, 1, 1.15]})
    a, b, c, d = axes
    for axis in (a, b):
        axis.axvspan(55, 70, color=GREY, alpha=.6, zorder=0, linewidth=0)
    draw(a, trajectory_means(ctcf, "oops_ap"), rng, BLUE, "o", "-", "OOPS")
    draw(a, trajectory_means(ctcf, "zoops_ap"), rng, VERMILLION, "s", "--", "ZOOPS")
    style_axis(a, "A  CTCF quality", "Average precision (AP)")
    a.text(72, .52, "55–70%", ha="left", va="center", fontsize=8, color=MUTED)
    a.legend(frameon=False, fontsize=8, loc="upper left", handlelength=1.4)

    draw(b, trajectory_means(ctcf, "jsd"), rng, GREEN, "D", "-", "JSD")
    draw(b, trajectory_means(ctcf, "zoops_fraction"), rng, VERMILLION, "s", "--", "ZOOPS fraction")
    style_axis(b, "B  CTCF internal signals", "Mean value")
    b.legend(frameon=False, fontsize=8, loc="upper left", handlelength=1.8)

    draw(c, trajectory_means(gabpa, "oops_ap"), rng, BLUE, "o", "-", "OOPS")
    draw(c, trajectory_means(gabpa, "zoops_ap"), rng, VERMILLION, "s", "--", "ZOOPS")
    style_axis(c, "C  GABPA quality", "Average precision (AP)")
    o, z = gabpa_diag["oops"], gabpa_diag["zoops"]
    c.text(.04, .70, f"Reference match\nat 100% signal\nOOPS: {o['matches']}/{o['total']}\nZOOPS: {z['matches']}/{z['total']}",
           transform=c.transAxes, ha="left", va="top", fontsize=8, color=INK)
    c.legend(frameon=False, fontsize=8, loc="upper left", handlelength=1.8)
    for axis in (a, b, c):
        axis.set_xlim(-3, 103)
        axis.set_xticks([0, 25, 50, 75, 100])
        axis.set_xlabel("Peak sequences retained (%)", fontsize=8, color=INK)

    # D: adjusted partial r with trajectory-bootstrap intervals.
    fine = groups["ctcf_fine"]
    labels, estimates = [], {"oops": [], "zoops": []}
    entries = [("CTCF broad", analysis["ctcf_coarse"], None), ("CTCF fine", analysis["ctcf_fine"], None)]
    entries += [(f"  {name}", None, cohort) for cohort, name in COHORTS.items()]
    entries += [("CTCF conf.", confirmatory, None), ("GABPA", analysis["gabpa_width"], None)]
    for k, (label, published, cohort) in enumerate(entries):
        labels.append(label)
        for model in ("oops", "zoops"):
            if published is not None:
                estimates[model].append((published[model]["partial_r"], *published[model]["partial_ci95"]))
            else:
                rows = [r for r in fine if r["cohort"] == cohort]
                s = FINAL.summarize(rows, model, boot=args.bootstrap, seed=args.seed + k)
                estimates[model].append((s["partial_r"], *s["partial_ci95"]))
    y = np.arange(len(labels))[::-1]
    for offset, model, color, marker in ((.15, "oops", BLUE, "o"), (-.15, "zoops", VERMILLION, "s")):
        values = np.asarray(estimates[model])
        d.errorbar(values[:, 0], y + offset, xerr=[values[:, 0] - values[:, 1], values[:, 2] - values[:, 0]],
                   fmt=marker, color=color, markersize=3.6, elinewidth=1.1, capsize=0, label=model.upper())
    d.axvline(0, color=MUTED, linewidth=.7)
    d.axhspan(y[1] - .45, y[1] + .45, color=GREY, alpha=.6, zorder=0, linewidth=0)
    d.set_yticks(y, labels, fontsize=8)
    d.set_xlim(-1, 1)
    d.set_xlabel("Adjusted r [95% interval]", fontsize=8, color=INK)
    d.set_title("D  Disagreement vs AP loss", loc="left", fontweight="bold", fontsize=8, color=INK)
    d.spines[["top", "right"]].set_visible(False)
    d.tick_params(labelsize=8, colors=INK)

    fig.tight_layout(w_pad=.8)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output, bbox_inches="tight")
    print(json.dumps({"output": str(args.output),
                      "panel_d": {m: dict(zip(labels, [[round(x, 3) for x in e] for e in v])) for m, v in estimates.items()}}))


if __name__ == "__main__":
    main()
