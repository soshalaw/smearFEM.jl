"""Figures of the probe stress test (probe_stress.jl): python3 probe_stress_plots.py <out dir>.

matrix.png   probe travel per mesh (rows) and probe x force (columns), β 100 on both; a cell that did not
             finish the run says why (fold step or error).
slip.png     the paper-1 slip pairs: probe travel and lateral drift per (β_c probe, β_b table), one column per setup.
"""
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, LogNorm

INK, INK2 = "#191919", "#666666"
SEQ = LinearSegmentedColormap.from_list("blue", ["#84b9f3", "#519ced", "#257de0", "#1b64be", "#0f4a96", "#0e3d7e"])
plt.rcParams.update({"font.size": 9, "text.color": INK, "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "axes.edgecolor": "#cccccc"})


def cell_text(ax, i, j, v, status, fmt):
    ok = status == "ok"
    txt = fmt.format(v) if ok else ("not run" if status == "missing" else "error")
    if status.startswith("fold"):
        txt = fmt.format(v) + "\nfold@" + status.split()[-1]
    dark = ok or status.startswith("fold")
    ax.text(j, i, txt, ha="center", va="center", fontsize=7, color="white" if dark else INK)


def heat(ax, M, S, rows, cols, fmt, vmin, vmax, title, log=False):
    masked = np.ma.masked_invalid(M)
    norm = LogNorm(vmin=max(vmin, 1e-3), vmax=vmax) if log else None
    im = ax.imshow(np.ma.masked_less_equal(masked, 0) if log else masked, cmap=SEQ, aspect="auto",
                   **({"norm": norm} if log else {"vmin": vmin, "vmax": vmax}))
    ax.set_facecolor("#efefef")
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            cell_text(ax, i, j, M[i, j], S[i][j], fmt)
    ax.set_xticks(range(len(cols)), cols, rotation=60, ha="right")
    ax.set_yticks(range(len(rows)), rows)
    ax.set_title(title, loc="left", fontsize=10)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.set_xticks(np.arange(-.5, len(cols)), minor=True)
    ax.set_yticks(np.arange(-.5, len(rows)), minor=True)
    ax.grid(which="minor", color="white", linewidth=2)
    ax.tick_params(which="minor", length=0)
    return im


def matrix_fig(df, out):
    df = df.copy()
    df["col"] = df["probe"] + "  " + df["force"]
    rows = list(dict.fromkeys(df["mesh"]))
    cols = list(dict.fromkeys(df["col"]))
    M = np.full((len(rows), len(cols)), np.nan)
    S = [["missing"] * len(cols) for _ in rows]
    for _, r in df.iterrows():
        i, j = rows.index(r["mesh"]), cols.index(r["col"])
        S[i][j] = str(r["status"])
        if r["status"] == "ok" or str(r["status"]).startswith("fold"):
            M[i, j] = r["travel_z"]
    fig, ax = plt.subplots(figsize=(13, 4.8))
    im = heat(ax, M, S, rows, cols, "{:.1f}", np.nanmin(M), np.nanmax(M),
              "Probe travel in z (mm) after the run: β = 100 on probe and table; grey = error")
    fig.colorbar(im, ax=ax, label="travel (mm)", fraction=0.025)
    fig.tight_layout()
    fig.savefig(out, dpi=160)


def slip_fig(df, out):
    setups = list(dict.fromkeys(zip(df["mesh"], df["probe"], df["force"])))
    betas = sorted(set(df["βc"]) | set(df["βb"]))
    lab = [f"{b:g}" for b in betas]
    fig, axes = plt.subplots(2, len(setups), figsize=(4.6 * len(setups), 9.4), squeeze=False,
                             gridspec_kw={"hspace": 0.45})
    for q, (key, fmt, title) in enumerate([("travel_z", "{:.1f}", "travel in z (mm)"),
                                           ("drift", "{:.3g}", "lateral drift |(x, y)| (mm, log colour)")]):
        mats = []
        for (mesh, probe, force) in setups:
            sub = df[(df["mesh"] == mesh) & (df["probe"] == probe) & (df["force"] == force)]
            M = np.full((len(betas), len(betas)), np.nan)
            S = [["missing"] * len(betas) for _ in betas]
            for _, r in sub.iterrows():
                i, j = betas.index(r["βc"]), betas.index(r["βb"])
                S[i][j] = str(r["status"])
                if r["status"] == "ok" or str(r["status"]).startswith("fold"):
                    M[i, j] = r["travel_z"] if key == "travel_z" else np.hypot(r["drift_x"], r["drift_y"])
            mats.append((M, S))
        vmin = np.nanmin([np.nanmin(M) for M, _ in mats])
        vmax = np.nanmax([np.nanmax(M) for M, _ in mats])
        for c, ((M, S), (mesh, probe, force)) in enumerate(zip(mats, setups)):
            ax = axes[q][c]
            im = heat(ax, M, S, lab, lab, fmt, vmin, vmax, f"{mesh}, {probe}, force {force}\n{title}", log=q == 1)
            ax.set_xlabel("β_b (table)")
            ax.set_ylabel("β_c (probe)")
            ax.set_xticks(range(len(lab)), lab, rotation=0, ha="center")
        fig.colorbar(im, ax=axes[q].tolist(), label=title, fraction=0.02)
    fig.suptitle("Paper-1 slip cases on probe and table (force F_ext(β_c), 10 s at dt 0.1 unless it folded)",
                 x=0.01, ha="left", fontsize=11)
    fig.savefig(out, dpi=160, bbox_inches="tight")


if __name__ == "__main__":
    d = sys.argv[1]
    import os
    if os.path.exists(f"{d}/stress.csv"):
        matrix_fig(pd.read_csv(f"{d}/stress.csv"), f"{d}/matrix.png")
    if os.path.exists(f"{d}/slip.csv"):
        slip_fig(pd.read_csv(f"{d}/slip.csv"), f"{d}/slip.png")
