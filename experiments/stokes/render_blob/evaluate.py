"""Score a perception reconstruction of a rendered FE run against the FE surface it was rendered from.

    python evaluate.py <recon.h5> <dataset data dir> <out dir> [--steps 0 25 50]

<recon.h5> is smearPerception's `reconstruct_bag.py ... --gt <data dir>` output, which holds each crossing's
signed distance to that step's FE surface (`gt_error`, m; + = outside the material). Writes:
  per_step.csv      step, views, crossings, |error| median / p95 / max [mm], share over 1 mm, mean signed [mm]
  error_by_step.png |error| median and p95 per step
  sections_<k>.png  the crossings of step k in a side view (x-z) and a top view (x-y), coloured by signed
                    error, over the FE surface's vertices, with the indentor's outline
  frames.gif        the four cameras' colour images per frame, quarter size, played once (with --frames)
"""
import argparse
import csv
import json
from pathlib import Path

import h5py
import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402

# Reference palette (dataviz skill): categorical slots 1-2, diverging blue <-> red over a gray midpoint.
BLUE, ORANGE = "#257de0", "#f47230"
TEXT, TEXT2 = "#191919", "#666666"
DIVERGING = LinearSegmentedColormap.from_list("blue_gray_red", ["#1757ac", "#84b9f3", "#efefef", "#f18a59",
                                                                "#dc3c3d"])
CLIP_MM = 3.0


def read_obj_vertices(path):
    return np.array([[float(x) for x in line.split()[1:4]] for line in open(path) if line.startswith("v ")])


def step_rows(f):
    """Per step: (n, views, points [mm, world], signed error [mm])."""
    index, n, views = f["index"][()], f["n"][()], f["n_views"][()]
    pts, err = f["points"][()] * 1e3, f["gt_error"][()] * 1e3
    for k, (start, length) in enumerate(index):
        yield int(n[k]), int(views[k]), pts[start:start + length], err[start:start + length]


def stats_table(f, out):
    rows = []
    for n, views, _, e in step_rows(f):
        a = np.abs(e)
        rows.append({"step": n, "views": views, "crossings": len(e),
                     "p50_mm": float(np.median(a)) if len(a) else np.nan,
                     "p95_mm": float(np.percentile(a, 95)) if len(a) else np.nan,
                     "max_mm": float(a.max()) if len(a) else np.nan,
                     "share_over_1mm": float((a > 1.0).mean()) if len(a) else np.nan,
                     "mean_signed_mm": float(e.mean()) if len(e) else np.nan})
    with open(out / "per_step.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    return rows


def plot_by_step(rows, out):
    s = [r["step"] for r in rows]
    fig, ax = plt.subplots(figsize=(7, 3.6), dpi=150)
    for key, colour, name in (("p50_mm", BLUE, "median"), ("p95_mm", ORANGE, "95th percentile")):
        y = [r[key] for r in rows]
        ax.plot(s, y, color=colour, lw=2, label=name)
        ax.annotate(name, (s[-1], y[-1]), xytext=(4, 0), textcoords="offset points", va="center",
                    color=TEXT, fontsize=8)
    ax.set_xlabel("FE step (0.1 s)", color=TEXT2)
    ax.set_ylabel("|distance to FE surface| [mm]", color=TEXT2)
    ax.set_title("Reconstructed crossings against the FE surface", color=TEXT, fontsize=10, loc="left")
    ax.grid(color="#e6e6e6", lw=0.6)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.legend(frameon=False, fontsize=8, loc="upper left")
    ax.set_xlim(s[0], s[-1] + max(1, 0.12 * (s[-1] - s[0])))
    fig.tight_layout()
    fig.savefig(out / "error_by_step.png")
    plt.close(fig)


def plot_sections(f, data, out, steps):
    params = json.loads((data / "sim_params.json").read_text())
    cyl_t = np.array(params["cyl_T"])
    radius = params.get("probe_radius", 15.0)
    traj = np.loadtxt(data / "indentor_trajectory.csv", delimiter=",", skiprows=1, usecols=(1, 2, 3))
    by_step = {n: (p, e) for n, _, p, e in step_rows(f)}
    for k in steps:
        if k not in by_step:
            continue
        p, e = by_step[k]
        p = p - cyl_t                                    # world -> specimen frame, as the FE mesh
        gt = read_obj_vertices(data / "Blender_obj" / f"play_dough_{k:03d}.obj")
        c = traj[k]
        fig, axes = plt.subplots(1, 2, figsize=(11, 4.4), dpi=150)
        for ax, (i, j, name) in zip(axes, ((0, 2, "side view (x-z)"), (0, 1, "top view (x-y)"))):
            ax.scatter(gt[:, i], gt[:, j], s=0.4, color="#bdbdbd", lw=0, label="FE surface vertices")
            sc = ax.scatter(p[:, i], p[:, j], c=np.clip(e, -CLIP_MM, CLIP_MM), cmap=DIVERGING, vmin=-CLIP_MM,
                            vmax=CLIP_MM, s=1.5, lw=0)
            ax.add_patch(plt.Circle((c[i], c[j]), radius, fill=False, color=TEXT2, lw=1, ls="--"))
            ax.set_aspect("equal")
            ax.set_title(name, color=TEXT, fontsize=9, loc="left")
            ax.set_xlabel("x [mm]", color=TEXT2)
            ax.set_ylabel(("z" if j == 2 else "y") + " [mm]", color=TEXT2)
            for side in ("top", "right"):
                ax.spines[side].set_visible(False)
        cb = fig.colorbar(sc, ax=axes, shrink=0.8)
        cb.set_label("signed distance to FE surface [mm]\n(+ outside, clipped at 3)", color=TEXT2)
        fig.suptitle(f"step {k}: {len(e)} crossings; dashed = indentor", color=TEXT, fontsize=10, x=0.01,
                     ha="left")
        fig.savefig(out / f"sections_{k:03d}.png")
        plt.close(fig)


def frames_gif(data, out, scale=4):
    import cv2
    from PIL import Image
    cams = sorted((data / "img_data" / "view_1" / "rgb_input").glob("cam_*"))
    files = [sorted(c.glob("*.hdf5")) for c in cams]
    frames = []
    for k in range(min(len(x) for x in files)):
        tiles = []
        for cam in files:
            with h5py.File(cam[k]) as h:
                img = h["colors"][()]
            size = (img.shape[1] // scale, img.shape[0] // scale)
            tiles.append(cv2.resize(img, size, interpolation=cv2.INTER_AREA))
        frames.append(Image.fromarray(np.vstack([np.hstack(tiles[:2]), np.hstack(tiles[2:4])])))
    # no `loop`: the GIF plays once and stops on the last frame
    frames[0].save(out / "frames.gif", save_all=True, append_images=frames[1:], duration=100)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("recon")
    ap.add_argument("data", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--steps", type=int, nargs="*", default=None)
    ap.add_argument("--frames", action="store_true")
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    with h5py.File(a.recon) as f:
        rows = stats_table(f, a.out)
        plot_by_step(rows, a.out)
        last = rows[-1]["step"]
        plot_sections(f, a.data, a.out, a.steps if a.steps is not None else sorted({0, last // 2, last}))
    if a.frames:
        frames_gif(a.data, a.out)
    for r in rows[:: max(1, len(rows) // 10)] + ([rows[-1]] if len(rows) > 1 else []):
        print(f"step {r['step']:3d} views {r['views']} crossings {r['crossings']:5d}"
              f"  |err| p50 {r['p50_mm']:.2f}"
              f"  p95 {r['p95_mm']:.2f}  max {r['max_mm']:.2f} mm  >1mm {100 * r['share_over_1mm']:.1f} %"
              f"  mean signed {r['mean_signed_mm']:+.2f} mm")


if __name__ == "__main__":
    main()
