import sys, csv, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
src, out = sys.argv[1], sys.argv[2]
cols = sys.argv[3].split(",")
titles = {"node_to_node": "FEM vs itself: node to node",
          "implicit_p2plane": "implicit FEM surface: point to plane",
          "implicit_p2plane_norim": "implicit FEM surface: point to plane,\nrim nodes out",
          "voxel_gated": "implicit surface on 1 mm voxels: gated",
          "voxel_normal_search": "implicit surface on 1 mm voxels:\nnormal search",
          "voxel_gated_norim": "voxels, gated, rim nodes out",
          "voxel_normal_search_norim": "voxels, normal search, rim nodes out",
          "exact_closest": "FEM sequence vs itself at (100, 100)\nside nodes, closest point",
          "gated": "φ_s field, gated cost", "normal_search": "φ_s field, normal search",
          "gated_norim": "φ_s field, gated, rim nodes out",
          "normal_search_norim": "φ_s field, normal search, rim nodes out"}
rows = list(csv.DictReader(open(src)))
eta = np.array([float(r["eta"]) for r in rows]); beta = np.array([float(r["beta"]) for r in rows])
E, B = np.unique(eta), np.unique(beta)
ramp = ["#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"]
cmap = LinearSegmentedColormap.from_list("blue", ramp)
ink, muted = "#1f1f1f", "#6b6b6b"
n = len(cols)
fig, axes = plt.subplots(1, n, figsize=(5.2 * n, 4.6), squeeze=False, dpi=150)
for ax, c in zip(axes[0], cols):
    v = np.full((len(B), len(E)), np.nan)
    for r, e, b in zip(rows, eta, beta):
        v[np.searchsorted(B, b), np.searchsorted(E, e)] = float(r[c])
    pos = v[v > 0]
    L = np.log10(np.maximum(v, pos.min() / 3))
    pc = ax.pcolormesh(E, B, L, cmap=cmap, shading="nearest")
    ax.contour(E, B, L, levels=10, colors=muted, linewidths=0.6)
    i = np.unravel_index(np.nanargmin(v), v.shape)
    ax.plot(100, 100, marker="X", ms=11, color="#ffffff", mec=ink, mew=1.2, ls="none", label="truth (100, 100)")
    ax.plot(E[i[1]], B[i[0]], marker="o", ms=9, mfc="none", mec="#d6470f", mew=2, ls="none",
            label=f"grid minimum ({E[i[1]]:.0f}, {B[i[0]]:.0f})")
    ax.set_title(titles.get(c, c), fontsize=10, color=ink)
    ax.set_xlabel("η", color=ink); ax.set_ylabel("β", color=ink)
    ax.tick_params(colors=muted, labelsize=8)
    for s in ax.spines.values(): s.set_color("#cfcfcf")
    cb = fig.colorbar(pc, ax=ax, shrink=0.85); cb.set_label("log10 cost", color=ink, fontsize=9)
    cb.ax.tick_params(colors=muted, labelsize=8)
    ax.legend(loc="upper right", fontsize=7, frameon=True, facecolor="#ffffff", edgecolor="#cfcfcf")
fig.tight_layout(); fig.savefig(out)
print("wrote", out)
