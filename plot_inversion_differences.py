"""Διαφορά 2D αντιστροφής από το πραγματικό μοντέλο, ανά γραμμή:
log10(rho_inv / rho_true) για ομογενές μοντέλο (μόνο φαινόμενο σήραγγας) και με ανωμαλία."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")   # pg.show() καλεί plt.show(), που αλλιώς μπλοκάρει
import pygimli as pg
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle
import test101_10d as T

base = Path(__file__).parent / "simulation_3d_forward_2d_inversion_outputs"
cases = [("homog_anak", "Homogeneous 1000 Ωm (tunnel effect only)", False),
         ("anom_anak", "With 10 Ωm anomaly", True)]
xs = T.floor_x_positions
corner = T.tunnel_radius * np.cos(T.start_rad)
VMAX = 0.5   # ±0.5 decade = ×/÷ 3.2

cmap = LinearSegmentedColormap.from_list(
    "div", ["#0e3d7e", "#338ced", "#efefef", "#eb6263", "#a3191a"])


def true_model(cc, with_anom):
    rho = np.full(len(cc), 1000.0)
    if with_anom:
        z, y = cc[:, 0], cc[:, 1]
        inside = ((z >= T.anomaly_z_min) & (z <= T.anomaly_z_max) &
                  (y <= T.anom_top) & (y >= T.anom_bot))
        rho[inside] = 10.0
    return rho


fig, axes = plt.subplots(len(xs), 2, figsize=(13, 2.15 * len(xs) + 1.2),
                         sharex=True, sharey=True)
stats = []
for j, (folder, title, with_anom) in enumerate(cases):
    for i, x in enumerate(xs):
        d = base / folder / f"2d_inversion_result_line_{i + 1}" / "ERTManager"
        mesh = pg.load(str(d / "resistivity-pd.bms"))
        rho = np.array(pg.load(str(d / "resistivity.vector")))
        cc = np.array(mesh.cellCenters())[:, :2]
        diff = np.log10(rho / true_model(cc, with_anom))
        ax = axes[i, j]
        pg.show(mesh, np.clip(diff, -VMAX, VMAX), ax=ax, cMap=cmap, cMin=-VMAX, cMax=VMAX,
                colorBar=False, showMesh=False, logScale=False)
        if with_anom:
            ax.add_patch(Rectangle((T.anomaly_z_min, T.anom_bot),
                                   T.anomaly_z_max - T.anomaly_z_min, T.anom_top - T.anom_bot,
                                   fill=False, ec="#222222", lw=1.2, ls="--"))
        # σταθμισμένη (ανά εμβαδόν) RMS απόκλιση στο background, ανά ζώνη βάθους, μόνο στο παράθυρο του σχήματος
        area = np.array([c.size() for c in mesh.cells()])
        depth = T.floor_y - cc[:, 1]
        bg = ((true_model(cc, with_anom) == 1000.0) &
              (cc[:, 0] >= T.floor_z_positions[0]) & (cc[:, 0] <= T.floor_z_positions[-1]))
        band = []
        for d0, d1 in [(0, 3), (3, 6)]:
            sel = bg & (depth >= d0) & (depth < d1)
            r = np.sqrt(np.sum(area[sel] * diff[sel] ** 2) / area[sel].sum())
            band.append(100 * (10 ** r - 1))
        stats.append((folder, x, *band))
        ax.set_xlim(T.floor_z_positions[0], T.floor_z_positions[-1])
        ax.set_ylim(T.floor_y - 6.0, T.floor_y)
        lbl = "centre" if x == 0 else f"{corner - abs(x):.2f} m from wall"
        ax.set_xlabel("")
        ax.set_title(f"x = {x:+.0f} m ({lbl})    background misfit: 0–3 m {band[0]:.0f} %, 3–6 m {band[1]:.0f} %",
                     loc="left", fontsize=9.5)
        ax.set_ylabel("Depth (m)" if j == 0 else "")
    axes[0, j].annotate(title, xy=(0.5, 1.32), xycoords="axes fraction", ha="center",
                        fontsize=12, fontweight="bold")

for ax in axes.ravel():
    yt = np.arange(0, 7, 1.0)
    ax.set_yticks(T.floor_y - yt)
    ax.set_yticklabels([f"{v:.0f}" for v in yt])
for ax in axes[-1]:
    ax.set_xlabel("Distance along tunnel z (m)")

fig.tight_layout(rect=(0, 0.06, 1, 1))
cax = fig.add_axes([0.3, 0.025, 0.4, 0.015])
sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(-VMAX, VMAX))
cb = fig.colorbar(sm, cax=cax, orientation="horizontal")
ticks = np.log10([1 / 3, 1 / 2, 1 / 1.5, 1, 1.5, 2, 3])
cb.set_ticks(ticks)
cb.set_ticklabels(["÷3", "÷2", "÷1.5", "true", "×1.5", "×2", "×3"])
cb.set_label("ρ inverted / ρ true   (blue = too conductive, red = too resistive; dashed box = true anomaly)")
out = base / "inversion_difference_from_true.png"
fig.savefig(out, dpi=200, bbox_inches="tight")
fig.savefig(out.with_suffix(".pdf"), bbox_inches="tight")
print("saved", out)
for f, x, b0, b1 in stats:
    print(f"{f:11s} x={x:+.0f}: background misfit 0-3 m {b0:4.0f} %   3-6 m {b1:4.0f} %")
