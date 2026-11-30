"""Σχήματα για την αναφορά: γεωμετρία μοντέλου και ψευδοτομές δεδομένων."""
import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.patches import Rectangle, Polygon
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import pygimli as pg
import test101_10d as T

here = Path(__file__).parent
base = here.parent / "simulation_3d_forward_2d_inversion_outputs"

# ---------------- 1. Γεωμετρία ----------------
fig, (a1, a2) = plt.subplots(1, 2, figsize=(12, 4.6), gridspec_kw={"width_ratios": [1, 1.5]})
ang = np.linspace(T.start_rad, np.pi - T.start_rad, 200)
tun = np.c_[T.tunnel_radius * np.cos(ang), T.tunnel_radius * np.sin(ang)]
ref = np.c_[T.ref_radius * np.cos(ang), T.ref_radius * np.sin(ang)]
a1.add_patch(Polygon([[-8, -9], [9.5, -9], [9.5, 7], [-8, 7]], fc="#e9dcc6", ec="none"))
a1.add_patch(Polygon(ref, closed=True, fc="#ddcbb0", ec="#8a7a60", lw=0.8, ls="--"))
a1.add_patch(Rectangle((-2.2, T.anom_bot), 4.4, 3.0, fc="#338ced", ec="#0e3d7e", lw=1))
wa = np.linspace(T.start_rad, np.radians(T.wall_angle_deg), 40)
r_w = T.tunnel_radius + T.wall_thickness
wall = np.r_[np.c_[r_w * np.cos(wa), r_w * np.sin(wa)],
             np.c_[T.tunnel_radius * np.cos(wa[::-1]), T.tunnel_radius * np.sin(wa[::-1])]]
a1.add_patch(Polygon(wall, closed=True, fc="none", ec="#a3191a", lw=1.3, hatch="////"))
a1.text(4.45, -0.4, "wall target\n(x > 0 only)", fontsize=8, color="#a3191a")
a1.add_patch(Polygon(tun, closed=True, fc="white", ec="black", lw=1.5))
xs = np.array(T.mesh_x_positions)
a1.plot(xs, np.full_like(xs, T.floor_y), "o", color="#ec4647", ms=7, mec="white", zorder=5)
for x in xs:
    a1.text(x, T.floor_y + 0.35, f"{x:+.0f}", ha="center", fontsize=8)
a1.text(0, 1.0, "tunnel (air)", ha="center", fontsize=9)
a1.text(0, (T.anom_top + T.anom_bot) / 2, "10 Ωm", ha="center", va="center", color="white", fontsize=9)
a1.text(-7.6, -8.4, "rock 1000 Ωm", fontsize=9)
a1.text(3.0, 4.9, "mesh-refinement shell\nr = 4.5 m (1000 Ωm)", fontsize=8, color="#5a4a30", ha="left")
a1.set_xlim(-8, 9.5); a1.set_ylim(-9, 7); a1.set_aspect("equal")
a1.set_xlabel("x (m)"); a1.set_ylabel("y (m)")
a1.set_title("(a) Cross-section (looking along the tunnel)", loc="left", fontsize=10)

a2.add_patch(Rectangle((15, -9), 40, 9 + T.floor_y, fc="#e9dcc6", ec="none"))
a2.add_patch(Rectangle((15, T.floor_y), 40, 3, fc="white", ec="none"))
a2.plot([15, 55], [T.floor_y, T.floor_y], "k", lw=1.5)
a2.add_patch(Rectangle((T.anomaly_z_min, T.anom_bot), T.anomaly_z_max - T.anomaly_z_min, 3,
                       fc="#338ced", ec="#0e3d7e"))
a2.plot(T.floor_z_positions, np.full(21, T.floor_y), "o", color="#ec4647", ms=6, mec="white")
a2.text(35, T.floor_y + 0.6, "21 electrodes, 1 m spacing (z = 25–45 m)", ha="center", fontsize=9)
a2.text(35, (T.anom_top + T.anom_bot) / 2, "4.4 m", ha="center", va="center", color="white", fontsize=9)
a2.set_xlim(15, 55); a2.set_ylim(-9, 1.5)
a2.set_xlabel("z, along tunnel (m)"); a2.set_ylabel("y (m)")
a2.set_title("(b) Long section along a floor line", loc="left", fontsize=10)
for a in (a1, a2):
    for s in ("top", "right"):
        a.spines[s].set_visible(False)
fig.tight_layout()
fig.savefig(here / "fig_model_geometry.png", dpi=200, bbox_inches="tight")
plt.close(fig)

# ---------------- 2. Ψευδοτομές δεδομένων ----------------
def pseudo(folder, line):
    d = pg.DataContainerERT(str(base / folder / f"2d_inversion_result_line_{line}" / "ERTManager" / "data.dat"))
    pos = np.array([d.sensorPosition(i).x() for i in range(d.sensorCount())])
    a, b, m, n = (np.array(d[k], dtype=int) for k in "abmn")
    mid = (pos[a] + pos[b] + pos[m] + pos[n]) / 4
    sep = np.abs(pos[m] - pos[b]) / np.abs(pos[b] - pos[a])
    dip = np.abs(pos[b] - pos[a])
    return mid, sep, dip, np.array(d["rhoa"])

fig, axes = plt.subplots(2, 2, figsize=(12, 5.6), sharex=True, sharey=True)
norm = LogNorm(100, 1500)
for j, (folder, title) in enumerate([("homog_anak", "Homogeneous"), ("anom_anak", "With anomaly")]):
    for i, (line, x) in enumerate([(3, 0), (5, 2)]):
        mid, sep, dip, rhoa = pseudo(folder, line)
        ax = axes[i, j]
        spread = (sep + 2) * dip                 # |A..N|
        sc = ax.scatter(mid, 0.2 * spread, c=rhoa,     # pseudo-depth ≈ 0.2 × spread
                        cmap="jet", norm=norm, s=22, marker="s")
        ax.invert_yaxis()
        ax.set_title(f"{title} — line x = {x:+d} m  (ρa range {rhoa.min():.0f}–{rhoa.max():.0f} Ωm)",
                     loc="left", fontsize=9.5)
        if j == 0:
            ax.set_ylabel("pseudo-depth ≈ 0.2·|AN| (m)")
        if i == 1:
            ax.set_xlabel("array midpoint z (m)")
fig.tight_layout(rect=(0, 0.13, 1, 1))
cax = fig.add_axes([0.3, 0.07, 0.4, 0.02])
cb = fig.colorbar(sc, cax=cax, orientation="horizontal")
cb.set_ticks([100, 200, 300, 500, 700, 1000, 1500]); cb.set_ticklabels(["100", "200", "300", "500", "700", "1000", "1500"]); cb.minorticks_off()
cb.set_label("apparent resistivity ρa (Ωm), half-space k, 3 % noise")
fig.savefig(here / "fig_data_pseudosections.png", dpi=200, bbox_inches="tight")
print("done")
