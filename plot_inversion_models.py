"""2D μοντέλα αντιστροφής ανά γραμμή (ομογενές μοντέλο και με ανωμαλία), σε κοινή λογαριθμική κλίμακα."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")   # pg.show() καλεί plt.show(), που αλλιώς μπλοκάρει
import pygimli as pg
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.patches import Rectangle
import test101_10d as T

base = Path(__file__).parent / "simulation_3d_forward_2d_inversion_outputs"
cases = [("homog_anak", "Homogeneous 1000 Ωm (tunnel effect only)", False),
         ("anom_anak", "With 10 Ωm anomaly", True)]
xs = T.floor_x_positions
corner = T.tunnel_radius * np.cos(T.start_rad)
C_MIN, C_MAX = 10.0, 3000.0
CMAP = "jet"   # ίδια χρωματική κλίμακα με τα σχήματα του test101_10d.py

fig, axes = plt.subplots(len(xs), 2, figsize=(13, 2.15 * len(xs) + 1.2),
                         sharex=True, sharey=True)
for j, (folder, title, with_anom) in enumerate(cases):
    summary = (base / folder / "inversion_summary_3d_fwd_2d_inv.txt").read_text().splitlines()
    chi2 = {float(l.split()[1]): (float(l.split()[3]), l.split()[4])
            for l in summary[3:] if l.strip()}
    for i, x in enumerate(xs):
        d = base / folder / f"2d_inversion_result_line_{i + 1}" / "ERTManager"
        mesh = pg.load(str(d / "resistivity-pd.bms"))
        rho = np.array(pg.load(str(d / "resistivity.vector")))
        ax = axes[i, j]
        pg.show(mesh, rho, ax=ax, cMap=CMAP, cMin=C_MIN, cMax=C_MAX, logScale=True,
                colorBar=False, showMesh=False)
        if with_anom:
            ax.add_patch(Rectangle((T.anomaly_z_min, T.anom_bot),
                                   T.anomaly_z_max - T.anomaly_z_min, T.anom_top - T.anom_bot,
                                   fill=False, ec="white", lw=1.3, ls="--"))
        ax.set_xlim(T.floor_z_positions[0], T.floor_z_positions[-1])
        ax.set_ylim(T.floor_y - 6.0, T.floor_y)
        ax.set_xlabel("")
        lbl = "centre" if x == 0 else f"{corner - abs(x):.2f} m from wall"
        c2, rms = chi2.get(x, (np.nan, "?"))
        ax.set_title(f"x = {x:+.0f} m ({lbl})    χ² = {c2:.2f}, RMS = {rms}",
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
sm = plt.cm.ScalarMappable(cmap=CMAP, norm=LogNorm(C_MIN, C_MAX))
cb = fig.colorbar(sm, cax=cax, orientation="horizontal")
cb.set_ticks([10, 30, 100, 300, 1000, 3000])
cb.set_ticklabels(["10", "30", "100", "300", "1000", "3000"])
cb.set_label("Inverted resistivity (Ωm)   (true background 1000 Ωm; dashed box = true 10 Ωm anomaly)")
out = base / "inversion_models_per_line.png"
fig.savefig(out, dpi=200, bbox_inches="tight")
fig.savefig(out.with_suffix(".pdf"), bbox_inches="tight")
print("saved", out)
