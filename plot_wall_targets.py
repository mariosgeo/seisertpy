"""Επίδραση στόχου στο τοίχωμα της σήραγγας (x > 0) σε 2D επεξεργασία γραμμών δαπέδου.

Συγκρίνει κάθε περίπτωση (resistive / conductive wall) με την ομογενή αναφορά στο ΙΔΙΟ πλέγμα
και με τον ΙΔΙΟ θόρυβο ανά γραμμή, ώστε οι διαφορές να οφείλονται μόνο στον στόχο.
Σχήματα: (1) μοντέλα αντιστροφής, (2) log10(ρ_case/ρ_ref) μοντέλων, (3) ρa_case/ρa_ref δεδομένων.
"""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")   # pg.show() καλεί plt.show(), που αλλιώς μπλοκάρει
import pygimli as pg
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, LogNorm, Normalize
import test101_10d as T

base = Path(__file__).parent / "simulation_3d_forward_2d_inversion_outputs" / "wall_study"
REF = "homog_anak"
CASES = [("homog_anak_wall-resistive", "Resistive wall target (100 000 Ωm)"),
         ("homog_anak_wall-conductive", "Conductive wall target (1 Ωm)")]
xs = T.floor_x_positions
corner = T.tunnel_radius * np.cos(T.start_rad)
DIV = LinearSegmentedColormap.from_list("div", ["#0e3d7e", "#338ced", "#efefef", "#eb6263", "#a3191a"])


def load(folder, i):
    d = base / folder / f"2d_inversion_result_line_{i + 1}" / "ERTManager"
    mesh = pg.load(str(d / "resistivity-pd.bms"))
    rho = np.array(pg.load(str(d / "resistivity.vector")))
    data = pg.DataContainerERT(str(d / "data.dat"))
    return mesh, rho, data


def line_label(x):
    side = "target side" if x > 0 else ("opposite side" if x < 0 else "centre")
    return f"x = {x:+.0f} m ({side}, {corner - abs(x):.2f} m from wall)"


def style_axes(axes):
    for ax in axes.ravel():
        yt = np.arange(0, 7, 1.0)
        ax.set_yticks(T.floor_y - yt)
        ax.set_yticklabels([f"{v:.0f}" for v in yt])
        ax.set_xlim(T.floor_z_positions[0], T.floor_z_positions[-1])
        ax.set_ylim(T.floor_y - 6.0, T.floor_y)
        ax.axvspan(T.wall_z_min, T.wall_z_max, ymin=0.97, ymax=1.0, color="#222222", lw=0)
    for ax in axes[-1]:
        ax.set_xlabel("Distance along tunnel z (m)")
    for ax in axes[:, 1:].ravel():
        ax.set_ylabel("")
    for ax in axes[:, 0]:
        ax.set_ylabel("Depth (m)")


def colorbar(fig, cmap, norm, ticks, labels, text):
    cax = fig.add_axes([0.3, 0.025, 0.4, 0.013])
    cb = fig.colorbar(plt.cm.ScalarMappable(cmap=cmap, norm=norm), cax=cax, orientation="horizontal")
    cb.set_ticks(ticks); cb.set_ticklabels(labels); cb.minorticks_off()
    cb.set_label(text)


summary = {}
for folder in [REF] + [c[0] for c in CASES]:
    lines = (base / folder / "inversion_summary_3d_fwd_2d_inv.txt").read_text().splitlines()[3:]
    summary[folder] = {float(l.split()[1]): (float(l.split()[3]), l.split()[4]) for l in lines if l.strip()}

# ---------- (1) Inverted models ----------
cols = [(REF, "Reference: homogeneous 1000 Ωm")] + CASES
fig, axes = plt.subplots(len(xs), 3, figsize=(17, 2.1 * len(xs) + 1.3), sharex=True, sharey=True)
for j, (folder, title) in enumerate(cols):
    for i, x in enumerate(xs):
        mesh, rho, _ = load(folder, i)
        ax = axes[i, j]
        pg.show(mesh, rho, ax=ax, cMap="jet", cMin=100, cMax=3000, logScale=True,
                colorBar=False, showMesh=False)
        ax.set_xlabel("")
        c2, rms = summary[folder][x]
        ax.set_title(f"{line_label(x)}   χ²={c2:.2f}", loc="left", fontsize=8.5)
    axes[0, j].annotate(title, xy=(0.5, 1.3), xycoords="axes fraction", ha="center",
                        fontsize=12, fontweight="bold")
style_axes(axes)
fig.tight_layout(rect=(0, 0.06, 1, 1))
colorbar(fig, "jet", LogNorm(100, 3000), [100, 300, 1000, 3000], ["100", "300", "1000", "3000"],
         "Inverted resistivity (Ωm)   (black bar on top = z-extent of the wall target)")
fig.savefig(base / "wall_models_per_line.png", dpi=170, bbox_inches="tight")
plt.close(fig)

# ---------- (2) Model change relative to reference ----------
VM = 0.3
fig, axes = plt.subplots(len(xs), 2, figsize=(13, 2.1 * len(xs) + 1.3), sharex=True, sharey=True)
stats = []
for j, (folder, title) in enumerate(CASES):
    for i, x in enumerate(xs):
        mesh, rho, _ = load(folder, i)
        _, rho_ref, _ = load(REF, i)
        diff = np.log10(rho / rho_ref)
        cc = np.array(mesh.cellCenters())
        win = ((cc[:, 0] >= T.floor_z_positions[0]) & (cc[:, 0] <= T.floor_z_positions[-1]) &
               (cc[:, 1] >= T.floor_y - 6.0))
        area = np.array([c.size() for c in mesh.cells()])
        rms = np.sqrt(np.sum(area[win] * diff[win] ** 2) / area[win].sum())
        k = np.argmax(np.abs(diff) * win)
        stats.append((folder, x, 100 * (10 ** rms - 1), 100 * (10 ** diff[k] - 1),
                      cc[k, 0], T.floor_y - cc[k, 1]))
        ax = axes[i, j]
        pg.show(mesh, np.clip(diff, -VM, VM), ax=ax, cMap=DIV, cMin=-VM, cMax=VM,
                colorBar=False, showMesh=False, logScale=False)
        ax.set_xlabel("")
        ax.set_title(f"{line_label(x)}   RMS change {stats[-1][2]:.0f} %, peak {stats[-1][3]:+.0f} %",
                     loc="left", fontsize=8.5)
    axes[0, j].annotate(title, xy=(0.5, 1.3), xycoords="axes fraction", ha="center",
                        fontsize=12, fontweight="bold")
style_axes(axes)
fig.tight_layout(rect=(0, 0.06, 1, 1))
t = np.log10([1 / 2, 1 / 1.5, 1 / 1.2, 1, 1.2, 1.5, 2])
colorbar(fig, DIV, Normalize(-VM, VM), t, ["÷2", "÷1.5", "÷1.2", "same", "×1.2", "×1.5", "×2"],
         "ρ inverted (with wall target) / ρ inverted (reference)   (black bar = z-extent of target)")
fig.savefig(base / "wall_model_change_per_line.png", dpi=170, bbox_inches="tight")
plt.close(fig)

# ---------- (3) Data change relative to reference ----------
fig, axes = plt.subplots(len(xs), 2, figsize=(13, 2.0 * len(xs) + 1.3), sharex=True, sharey=True)
dstats = []
for j, (folder, title) in enumerate(CASES):
    for i, x in enumerate(xs):
        _, _, d = load(folder, i)
        _, _, dr = load(REF, i)
        pos = np.array([d.sensorPosition(s).x() for s in range(d.sensorCount())])
        a, b, m, n = (np.array(d[q], dtype=int) for q in "abmn")
        mid = (pos[a] + pos[b] + pos[m] + pos[n]) / 4
        spread = np.max([pos[a], pos[b], pos[m], pos[n]], 0) - np.min([pos[a], pos[b], pos[m], pos[n]], 0)
        ratio = np.log10(np.array(d["rhoa"]) / np.array(dr["rhoa"]))
        dstats.append((folder, x, 100 * (10 ** ratio[np.argmax(np.abs(ratio))] - 1),
                       100 * (10 ** np.sqrt(np.mean(ratio ** 2)) - 1)))
        ax = axes[i, j]
        ax.scatter(mid, 0.2 * spread, c=np.clip(ratio, -VM, VM), cmap=DIV, vmin=-VM, vmax=VM, s=20, marker="s")
        ax.set_ylim(4.3, 0.3)
        ax.axvspan(T.wall_z_min, T.wall_z_max, ymin=0.97, ymax=1.0, color="#222222", lw=0)
        ax.set_title(f"{line_label(x)}   max {dstats[-1][2]:+.0f} %, RMS {dstats[-1][3]:.1f} %",
                     loc="left", fontsize=8.5)
    axes[0, j].annotate(title, xy=(0.5, 1.3), xycoords="axes fraction", ha="center",
                        fontsize=12, fontweight="bold")
for ax in axes[:, 0]:
    ax.set_ylabel("pseudo-depth (m)")
for ax in axes[-1]:
    ax.set_xlabel("array midpoint z (m)")
fig.tight_layout(rect=(0, 0.06, 1, 1))
colorbar(fig, DIV, Normalize(-VM, VM), t, ["÷2", "÷1.5", "÷1.2", "same", "×1.2", "×1.5", "×2"],
         "ρa (with wall target) / ρa (reference), same noise   (black bar = z-extent of target)")
fig.savefig(base / "wall_data_change_per_line.png", dpi=170, bbox_inches="tight")
plt.close(fig)

print("Model change (RMS / peak, location):")
for f, x, r, pk, z, dep in stats:
    print(f"  {f:28s} x={x:+.0f}: RMS {r:5.1f} %  peak {pk:+6.1f} % at z={z:.1f} m, depth {dep:.1f} m")
print("Data change (max / RMS):")
for f, x, mx, r in dstats:
    print(f"  {f:28s} x={x:+.0f}: max {mx:+6.1f} %  RMS {r:5.1f} %")
print("chi2:")
for f in summary:
    print("  ", f, {k: v[0] for k, v in summary[f].items()})
