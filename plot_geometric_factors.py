"""3D (σήραγγα) vs 2D (επίπεδος ημιχώρος) γεωμετρικός συντελεστής ανά γραμμή.

k_3D = 1 / R(ομογενές 1 Ωm) από το 3D μοντέλο της σήραγγας,
k_2D = αναλυτικός k ημιχώρου (ό,τι υποθέτει η 2D αντιστροφή).
Ο λόγος k_2D / k_3D = rhoa_ομογενούς / rho  ->  το "φαινόμενο σήραγγας".

Χρήση: python plot_geometric_factors.py [ru.npy]
  (χωρίς όρισμα τρέχει το 3D forward, ~2 λεπτά)
"""
import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
import test101_10d as T

out_dir = Path(__file__).parent / "simulation_3d_forward_2d_inversion_outputs"
out_dir.mkdir(exist_ok=True)

scheme, info = T.build_scheme(T.mesh_x_positions)
if len(sys.argv) > 1:
    r_unit = np.load(sys.argv[1])
else:
    r_unit = T.simulate_resistance(T.build_mesh_3d(), scheme, 1.0)
    np.save(out_dir / "r_unit_homogeneous_1ohmm.npy", r_unit)

colors = {0.0: "#257de0", 1.0: "#f47230", 2.0: "#00b894"}   # categorical slots 1-3
markers = {0.0: "o", 1.0: "s", 2.0: "^"}
corner = T.tunnel_radius * np.cos(T.start_rad)

rows = []
for line, s, e in info:
    x = line[0][0]
    sd = T.line_data_2d(line)
    k2 = np.abs(np.array(sd["k"]))
    k3 = np.abs(1.0 / r_unit[s:e])
    a, b, m, n = (np.array(sd[t], dtype=int) for t in "abmn")
    spread = (np.max([a, b, m, n], axis=0) - np.min([a, b, m, n], axis=0)).astype(float)
    spread *= np.diff(T.floor_z_positions)[0]
    rows.append((x, k2, k3, spread))

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5.2))
for ax in (ax1, ax2):
    ax.grid(True, color="#e6e6e6", lw=0.8)
    ax.set_axisbelow(True)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)

# (a) k_3D vs k_2D
for x, k2, k3, _ in rows:
    if x < 0:
        continue           # x<0 είναι ταυτόσημες με x>0 (συμμετρία)
    ax1.scatter(k2, k3, s=22, marker=markers[x], color=colors[x], alpha=0.8,
                edgecolor="white", linewidth=0.5,
                label=f"x = ±{x:.0f} m ({corner - x:.2f} m from wall)" if x else "x = 0 m (centre)")
lim = [min(r[1].min() for r in rows) * 0.8, max(r[2].max() for r in rows) * 1.2]
ax1.plot(lim, lim, color="#555555", lw=1.2, ls="--", label="k_3D = k_2D")
ax1.plot(lim, [2 * v for v in lim], color="#9c9c9c", lw=1.0, ls=":", label="k_3D = 2·k_2D (full space)")
ax1.set_xscale("log"); ax1.set_yscale("log"); ax1.set_xlim(lim); ax1.set_ylim(lim)
ax1.set_xlabel("|k| 2D half-space (m)")
ax1.set_ylabel("|k| 3D tunnel (m)")
ax1.set_title("(a) Geometric factor: 3D tunnel vs 2D half-space", loc="left")
ax1.legend(frameon=False, fontsize=9)

# (b) λόγος vs άνοιγμα διάταξης
for x, k2, k3, spread in rows:
    if x < 0:
        continue
    ratio = k2 / k3
    us = np.unique(spread)
    med = [np.median(ratio[spread == u]) for u in us]
    ax2.scatter(spread, ratio, s=14, marker=markers[x], color=colors[x], alpha=0.35, edgecolor="none")
    ax2.plot(us, med, color=colors[x], lw=2, marker=markers[x], ms=5,
             label=f"x = ±{x:.0f} m" if x else "x = 0 m")
ax2.axhline(1.0, color="#555555", lw=1.2, ls="--")
ax2.axhline(0.5, color="#9c9c9c", lw=1.0, ls=":")
ax2.text(22.3, 1.006, "flat half-space", ha="right", va="bottom", fontsize=9, color="#555555")
ax2.text(22.3, 0.506, "full space", ha="right", va="bottom", fontsize=9, color="#555555")
ax2.set_ylim(0.45, 1.05)
ax2.set_xlim(2, 22.5)
ax2.set_xlabel("Array spread |A…N| (m)")
ax2.set_ylabel("k_2D / k_3D  =  ρa(homogeneous) / ρ")
ax2.set_title("(b) Tunnel effect vs array size (line = median)", loc="left")
ax2.legend(frameon=False, fontsize=9, loc="lower left", bbox_to_anchor=(0, 0.08))

fig.suptitle("Dipole-dipole on the tunnel floor: 3D tunnel geometric factor vs 2D half-space "
             "(x = ±1, ±2 identical by symmetry)", fontsize=11)
fig.tight_layout()
png = out_dir / "geometric_factor_3D_vs_2D.png"
fig.savefig(png, dpi=200, bbox_inches="tight")
fig.savefig(png.with_suffix(".pdf"), bbox_inches="tight")
print("saved", png)
for x, k2, k3, _ in rows:
    r = k2 / k3
    print(f"x={x:+.0f}: k2D/k3D min {r.min():.3f} median {np.median(r):.3f} max {r.max():.3f}")
