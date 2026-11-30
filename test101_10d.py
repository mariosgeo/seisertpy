import os
from pathlib import Path
import pygimli as pg
import pygimli.meshtools as mt
import numpy as np
import pygimli.physics.ert as ert
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

# ==========================================
# ΠΑΡΑΜΕΤΡΟΙ
# ==========================================
tunnel_radius = 3.0
deg = 250                     # άνοιγμα τόξου (πέταλο)
ref_radius = 4.5              # ακτίνα πυκνωμένου κελύφους

# Θέσεις ηλεκτροδίων που ΕΝΣΩΜΑΤΩΝΟΝΤΑΙ ΠΑΝΤΑ στο πλέγμα (ίδιο πλέγμα σε κάθε σενάριο).
# Πρέπει να είναι συμμετρικές ως προς x=0.
mesh_x_positions = [-2.0, -1.0, 0.0, 1.0, 2.0]
# Γραμμές που προσομοιώνονται/αντιστρέφονται (υποσύνολο του mesh_x_positions)
floor_x_positions = [-2.0, -1.0, 0.0, 1.0, 2.0]

n_floor_electrodes = 21
floor_z_positions = np.linspace(25, 45, n_floor_electrodes)
z_center = 35.0               # κέντρο διάταξης / ανωμαλίας κατά μήκος της σήραγγας

anomaly_z_min, anomaly_z_max = 32.8, 37.2
include_anomaly = True        # False -> ομογενές μοντέλο: μόνο το "φαινόμενο σήραγγας"

# Στόχος στο πλευρικό τοίχωμα της σήραγγας (πλευρά x > 0): None, "resistive" ή "conductive".
# Η γεωμετρία του υπάρχει ΠΑΝΤΑ στο πλέγμα και στις δύο πλευρές (συμμετρικό πλέγμα),
# αλλά η αντίσταση του στόχου δίνεται μόνο στην πλευρά x > 0.
wall_target = None
wall_target_rho = {"resistive": 1.0e5, "conductive": 1.0}
wall_angle_deg = 35.0         # τομέας από τη γωνία δαπέδου (-35°) έως +35° (ύψος ~1.7 m)
wall_thickness = 1.0          # πάχος μέσα στο πέτρωμα (m)
wall_z_min, wall_z_max = 32.8, 37.2

output_subdir = ""            # υποφάκελος εξόδου (π.χ. "wall_study")

# Γεωμετρικός συντελεστής για τη μετατροπή R -> rhoa:
#   "analytical": επίπεδος ημιχώρος (ό,τι υποθέτει η 2D αντιστροφή, όπως στο πεδίο)
#                 -> το φαινόμενο της σήραγγας ΠΑΡΑΜΕΝΕΙ στα δεδομένα
#   "numerical" : k από το 3D μοντέλο της σήραγγας -> το φαινόμενο σήραγγας ΑΦΑΙΡΕΙΤΑΙ
geom_factor = "analytical"

# Μέγεθος κόσμου: η σήραγγα είναι "άπειρη" κατά z, τα εξωτερικά όρια μακριά (mixed BC)
world_half_width = 200.0      # |x| και βάθος κάτω από τη σήραγγα
surface_y = 30.0              # ελεύθερη επιφάνεια εδάφους (Neumann) πάνω από τη σήραγγα
z_extent = 200.0              # έκταση μοντέλου ± από z_center
dz_core = 0.2                 # πάχος τομών στην περιοχή των ηλεκτροδίων
fine_area = 0.1               # μέγιστο εμβαδόν κελιών κοντά στο δάπεδο

noise_level = 0.03            # σχετικός θόρυβος
noise_abs_u = 1e-4            # απόλυτος θόρυβος τάσης (V, για I=1A)
noise_seed = 42

start_rad = np.radians(90 - deg / 2)
floor_y = tunnel_radius * np.sin(start_rad)          # y του δαπέδου
ref_floor_y = ref_radius * np.sin(start_rad)
anom_top = floor_y - 1.0
anom_bot = floor_y - 4.0
fine_box_bot = floor_y - 6.0


# ==========================================
# ΣΥΜΜΕΤΡΙΚΟ 2D MESH (μισό πλέγμα x>=0 + κατοπτρισμός)
# ==========================================
def _build_half_mesh(elec_abs_x, quality=32):
    """2D πλέγμα μόνο για x >= 0. Τα ηλεκτρόδια είναι κόμβοι ΠΑΝΩ στο δάπεδο."""
    W = world_half_width
    plc = pg.Mesh(2)

    def polyline(pts, marker):
        nodes = [plc.createNodeWithCheck(pg.Pos(p[0], p[1])) for p in pts]
        for n1, n2 in zip(nodes[:-1], nodes[1:]):
            plc.createEdge(n1, n2, marker)

    n_arc = 30
    wall_rad = np.radians(wall_angle_deg)
    # από την κορυφή προς τη γωνία δαπέδου, με κόμβο και στη γωνία του στόχου τοιχώματος
    ang = np.unique(np.r_[np.linspace(np.pi / 2, start_rad, n_arc), wall_rad])[::-1]

    # Κόσμος (μισός): κάτω/δεξιά mixed (-2), πάνω επιφάνεια (-1)
    polyline([[0, -W], [W, -W], [W, surface_y]], -2)
    polyline([[W, surface_y], [0, surface_y]], -1)

    # Ενδιάμεσο κουτί (μεταβατική πύκνωση)
    polyline([[0, -15], [15, -15], [15, 15], [0, 15]], 0)

    # Σήραγγα: τόξο + δάπεδο με τα ηλεκτρόδια ως κόμβους
    corner_x = tunnel_radius * np.cos(start_rad)
    floor_pts = [[corner_x, floor_y]] + [[x, floor_y] for x in sorted(elec_abs_x, reverse=True)]
    if floor_pts[-1][0] != 0.0:
        floor_pts.append([0.0, floor_y])
    polyline([[tunnel_radius * np.cos(a), tunnel_radius * np.sin(a)] for a in ang] + floor_pts, 1)

    # Κέλυφος πύκνωσης
    polyline([[ref_radius * np.cos(a), ref_radius * np.sin(a)] for a in ang]
             + [[0.0, ref_floor_y]], 0)

    # Στόχος τοιχώματος: δακτυλιοειδής τομέας r = R .. R + wall_thickness, γωνίες start_rad .. wall_rad
    r_w = tunnel_radius + wall_thickness
    w_ang = ang[ang <= wall_rad + 1e-12]
    polyline([[tunnel_radius * np.cos(wall_rad), tunnel_radius * np.sin(wall_rad)]]
             + [[r_w * np.cos(a), r_w * np.sin(a)] for a in w_ang]
             + [[tunnel_radius * np.cos(start_rad), tunnel_radius * np.sin(start_rad)]], 0)

    # Ανωμαλία (μισή) + λεπτό κουτί κάτω από το δάπεδο που τη περιβάλλει
    polyline([[0, anom_top], [2.2, anom_top], [2.2, anom_bot], [0, anom_bot]], 0)
    polyline([[2.2, anom_top], [6.0, anom_top], [6.0, fine_box_bot], [0, fine_box_bot]], 0)

    # Άξονας συμμετρίας x=0 με όλα τα σημεία τομής
    axis_y = sorted([-W, -15, fine_box_bot, anom_bot, anom_top, ref_floor_y, floor_y,
                     tunnel_radius, ref_radius, 15, surface_y])
    polyline([[0, y] for y in axis_y], 0)

    plc.addRegionMarker(pg.Pos(W / 2, -W / 2), 1, area=W * W / 40)    # Μακρινό background
    plc.addRegionMarker(pg.Pos(10, 0), 1, area=2.0)                    # Ενδιάμεσο κουτί
    plc.addRegionMarker(pg.Pos(4.0, anom_bot), 1, area=fine_area)      # Λεπτό κουτί κάτω από το δάπεδο
    plc.addRegionMarker(pg.Pos(0.5, (tunnel_radius + ref_radius) / 2), 2,
                        area=fine_area)                                # Refined rock shell
    plc.addRegionMarker(pg.Pos(1.0, anom_top - 1.5), 3, area=fine_area)  # Anomaly
    mid_w = (start_rad + wall_rad) / 2
    plc.addRegionMarker(pg.Pos((tunnel_radius + wall_thickness / 2) * np.cos(mid_w),
                               (tunnel_radius + wall_thickness / 2) * np.sin(mid_w)), 4,
                        area=fine_area)                                # Στόχος τοιχώματος
    plc.addHoleMarker(pg.Pos(0.5, 0.0))                                # Σήραγγα (κενό)

    return mt.createMesh(plc, quality=quality)


def _mirror_merge(half):
    """Ενώνει το μισό πλέγμα με το κατοπτρικό του ως προς x=0."""
    W = world_half_width
    m = pg.Mesh(2)
    ids_r = [m.createNodeWithCheck(n.pos()).id() for n in half.nodes()]
    ids_l = [m.createNodeWithCheck(pg.Pos(-n.pos().x(), n.pos().y())).id()
             for n in half.nodes()]
    for c in half.cells():
        nid = [n.id() for n in c.nodes()]
        m.createCell([ids_r[i] for i in nid], c.marker())
        # σωστός προσανατολισμός· ο στόχος τοιχώματος υπάρχει μόνο στην πλευρά x > 0
        m.createCell([ids_l[i] for i in reversed(nid)], 2 if c.marker() == 4 else c.marker())
    m.createNeighborInfos()

    # Δείκτες ορίων: επιφάνεια -1, υπόλοιπα όρια κόσμου -2 (mixed), τοίχωμα σήραγγας 1, εσωτερικά 0
    for b in m.boundaries():
        if b.leftCell() is not None and b.rightCell() is not None:
            b.setMarker(0)
            continue
        c = b.center()
        if abs(c.y() - surface_y) < 1e-6:
            b.setMarker(-1)
        elif abs(abs(c.x()) - W) < 1e-6 or abs(c.y() + W) < 1e-6:
            b.setMarker(-2)
        else:
            b.setMarker(1)
    return m


def build_mesh_2d(x_positions=mesh_x_positions):
    xs = np.asarray(x_positions, dtype=float)
    if not np.allclose(np.sort(xs), np.sort(-xs)):
        raise ValueError("mesh_x_positions πρέπει να είναι συμμετρικές ως προς x=0")
    corner_x = tunnel_radius * np.cos(start_rad)
    if np.any(np.abs(xs) >= corner_x):
        raise ValueError(f"Τα ηλεκτρόδια πρέπει να είναι εντός |x| < {corner_x:.3f}")
    abs_x = sorted(set(np.abs(xs).tolist()))
    return _mirror_merge(_build_half_mesh(abs_x))


def build_z_slices(dz=dz_core, half_core=15.0, growth=1.3):
    """Ομοιόμορφες τομές dz γύρω από τα ηλεκτρόδια, προοδευτικά αραιότερες έως ±z_extent.
    Συμμετρικές ως προς z_center."""
    offs = list(np.arange(0.0, half_core + dz / 2, dz))
    step = dz
    while offs[-1] < z_extent:
        step *= growth
        offs.append(min(offs[-1] + step, z_extent))
    offs = np.array(offs)
    zs = np.concatenate([z_center - offs, z_center + offs, floor_z_positions,
                         [anomaly_z_min, anomaly_z_max]])
    return np.unique(np.round(zs, 6))


def build_mesh_3d(mesh_2d=None, z_slices=None):
    mesh_2d = build_mesh_2d() if mesh_2d is None else mesh_2d
    z_slices = build_z_slices() if z_slices is None else z_slices
    mesh_3d = mt.extrudeMesh(mesh_2d, a=z_slices)
    for cell in mesh_3d.cells():
        if cell.marker() == 3:
            z = cell.center().z()
            if z < anomaly_z_min or z > anomaly_z_max:
                cell.setMarker(1)
        elif cell.marker() == 4:
            z = cell.center().z()
            if z < wall_z_min or z > wall_z_max:
                cell.setMarker(2)
    # Άκρα του μοντέλου κατά z: mixed BC (η σήραγγα συνεχίζεται)
    mesh_3d.createNeighbourInfos()
    zmin, zmax = z_slices[0], z_slices[-1]
    for b in mesh_3d.boundaries():
        if b.outside():
            z = b.center().z()
            if abs(z - zmin) < 1e-6 or abs(z - zmax) < 1e-6:
                b.setMarker(-2)
    return mesh_3d


def build_scheme(x_positions):
    """Ένα scheme με όλες τις γραμμές. Επιστρέφει scheme και (sensors, start, end) ανά γραμμή."""
    scheme = pg.DataContainerERT()
    line_info, offset = [], 0
    for x in x_positions:
        line = [[x, floor_y, z] for z in floor_z_positions]
        for pos in line:
            scheme.createSensor(pos)
        ls = ert.createData(elecs=line, schemeName='dd')
        start = scheme.size()
        for i in range(ls.size()):
            scheme.createFourPointData(scheme.size(),
                                       *[int(ls(k)[i]) + offset for k in 'abmn'])
        line_info.append((line, start, scheme.size()))
        offset += len(line)
    return scheme, line_info


def line_data_2d(line_sensors_3d):
    """2D scheme της γραμμής (z -> οριζόντια, y -> κατακόρυφη) με αναλυτικό k ημιχώρου."""
    sub = ert.createData(elecs=[[s[2], s[1]] for s in line_sensors_3d], schemeName='dd')
    sub['k'] = ert.createGeometricFactors(sub, numerical=False)
    return sub


def simulate_resistance(mesh_3d, scheme, res):
    """Αντιστάσεις μεταφοράς R = U/I από το 3D μοντέλο.
    Χωρίς singularity removal: το αναλυτικό πρωτογενές δυναμικό του pyGIMLi υποθέτει
    κατακόρυφο άξονα z και επιφάνεια z=0, που ΔΕΝ ισχύει εδώ (κατακόρυφος άξονας = y)."""
    d = ert.simulate(mesh_3d, scheme=pg.DataContainerERT(scheme), res=res,
                     calcOnly=True, sr=False, verbose=False)
    return np.array(d['r'])


def add_line_noise(rhoa, r, x_val, rel=noise_level, abs_u=noise_abs_u, seed=noise_seed):
    """Θόρυβος ανά γραμμή με seed που εξαρτάται μόνο από τη θέση x της γραμμής,
    ώστε η ίδια γραμμή να έχει τον ίδιο θόρυβο ανεξάρτητα από το ποιες άλλες
    γραμμές προσομοιώνονται. r: αντίσταση μεταφοράς (U για I=1A)."""
    rhoa = np.asarray(rhoa, dtype=float)
    err = rel + abs_u / np.abs(np.asarray(r))
    rng = np.random.default_rng(seed + int(round(x_val * 1000)) + 100000)
    return rhoa * (1.0 + rng.standard_normal(len(rhoa)) * err), err


def get_rhomap():
    return [
        [1, 1000.0],                                 # Background rock
        [2, 1000.0],                                 # Refined rock shell
        [3, 10.0 if include_anomaly else 1000.0],    # Conductive anomaly
        [4, wall_target_rho[wall_target] if wall_target else 1000.0],  # Wall target (x > 0)
    ]


def main():
    current_dir = Path(__file__).parent
    os.chdir(current_dir)

    tag = f"{'anom' if include_anomaly else 'homog'}_{geom_factor[:3]}k"
    if wall_target:
        tag += f"_wall-{wall_target}"
    output_dir = current_dir / "simulation_3d_forward_2d_inversion_outputs" / output_subdir / tag
    output_dir.mkdir(parents=True, exist_ok=True)

    summary_file_path = output_dir / "inversion_summary_3d_fwd_2d_inv.txt"
    with open(summary_file_path, "w", encoding="utf-8") as f:
        f.write(f"include_anomaly={include_anomaly}  wall_target={wall_target}  geom_factor={geom_factor}\n")
        f.write("Line_Number\tX_Position(m)\tHomog_rhoa_min/mean/max\tChi2_Misfit\tRMS_Error\n")
        f.write("-" * 80 + "\n")

    # ------------------ 3D MESH ------------------
    print("Δημιουργία Συμμετρικού 3D Mesh...")
    mesh_3d = build_mesh_3d()
    print(mesh_3d)
    mesh_3d.exportVTK(str(output_dir / "mesh_3d.vtk"))

    # ------------------ 3D FORWARD ------------------
    scheme, line_info = build_scheme(floor_x_positions)
    print("Εκτέλεση 3D Forward ERT Simulation (χωρίς θόρυβο)...")
    r_model = simulate_resistance(mesh_3d, scheme, get_rhomap())
    r_unit = simulate_resistance(mesh_3d, scheme, 1.0)   # ομογενές 1 Ωm -> αριθμητικό k = 1/r_unit

    # ------------------ 2D ΑΝΤΙΣΤΡΟΦΗ ΑΝΑ ΓΡΑΜΜΗ ------------------
    c_min_val = 100.0
    c_max_val = 1000.0 if include_anomaly else 3000.0

    for line_idx, (line_sensors_3d, start_idx, end_idx) in enumerate(line_info):
        x_val = line_sensors_3d[0][0]
        line_number = line_idx + 1

        print(f"\n==========================================")
        print(f"ΕΚΤΕΛΕΣΗ 2D ΑΝΤΙΣΤΡΟΦΗΣ ΓΙΑ ΤΗ ΓΡΑΜΜΗ {line_number} (x = {x_val:.2f} m)")
        print(f"==========================================")

        sub_data = line_data_2d(line_sensors_3d)
        r = r_model[start_idx:end_idx]
        k_ana = np.array(sub_data['k'])
        k_num = 1.0 / r_unit[start_idx:end_idx]
        k = k_ana if geom_factor == "analytical" else k_num

        # "Φαινόμενο σήραγγας": rhoa ομογενούς 1000 Ωm με αναλυτικό k
        homog = 1000.0 * r_unit[start_idx:end_idx] * k_ana
        print(f"Ομογενές 1000 Ωm, αναλυτικό k: rhoa min/mean/max = "
              f"{homog.min():.0f} / {homog.mean():.0f} / {homog.max():.0f}")

        rhoa_noisy, _ = add_line_noise(r * k, r, x_val)
        sub_data['rhoa'] = rhoa_noisy
        sub_data['k'] = k

        sub_data.markInvalid(sub_data("rhoa") <= 0)
        sub_data.removeInvalid()
        sub_data["err"] = 0.03

        mgr = ert.ERTManager(sub_data)

        inv_res = mgr.invert(sub_data, lam=20, paraDepth=6.0, paraMaxCellSize=0.3, verbose=True)

        chi2_val = mgr.inv.chi2()
        pred_rhoa = mgr.inv.response
        rms_val = np.sqrt(np.mean(((sub_data['rhoa'] - pred_rhoa) / sub_data['rhoa']) ** 2)) * 100

        print(f"--> 2D Inversion | Line {line_number} (x={x_val:.2f}m) | Chi2: {chi2_val:.4f} | RMS Error: {rms_val:.2f}%")

        with open(summary_file_path, "a", encoding="utf-8") as f:
            f.write(f"{line_number}\t\t{x_val:.2f}\t\t{homog.min():.0f}/{homog.mean():.0f}/{homog.max():.0f}"
                    f"\t\t{chi2_val:.4f}\t\t{rms_val:.2f}%\n")

        vtk_filename = output_dir / f"inversion_2d_from_3fwd_line_{line_number}_x_{x_val:.2f}.vtk"
        mgr.paraDomain.addData("Resistivity", inv_res)
        mgr.paraDomain.exportVTK(str(vtk_filename))

        ax, cbar = mgr.showResult(
            cMin=c_min_val,
            cMax=c_max_val,
            logScale=True,
            cMap="jet",
            colorBar=True,
            coverage=1
        )

        if cbar is not None:
            cbar.set_label(r"Resistivity ($\Omega$m)")
        else:
            sm = plt.cm.ScalarMappable(cmap="jet", norm=LogNorm(vmin=c_min_val, vmax=c_max_val))
            sm.set_array([])
            fig = ax.get_figure()
            cbar = fig.colorbar(sm, ax=ax, orientation="vertical", pad=0.02)
            cbar.set_label(r"Resistivity ($\Omega$m)")

        ax.set_xlim(floor_z_positions[0], floor_z_positions[-1])

        current_yticks = ax.get_yticks()
        new_labels = [f"{abs(y - floor_y):.1f}" if y <= floor_y else "" for y in current_yticks]
        ax.set_yticks(current_yticks)
        ax.set_yticklabels(new_labels)

        ax.set_xlabel("Distance along tunnel (z in m)")
        ax.set_ylabel("Depth from floor (m)")
        ax.set_title(f"2D ERT Inversion (3D Fwd) - Line {line_number} (x = {x_val:.2f} m - $\\chi^2$={chi2_val:.2f}, RMS={rms_val:.1f}%)")

        fig = ax.get_figure()
        png_filename = output_dir / f"inversion_2d_line_{line_number}_x_{x_val:.2f}.png"
        pdf_filename = output_dir / f"inversion_2d_line_{line_number}_x_{x_val:.2f}.pdf"

        fig.savefig(png_filename, dpi=300, bbox_inches="tight")
        fig.savefig(pdf_filename, dpi=300, bbox_inches="tight")
        plt.close(fig)
        mgr.saveResult(str(output_dir / f'2d_inversion_result_line_{line_number}'))

    print(f"\nΌλες οι 2D αντιστροφές ολοκληρώθηκαν με επιτυχία!")


if __name__ == "__main__":
    main()
