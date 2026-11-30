---
title: "Tunnel effect on 2D ERT inversion of tunnel-floor lines"
subtitle: "3D synthetic study: symmetric forward model, 3D vs 2D geometric factors, 2D inversion artifacts, and targets behind the tunnel wall"
date: "30 November 2026"
---

# Summary

Electrical resistivity lines laid on the floor of a tunnel are usually inverted with standard 2D software, which assumes the electrodes sit on the flat surface of an infinite half-space. In a tunnel this assumption is wrong: the floor is only about 5 m wide and rock surrounds the opening on all sides. This study quantifies that error ("tunnel effect") with a 3D synthetic experiment: five parallel dipole-dipole lines on the floor of a horseshoe tunnel are simulated in 3D and each line is then inverted in 2D, exactly as field data would be.

Main findings:

- The tunnel changes the geometric factor substantially. For a homogeneous 1000 Ωm rock, the apparent resistivity computed with the 2D half-space geometric factor drops to 600–640 Ωm for the longest arrays (−36 to −40 %), on every line.
- Lines close to the tunnel walls are clearly more affected. On the lines 0.46 m from the wall (x = ±2 m), apparent resistivity is already 7–17 % too low for the shortest arrays, and the median error is 24 %, against 7 % on the centre line.
- The 2D inversion fits the distorted data well (χ² ≈ 0.6–1.0 in the homogeneous case), so the misfit gives no warning. The tunnel effect appears instead as a false decrease of resistivity with depth (about ÷1.6 to ÷2 below 3 m) on all lines, and close to the floor on the edge lines (about 30 % error in the top 3 m, against 14 % on the centre line).
- A 10 Ωm target 1–4 m below the floor is recovered on every line, but on the edge lines it appears weaker (about 40 Ωm against 21–24 Ωm on the three central lines) and is surrounded by broad false lows of about 500 Ωm.
- A conductive body in the rock behind one tunnel wall (1 Ωm) appears in 2D as a false target below the floor: a 115 Ωm body at about 1.6 m depth on the line next to that wall, fitted to the noise level. Its apparent depth increases with distance from the wall (about 4.4 m on the line 3.5 m away). A very resistive body (100,000 Ωm) at the same place has a much smaller effect (at most +46 %, only on the nearest line).

Several problems in the first version of the model hid the tunnel effect or made mirror lines give different results. They were fixed, and are listed under "Verification and problems fixed" because they matter for any similar modelling.

# Objective

The experiment answers three questions:

1. How different is the true (3D) geometric factor of a dipole-dipole array on a tunnel floor from the half-space factor that 2D inversion software assumes?
2. Does this difference depend on where the line is placed across the floor, in particular close to the walls?
3. What artifacts does it produce in a standard 2D inversion, both for homogeneous rock and in the presence of a conductive target?

Because the tunnel and the target are symmetric about the tunnel axis, lines at x = −a and x = +a must give identical data. This symmetry is used as a check of the numerical modelling.

# Model

## Geometry

The tunnel has a horseshoe cross-section: a circular arc of radius 3 m spanning 250°, closed by a flat floor at y = −1.72 m. The floor is 4.91 m wide (corners at x = ±2.457 m). The tunnel runs along the z axis and is treated as infinitely long (the model extends 200 m on each side of the survey).

![Model geometry. (a) Cross-section with the five floor lines (x = −2 … +2 m) and the conductive target. The shaded ring is only a mesh-refinement zone and has the background resistivity. (b) Long section along one floor line.](fig_model_geometry.png){width=16.5cm}

| Item | Value |
|---|---|
| Tunnel | horseshoe, radius 3 m, 250° arc, floor width 4.91 m, air (insulating) |
| Background rock | 1000 Ωm |
| Conductive target | 10 Ωm block, 4.4 m wide (x = −2.2 … 2.2 m), 1–4 m below the floor, z = 32.8–37.2 m |
| Lines | 5 lines at x = −2, −1, 0, +1, +2 m (0.46, 1.46, 2.46, 1.46, 0.46 m from the wall) |
| Electrodes | 21 per line, 1 m spacing, z = 25–45 m, placed exactly on the floor |
| Ground surface | 31.7 m above the floor (free surface) |

Two models are run with the same geometry: **homogeneous** (1000 Ωm everywhere; isolates the tunnel effect) and **with anomaly** (10 Ωm target). A third set of models, with a target against one tunnel wall (hatched in the figure), is described in the section "Targets against the tunnel wall".

# Numerical forward modelling

## Mesh

The 3D mesh is built by extruding a 2D cross-section mesh along the tunnel axis (pyGIMLi).

- **Mirror-symmetric cross-section.** Only the half x ≥ 0 is meshed and then mirrored, so every node has an exact partner at −x. The electrode positions of all five lines are always mesh nodes on the floor, so the mesh is identical whichever lines are simulated.
- **Resolution.** Cells of at most 0.1 m² in a 4.5 m shell around the tunnel and in a 6 m × 6 m zone below the floor; 0.2 m slices along the tunnel for z = 20–50 m, growing by a factor 1.3 outside.
- **Domain.** x = ±200 m, 200 m below the tunnel, z = −165 … 235 m. The surface boundary is insulating (Neumann); all other outer faces, including the tunnel ends, use mixed boundary conditions.
- **Size.** 3,798 triangles × 193 slices = 729,216 prisms. One 3D forward run for all five lines takes about 2 minutes.

## Synthetic data

- Array: dipole-dipole, 171 readings per line (855 in total), simulated together in one 3D run.
- Forward output: transfer resistance R = U/I for every reading.
- **Apparent resistivity:** ρa = k₂D · R, where k₂D is the analytical geometric factor of a flat half-space, i.e. exactly what a field crew and the 2D inversion would use. The tunnel effect therefore stays in the data.
- Noise: 3 % relative plus 0.1 mV absolute (for 1 A), Gaussian. Each line has its own random seed, which depends only on the line position, so a line gets the same noise whether it is simulated alone or with the others.

![Synthetic apparent resistivity (half-space geometric factor, with noise) for the centre line (x = 0) and an edge line (x = +2 m). Left: homogeneous 1000 Ωm rock. Right: with the 10 Ωm target.](fig_data_pseudosections.png){width=16.5cm}

Even without any target, the apparent resistivity is not 1000 Ωm: it falls to 611 Ωm (centre line) and 562 Ωm (edge line) for the largest arrays.

## Verification and problems fixed

The forward modelling was checked against analytical solutions and against the model symmetry. Three problems were found in the first version and corrected:

| Problem | Effect | Fix |
|---|---|---|
| Geometric factor computed numerically on the tunnel mesh (pyGIMLi default in `simulate`) | The tunnel effect is divided out of the data: a homogeneous model gives exactly 1000 Ωm on every line, so no tunnel artifacts can appear | Use the analytical half-space factor, as in the field |
| Singularity removal (pyGIMLi default) assumes the vertical axis is z with the surface at z = 0; here the vertical axis is y | Flat half-space test 24 % wrong | Simulate without singularity removal, with a finer mesh |
| Small domain (±30 m, tunnel ends 25 m from the electrodes, insulating) | Half-space test up to 14 % wrong for long arrays | Domain ±200 m with mixed boundary conditions |
| Unstructured, non-symmetric mesh that also changed with the number of lines | Mirror lines differed by up to 3.6 %; the same line differed by up to 2.2 % between a 1-line and a 5-line run | Mirror-symmetric mesh with all electrode nodes always present |
| One noise vector drawn for the whole data set | A line got different noise depending on which other lines were simulated | Per-line noise seed |

Results of the checks after the fixes:

| Check | Result |
|---|---|
| Flat half-space, analytical vs numerical (same mesh settings) | mean error 0.33 %, max 0.73 % |
| Mirror lines x = −2 vs +2 and −1 vs +1 (noise-free) | identical (0.0000 %) |
| Line x = 0 simulated alone vs with all five lines | identical (0.0000 %) |

# 3D tunnel vs 2D half-space geometric factor

For every reading, the 3D geometric factor of the tunnel was computed as k₃D = 1 / R(1 Ωm homogeneous) and compared with the analytical half-space factor k₂D. The ratio k₂D / k₃D is the apparent resistivity that homogeneous rock of resistivity ρ shows in 2D processing, divided by ρ. A value of 1 means no tunnel effect; 0.5 is the full-space limit (electrodes buried in infinite rock).

![(a) 3D tunnel geometric factor against the 2D half-space factor for all readings. (b) Ratio k₂D / k₃D against array spread; lines show the median per spread. Lines at −x are identical to +x by symmetry.](geometric_factor_3D_vs_2D.png){width=16.5cm}

| Line | Distance from wall | k₂D / k₃D min | median | max |
|---|---|---|---|---|
| x = 0 (centre) | 2.46 m | 0.64 | 0.93 | 0.99 |
| x = ±1 m | 1.46 m | 0.63 | 0.89 | 0.99 |
| x = ±2 m | 0.46 m | 0.60 | 0.76 | 0.93 |

- For all lines the ratio falls from about 1 towards the full-space limit as the array grows: long arrays "see" rock on both sides and above the floor level, which the half-space model does not have.
- The centre line stays within 1–5 % of the half-space value up to about 6 m spread. The edge lines are already 7–17 % low for the shortest arrays (3–5 m spread), up to 16 % below the centre line; the gap narrows to about 4 % for the longest arrays, where all lines approach the full-space limit.

# 2D inversion

Each line was inverted separately with the pyGIMLi ERT manager, treating the floor as the flat surface of a half-space: dipole-dipole data with the half-space geometric factor, 3 % data error, regularisation λ = 20, parameter depth 6 m, maximum cell size 0.3 m.

## Inverted models

![Inverted resistivity for every line, on a common log scale. Left: homogeneous 1000 Ωm rock (tunnel effect only). Right: with the 10 Ωm target (dashed box).](inversion_models_per_line.png){width=16.5cm}

| Line | Homogeneous χ² | RMS | With anomaly χ² | RMS |
|---|---|---|---|---|
| x = −2 m | 0.61 | 2.3 % | 1.27 | 3.4 % |
| x = −1 m | 0.94 | 2.9 % | 3.06 | 5.3 % |
| x = 0 | 0.69 | 2.5 % | 3.10 | 5.3 % |
| x = +1 m | 0.96 | 2.9 % | 3.05 | 5.3 % |
| x = +2 m | 0.86 | 2.8 % | 1.36 | 3.5 % |

Mirror lines give almost the same misfit; the small differences come only from their different noise.

## Difference from the true model

![Ratio of inverted to true resistivity for every line. Blue: inversion too conductive; red: too resistive. The dashed box is the true target.](inversion_difference_from_true.png){width=16.5cm}

Background misfit, i.e. the area-weighted RMS of log₁₀(ρ_inverted / ρ_true) outside the target, expressed as a percentage, for z = 25–45 m:

| Line | Homogeneous 0–3 m | Homogeneous 3–6 m | With anomaly 0–3 m | With anomaly 3–6 m |
|---|---|---|---|---|
| x = ±2 m (0.46 m from wall) | 29–30 % | 61–65 % | 47–48 % | 43–45 % |
| x = ±1 m | 14–17 % | 56–60 % | 44–45 % | 70 % |
| x = 0 (centre) | 14 % | 58 % | 46 % | 86 % |

**Homogeneous rock (tunnel effect only).**

- Every line is too conductive at depth, about ÷1.6 to ÷2 below 3 m. This comes from the long arrays, which are affected on every line.
- The edge lines are clearly worse near the floor: on x = ±2 m the false low starts at about 0.5 m depth and the error in the top 3 m is about 30 %, against 14 % on the centre line, where the top 2.5 m stays close to the true value.
- All inversions fit the data to the noise level (χ² < 1). A 2D model can explain the tunnel effect as a smooth decrease of resistivity with depth, so the misfit does not reveal the problem.

**With the conductive target.**

- The target is found on every line at the correct position (z ≈ 32.5–37.5 m, 1–3.5 m below the floor). Its minimum resistivity is 21–24 Ωm on the three central lines and about 40 Ωm on the edge lines (true 10 Ωm).
- On the centre lines the inversion overshoots below the target (×2–3 too resistive); this is a usual smoothing artifact and not related to the tunnel.
- On the edge lines the overshoot is weaker and both flanks of the target become strongly too conductive (about ÷2, about 500 Ωm). The lower deep misfit on the edge lines (43–45 %) is the conductive tunnel bias partly cancelling the resistive overshoot, not better imaging.

# Targets against the tunnel wall

## Purpose and setup

Floor lines are also sensitive to rock that is not below the floor. This test shows what a body against the tunnel wall, i.e. beside and above the floor level, does to the 2D sections.

- **Target:** a block in the rock against the +x wall only, 1 m thick, from the floor corner up to 35° on the arch (about 1.7 m above the floor), 4.4 m long along the tunnel (z = 32.8–37.2 m, centred on the lines).
- **Cases:** resistive target 100,000 Ωm and conductive target 1 Ωm, both in homogeneous 1000 Ωm rock with no floor target.
- **Reference:** a homogeneous run on the same mesh and with the same noise for each line. Each case is compared with this reference, so all differences come from the wall target alone and the tunnel effect cancels out.
- **Mesh:** the outline of the block is meshed on both sides of the tunnel, so the mesh stays mirror-symmetric, but the target resistivity is given only on the +x side. Lines at −x and +x therefore differ only because of the target.

## Effect on the data

![Apparent resistivity with the wall target divided by the reference, for every line. The black bar marks the z-extent of the target. Same noise in both runs, so the ratio shows the target effect.](wall_data_change_per_line.png){width=16.5cm}

| Line | Distance from target wall | Resistive: max change | RMS | Conductive: max change | RMS |
|---|---|---|---|---|---|
| x = −2 m | 4.46 m | +2 % | 0.8 % | −4 % | 2.1 % |
| x = −1 m | 3.46 m | +3 % | 1.5 % | −7 % | 3.8 % |
| x = 0 | 2.46 m | +5 % | 2.5 % | −11 % | 6.5 % |
| x = +1 m | 1.46 m | +12 % | 4.7 % | −22 % | 12.7 % |
| x = +2 m | 0.46 m | +42 % | 10.6 % | −60 % | 50.0 % |

The effect decays quickly with distance from the target wall. Beyond about 3.5 m it is at or below the 3 % noise level for the resistive target and only a few percent for the conductive target.

## Effect on the inverted models

![Inverted models for every line. Left: homogeneous reference. Middle: resistive wall target. Right: conductive wall target. The black bar marks the z-extent of the target.](wall_models_per_line.png){width=16.5cm}

![Inverted model with the wall target divided by the reference inverted model, for every line.](wall_model_change_per_line.png){width=16.5cm}

| Line | Resistive: peak change (depth) | Conductive: peak change (depth) | Conductive: χ² | Conductive: min ρ |
|---|---|---|---|---|
| x = −2 m | +4 % (5.8 m) | +18 % (line end) | 0.64 | 522 Ωm |
| x = −1 m | +7 % (5.8 m) | −20 % (4.4 m) | 0.74 | 503 Ωm |
| x = 0 | +10 % (3.6 m) | −34 % (3.6 m) | 0.63 | 406 Ωm |
| x = +1 m | +18 % (2.5 m) | −54 % (2.5 m) | 0.70 | 396 Ωm |
| x = +2 m | +46 % (1.2 m) | −85 % (1.6 m) | 1.72 | 115 Ωm |

The reference minimum resistivity is 480–553 Ωm on all lines (the tunnel effect at depth).

- **Conductive wall target.** It produces a convincing false target below the floor. On the line next to the target wall (x = +2 m) the inversion shows a 115 Ωm body 1–2.5 m below the floor, directly under the wall target, and the data are fitted almost to the noise level (χ² = 1.7). The false body appears deeper on lines further from the wall: about 1.6 m on x = +2 m, 2.5 m on x = +1 m, 3.6 m on the centre line and 4.4 m on x = −1 m. The 2D inversion converts sideways distance into depth.
- **Resistive wall target.** Its effect is much smaller: a resistive zone of +25–46 % at 1–2 m depth under x = +2 m, and less than 10 % beyond 1.5 m from the wall. Current already cannot flow through the tunnel, so an additional insulator next to it changes the current paths very little.
- **Lines on the far side.** The lines near the opposite wall change by only a few percent, within or close to the noise.

## How to recognise a wall target

A real target below the floor appears at about the same depth on all floor lines and symmetrically on lines at the same distance from the centre. A target behind one wall appears strongest on the line next to that wall, moves deeper on lines further away, and does not appear on the lines near the opposite wall. Comparing parallel lines is therefore the simplest way to separate the two.

# Conclusions

1. The tunnel effect on floor lines is large: up to about −40 % in apparent resistivity for the longest dipole-dipole arrays of a 20 m line on a 5 m wide floor, for every line position.
2. Lines close to the walls are affected much more and already at short arrays. Within 0.5 m of the wall the median apparent-resistivity error is about 24 % (7 % at the centre).
3. Standard 2D inversion absorbs the tunnel effect without a misfit penalty and turns it into a false conductive trend with depth (all lines) and a false conductive layer near the floor (edge lines). These artifacts can be mistaken for real geology.
4. A real target is still detected, but its contrast is under-estimated and its surroundings are distorted on lines close to the walls.
5. Conductive bodies behind the tunnel wall are imaged by the nearest floor line as false targets below the floor, with apparent depth increasing with distance from the wall. Resistive bodies at the same place have a much smaller effect. Parallel lines across the floor make it possible to tell wall targets from real floor targets.
6. Practical consequences: lines should be placed near the tunnel centre where possible; the deeper part of 2D sections from tunnel floors should be interpreted with caution; and data can be corrected by replacing the half-space factor with the 3D tunnel factor k₃D (or the tunnel geometry can be included in a 2.5D/3D inversion). With k₃D the homogeneous data return exactly the true resistivity on every line.

# Reproducing the results

All scripts are in the project repository (`seisertpy`):

| Script | Purpose |
|---|---|
| `test101_10d.py` | Mesh, 3D forward modelling, noise and 2D inversion of all lines. Switches: `include_anomaly` (floor target on/off), `wall_target` (`None`, `"resistive"`, `"conductive"`), `geom_factor` (`"analytical"` keeps the tunnel effect, `"numerical"` removes it) and `output_subdir`. |
| `plot_geometric_factors.py` | 3D vs 2D geometric factor figure |
| `plot_inversion_models.py` | Inverted models per line |
| `plot_inversion_differences.py` | Inverted / true model per line and background misfit |
| `plot_wall_targets.py` | Wall-target study: data change, inverted models and model change relative to the reference |
| `report/make_report_figures.py` | Geometry and pseudosection figures of this report |

Software: pyGIMLi 1.5.5. Runtime: about 2 minutes per 3D forward run, and a few minutes for the five 2D inversions.
