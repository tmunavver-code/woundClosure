# Arbitrary Wound Geometries

Tests of the wound-closure model on five non-circular wounds. The aim is to check that the model closes wounds of arbitrary shape, not only the circular wound of the main simulation (`../runForceClosureStrategy.m`).

All five wounds close completely, with valid tissue topology at every step.

---

## Contents

1. [What is tested](#1-what-is-tested)
2. [Folder structure](#2-folder-structure)
3. [The five geometries](#3-the-five-geometries)
4. [Results](#4-results)
5. [How to run](#5-how-to-run)
6. [Output files](#6-output-files)
7. [How a geometry run differs from the main simulation](#7-how-a-geometry-run-differs-from-the-main-simulation)
8. [Adding a new geometry](#8-adding-a-new-geometry)
9. [Notes](#9-notes)

---

## 1. What is tested

Each run uses exactly the model of the main simulation:

- the same tissue: a periodic 15 x 15 box with 225 cells before wounding, generated with `rng('default')`, so every geometry starts from the same mesh;
- the same parameters (`../SingleCellContractionParameters.m`, `p0 = 4`, fluid regime);
- the same active forces (purse string and crawling, recruited in time) and margin stiffening;
- the same topological events (bulk T1, wound-margin handoffs, corner trims) with the same Bell-threshold and energy rules;
- the same closure detection: the wound is closed when its area is below 0.1% of the initial area and has changed by less than 0.05% of the initial area over the last 50 steps, and the run then stops.

Only the shape of the wound is different. The wound is made by removing every cell whose centre lies inside a polygon. Nothing outside this folder is changed or used to make the wound.

---

## 2. Folder structure

```
arbitrary_geometries/
├── README.md                          this file
├── arbitrary_geometry_1/              rotated ellipse
│   ├── run_arbitrary_geometry.m       driver for this geometry
│   ├── arbitraryWoundPolygon.m        wound outline
│   ├── createArbitraryWound.m         removes the cells inside the outline
│   ├── console.log                    console output of the run
│   └── results/
│       └── arbitrary_geometry_1_<timestamp>/   outputs of the run
├── arbitrary_geometry_2/              rotated square        (same files)
├── arbitrary_geometry_3/              equilateral triangle  (same files)
├── arbitrary_geometry_4/              lobed blob            (same files)
└── arbitrary_geometry_5/              L-shape               (same files)
```

| File | Purpose |
| :--- | :--- |
| `run_arbitrary_geometry.m` | Copy of `runForceClosureStrategy.m`. It builds the wound from this folder's polygon instead of the circle, and saves into this folder's `results/`. Everything else (model, parameters, closure detection, plots, logs) is unchanged. |
| `arbitraryWoundPolygon.m` | Returns `poly`, the wound outline as an `N x 2` list of vertices in box coordinates (box `0..15 x 0..15`), and `description`, a one-line name used in titles and the console. |
| `createArbitraryWound.m` | Computes the barycenter of every cell (with periodic unwrapping of its vertices), removes all cells whose barycenter lies inside `poly` (`inpolygon`), and rebuilds the cell list, areas, perimeters and the vertex-to-cell map. |
| `console.log` | Full console output of the run (event messages, progress every 100 steps, closure step, summary). Written by the Terminal command of Section 5. |
| `results/arbitrary_geometry_N_<timestamp>/` | All outputs of the run (Section 6). |

---

## 3. The five geometries

All wounds are placed near the centre of the box, away from its edges, and are roughly comparable in size to the circular wound of radius 2 (area about 12.6).

| # | Shape | Definition in `arbitraryWoundPolygon.m` | Centre | Polygon vertices |
| :--- | :--- | :--- | :--- | :--- |
| 1 | Rotated ellipse | semi-axes `a = 3.0`, `b = 1.4`, rotated by 20 deg | (7.5, 7.5) | 119 |
| 2 | Rotated square | side 3.6, rotated by 30 deg | (7.5, 7.5) | 4 |
| 3 | Equilateral triangle | side 5.4, one corner pointing up | (7.5, 7.3) | 3 |
| 4 | Lobed blob | radius `r(t) = 2.1 (1 + 0.3 cos 3t + 0.12 sin 5t)` | (7.5, 7.5) | 179 |
| 5 | L-shape (non-convex) | corners (5,5), (10,5), (10,7.2), (7.2,7.2), (7.2,10), (5,10); arm width 2.2 | - | 6 |

Because cells are removed when their centre lies inside the polygon, the actual hole follows the cell boundaries and is slightly irregular; `initial_state.png` of each run shows the intended polygon as a dashed line over the wounded tissue.

---

## 4. Results

| # | Shape | Cells removed | Cells left | Initial wound area | Margin cells | Closed at step (time) | Area at closure | Handoffs | Corner trims | Bulk T1 | Energy |
| :--- | :--- | ---: | ---: | ---: | :--- | :--- | ---: | ---: | ---: | ---: | :--- |
| ref | Circle, radius 2 (main simulation) | 12 | 213 | 12.33 | 15 -> 5 | 580 (5.80) | 0.0129% | 10 | 9 | 16 | 105.2 -> 28.4 |
| 1 | Rotated ellipse | 14 | 211 | 13.95 | 19 -> 5 | 583 (5.83) | 0.0114% | 14 | 12 | 20 | 124.8 -> 28.4 |
| 2 | Rotated square | 13 | 212 | 13.68 | 18 -> 5 | 543 (5.43) | 0.0030% | 13 | 11 | 9 | 120.2 -> 28.4 |
| 3 | Equilateral triangle | 11 | 214 | 11.17 | 14 -> 5 | 559 (5.59) | 0.0085% | 9 | 8 | 14 | 100.3 -> 28.0 |
| 4 | Lobed blob | 13 | 212 | 13.78 | 18 -> 5 | 604 (6.04) | 0.0057% | 13 | 11 | 18 | 120.1 -> 28.3 |
| 5 | L-shape | 19 | 206 | 19.16 | 21 -> 5 | 642 (6.42) | 0.0066% | 16 | 17 | 23 | 135.4 -> 29.7 |

- **Every wound closes.** All five reach the closure criterion, between steps 543 and 642, with a residual area below 0.012% of the initial area.
- **Margin turnover scales with the wound edge.** Each wound ends with 5 margin cells around the closure point. Wounds with a longer initial edge have more margin cells to lose, and accordingly more handoffs (for example 21 -> 5 cells with 16 handoffs for the L-shape).
- **Larger wounds take longer.** The L-shape, with the largest initial area (19.2) and a concave corner, closes last (step 642); the square, triangle and ellipse close within a few tens of steps of the circle.
- **Topology** is valid at every step of every run (maximum vertex degree 3), and no cells are created or destroyed during closure.
- **Energy.** Each accepted handoff, trim and T1 lowers the energy. The total energy can rise between events while the purse string and margin stiffness are being recruited and crawling is active, as in the main simulation.

---

## 5. How to run

All commands are run from the `2D_VX_model` folder. On macOS the MATLAB executable is `/Applications/MATLAB_<release>.app/bin/matlab`; replace `R2025b` below with your release.

**One geometry, in MATLAB**

```matlab
cd('/path/to/woundclosure/2D_VX_model')
run('arbitrary_geometries/arbitrary_geometry_1/run_arbitrary_geometry.m')
```

**One geometry, from a Terminal** (the output is also saved in `console.log`)

```bash
cd /path/to/woundclosure/2D_VX_model
/Applications/MATLAB_R2025b.app/bin/matlab -batch "run('arbitrary_geometries/arbitrary_geometry_1/run_arbitrary_geometry.m')" 2>&1 | tee arbitrary_geometries/arbitrary_geometry_1/console.log
```

**All five, one after another, from a Terminal**

```bash
cd /path/to/woundclosure/2D_VX_model
for i in 1 2 3 4 5; do /Applications/MATLAB_R2025b.app/bin/matlab -batch "run('arbitrary_geometries/arbitrary_geometry_$i/run_arbitrary_geometry.m')" 2>&1 | tee arbitrary_geometries/arbitrary_geometry_$i/console.log; done
```

Each run takes about 2 minutes and ends with a summary such as

```
Wound closed at step 583
Total T1 transitions: 20
Wound handoffs: 14; corner trims: 12; seals: 0
Maximum vertex degree: 3; all topology checks valid: 1
```

**Options.** These environment variables of the main simulation also work here:

| Variable | Effect |
| :--- | :--- |
| `WOUND_NSTEPS` | maximum number of timesteps (default 1000) |
| `WOUND_CONFIG_JSON` | JSON file of parameter overrides, for example `{"stopAtClosure": false}` to run all steps |
| `WOUND_SAVE_VIDEO` | `1` to record `wound_closure_every_timestep.mp4` (one frame per step) |
| `WOUND_VIDEO_FPS` | video frame rate (default 20) |

Example: `WOUND_SAVE_VIDEO=1 /Applications/MATLAB_R2025b.app/bin/matlab -batch "run('arbitrary_geometries/arbitrary_geometry_5/run_arbitrary_geometry.m')"`.

`WOUND_RUN_TAG` has no effect here (the folder name is always `arbitrary_geometry_N_<timestamp>`), and `WOUND_SAVE_EDGE_FORCES` is not available in these drivers: they were copied from `runForceClosureStrategy.m` before the edge-force plots were added.

---

## 6. Output files

Each run writes `arbitrary_geometry_N/results/arbitrary_geometry_N_<timestamp>/`:

| File | Content |
| :--- | :--- |
| `initial_state.png` | wounded tissue at step 0, margin cells in magenta, target polygon dashed, geometry name in the title |
| `final_state.png` | tissue at the closure step |
| `snapshots/wound_tNNNN.png` | tissue every 50 steps |
| `wound_area_vs_time.png` | wound-loop area as % of its initial value, closure step marked in red |
| `energy_vs_time.png` | mechanical energy vs model time |
| `wound_topology_diagnostics.png` / `.csv` | per-step loop area, area deficit, perimeter, margin cells and edges, vertex degrees, smallest cell area and edge length, topology check |
| `wound_intercalation_events.csv` | per-step record of the margin-event evaluation (candidates, thresholds, accepted handoffs and trims, energy changes) |
| `wound_seal_events.csv` | per-step record of the sealing evaluation (sealing is off) |
| `ka_contractility_every_50_steps.png` / `.csv` | margin area and contractility factors every 50 steps |
| `workspace.mat` | complete MATLAB workspace: parameters, final tissue, all logs, `woundPolygon`, `woundDescription`, `closureStep` |
| `wound_closure_every_timestep.mp4` | video, only with `WOUND_SAVE_VIDEO=1` |

---

## 7. How a geometry run differs from the main simulation

`run_arbitrary_geometry.m` is `runForceClosureStrategy.m` with these changes only:

| Part | `runForceClosureStrategy.m` | `run_arbitrary_geometry.m` |
| :--- | :--- | :--- |
| Wound definition | circle, centre (7.5, 7.5), radius 2 | polygon from `arbitraryWoundPolygon.m` |
| Wound creation | `functions2D/createWound.m` (`'circular'`) | `createArbitraryWound.m` in this folder |
| Paths | run from `2D_VX_model/` | changes to `2D_VX_model/` itself and adds this folder to the path, so it can be started from anywhere with `run(...)` |
| Output folder | `results/force_closure_gradual_intercalation_<timestamp>/` | `arbitrary_geometry_N/results/arbitrary_geometry_N_<timestamp>/` |
| Initial-state plot | tissue and margin cells | also the target polygon (dashed) and the geometry name |
| Edge-force plots | optional (`WOUND_SAVE_EDGE_FORCES=1`) | not included |

The function names `arbitraryWoundPolygon` and `createArbitraryWound` are different from every file in `2D_VX_model/`, so the main code is never shadowed.

---

## 8. Adding a new geometry

1. Copy a folder, for example `arbitrary_geometry_5`, to `arbitrary_geometry_6`. Delete the copied `console.log` and `results/`.
2. In `arbitrary_geometry_6/arbitraryWoundPolygon.m`, set `description` and write the new outline into `poly` (an `N x 2` list of vertices in order around the shape, inside the box `0..15`, preferably at least 2 away from the edges).
3. In `arbitrary_geometry_6/run_arbitrary_geometry.m`, change the line `geomName = 'arbitrary_geometry_5';` to `geomName = 'arbitrary_geometry_6';`.
4. Run it as in Section 5 with `arbitrary_geometry_6`.

Keep the wound a single connected region at least about two cells wide everywhere. A very thin or pinched shape can leave a cell attached to the rest of the tissue only at a corner; the run then stops at once with `Initial wound boundary is not a valid simple loop.`, and the outline needs to be widened.

---

## 9. Notes

- **One MATLAB session per geometry.** The five folders use the same function names; `run_arbitrary_geometry.m` adds its own folder to the MATLAB path. Running several geometries in one MATLAB session can therefore pick up the polygon of an earlier geometry. The Terminal commands above start a fresh session for each geometry; in the MATLAB window, restart MATLAB (or remove the previous folder with `rmpath`) between geometries.
- **Same mesh.** Every geometry starts from the same 225-cell tissue, so differences between runs come only from the wound shape.
- **No wrapping.** The polygons lie inside the box, so the wound does not cross the periodic boundary (`createArbitraryWound.m` uses the plain polygon test on the barycenters).
- **Full model description.** See `../README.md` (Sections 2, 3.5 and 5.6) for the model, the parameters and the main simulation.
