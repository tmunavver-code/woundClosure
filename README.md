# Force-Based Vertex Model of Epithelial Wound Closure

B.Tech. project, Department of Applied Mechanics, IIT Delhi.

A two-dimensional vertex model of epithelial wound closure in MATLAB. Polygonal cells move under area and perimeter elasticity, purse-string tension and lamellipodial crawling; neighbour exchanges and wound-margin rearrangements are selected from the local mechanical state and accepted through an energy criterion. The wound boundary is tracked as an ordered loop, and the run ends once the wound has closed. The code can also record a video of the closing wound, plot the tension and pressure forces acting on every cell edge, and run non-circular wound geometries. The implemented mechanics are validated against the Farhadifar et al. (2007) soft/hexagonal phase diagram.

## Repository structure

| Folder | Content |
| :--- | :--- |
| `2D_VX_model/` | Current model, results, arbitrary-geometry tests and phase-diagram validation. See [`2D_VX_model/README.md`](2D_VX_model/README.md) for the full model description, all results, how to run every workflow, every parameter and a description of every file. |
| `2D_VX_model/arbitrary_geometries/` | Five wound-closure tests with non-circular wounds (ellipse, square, triangle, lobed blob, L-shape), each in its own folder with its own driver and results. See [`arbitrary_geometries/README.md`](2D_VX_model/arbitrary_geometries/README.md). |
| `2D_VX_model/results/` | Final 1000-step run (`endsem_btp_results`), run until closure with edge-force vectors, phase-diagram validation and NumPy cross-check. |
| `2D_VX_model_reverted/` | Earlier development version of the model, kept for reference (see its own `README.md`). |

## Requirements

MATLAB R2020a or newer (base MATLAB, no toolboxes). Python 3 with NumPy, pandas and Matplotlib only for the optional NumPy cross-check.

## Quick start

All commands are run from the `2D_VX_model` folder. In MATLAB:

```matlab
cd('2D_VX_model')
runForceClosureStrategy                    % wound-closure simulation, stops at closure
setenv('WOUND_SAVE_VIDEO','1'); runForceClosureStrategy; setenv('WOUND_SAVE_VIDEO','')               % with video
setenv('WOUND_SAVE_EDGE_FORCES','1'); runForceClosureStrategy; setenv('WOUND_SAVE_EDGE_FORCES','')   % with edge-force plots
run('arbitrary_geometries/arbitrary_geometry_1/run_arbitrary_geometry.m')                            % arbitrary wound 1 (of 5)
phaseDiagramValidation                     % phase-diagram validation of the mechanics
```

From a Terminal (macOS; replace the MATLAB path with your installation):

```bash
cd 2D_VX_model
MATLAB=/Applications/MATLAB_R2025b.app/bin/matlab
$MATLAB -batch "runForceClosureStrategy"                                  # wound-closure simulation
WOUND_SAVE_VIDEO=1 $MATLAB -batch "runForceClosureStrategy"               # with video
WOUND_SAVE_EDGE_FORCES=1 $MATLAB -batch "runForceClosureStrategy"         # with edge-force plots
for i in 1 2 3 4 5; do $MATLAB -batch "run('arbitrary_geometries/arbitrary_geometry_$i/run_arbitrary_geometry.m')"; done   # all arbitrary wounds
$MATLAB -batch "phaseDiagramValidation"                                   # phase-diagram validation
```

Results are written to `2D_VX_model/results/` (arbitrary geometries: to `arbitrary_geometry_N/results/`). Section 5 of [`2D_VX_model/README.md`](2D_VX_model/README.md) describes every option and output.
