Arbitrary wound geometry tests

Five runs of the wound-closure simulation with non-circular wounds. The model,
parameters, closure detection and options are exactly those of
runForceClosureStrategy.m; only the wound shape differs. Nothing outside this
folder is used to make the wound.

Each arbitrary_geometry_N folder contains
  run_arbitrary_geometry.m   copy of runForceClosureStrategy.m that builds the
                             wound from the polygon below and saves into
                             ./results/arbitrary_geometry_N_<timestamp>/
  arbitraryWoundPolygon.m    the wound outline (polygon in box coordinates,
                             box 15 x 15) and a one-line description
  createArbitraryWound.m     removes every cell whose centre lies inside the
                             polygon
  console.log                console output of the run
  results/                   outputs (same files as runForceClosureStrategy.m;
                             initial_state.png also shows the polygon, dashed)

Geometries and results (all wounds close completely)
  N  shape                                   margin   closed at  area left
  1  rotated ellipse 3.0 x 1.4, tilted 20 deg 19 -> 5  step 583   0.0114%
  2  square, side 3.6, rotated 30 deg         18 -> 5  step 543   0.0030%
  3  equilateral triangle, side 5.4           14 -> 5  step 559   0.0085%
  4  lobed blob r = 2.1(1+0.3cos3t+0.12sin5t) 18 -> 5  step 604   0.0057%
  5  non-convex L-shape, arm width 2.2        21 -> 5  step 642   0.0066%
  (circular reference wound: 15 -> 5, step 580, 0.0129%)

How to run (from the 2D_VX_model folder)
  MATLAB:    run('arbitrary_geometries/arbitrary_geometry_1/run_arbitrary_geometry.m')
  Terminal:  /Applications/MATLAB_R2025b.app/bin/matlab -batch "run('arbitrary_geometries/arbitrary_geometry_1/run_arbitrary_geometry.m')" 2>&1 | tee arbitrary_geometries/arbitrary_geometry_1/console.log
  All five:  for i in 1 2 3 4 5; do /Applications/MATLAB_R2025b.app/bin/matlab -batch "run('arbitrary_geometries/arbitrary_geometry_$i/run_arbitrary_geometry.m')" 2>&1 | tee arbitrary_geometries/arbitrary_geometry_$i/console.log; done

Run each geometry in its own MATLAB session (as in the commands above): the
five folders use the same function names, so several geometries in one session
can pick up the wrong polygon.

New shape: copy a folder to arbitrary_geometry_6, edit the polygon in
arbitraryWoundPolygon.m and set geomName = 'arbitrary_geometry_6' in
run_arbitrary_geometry.m. The WOUND_* environment variables of
runForceClosureStrategy.m (video, edge forces, step count, JSON overrides) also
work here. Full details: 2D_VX_model/README.md, Sections 3.5 and 5.6.
