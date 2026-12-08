Arbitrary wound geometry tests (temporary)

Five test runs of the wound-closure simulation with non-circular wounds.
Nothing outside this folder is changed: each arbitrary_geometry_N folder has
  run_arbitrary_geometry.m   copy of runForceClosureStrategy.m that uses the
                             polygon wound below and saves into ./results
  arbitraryWoundPolygon.m    the wound outline (polygon in box coordinates)
  createArbitraryWound.m     removes cells whose centres lie inside the polygon

1 rotated ellipse   2 rotated square   3 triangle   4 lobed blob   5 L-shape

Run from Terminal (one geometry):
  cd ~/Desktop/woundclosure/2D_VX_model
  /Applications/MATLAB_R2025b.app/bin/matlab -batch "run('arbitrary_geometries/arbitrary_geometry_1/run_arbitrary_geometry.m')"
