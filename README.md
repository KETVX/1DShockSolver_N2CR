# 1D Shock Solver Using a collisional-radiative model in pure nitrogen (N2, N, N+, N2+, e-)

1. In MATLAB, set "1DShockSolver" as the current folder.
2. Run N2_5sp_CRM_1D.m. The default setting (mode = 2) runs the
   one-dimensional nitrogen shock calculation using the
   collisional-radiative model.
3. When the calculation finishes, the post-shock profiles are saved
   in Data/Relaxation_N2CR.mat as the Gas structure.

Input settings

Edit and save N2_5sp_CRM_1D.m before running it.

- Under "Freestream for Rankine Hugoniot relations", edit the active
  assignment in the mode == 2 branch. Set Uinf (upstream speed, m/s),
  Tinf (upstream temperature, K), and Pinf (upstream pressure, Pa).
  The supplied case uses Uinf = 6792, Tinf = 293, and Pinf = 200.
  The script assumes pure N2 upstream and calculates the initial
  post-shock state from these inputs.

- Near the top, under "choose mode", keep mode = 2 for a shock run.
  Set n for the number of logarithmically spaced sampling points, and
  set x_min and x_max in the mode == 2 branch for their range (m).

If you use this code, please kindly cite Liu, Z., and Gu, S. (2025). Collisional-radiative modeling of nonequilibrium radiation in nitrogen plasma using adiabatic reactors. Physics of Plasmas, 32(11), 113303.
