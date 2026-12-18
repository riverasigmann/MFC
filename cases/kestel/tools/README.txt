extract_plane.py: 2-D plane and line profiles straight from restart_data, no post_process.
  cd <case dir>; python3 ../../tools/extract_plane.py . [--steps N ...]
Writes profiles/plane_z_<step>.npz (z plane through the sphere centre: T, p, u, v, w, rho, Y_k),
profiles/line_x_<step>.csv (stagnation line) and profiles/line_y_<step>.csv.
Reads ~4 MB per frame instead of the 2.4 GB 3-D file. Tested on synthetic restart files only:
check T against one post_process frame (or ib_surface T) before trusting it.
MFC's native alternative, output_partial_domain, is post_process only, needs format = 2 (binary),
and the validator rejects it with ib = T, schlieren_wrt or omega_wrt, so it does not work for these cases.

plot_profiles.py OUT_DIR CASE_DIR ...: plots the newest extract_plane.py output of each case
(6_plane_fields.png, 7_stagnation_line.png, 8_cross_line.png).
extract_plane.py --last does only the last restart step. Its printed inflow T and p are a self-check:
they must come back at T_inf and p_inf.
