# Sec. VI.A: loss of coherence in a sheet of finite length (runs of 2026-12-14)

Does a smooth longitudinal profile only multiply the coherent field by its form factor, leaving the LG content, waist,
lens and winding unchanged? Configs: `make_configs.py` (sets A, B, C in its docstring); launcher `launch.sh` (cluster);
post-processing through `../fig_lg/run_all.sh` (CONFIG_DIR / OUT_DIR). Output:
`~/Dropbox/work/output/paper_2026/prelim/sec6a_length/<id>/`. Flat-sheet references: the fig_lg peak maps.
Local check before launch: the stack's logged sheet sum equals the smooth Gaussian form factor to 4e-7 at N = 1, 2
(q_1 sigma = 1.5: 0.3247, 0.0111); no aliasing warning at M = 16.
