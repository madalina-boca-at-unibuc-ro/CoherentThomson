#!/bin/bash
# Sec. IV.D/E (LG content, ponderomotive lens), stage 1: build once on this (compute) node, run the given config ids
# (default: the a0 = 0.25 lines first, since they set the a0 = 0.25 map frequencies, then the a0 = 0.1 lines and the
# a0 = 0.1 maps), then post-process each run: line runs with plot_spectrum_map.py, map runs as fig_maps (scaled
# parameters into run_log.txt, observables, carrier-removed field and helicity components, LG decomposition).
# Meant to be the whole Slurm job, so the node is released when it ends (theory/cluster.md):
#   cd ~/work/c++/CoherentThomson && git pull
#   tmux new -s lg
#   srun --partition=cpu-wide --time=05:00:00 --cpus-per-task=128 --exclude=hpc-db01,hpc-ctrl01 \
#        bash reports/2026_thomson_paper/prelim/fig_lg/run_all.sh [stage2 | zscan2 | zscan4 | lg00 | lg00maps | a0_1 | id ...]
#   (detach: Ctrl-b d; never type exit inside tmux)
# Stage 1 (default): use 128 CPUs, not 256: the a0 = 0.25, N = 2 line buffers (~0.04 GB per thread) would pass the
# 8 GB cap. Estimate (make_configs.py): ~250 CPU h, ~2 h on 128 CPUs (job 32588: 2 h 20 min).
# Stage 2 (`stage2`): the 8 maps at the spectral peaks (a0 = 0.1, then 0.25), one frequency each, so 256 CPUs are
# fine for memory. Estimate ~500 CPU h, ~2 h on 256 CPUs (job 32594: 3 h 04 min).
# Z test (`zscan2`, `zscan4`): the 8 peak maps at 2 Z / 4 Z (screen radius scaled), one job each on 256 CPUs, ~3 h each;
# `zscan2` also runs the 2048-ring check of LG (2, 2) a0 = 0.25 N = 1 (~40 min).
# LG (0, 0), a0 = 0.1 (`lg00`): its two lines and two peak maps; `lg00maps`: the maps only (0.5 lambda, 2048 rings:
# ~400 CPU h, 1-2 h on 256 CPUs).
# a0 = 1, N_c = 8 (`a0_1`): 8 maps for Table II (LG (0, 2), LG (0, 0), LG (2, 2)), shortest first; use --time=08:00:00.
# Frequency scan (`oscan`, stage 6 of make_configs.py): 12 runs `10um_LG02_a0_{0p25,1p0}_N{1,2}_map_oscan{0,1,2}`, 4
# frequencies each. Meant as one job per id in parallel: build once (`run_all.sh build`), then each job with
# SKIP_BUILD=1 (parallel jobs must not rebuild the shared build/ and bin/; all compute nodes are AMD EPYC 7713).
set -uo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
# Other run sets reuse this script: CONFIG_DIR (default: configs/ here) and OUT_DIR (default: the fig_lg output folder).
CONFIG_DIR="${CONFIG_DIR:-$HERE/configs}"
OUT_DIR="${OUT_DIR:-$HOME/Dropbox/work/output/paper_2026/prelim/fig_lg}"
REPO="$(cd "$HERE/../../../.." && pwd)"
cd "$REPO" || exit 1
if ! command -v cmake >/dev/null && [ -d "$HOME/anaconda3/bin" ]; then export PATH="$HOME/anaconda3/bin:$PATH"; fi
echo "host $(hostname), $(nproc) CPUs, commit $(git rev-parse --short HEAD)"
if [ "${SKIP_BUILD:-0}" = 1 ]; then
  [ -x ./bin/coherent_thomson_solver ] || { echo "SKIP_BUILD=1 but no ./bin/coherent_thomson_solver"; exit 1; }
  echo "SKIP_BUILD=1: using the existing ./bin/coherent_thomson_solver"
else
  cmake -B build/ && cmake --build build/ --clean-first -j "$(nproc)" || exit 1
fi
[ "${1:-}" = build ] && { echo "built"; exit 0; }

DEFAULT=""
for a in 0p25 0p1; do
  for m in LG02 LG22; do for N in 1 2; do DEFAULT="$DEFAULT 10um_${m}_a0_${a}_N${N}_line"; done; done
done
DEFAULT="$DEFAULT 10um_LG02_a0_0p1_map 10um_LG22_a0_0p1_map"
STAGE2=""
for a in 0p1 0p25; do
  for m in LG02 LG22; do for N in 1 2; do STAGE2="$STAGE2 10um_${m}_a0_${a}_N${N}_map"; done; done
done
case "${1:-}" in
  stage2) IDS="$STAGE2" ;;
  zscan2) IDS="$(for id in $STAGE2; do printf ' %s_Z2' "$id"; done) 10um_LG22_a0_0p25_N1_map_R2048" ;;
  zscan4) IDS="$(for id in $STAGE2; do printf ' %s_Z4' "$id"; done)" ;;
  lg00) IDS="10um_LG00_a0_0p1_N1_line 10um_LG00_a0_0p1_N2_line 10um_LG00_a0_0p1_N1_map 10um_LG00_a0_0p1_N2_map" ;;
  a0_1) IDS="10um_LG02_a0_1p0_N1_map 10um_LG00_a0_1p0_N1_map_w0p861 10um_LG00_a0_1p0_N1_map_w1p053 10um_LG00_a0_1p0_N1_map_w1p413 10um_LG00_a0_1p0_N2_map 10um_LG02_a0_1p0_N2_map 10um_LG22_a0_1p0_N1_map 10um_LG22_a0_1p0_N2_map" ;;
  lg00maps) IDS="10um_LG00_a0_0p1_N1_map 10um_LG00_a0_0p1_N2_map" ;;
  oscan) IDS="$(for a in 0p25 1p0; do for N in 1 2; do for k in 0 1 2; do printf ' 10um_LG02_a0_%s_N%s_map_oscan%s' $a $N $k; done; done; done)" ;;
  *) IDS="${*:-$DEFAULT}" ;;
esac
failed=""
for id in $IDS; do
  echo "=== $id  $(date)"
  ./bin/coherent_thomson_solver "$CONFIG_DIR/$id.cfg" || failed="$failed $id"
done

PY="${PYTHON:-python3}"
for id in $IDS; do
  run="$(ls -d "$OUT_DIR/$id"/*/ 2>/dev/null | sort | tail -1)"
  [ -n "$run" ] && [ -f "$run/radiation_field.dat" ] || continue
  echo "=== post-process $id: $run  $(date)"
  "$PY" py_scripts/utils/scaled_parameters.py "$run" --write-log || echo "scaled_parameters failed: $id"
  case "$id" in
    *_line)
      "$PY" py_scripts/radiation/plot_spectrum_map.py "$run" || echo "plot_spectrum_map failed: $id" ;;
    *)
      "$PY" py_scripts/radiation/plot_observables.py "$run" || echo "plot_observables failed: $id"
      for what in total plus minus; do
        "$PY" py_scripts/radiation/plot_field_carrier_removed.py "$what" "$run" || echo "carrier_removed $what failed: $id"
      done
      "$PY" py_scripts/radiation/lg_decomposition.py "$run" || echo "lg_decomposition failed: $id" ;;
  esac
done
echo "done $(date); failed runs:${failed:- none}"
