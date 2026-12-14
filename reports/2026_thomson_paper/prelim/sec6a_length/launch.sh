#!/bin/bash
# Sec. VI.A runs (make_configs.py here): build once, then one Slurm job per run id, in parallel, through
# fig_lg/run_all.sh (solver + post-processing: observables, carrier-removed fields, LG decomposition).
# On the cluster head node, inside tmux:  cd ~/work/c++/CoherentThomson && git pull && bash <this script> [ids ...]
export PATH=/mnt/home/madalinaboca/anaconda3/bin:$PATH
cd ~/work/c++/CoherentThomson || exit 1
HERE=reports/2026_thomson_paper/prelim/sec6a_length
S=reports/2026_thomson_paper/prelim/fig_lg/run_all.sh
export CONFIG_DIR=$PWD/$HERE/configs OUT_DIR=$HOME/Dropbox/work/output/paper_2026/prelim/sec6a_length
LOG=$OUT_DIR/logs
mkdir -p $LOG
SR="srun --partition=cpu-wide --exclusive --exclude=hpc-db01,hpc-ctrl01"
IDS="${*:-$(ls $HERE/configs | sed 's/\.cfg$//' | sort -t_ -k5)}"
echo "build $(date)"
$SR --time=00:40:00 --job-name=s6a_build bash $S build > $LOG/build.log 2>&1 || { echo "build failed"; exit 1; }
echo "built $(date)"
for id in $IDS; do
  case $id in *0p25_N2_stack*) T=16:00:00 ;; *1p0_N2_stack*|*Ne64k*) T=12:00:00 ;; *) T=06:00:00 ;; esac
  SKIP_BUILD=1 $SR --time=$T --job-name=$id bash $S $id > $LOG/$id.log 2>&1 &
  sleep 2
done
wait
echo "all done $(date)"
