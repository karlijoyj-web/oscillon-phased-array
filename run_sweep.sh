#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"

mkdir -p runs
cc -O3 -mcpu=native -o relax_oscillon relax_oscillon.c -lm
cc -O3 -mcpu=native -o phased_array_2d phased_array_2d.c -lm

if [ ! -f osc2d_eighth.bin ]; then
    ./relax_oscillon osc2d_peak.bin osc2d_eighth.bin
fi

JOBS_FILE="runs/jobs.txt"
: > "$JOBS_FILE"

SPACINGS=(24.80 24.90 25.00 25.10 25.20 25.30 25.40 25.50 25.60 25.70 25.80 25.90 26.00 26.10 26.20 26.30 26.40 26.50)

for grid in "c 0.25 0.04" "f 0.16 0.025"; do
    set -- $grid
    tag=$1; dx=$2; dt=$3
    for d in "${SPACINGS[@]}"; do
        echo "osc2d_eighth.bin $d $dx $dt chiral 600 runs/${tag}_chiral_${d} 0" >> "$JOBS_FILE"
    done
    echo "osc2d_eighth.bin 25.20 $dx $dt mirror 600 runs/${tag}_mirror_25.20 0" >> "$JOBS_FILE"
    echo "osc2d_eighth.bin 25.80 $dx $dt mirror 600 runs/${tag}_mirror_25.80 0" >> "$JOBS_FILE"
    echo "osc2d_eighth.bin 25.40 $dx $dt instep 600 runs/${tag}_instep_25.40 0" >> "$JOBS_FILE"
    echo "osc2d_eighth.bin 25.40 $dx $dt checker 600 runs/${tag}_checker_25.40 0" >> "$JOBS_FILE"
done

echo "Launching $(wc -l < "$JOBS_FILE") runs across 12 cores..."
HEADER="tag,d,dx,dt,mode,N,w0_live,T0_live,k3_cont,E0_bub,E1_bub,drift_c0,tau_early,negPhi_early,tau_late_ols,tau_late_net,negPhi_late,negSumPhi_m,recoil_pos_m,recoil_neg_m,net_hand,m1_L_share,m1_asym,c4_frac,P_E_tot"
echo "$HEADER" > sweep_summary.csv

xargs -P 12 -L 1 ./phased_array_2d < "$JOBS_FILE" | sort -t, -k3,3r -k5,5 -k2,2n >> sweep_summary.csv
echo "Done! Wrote $(wc -l < sweep_summary.csv) lines to sweep_summary.csv."
