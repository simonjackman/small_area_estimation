#!/bin/bash
# Sensitivity fits: reported model (linear_booth, 4 x 60,000 sweeps, 10,000 warm-up, thin 20)
# with a normal prior on the postal LP-vs-Teal offset. Waits for any running
# check_gibbs_spatial_recovery.R jobs, runs the 8 chains, then compare_postal_prior.R.
#
# Run from the project root:  nohup bash analysis/sa1/mcem/run_postal_prior.sh &

cd "$(dirname "$0")" || exit 1
logs=gibbs_real/postal_prior_logs
mkdir -p "$logs"

while pgrep -f check_gibbs_spatial_recovery.R > /dev/null; do sleep 60; done
echo "$(date '+%F %T') starting chains" >> "$logs/queue.log"

for spec in "_postal10 0.15,0.10" "_postal02 0.15,0.02"; do
  set -- $spec
  for chain in 1 2 3 4; do
    Rscript run_gibbs_real.R linear_booth $chain 60000 10000 20 "$1" "$2" > "$logs/linear_booth$1_chain$chain.log" 2>&1 &
  done
done
wait
echo "$(date '+%F %T') chains done" >> "$logs/queue.log"

Rscript compare_postal_prior.R _postal10 _postal02 > "$logs/comparison.txt" 2>&1
echo "$(date '+%F %T') comparison written" >> "$logs/queue.log"
