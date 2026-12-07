#!/bin/bash
# Sensitivity fit: reported model (linear_booth, 4 x 60,000 sweeps, 10,000 warm-up, thin 20)
# with the declaration pre-poll tally as its own polling place type. Waits for the running
# prior-SD sensitivity chains (tags _priorsd*), runs the 4 chains, then compare_prepoll_type.R.
#
# Run from the project root:  nohup bash analysis/sa1/mcem/run_prepoll_type.sh &

cd "$(dirname "$0")" || exit 1
logs=gibbs_real/prepoll_logs
mkdir -p "$logs"
echo "$(date '+%F %T') queued" >> "$logs/queue.log"

while pgrep -f "run_gibbs_real.R.*_priorsd" > /dev/null; do sleep 60; done
echo "$(date '+%F %T') starting chains" >> "$logs/queue.log"

for chain in 1 2 3 4; do
  caffeinate -i Rscript run_gibbs_prepoll.R $chain 60000 10000 20 > "$logs/linear_booth_prepoll_chain$chain.log" 2>&1 &
done
wait
echo "$(date '+%F %T') chains done" >> "$logs/queue.log"

Rscript compare_prepoll_type.R > "$logs/comparison.txt" 2>&1
echo "$(date '+%F %T') comparison written" >> "$logs/queue.log"
