#!/bin/bash
# Variant fit: reported model with polling place effects at PPVCs only
# (4 x 60,000 sweeps, 10,000 warm-up, thin 20), then compare_booth_variants.R.
# Holds for 2.5 hours, then waits until no run_gibbs_real.R chains are running and the
# 1-minute load average is below 6, so it does not compete with jobs already on the machine.
#
# Run from the project root:  nohup bash analysis/sa1/mcem/run_ppvconly.sh &

cd "$(dirname "$0")" || exit 1
logs=gibbs_real/ppvconly_logs
mkdir -p "$logs"
echo "$(date '+%F %T') queued" >> "$logs/queue.log"

sleep 9000
while pgrep -f "run_gibbs_real.R" > /dev/null ||
      [ "$(sysctl -n vm.loadavg | awk '{print ($2 >= 6)}')" = 1 ]; do sleep 120; done
echo "$(date '+%F %T') starting chains" >> "$logs/queue.log"

for chain in 1 2 3 4; do
  caffeinate -i Rscript run_gibbs_ppvconly.R $chain 60000 10000 20 > "$logs/linear_booth_ppvconly_chain$chain.log" 2>&1 &
done
wait
echo "$(date '+%F %T') chains done" >> "$logs/queue.log"

Rscript compare_booth_variants.R > "$logs/comparison.txt" 2>&1
echo "$(date '+%F %T') comparison written" >> "$logs/queue.log"
