#!/bin/bash
# run_watch.sh INPUT LOG [MAXGB]: phi3_solve on 12 threads under /usr/bin/time -v; killed if its memory exceeds MAXGB
# (default 19) or it runs longer than 30 minutes.
in=$1; log=$2; max=${3:-19}
OMP_NUM_THREADS=12 timeout 1800 /usr/bin/time -v ./phi3_solve "$in" > "$log" 2>&1 &
sleep 1
pid=$(pgrep -f "^\./phi3_solve $in\$")
echo "run_watch: pid $pid" >&2
while kill -0 $pid 2>/dev/null; do
  rss=$(awk '/VmRSS/ {print $2}' /proc/$pid/status 2>/dev/null)
  if [ -n "$rss" ] && [ "$rss" -gt $((max * 1048576)) ]; then
    echo "run_watch: memory above $max GB, stopped" >> "$log"; kill $pid
  fi
  sleep 2
done
wait
