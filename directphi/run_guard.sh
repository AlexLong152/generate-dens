#!/bin/bash
# run_guard.sh LOG COMMAND [ARGS]: the command under /usr/bin/time -v, output in LOG; it is stopped when less than
# 1.5 GB of memory is left on the machine.  Threads: OMP_NUM_THREADS (default 16).
log=$1; shift
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-16}
/usr/bin/time -v "$@" > "$log" 2>&1 &
tpid=$!
while kill -0 $tpid 2>/dev/null; do
  avail=$(awk '/MemAvailable/ {print $2}' /proc/meminfo)
  if [ "$avail" -lt 1572864 ]; then
    echo "run_guard.sh: less than 1.5 GB left, run stopped" >> "$log"; pkill -P $tpid; kill $tpid
  fi
  sleep 1
done
wait $tpid
grep -E "Elapsed|Maximum resident|Exit status|stopped" "$log"
