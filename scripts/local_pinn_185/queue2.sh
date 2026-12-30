#!/bin/bash
# lines: script<TAB>json
cd /home/user/work/lp
while IFS=$'\t' read -r s j; do printf '%s\n%s\n' "$s" "$j"; done < "$1" | OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PROC=c185 xargs -d '\n' -n 2 -P "${2:-4}" python -W ignore
echo QUEUE DONE $1
