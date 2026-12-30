#!/bin/bash
# one json job per line -> 4 parallel single-thread runs
cd /home/user/work/lp
cat "$1" | OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PROC=c185 xargs -d '\n' -P "${2:-4}" -I{} python -W ignore run.py '{}'
echo QUEUE DONE $1
