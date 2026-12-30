#!/bin/sh
# usage: q.sh file  (one json per line), 3 parallel single-thread workers
. /home/user/venv/bin/activate; cd /home/user/w
xargs -d '\n' -P${P:-3} -I{} sh -c 'python run.py "$1" 2>/dev/null | grep -v "^{" | grep "="' _ {} < "$1"
