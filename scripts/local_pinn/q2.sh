#!/bin/sh
. /home/user/venv/bin/activate; cd /home/user/w; export PROC=e6c4_temiz2
xargs -d '\n' -P${P:-4} -I{} python run2.py '{}' < "$1" 2>&1 | grep -v -i warn
echo ALLDONE
