#!/bin/bash

cd /mnt/d/Bipolaris_genomes/Orthoven3 || exit 1

exec 9>recovery_progress/live_progress.lock
flock -n 9 || exit 1

while true
do
    python3 recovery_progress/update_real_progress.py \
        > /dev/null
    sleep 10
done
