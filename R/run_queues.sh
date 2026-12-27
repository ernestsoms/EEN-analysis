#!/bin/bash
# Launch the two empirical queues; safe to rerun (completed splits are skipped).
# Data sets fixed before results were examined: Tecator (fat, water, protein),
# Canadian weather, corn moisture, gasoline octane, cookie fat. Cookie sucrose
# was dropped for run time (decided before any cookie result was available).
# NIRsoil (n > p, most expensive) and cookie flour/water were prepared but
# dropped for computational reasons.
cd "$(dirname "$0")"
if pgrep -f "een_empirical.R" > /dev/null; then echo "queues already running"; exit 0; fi
L=../outputs/empirical; mkdir -p $L
nohup setsid Rscript een_empirical.R tecator_fat tecator_water tecator_protein weather_logprec corn_moisture >> $L/queueA.log 2>&1 &
nohup setsid Rscript een_empirical.R gasoline_octane cookie_fat >> $L/queueB.log 2>&1 &
