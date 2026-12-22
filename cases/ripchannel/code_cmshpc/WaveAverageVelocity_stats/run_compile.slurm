#!/bin/bash
# Array of run directories to submit
dirs=("compStats")
# job_name="$dir"
# output_file="$dir.out"

module load matlab

for dir in "${dirs[@]}"; do
    job_name="$dir"
    output_file="$dir.out"
    sbatch --time=1000 \
       --job-name="$job_name" \
       --output="$output_file" \
       --mem=100G \
       --partition=general\
       --mail-user=coastesthydro@gmail.com \
       --mail-type=BEGIN,END,FAIL          \
        /storage/cms/grimesdj_lab/grimesdj/matlab_bg.sh /storage/cms/grimesdj_lab/grimesdj/git/funwave/cases/ripchannel/code_cmshpc/WaveAverageVelocity_stats/main.m compStats.out
done
