#!/bin/bash
#Run from HW3 after Snakemake workflow.
#Creates HW4/input/featurecounts_counts.tsv from HW3 featureCounts output.
tail -n +2 results/featurecounts/counts.txt | cut -f1,7-10 > HW4/input/featurecounts_counts.tsv
sed -i '1s#results/hisat2/##g; 1s#\.sorted\.bam##g' HW4/input/featurecounts_counts.tsv


mkdir -p HW4/input/kallisto
cp -r results/kallisto/* HW4/input/kallisto/
