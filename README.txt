Project folder must be ~/HW3. Commands should be run from project folder.
Conda environment `snakemake` with snakemake and pandas is required.

1. Download the reads from ENA (sample IDs must be in data/assigned.txt):
	sbatch scripts/download_raw_ena.sh

2. Download the reference and unpack it:
	sbatch scripts/download_reference.sh

3. Activate snakemake:
	conda activate snakemake

4. Run the workflow:
	sbatch scripts/run_snakemake.sh





HW4:

Run HW4/prep_input.sh from HW3 directory after the Snakemake workflow. 
The script creates HW4/input/featurecounts_counts.tsv and copies results/kallisto/* to HW4/input/kallisto/

Open HW4/hw4.Rmd in RStudio, set working directory to HW4 and Knit.

Output: HW4/hw4.html, tables in HW4/tables/, metadata in HW4/input/metadata_provided.tsv and metadata_24.tsv.
