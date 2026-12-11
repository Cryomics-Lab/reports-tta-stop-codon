#!/bin/bash
#SBATCH --job-name=ft32-clade
#SBATCH --partition=genoa
#SBATCH --cpus-per-task=32
#SBATCH --mem=96G
#SBATCH --time=8:00:00
#SBATCH --output=/project/6043541/rec3141/scratch/ft32/clade/%x-%j.out
# Second check of the 20-genome Polyangiaceae table: tRNAscan-SE 2 (bacterial mode) on each genome,
# Leu tRNAs by anticodon, and CheckM2 1.1.0 with its own gene calling under --ttable 11 and --ttable 23.
# Genomes come straight from NCBI (genomes/<accession>.fna); 00_1-FT3.2 is the polished circle 3bb2327b.
set -euo pipefail
W=/project/6043541/rec3141/scratch/ft32/clade
S=/project/6043541/rec3141/GENICE/danaSeq/mag_analysis/.sif-store/danaseq-mag-analysis-801be5c745b8b863.sif
A=/opt/singularity-ce-4.2.2/bin/apptainer
DB=/project/6043541/rec3141/scratch/databases/checkm2_db/CheckM2_database/uniref100.KO.1.dmnd
cd $W; mkdir -p trna
for f in genomes/*.fna; do
  n=$(basename $f .fna)
  [ -s trna/$n.txt ] || $A exec -B /project $S /opt/conda/envs/dana-mag-annotate/bin/tRNAscan-SE -B -q --thread 32 -o trna/$n.txt $f >/dev/null 2>&1
done
for t in 11 23; do
  $A exec -B /project $S /opt/conda/envs/dana-mag-quality/bin/checkm2 predict --threads 32 --ttable $t --allmodels -x fna --input genomes --output-directory checkm2_t$t --database_path $DB --force
done
python3 -I $W/summarise.py > clade_check.tsv
echo done > done
