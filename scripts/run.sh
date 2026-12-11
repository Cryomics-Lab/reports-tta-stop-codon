#!/bin/bash
#SBATCH --job-name=ft32-edge
#SBATCH --partition=genoa
#SBATCH --cpus-per-task=48
#SBATCH --mem=160G
#SBATCH --time=12:00:00
#SBATCH --output=/project/6043541/rec3141/scratch/ft32/edge/%x-%j.out
# Boundary screen for UUA (TTA) as a stop codon: the 251 GTDB r232 species representatives in the
# immediate sister subtree of the 8-genome ingroup node (Kite's r232_boundary_walk.tsv, level 1) and
# the 2 non-representative GTDB genomes in the ingroup genera. Three independent marks per genome:
# tRNA-Leu(UAA) by tRNAscan-SE 2.0.13 (-B), CheckM2 1.1.0 completeness under --ttable 11 vs 23, and
# the gene-end test (endtest.py: prodigal -g 23 + diamond against Sorangium and Polyangium proteins).
set -euo pipefail
W=/project/6043541/rec3141/scratch/ft32/edge
S=/project/6043541/rec3141/GENICE/danaSeq/mag_analysis/.sif-store/danaseq-mag-analysis-17fcb563db54c8fb.sif
A=/opt/singularity-ce-4.2.2/bin/apptainer
DB=/project/6043541/rec3141/scratch/databases/checkm2_db/CheckM2_database/uniref100.KO.1.dmnd
CL=/project/6043541/rec3141/scratch/ft32/clade/genomes
x() { $A exec -B /project $S "$@"; }
cd $W; mkdir -p trna end refs
# reference proteins: standard-code isolates, table 11, complete genes
for r in GCF_000067165.1 GCF_005144635.2; do
  [ -s refs/$r.faa ] || x /opt/conda/envs/dana-mag-annotate/bin/prodigal -q -g 11 -p single -i $CL/$r.fna -a refs/$r.faa -o /dev/null
done
cat refs/GCF_*.faa | sed 's/\*$//' > refs/ref.faa
x /opt/conda/envs/dana-mag-annotate/bin/diamond makedb --quiet --in refs/ref.faa -d refs/ref
export S A W
ls genomes/*.fna | xargs -P 12 -I{} sh -c 'n=$(basename {} .fna); [ -s trna/$n.txt ] || $A exec -B /project $S /opt/conda/envs/dana-mag-annotate/bin/tRNAscan-SE -B -q --thread 4 -o trna/$n.txt {} >/dev/null 2>&1 || true'
ls genomes/*.fna | xargs -P 12 -I{} sh -c '$A exec -B /project $S /opt/conda/envs/dana-mag-annotate/bin/python -I '"$W"'/endtest.py {} '"$W"'/refs/ref.dmnd '"$W"'/end/work 2>/dev/null || echo "$(basename {} .fna)	FAILED"' > endtest.tsv
for t in 11 23; do
  x /opt/conda/envs/dana-mag-quality/bin/checkm2 predict --threads 48 --ttable $t --allmodels -x fna --input genomes --output-directory checkm2_t$t --database_path $DB --force
done
python3 -I $W/summary.py > edge_check.tsv
echo done > done
