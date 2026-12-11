#!/bin/bash
#SBATCH --job-name=ft32-stops
#SBATCH --partition=genoa
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=2:00:00
#SBATCH --output=/project/6043541/rec3141/scratch/ft32/edge/%x-%j.out
# Stop-codon use per tip of the 36-tip tree: prodigal (single mode) under table 11 and table 23,
# complete genes only, counts of genes ending TAA, TAG, TGA, TTA. Read-only use of the genome files
# under clade/, edge/ and meridian/gtdb_tta/phylo_walk/.
set -euo pipefail
F=/project/6043541/rec3141/scratch/ft32; W=$F/edge
S=/project/6043541/rec3141/GENICE/danaSeq/mag_analysis/.sif-store/danaseq-mag-analysis-17fcb563db54c8fb.sif
A=/opt/singularity-ce-4.2.2/bin/apptainer
mkdir -p $W/stops; cd $W
( echo "00_1-FT3.2 $F/clade/genomes/00_1-FT3.2.fna"
  for a in $(cat tips36.txt); do for d in edge/genomes edge/genomes2 clade/genomes meridian/gtdb_tta/phylo_walk/genomes; do [ -s $F/$d/$a.fna ] && { echo "$a $F/$d/$a.fna"; break; }; done; done ) > stops/inputs.txt
export A S W
while read n f; do for t in 11 23; do echo "$n $f $t"; done; done < stops/inputs.txt | xargs -P 16 -n 3 sh -c '$A exec -B /project $S /opt/conda/envs/dana-mag-annotate/bin/prodigal -q -g $2 -p single -i $1 -d $W/stops/$0.t$2.ffn -o /dev/null && $A exec -B /project $S /opt/conda/envs/dana-mag-annotate/bin/python -I $W/stopcount.py $W/stops/$0.t$2.ffn $0 $2 > $W/stops/$0.t$2.tsv'
( printf "genome\ttable\tgenes\tTAA\tTAG\tTGA\tTTA\n"; cat stops/*.tsv | sort ) > stop_codon_use.tsv
rm -f stops/*.ffn
