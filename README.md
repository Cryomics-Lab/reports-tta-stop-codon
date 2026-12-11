# A candidate TTA stop codon in a Polyangiaceae lineage

Analysis behind the cryomics.org report at https://cryomics.org/reports/tta-stop-codon/ (draft).

In the closed chromosome of Polyangiaceae bacterium 1-FT3.2, genes ending in TTA (a leucine codon in the
standard bacterial code) end where their relatives' proteins end, the leucine tRNA that reads UUA is missing,
and release factor 2 carries an L-to-F change. This repository holds the scripts and result tables used to test
that signal in the genome, across its GTDB release 232 clade, and on the clade's sister branch.

This is a candidate reassignment inferred from sequence. It has not been tested by ribosome profiling,
proteomics or a reporter assay.

## Data

- Reads: NCBI BioProject PRJNA1337162 (PacBio HiFi SRR37974964; AVITI SRR35705333), a mixed culture of
  *Mucilaginibacter cryoferens* and the Polyangiaceae bacterium. The published draft assembly is GCA_982529355.1.
- Comparison genomes: GTDB release 232 species representatives and non-representative genomes, downloaded
  from NCBI by accession (lists in `results/`).
- The closed 1-FT3.2 chromosome used here (7,683,220 bp) is not deposited; its closure is described in a
  companion report.

## Pipeline

| Step | Script | Output |
|---|---|---|
| tRNAscan-SE and CheckM2 (tables 11, 23) on the 20-genome clade survey | `scripts/clade_run.sh`, `scripts/clade_summarise.py` | `results/clade_check.tsv` |
| Sister-branch screen: tRNAscan-SE, CheckM2 (tables 11, 23), gene-end test on 253 genomes | `scripts/run.sh`, `scripts/endtest.py`, `scripts/summary.py` | `results/endtest.tsv`, `results/edge_check.tsv`, `results/leu_taa.tsv` |
| The same for four further PMG-095 genomes | `scripts/run2.sh` | `results/endtest2.tsv` |
| Stop-codon counts per tree tip, Prodigal tables 11 and 23 | `scripts/stops.sh`, `scripts/stopcount.py` | `results/stop_codon_use.tsv` |
| Small CSVs for the report's figures | `scripts/make_report_data.py` | `gene_ends.csv`, `checkm2.csv` |

`python3 scripts/make_report_data.py results <out_dir>` reproduces the report's two data files byte for byte.

The shell scripts were run as Slurm jobs on the Grex cluster with Apptainer images of the danaSeq containers;
paths in them are the cluster paths used.

### The gene-end test (`scripts/endtest.py`)

Genes are called with Prodigal under table 23 (TTA, TAA, TAG and TGA all stops), complete genes only. Each
protein is aligned with DIAMOND to Prodigal proteins of *Sorangium cellulosum* (GCF_000067165.1) and
*Polyangium aurulentum* (GCF_005144635.2). For the best hit (at least 40% identity over half the query, query at
least 100 aa), offset = related protein's residues after the alignment end minus the query's. If TTA is read as
leucine, genes cut at TTA stop early and their offsets are large; if TTA is a stop, TTA-ending genes end where
their relatives end, as TAA/TAG/TGA-ending genes do.

## Tables from other analyses of the same project

These were produced in the same project by separate code and are included because the report uses them:

- `results/phylo_walk_summary.tsv`: one or more genomes from every genus of f__Polyangiaceae and every family
  and order out to the sister phyla: tRNA calls (ARAGORN), release factor loops, gene-end test, CheckM2.
- `results/stop_codon_use_t111.tsv`, `results/checkm2_t111_controls.tsv`, `results/checkm2_1-FT3.2_by_code.tsv`:
  stop-codon counts and CheckM2 under table 111 (table 11 with TTA as a fourth stop) from the patched Prodigal,
  https://github.com/rec3141/Prodigal/tree/tta-stop (commit a8ff66a); pyrodigal at
  https://github.com/rec3141/pyrodigal/tree/tta-stop (commit 3d47f25).
- `results/r232_boundary_walk.tsv`: the GTDB r232 tree nodes walked outward from the clade, with the tips added
  at each level.
- `results/tip_species_N.tsv`: genomes per GTDB r232 species for the tree's tips.

## Software

Prodigal 2.6.3, DIAMOND (dana-mag-annotate environment), tRNAscan-SE 2.0.13, CheckM2 1.1.0, GTDB release 232.
