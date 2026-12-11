"""Write the two CSVs the cryomics.org report's figures load, from the tables in results/.

gene_ends.csv: one row per genome with the median offset of its TTA-ending genes from the end of the closest
related protein (Sorangium / Polyangium), the number of testable TTA-ending genes, and the share within 10 aa.
  clade + sister rows come from the species-level screen (endtest.tsv, endtest2.tsv, written by endtest.py);
  the remaining clade rows and the wider sample come from the family-to-phylum walk (phylo_walk_summary.tsv),
  skipping any genome already in the species-level screen.
checkm2.csv: CheckM2 completeness and contamination for 1-FT3.2 and two standard-code relatives under three codes.

Usage: python3 scripts/make_report_data.py results out_dir
"""
import csv
import os
import sys

R, O = sys.argv[1:3]
os.makedirs(O, exist_ok=True)

genus = {}
for line in open(os.path.join(R, "sister_meta.tsv")):
    f = line.rstrip("\n").split("\t")
    genus[f[0][3:]] = f[7].split(";g__")[-1].split(";")[0]
nonrep = {"GCA_033578855.1": "JANWXX01", "GCA_963169955.1": "JADLFU01"}
for acc in open(os.path.join(R, "pmg_nonrep.txt")).read().split():
    genus[acc] = "PMG-095"
genus.update(nonrep)

rows, seen = [], set()
# endtest columns: genome, complete genes, then for TAA, TAG, TGA, TTA: genes, testable, median, within10, gt30
for fn in ("endtest.tsv", "endtest2.tsv"):
    for line in open(os.path.join(R, fn)):
        f = line.rstrip("\n").split("\t")
        if len(f) < 22 or f[19] == "NA":
            continue
        acc = f[0]
        rows.append(dict(genome=acc, genus=genus.get(acc, ""), group="clade" if acc in nonrep else "sister",
                         source="species-level screen", tta_genes=int(f[18]), median_offset=float(f[19]),
                         within10=round(100 * float(f[20]), 1)))
        seen.add(acc)
for r in csv.DictReader(open(os.path.join(R, "phylo_walk_summary.tsv")), delimiter="\t"):
    acc = r["genome"]
    if acc in seen or r["med_off_TTA"] in ("", "NA") or r["n_orth_TTA"] in ("", "NA"):
        continue
    g = "1-FT3.2" if acc.startswith("00_") else r["taxonomy"].split(";g__")[-1].split(";")[0]
    rows.append(dict(genome=acc.replace("00_", ""), genus=g, group="clade" if r["call"] == "PRESENT" else "wider",
                     source="family-to-phylum walk", tta_genes=int(r["n_orth_TTA"]),
                     median_offset=float(r["med_off_TTA"]), within10=float(r["w10_TTA%"])))
with open(os.path.join(O, "gene_ends.csv"), "w", newline="") as o:
    w = csv.DictWriter(o, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)

labels = {"1-FT3.2": "1-FT3.2 (closed)", "GCF_000067165.1": "Sorangium (closed; standard code)",
          "GCA_037720395.1": "JBBJMR01 (552 contigs; standard code)"}
codes = [("g11", "table 11"), ("g23", "table 23"), ("g111", "table 11 + TTA stop")]
cm = {}
for fn in ("checkm2_1-FT3.2_by_code.tsv", "checkm2_t111_controls.tsv"):
    for r in csv.DictReader(open(os.path.join(R, fn)), delimiter="\t"):
        cm[r["Name"]] = (r["Completeness"], r["Contamination"])
with open(os.path.join(O, "checkm2.csv"), "w", newline="") as o:
    w = csv.writer(o, lineterminator="\n")
    w.writerow(["genome", "label", "code", "completeness", "contamination"])
    for acc, lab in labels.items():
        for suf, name in codes:
            comp, cont = cm[acc + "." + suf]
            w.writerow([acc, lab, name, comp, cont])
