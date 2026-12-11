"""One row per edge genome: GTDB metadata (completeness, contamination, contigs, taxonomy), Leu tRNA anticodons
from tRNAscan-SE, CheckM2 general/specific completeness under tables 11 and 23, and the TTA gene-end test."""
import collections, glob, os
W = "/project/6043541/rec3141/scratch/ft32/edge"
meta = {}
for l in open(W + "/meta_slim.tsv"):
    f = l.rstrip("\n").split("\t")
    a = f[0][3:] if f[0][:3] in ("RS_", "GB_") else f[0]
    meta[a] = f
def cm(t):
    d, h = {}, None
    for l in open(W + "/checkm2_t%d/quality_report.tsv" % t):
        f = l.rstrip("\n").split("\t")
        if f[0] == "Name":
            h = f
            continue
        r = dict(zip(h, f))
        d[r["Name"]] = (float(r["Completeness_General"]), float(r["Completeness_Specific"]))
    return d
c11, c23 = cm(11), cm(23)
end = {}
for l in open(W + "/endtest.tsv"):
    f = l.rstrip("\n").split("\t")
    end[f[0]] = f
nan = (float("nan"), float("nan"))
print("genome\tgenus\tgtdb_comp\tgtdb_cont\tcontigs\trep\ttRNAs\tLeu_TAA\tgen11\tgen23\tdgen\tspec11\tspec23\tdspec\t"
      "TAA_n\tTAA_med\tTAA_in10\tTTA_genes\tTTA_n\tTTA_med\tTTA_in10\tTTA_gt30")
for f in sorted(glob.glob(W + "/trna/*.txt")):
    n = os.path.basename(f)[:-4]
    leu, tot = collections.Counter(), 0
    for l in open(f):
        p = l.split("\t")
        if len(p) < 6 or not p[1].strip().isdigit():
            continue
        tot += 1
        if p[4].strip() == "Leu":
            leu[p[5].strip().upper()] += 1
    m = meta.get(n, [n] + ["NA"] * 7)
    genus = m[7].split(";g__")[-1].split(";")[0] if m[7] != "NA" else "NA"
    g11, s11 = c11.get(n, nan)
    g23, s23 = c23.get(n, nan)
    e = end.get(n, [n, "NA"] + ["NA"] * 20)
    # endtest columns: genome, complete genes, then per stop class TAA, TAG, TGA, TTA: n_genes, n_hits, median, in10, gt30
    taa, tta = e[2:7], e[17:22]
    print("\t".join([n, genus, m[1], m[2], m[3], m[5], str(tot), str(leu.get("TAA", 0)),
                     "%.2f" % g11, "%.2f" % g23, "%+.2f" % (g23 - g11), "%.2f" % s11, "%.2f" % s23, "%+.2f" % (s23 - s11),
                     taa[1], taa[2], taa[3], tta[0], tta[1], tta[2], tta[3], tta[4]]))
