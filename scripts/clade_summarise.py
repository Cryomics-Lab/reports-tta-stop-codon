"""One row per genome: tRNA count and Leu anticodons from tRNAscan-SE, CheckM2 general/specific under tables 11 and 23."""
import glob, os, collections
W = "/project/6043541/rec3141/scratch/ft32/clade"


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
nan = float("nan")
print("genome\ttRNAs\tLeu_anticodons\tLeu_TAA\tgen11\tgen23\tdgen\tspec11\tspec23\tdspec")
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
    g11, s11 = c11.get(n, (nan, nan))
    g23, s23 = c23.get(n, (nan, nan))
    ac = ",".join("%s:%d" % (k, v) for k, v in sorted(leu.items()))
    print("%s\t%d\t%s\t%d\t%s\t%s\t%+.2f\t%s\t%s\t%+.2f" % (n, tot, ac, leu.get("TAA", 0), g11, g23, g23 - g11, s11, s23, s23 - s11))
