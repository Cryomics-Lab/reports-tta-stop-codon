"""Gene-end test for UUA (TTA) as a stop codon, one genome per call.

Genes are called with prodigal under table 23 (TTA, TAA, TAG, TGA all stops), complete genes only
(partial=00). Each protein is aligned with diamond to reference proteins of two standard-code
Polyangiaceae isolates (Sorangium cellulosum GCF_000067165.1, Polyangium aurulentum GCF_005144635.2).
For the best hit, offset = (subject residues after the alignment end) - (query residues after it):
near 0 means the gene ends where its ortholog ends; large positive means the gene stops early.
If TTA is read as leucine in this genome, genes cut at TTA stop early, so their offsets are large;
if TTA is a real stop, TTA-ending genes end where orthologs end, like TAA/TAG/TGA genes.

Usage: endtest.py <genome.fna> <refdb.dmnd> <workdir>   -> one TSV line on stdout
"""
import os, statistics, subprocess, sys

PROD = "/opt/conda/envs/dana-mag-annotate/bin/prodigal"
DIAM = "/opt/conda/envs/dana-mag-annotate/bin/diamond"


def run(cmd):
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)


def fasta(path):
    name, seq = None, []
    for l in open(path):
        if l.startswith(">"):
            if name:
                yield name, "".join(seq)
            name, seq = l[1:].rstrip("\n"), []
        else:
            seq.append(l.strip())
    if name:
        yield name, "".join(seq)


def main(fna, db, wd):
    g = os.path.basename(fna).rsplit(".", 1)[0]
    os.makedirs(wd, exist_ok=True)
    faa, ffn = os.path.join(wd, g + ".t23.faa"), os.path.join(wd, g + ".t23.ffn")
    run([PROD, "-q", "-g", "23", "-p", "single", "-i", fna, "-a", faa, "-d", ffn, "-o", os.devnull])
    stop = {}
    for h, s in fasta(ffn):
        if "partial=00" in h:
            stop[h.split()[0]] = s[-3:].upper()
    q = os.path.join(wd, g + ".complete.faa")
    with open(q, "w") as o:
        for h, s in fasta(faa):
            k = h.split()[0]
            if k in stop:
                o.write(">%s\n%s\n" % (k, s.rstrip("*")))
    hits = os.path.join(wd, g + ".hits.tsv")
    run([DIAM, "blastp", "--quiet", "-p", "4", "-q", q, "-d", db, "-o", hits, "--max-target-seqs", "1",
         "--evalue", "1e-10", "--outfmt", "6", "qseqid", "sseqid", "pident", "length", "qlen", "slen",
         "qstart", "qend", "sstart", "send"])
    off = {c: [] for c in ("TAA", "TAG", "TGA", "TTA")}
    seen = set()
    for l in open(hits):
        f = l.rstrip("\n").split("\t")
        if f[0] in seen:
            continue
        seen.add(f[0])
        pid, ln, ql, sl, qe, se = float(f[2]), int(f[3]), int(f[4]), int(f[5]), int(f[7]), int(f[9])
        if pid < 40 or ln < 0.5 * ql or ql < 100:
            continue
        c = stop.get(f[0])
        if c in off:
            off[c].append((sl - se) - (ql - qe))
    n_stop = {c: sum(1 for v in stop.values() if v == c) for c in off}
    out = [g, str(len(stop))]
    for c in ("TAA", "TAG", "TGA", "TTA"):
        v = off[c]
        if v:
            out += [str(n_stop[c]), str(len(v)), "%.1f" % statistics.median(v),
                    "%.2f" % (sum(1 for x in v if abs(x) <= 10) / len(v)), "%.2f" % (sum(1 for x in v if x > 30) / len(v))]
        else:
            out += [str(n_stop[c]), "0", "NA", "NA", "NA"]
    print("\t".join(out))


if __name__ == "__main__":
    main(*sys.argv[1:4])
