"""Stop codon of every complete gene (prodigal partial=00) in one .ffn file; prints genome, table, n, TAA, TAG, TGA, TTA."""
import sys, collections
ffn, name, table = sys.argv[1:4]
c, seq, keep = collections.Counter(), [], False
def flush():
    if keep and seq:
        c["".join(seq)[-3:].upper()] += 1
for l in open(ffn):
    if l.startswith(">"):
        flush(); seq = []; keep = "partial=00" in l
    else:
        seq.append(l.strip())
flush()
n = sum(c.values())
print("\t".join([name, table, str(n)] + [str(c[k]) for k in ("TAA", "TAG", "TGA", "TTA")]))
