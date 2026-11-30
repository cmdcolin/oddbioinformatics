import sys, collections
sites = {}
for line in open(sys.argv[1]):
    c, pos, ref, alt, cls = line.rstrip("\n").split("\t")
    if c != "chrom":
        sites[pos] = (ref, alt, cls)
alt_reads, depth = collections.Counter(), collections.Counter()
for line in sys.stdin:
    pos, ref, alts, ad = line.rstrip("\n").split("\t")
    if pos not in sites or ad == ".":
        continue
    sref, salt, cls = sites[pos]
    counts = dict(zip([ref] + alts.split(","), (int(x) for x in ad.split(","))))
    alt_reads[cls] += counts.get(salt, 0)
    depth[cls] += sum(counts.values())
for cls in sorted(depth):
    print(f"{sys.argv[2]}\t{cls}\t{alt_reads[cls]}\t{depth[cls]}")
