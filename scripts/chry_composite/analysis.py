#!/usr/bin/env python3
"""Prints the allele-sharing and contamination counts in docs/chrY.md.

Reads data/chm13_realign.tsv and the pileups make_inputs.sh leaves in the work
directory:

  <sample>.xtr.pile   chrY:3,050,000-6,234,000, position/depth/non-reference count
  <sample>.msy.pile   chrY:13,000,000-20,000,000, position/ref/depth/bases
  family.chr20.pile   chr20:31-35 Mb, seven samples, no reference

  usage:  python3 analysis.py [workdir]        (default: ./work)
"""

import collections
import csv
import os
import sys

WORK = sys.argv[1] if len(sys.argv) > 1 else "work"
DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")


def sites(sample, mindepth=3, minalt=2, frac=0.8):
    """Positions where the sample's reads disagree with the chrY reference."""
    called, covered = set(), {}
    for line in open(f"{WORK}/{sample}.xtr.pile"):
        pos, depth, alt = (int(x) for x in line.split())
        if depth < mindepth:
            continue
        covered[pos] = (depth, alt)
        if alt >= minalt and alt / depth >= frac:
            called.add(pos)
    return called, covered


print("non-reference alleles in the X-transposed region")
xx_sites, _ = sites("NA12878_mother")
print(f"  sites called from NA12878 reads ({len(xx_sites):,}), carried by:")
for label, s in [("NA12882", "NA12882_son"), ("NA12886", "NA12886_son2"),
                 ("NA12889", "NA12889_unrel_male"), ("NA12891", "NA12891_her_father"),
                 ("NA12879", "NA12879_daughter")]:
    _, cov = sites(s)
    shared = [p for p in xx_sites if p in cov]
    carry = [p for p in shared if cov[p][1] / cov[p][0] >= 0.5]
    print(f"    {label:24s} {100 * len(carry) / max(1, len(shared)):5.1f}%  ({len(carry):,}/{len(shared):,})")

xy_sites, _ = sites("NA12882_son", mindepth=5, minalt=3)
_, xx_cov = sites("NA12878_mother")
shared = [p for p in xy_sites if p in xx_cov]
carry = [p for p in shared if xx_cov[p][1] / xx_cov[p][0] >= 0.5]
print(f"  sites called from NA12882 reads ({len(xy_sites):,}), carried by:")
print(f"    {'NA12878':24s} {100 * len(carry) / max(1, len(shared)):5.1f}%  ({len(carry):,}/{len(shared):,})")


def genotype(c, mindepth=15, purity=0.85):
    total = sum(c.values())
    if total >= mindepth:
        base, n = c.most_common(1)[0]
        return base if n / total >= purity else None
    return None


def pileup_counts(bases):
    counts, i = collections.Counter(), 0
    while i < len(bases):
        ch = bases[i]
        if ch.upper() in "ACGT":
            counts[ch.upper()] += 1
            i += 1
        elif ch == "^":
            i += 2
        elif ch in "+-":
            j, num = i + 1, ""
            while j < len(bases) and bases[j].isdigit():
                num += bases[j]
                j += 1
            i = j + int(num or 0)
        else:
            i += 1
    return counts


def base_counts(sample):
    out = {}
    for line in open(f"{WORK}/{sample}.msy.pile"):
        pos, ref, _, bases = line.rstrip("\n").split("\t")
        counts = pileup_counts(bases.replace(".", ref).replace(",", ref))
        if counts:
            out[int(pos)] = counts
    return out


print("\nY lineage of XX reads in chrY:13-20 Mb")
lineage = {p: genotype(c, 8, 0.9) for p, c in base_counts("NA12882_son").items()}
other = {p: genotype(c, 8, 0.9) for p, c in base_counts("NA12891_her_father").items()}
informative = {p: (b, other[p]) for p, b in lineage.items() if b and other.get(p) and b != other[p]}
print(f"  sites where the NA12882 and NA12891 Ys differ: {len(informative):,}")
for s in ["NA12878_mother", "NA12879_daughter"]:
    counts = base_counts(s)
    a = sum(counts[p][x] for p, (x, _) in informative.items() if p in counts)
    b = sum(counts[p][y] for p, (_, y) in informative.items() if p in counts)
    print(f"    {s.split('_')[0]:10s} reads with NA12882's allele {a:3d}, with NA12891's {b:3d}")

print("\nmale DNA predicted from the MSY: GRCh38 MAPQ >= 30 reads still on CHM13 chrY at MAPQ >= 30")
stay = collections.defaultdict(lambda: collections.defaultdict(int))
primary = collections.defaultdict(int)
for r in csv.DictReader(open(f"{DATA}/chm13_realign.tsv"), delimiter="\t"):
    primary[r["sample"]] += int(r["reads"])
    if r["grch38_mapq"] == "MAPQ30" and r["chm13_destination"] == "chrY_MAPQ30":
        stay[r["sample"]][r["grch38_region"]] += int(r["reads"])
for xx in ["NA12878", "NA12879"]:
    f = stay[xx]["other_MSY"] / stay["NA12882"]["other_MSY"]
    print(f"  {xx}: {100 * f:.2f}% of NA12882's reads in the rest of the MSY")
    for region in ["X-transposed", "centromeric_satellite", "proximal_PAR2_satellite"]:
        print(f"    {region:24s} predicted {f * stay['NA12882'][region]:6,.0f}   observed {stay[xx][region]:6,}")
    print(f"    all chrY reads from male DNA: {f * primary['NA12882']:,.0f} of {primary[xx]:,}")


print("\nNA12878 reads carrying a relative's allele on chr20:31-35 Mb")
family = ["NA12878", "NA12877", "NA12879", "NA12882", "NA12886", "NA12889", "NA12891"]
donor = {"NA12877": [0, 0, 0], "NA12889": [0, 0, 0]}
mismatches = total = 0
for line in open(f"{WORK}/family.chr20.pile"):
    fields = line.rstrip("\n").split("\t")
    counts = {s: pileup_counts(fields[4 + 3 * i]) for i, s in enumerate(family)}
    calls = {s: genotype(c) for s, c in counts.items()}
    own = calls["NA12878"]
    if own and all(calls.values()) and len(set(calls.values())) == 1:
        mismatches += sum(counts["NA12878"].values()) - counts["NA12878"][own]
        total += sum(counts["NA12878"].values())
    elif own:
        for d, tally in donor.items():
            if calls[d] and calls[d] != own:
                tally[0] += 1
                tally[1] += counts["NA12878"][calls[d]]
                tally[2] += sum(counts["NA12878"].values())
print(f"  sequencing error, per specific base: {100 * mismatches / total / 3:.3f}%")
for d, (sites, alt, depth) in donor.items():
    print(f"  {sites:4d} sites homozygous in NA12878 and for another base in {d}: {100 * alt / depth:.2f}% of reads")
