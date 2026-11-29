#!/usr/bin/env python3
"""Prints the X-transposed allele-sharing counts in docs/chrY.md.

Reads the pileups make_inputs.sh leaves in the work directory:

  <sample>.xtr.pile   chrY:3,050,000-6,234,000, position/depth/non-reference count

  usage:  python3 analysis.py [workdir]        (default: ./work)
"""

import sys

WORK = sys.argv[1] if len(sys.argv) > 1 else "work"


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
