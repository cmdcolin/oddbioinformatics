import sys
S = ["NA12878", "NA12879", "NA12877", "NA12882", "NA12886", "NA12889", "NA12891", "NA12892"]
TRANSITION = {"A": "G", "G": "A", "C": "T", "T": "C"}


def alt_frac(ad):
    return sum(ad[1:]) / sum(ad)


print("chrom\tpos\tref\talt\tclass")
for line in open(sys.argv[1]):
    pos, ref, alt, *ads = line.rstrip("\n").split("\t")
    alts = [a for a in alt.split(",") if a != "<*>"]
    ads = [[int(x) for x in a.split(",")] for a in ads]
    if ref not in TRANSITION or any(sum(a) < 15 for a in ads):
        continue
    if not all(alt_frac(ads[S.index(s)]) < 0.05 for s in ["NA12891", "NA12892", "NA12878"]):
        continue
    homref = [alt_frac(a) < 0.05 for a in ads]
    if all(homref):
        if int(pos) % 50 == 0:
            print(f"chr20\t{pos}\t{ref}\t{TRANSITION[ref]}\tcontrol")
    elif len(alts) == 1 and len(alts[0]) == 1:
        f77 = alt_frac(ads[S.index("NA12877")])
        f89 = alt_frac(ads[S.index("NA12889")])
        cls = ("NA12877_homalt" if f77 > 0.9 else "NA12877_het" if 0.3 < f77 < 0.7
               else "NA12889_only" if f77 < 0.05 and f89 > 0.3 else None)
        if cls:
            print(f"chr20\t{pos}\t{ref}\t{alts[0]}\t{cls}")
