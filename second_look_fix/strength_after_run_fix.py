#!/usr/bin/env python3
"""
strength_after_run.py - how strong was the main test for the survey we got?

Done after the result was known, so it explains the answer and does not change it. The simulations made before
locking (prelock/power_v3.txt) went up to 400 targets, and there the targets would fall in many genera. The real
survey gave fewer genera. This repeats the same simulation with the number of targets on the list that we got, twice:

  as before     genera differ as much in how easily they are found as in prelock_check_v3.py
  like ours     genera differ more, chosen so that the targets fall in about as many genera as ours did

Run it from ~/Downloads:   python3 strength_after_run_fix.py --results second_look_fix/main_test
Needs numpy. Writes strength_after_run.txt, or the file given with --out
"""
import argparse
import csv
import os
import sys
from collections import Counter

import numpy as np

sys.dont_write_bytecode = True                  # leave the locked folder as it is
TRUE = (0.00, 0.10, 0.25)                       # share of targets that are gap species
BEFORE = 1.0                                    # how much genera differ, as in prelock_check_v3.py


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--locked", default="chile-fungi-gap")
    ap.add_argument("--results", help="folder with genera.tsv (default: main_test in the locked folder)")
    ap.add_argument("--out", default="strength_after_run.txt")
    ap.add_argument("--runs", type=int, default=1000)
    args = ap.parse_args()
    sys.path.insert(0, os.path.abspath(args.locked))
    import prelock_check_v3 as P

    def rows(name):
        with open(os.path.join(args.locked, name), encoding="utf-8", newline="") as fh:
            return list(csv.DictReader(fh, delimiter="\t"))

    joins = {r["genus"].strip(): r["joined"].strip() for r in rows("genus_map_final.tsv")}
    group = {r["genus"]: r["group"] for r in rows("genus_groups.tsv")}
    listed, gap = Counter(), Counter()
    for r in rows("species.tsv"):
        if r["class"] == "Agaricomycetes" and r["species"] != "Sugiyamaella castrensis":
            g = joins.get(r["genus"], r["genus"])
            listed[g] += 1
            gap[g] += r["status"] == "none" and r["genus_in_reference"] == "yes"
    genera = sorted(listed, key=lambda g: (-listed[g], g))
    C, U = np.array([listed[g] for g in genera]), np.array([gap[g] for g in genera])
    groups = [group[g] for g in genera]
    share, bins = U / C, P.size_bins(C, groups)
    ease = np.array([P.HARD_TO_FIND.get(k, 1.0) for k in groups])
    owner = np.repeat(np.arange(len(C)), U)
    rng = np.random.default_rng(2026)

    with open(os.path.join(args.results or os.path.join(args.locked, "main_test"), "genera.tsv"), encoding="utf-8",
              newline="") as fh:
        got = [int(r["targets"]) for r in csv.DictReader(fh, delimiter="\t") if r["genus"] in listed]
    TARGETS, GENERA = sum(got), sum(n > 0 for n in got)

    def survey(true, spread, rng):
        """Targets per genus in one made-up survey."""
        w = rng.lognormal(0, spread, len(C)) * ease
        k = min(rng.binomial(TARGETS, true), len(owner))
        p = w[owner] / w[owner].sum()
        k = min(k, np.count_nonzero(p))
        A = np.bincount(rng.choice(owner, k, replace=False, p=p), minlength=len(C))
        return A + rng.multinomial(TARGETS - k, w * C / (w * C).sum())

    def spread_like_ours(true):
        """The spread at which the targets fall in as many genera as ours, by halving the interval."""
        lo, hi = 0.5, 6.0
        for _ in range(12):
            mid = (lo + hi) / 2
            r = np.random.default_rng(1)
            many = np.mean([(survey(true, mid, r) > 0).sum() for _ in range(300)])
            lo, hi = (mid, hi) if many > GENERA else (lo, mid)
        return round((lo + hi) / 2, 1)

    L = ["%d targets in %d genera, %d simulated surveys per line, %d genera with %d listed and %d gap species"
         % (TARGETS, GENERA, args.runs, len(C), C.sum(), U.sum()), "",
         "%-12s %-10s %14s %18s" % ("genera found", "true share", "genera hit", "test says yes")]
    for true in TRUE:
        for label, spread in (("as before", BEFORE), ("like ours", spread_like_ours(true))):
            yes, hit = 0, []
            for _ in range(args.runs):
                found = (survey(true, spread, rng) > 0).astype(float)
                hit.append(found.sum())
                yes += P.p_value(found, share, P.shuffled(share, bins, 499, rng)) <= 0.05
            L.append("%-12s %9.0f%% %14.0f %17.0f%%" % (label, 100 * true, np.mean(hit), 100 * yes / args.runs))
    text = "\n".join(L) + "\n"
    with open(args.out, "w", encoding="utf-8") as fh:
        fh.write(text)
    print(text)


if __name__ == "__main__":
    main()
