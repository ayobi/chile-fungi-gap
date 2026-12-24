#!/usr/bin/env python3
"""
prelock_check_v3.py - checks to run before locking PROTOCOL.md.

Asks whether the main test can tell the answers apart, using the real number of
listed species and gap species in each genus. Also draws the 50 gap species for
the hand check (R3), unless that file is already there.

The test (section 7): take the gap share of each genus (gap species / listed
species), and average it over the genera that hold at least one target cluster.
The chance level comes from shuffling the gap shares between genera with similar
numbers of listed species AND the same lifestyle. The second column shows what
happens if lifestyle is ignored.

The simulated surveys are of soil: genera in the wood_saprotroph and other groups
are made five times harder to find than root partners and ground saprotrophs.

Uses only gap_results/species.tsv. No survey reads. Needs numpy.

  python3 prelock_check_v3.py --species gap_results/species.tsv \\
      --groups genus_groups.tsv --out prelock

genus_groups.tsv comes from make_groups.py.
"""
import argparse
import csv
import os
import random
from collections import Counter

import numpy as np

BIN = 5       # genera per size bin; genera tied in size always stay together
HARD_TO_FIND = {"wood_saprotroph": 0.2, "other": 0.2}      # in a soil survey


def size_bins(C, groups):
    """Lists of genus positions that may swap gap shares with each other."""
    out = []
    for group in sorted(set(groups)):
        ix = [i for i in np.argsort(-C, kind="stable") if groups[i] == group]
        i = 0
        while i < len(ix):
            j = min(len(ix), i + BIN)
            while j < len(ix) and C[ix[j]] == C[ix[j - 1]]:
                j += 1
            out.append(np.array(ix[i:j]))
            i = j
    return out


def shuffled(share, bins, n, rng):
    out = np.empty((n, len(share)))
    for ix in bins:
        out[:, ix] = rng.permuted(np.tile(share[ix], (n, 1)), axis=1)
    return out


def p_value(weights, share, null):
    """One-sided: is the average gap share higher than after shuffling?"""
    seen = weights @ share
    return (1 + (null @ weights >= seen - 1e-9).sum()) / (len(null) + 1)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--species", required=True)
    ap.add_argument("--groups", required=True, help="genus_groups.tsv from make_groups.py")
    ap.add_argument("--class-name", default="Agaricomycetes")
    ap.add_argument("--runs", type=int, default=1000, help="simulated surveys per cell")
    ap.add_argument("--perms", type=int, default=499, help="shuffles per survey")
    ap.add_argument("--seed", type=int, default=2026)
    ap.add_argument("--out", default="prelock")
    args = ap.parse_args()

    with open(args.species, encoding="utf-8", newline="") as fh:
        rows = [r for r in csv.DictReader(fh, delimiter="\t") if r["class"] == args.class_name]
    if not rows:
        ap.error("no species of class %s in %s" % (args.class_name, args.species))
    is_gap = lambda r: r["status"] == "none" and r["genus_in_reference"] == "yes"
    listed = Counter(r["genus"] for r in rows)
    gap = Counter(r["genus"] for r in rows if is_gap(r))
    genera = sorted(listed, key=lambda g: (-listed[g], g))
    C = np.array([listed[g] for g in genera])
    U = np.array([gap[g] for g in genera])
    if U.sum() == 0:
        ap.error("no gap species found")
    share = U / C

    with open(args.groups, encoding="utf-8", newline="") as fh:
        group_of = {r["genus"]: r["group"] for r in csv.DictReader(fh, delimiter="\t")}
    groups = [group_of.get(g, "not in table") for g in genera]
    waiting = [g for g, k in zip(genera, groups) if k in ("undecided", "not in table")]
    if waiting:
        ap.error("these genera have no group yet, add them with make_groups.py --decisions: "
                 + ", ".join(waiting))
    bins = size_bins(C, groups)
    bins_ignoring = size_bins(C, ["all"] * len(genera))
    ease = np.array([HARD_TO_FIND.get(k, 1.0) for k in groups])

    lines = ["%s: %d listed species in %d genera; %d gap species in %d genera"
             % (args.class_name, C.sum(), len(C), U.sum(), (U > 0).sum()),
             "", "  %-18s %7s %8s %5s  %s" % ("group", "genera", "species", "gap", "gap share")]
    for k in sorted(set(groups)):
        m = np.array([x == k for x in groups])
        lines.append("  %-18s %7d %8d %5d  %5.0f%%" % (
            k, m.sum(), C[m].sum(), U[m].sum(), 100 * U[m].sum() / C[m].sum()))
    lines += ["", "Simulated main test (p <= 0.05), %d surveys per cell" % args.runs,
              "clusters  true share   main test says yes   if lifestyle is ignored"]
    rng = np.random.default_rng(args.seed)
    owner = np.repeat(np.arange(len(C)), U)          # one entry per gap species
    for n in (50, 100, 200, 400):
        for true in (0.0, 0.25, 0.5, 0.75):
            main_yes = ignoring_yes = 0
            for _ in range(args.runs):
                w = rng.lognormal(0, 1, len(C)) * ease   # some genera are easier to find
                k = min(rng.binomial(n, true), len(owner))
                p = w[owner] / w[owner].sum()
                A = np.bincount(rng.choice(owner, k, replace=False, p=p), minlength=len(C))
                q = w * C
                A = A + rng.multinomial(n - k, q / q.sum())
                found = (A > 0).astype(float)
                main_yes += p_value(found, share, shuffled(share, bins, args.perms, rng)) <= 0.05
                ignoring_yes += p_value(
                    found, share, shuffled(share, bins_ignoring, args.perms, rng)) <= 0.05
            lines.append("%8d  %9.0f%%  %18.0f%%  %23.0f%%" % (
                n, 100 * true, 100 * main_yes / args.runs, 100 * ignoring_yes / args.runs))
    lines += ["", "Rows with true share 0% are false alarms and should be close to 5%."]

    os.makedirs(args.out, exist_ok=True)
    text = "\n".join(lines) + "\n"
    with open(os.path.join(args.out, "power_v3.txt"), "w") as fh:
        fh.write(text)
    print(text)

    path = os.path.join(args.out, "handcheck_50.tsv")
    if os.path.exists(path):
        print("%s already exists, so I left it alone." % path)
        return
    pool = sorted(r["species"] for r in rows if is_gap(r))
    info = {r["species"]: r for r in rows}
    with open(path, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["species", "family", "in_ncbi_taxonomy", "current_name",
                    "its_accession_found", "has_its_yes_no", "notes"])
        for s in random.Random(args.seed).sample(pool, min(50, len(pool))):
            w.writerow([s, info[s]["family"], info[s]["in_ncbi_taxonomy"], "", "", "", ""])
    print("Wrote %s" % path)


if __name__ == "__main__":
    main()
