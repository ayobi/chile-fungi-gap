#!/usr/bin/env python3
"""
names_review.py - repeats the test with the names as Cristian Riquelme judged them.

GBIF suggested that some gap species have a reference under another name. C. Riquelme went through these names one by one, with
Index Fungorum, MycoBank, Catalogue of Life and the literature. His answers are in names_reviewed.tsv: yes, no or unsure.

  1. Looks up the spellings that he confirmed in UNITE and EUKARYOME.
  2. Takes species with a reference off the gap, twice: only the confirmed ones, then the unsure ones as well.
  3. Repeats the main test with each list, for mycoBaseCL v1.0 and v1.1. The clusters are not touched.
  4. Writes the shares that the shuffles of the main test gave, for a figure.

First it repeats the finished result from the same files. If that does not match RESULT.txt, it stops.
The locked answer stands. This is a check added afterwards.

Run it from ~/Downloads with the maintest environment:   python3 names_review.py
Writes names_review/NAMES.txt, names_review/taken_off.tsv and names_review/shuffles.tsv
"""
import argparse
import os
import sys
from collections import Counter, defaultdict

sys.dont_write_bytecode = True                  # leave the locked folder as it is


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--locked", default="chile-fungi-gap", help="folder of the locked test")
    ap.add_argument("--results", default="second_look_fix/main_test")
    ap.add_argument("--reviewed", default="names_reviewed.tsv")
    ap.add_argument("--checks", default="cristian_checks", help="folder written by cristian_checks.py")
    ap.add_argument("--species", default="gap_results_v11/species.tsv")
    ap.add_argument("--groups", default="genus_groups_v11.tsv")
    ap.add_argument("--unite", default="UNITE_public_20.11.2026.fasta.gz")
    ap.add_argument("--eukaryome", default="eukaryome/General_EUK_ITS_v2.1.fasta")
    ap.add_argument("--out", default="names_review")
    args = ap.parse_args()
    lk = lambda f: os.path.join(args.locked, f)
    res = lambda f: os.path.join(args.results, f)
    ck = lambda f: os.path.join(args.checks, f)
    for f in (res("RESULT.txt"), res("clusters.tsv"), args.reviewed, ck("not_gap.tsv"), args.species, args.groups,
              args.unite, args.eukaryome):
        if not os.path.isfile(f):
            sys.exit("ERROR: %s is not here." % f)
    sys.path.insert(0, os.path.abspath(args.locked))
    import numpy as np
    import main_test as M
    import mycobase_gap_v3 as G
    import rehearsal_v3 as R

    answers = R.read_tsv(args.reviewed)
    if {r["answer"] for r in answers} - {"yes", "no", "unsure"}:
        sys.exit("ERROR: an answer in %s is not yes, no or unsure." % args.reviewed)
    pick = lambda sheet, answer: [r for r in answers if r["sheet"] == sheet and r["answer"] == answer]

    # ----- 1. confirmed spellings in the references -----
    print("Reading the names in the references (a few minutes)", flush=True)
    where = defaultdict(set)
    with G.open_text(args.unite) as fh:
        for l in fh:
            if l[0] == ">":
                name = G.binomial(G.parse_unite(l[1:].strip())[1].get("s", ""))
                if name:
                    where[name].add("UNITE")
    for name in G.read_reference(args.eukaryome, set())["names"]:
        where[name].add("EUKARYOME")
    L = ["The test with the names as C. Riquelme judged them (not the locked test)", "=" * 78, ""]
    for sheet, what in (("synonym", "synonyms suggested by GBIF"), ("rust", "rusts with another name in GBIF"),
                        ("spelling", "similar spellings in GBIF")):
        c = Counter(r["answer"] for r in answers if r["sheet"] == sheet)
        L.append("  %-34s %3d: yes %d, no %d, unsure %d" % (what, sum(c.values()), c["yes"], c["no"], c["unsure"]))

    why = {"yes": {}, "unsure": {}}
    for r in R.read_tsv(ck("not_gap.tsv")):
        if not r["why"].startswith("GBIF synonym"):
            why["yes"][r["species"]] = r["why"]
    for r in R.read_tsv(lk("prelock/handcheck_50_final.tsv")):
        if r["has_its_yes_no"].strip().lower() == "yes":
            why["yes"].setdefault(r["species"], "hand check")
    records = len(why["yes"])
    for a in ("yes", "unsure"):
        for r in pick("synonym", a):
            why[a][r["species"]] = "synonym: " + r["other_name"]
        for r in pick("spelling", a):
            hit = [n for n in r["other_name"].split("; ") if n in where]
            if hit:
                why[a][r["species"]] = "spelling: %s (%s)" % (hit[0], " and ".join(sorted(where[hit[0]])))
    spelled = [(s, w) for a in why for s, w in why[a].items() if w.startswith("spelling")]
    L += ["", "  Spellings he did not reject that are in a reference: %s" % (
        "; ".join("%s, %s" % (s, w[10:]) for s, w in spelled) or "none")]
    # two listed rusts that are one species: keep one of them
    listed = {r["species"] for r in R.read_tsv(lk("species.tsv"))}
    twice = {r["species"] for r in pick("rust", "yes") if r["other_name"] in listed}
    L.append("  Listed twice under two names: %s" % (", ".join(sorted(twice)) or "none"))
    L.append("  Taken off the gap: %d with an ITS record of their own, and by name %d confirmed or %d with the unsure ones" % (
        records, len(why["yes"]) - records, len(why["yes"]) - records + len(why["unsure"])))

    # ----- 2 and 3. the test -----
    joins = {r["genus"].strip(): r["joined"].strip() for r in R.read_tsv(lk("genus_map_final.tsv"))}
    joined = lambda g: joins.get(g, g)
    lists = {}
    for v, sp, gr in (("v1.0", lk("species.tsv"), lk("genus_groups.tsv")), ("v1.1", args.species, args.groups)):
        species, gr = R.read_tsv(sp), {r["genus"]: r["group"] for r in R.read_tsv(gr)}
        lists[v] = (species, gr)
        for label, off in (("confirmed names", set(why["yes"])), ("confirmed and unsure", set(why["yes"]) | set(why["unsure"]))):
            lists["%s, %s" % (v, label)] = (
                [dict(r, status="corrected") if r["status"] == "none" and r["species"] in off else r
                 for r in species if r["species"] not in twice], gr)
    targets = [r["genus"] for r in R.read_tsv(res("clusters.tsv")) if r["target"] == "yes" and r["class"] == M.CLASS]
    table = lambda v: M.genus_table(lists[v][0], lists[v][1], joined, lambda r: r["class"] == M.CLASS)
    result = open(res("RESULT.txt"), encoding="utf-8").read()
    if M.line("Main test, Agaricomycetes", M.main_test(targets, table("v1.0"))) not in result:
        sys.exit("STOPPED: the main test does not come out as in RESULT.txt. Tell me.")
    L += ["", "  %-46s %7s %8s %7s %9s %9s %8s" % ("MAIN TEST, Agaricomycetes", "targets", "on list", "genera", "gap share",
                                                    "by chance", "p")]
    L += [M.line(v, M.main_test(targets, table(v))) for v in lists]
    L += ["", "GAP SPECIES, all classes"]
    for v, (species, _) in lists.items():
        gap = [r for r in species if r["status"] == "none" and r["genus_in_reference"] == "yes"]
        a, b = sum(r["class"] == "Pucciniomycetes" for r in gap), sum(r["class"] == "Pucciniomycetes" for r in species)
        L.append("  %-30s %5d of %5d (%.1f%%)    rusts and relatives %d of %d (%.0f%%)" % (
            v, len(gap), len(species), 100 * len(gap) / len(species), a, b, 100 * a / b))

    # ----- 4. the shuffles behind the main test -----
    os.makedirs(args.out, exist_ok=True)
    t = table("v1.0")
    hit = np.array([g in set(targets) for g in t["genera"]], float)
    share = t["U"] / t["C"]
    null = M.P.shuffled(share, M.P.size_bins(t["C"], t["groups"]), M.SHUFFLES, np.random.default_rng(M.SEED)) @ hit / hit.sum()
    edges = np.arange(0.0, 1.0001, 0.01)
    n, _ = np.histogram(null, edges)
    M.write_tsv(os.path.join(args.out, "shuffles.tsv"), ["gap_share_from", "gap_share_to", "shuffles"],
                [["%.2f" % a, "%.2f" % b, k] for a, b, k in zip(edges, edges[1:], n) if k])
    lo, hi = np.quantile(null, (0.025, 0.975))
    L += ["", "  Main test, v1.0: found %.1f%%. Of the %d shuffles, 95%% lie between %.1f%% and %.1f%%; %d reach what was found." % (
        100 * share @ hit / hit.sum(), len(null), 100 * lo, 100 * hi, (null >= share @ hit / hit.sum() - 1e-12).sum())]

    M.write_tsv(os.path.join(args.out, "taken_off.tsv"), ["species", "answer", "why"],
                [[s, a, w] for a in why for s, w in sorted(why[a].items())])
    with open(os.path.join(args.out, "NAMES.txt"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(L) + "\n")
    print("\n" + "\n".join(L))


if __name__ == "__main__":
    main()
