#!/usr/bin/env python3
"""
distance_check.py - does the answer depend on clusters that are far from every named species?

Done after the result was known, so it explains the answer and does not change it. A target can have a genus and
still be distant from any named species, and then its genus is less certain. This repeats the main test after leaving
out targets whose closest named species is below a given identity. It also counts, genus by genus, how many targets
the Chilean list could explain.

Run it from ~/Downloads:   python3 distance_check_fix.py
Needs numpy. Writes distance_check.txt, or the file given with --out
"""
import argparse
import os
import sys

sys.dont_write_bytecode = True                  # leave the locked folder as it is


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--locked", default="chile-fungi-gap")
    ap.add_argument("--results", help="folder with clusters.tsv and genera.tsv (default: main_test in the locked folder)")
    ap.add_argument("--out", default="distance_check.txt")
    args = ap.parse_args()
    lk = lambda f: os.path.join(args.locked, f)
    res = args.results or lk("main_test")
    sys.path.insert(0, os.path.abspath(args.locked))
    import main_test as M
    import rehearsal_v3 as R

    joins = {r["genus"].strip(): r["joined"].strip() for r in R.read_tsv(lk("genus_map_final.tsv"))}
    groups = {r["genus"]: r["group"] for r in R.read_tsv(lk("genus_groups.tsv"))}
    table = M.genus_table(R.read_tsv(lk("species.tsv")), groups, lambda g: joins.get(g, g), lambda r: r["class"] == M.CLASS)
    targets = [r for r in R.read_tsv(os.path.join(res, "clusters.tsv")) if r["target"] == "yes" and r["class"] == M.CLASS]
    L = ["Main test without targets that are far from every named species", "",
         "%-26s %8s %7s %10s %10s %8s   %s" % ("closest named species", "targets", "genera", "gap share", "by chance", "p",
                                              "cannot be gap species")]
    for cut in (0, 80, 85, 90, 95):
        t = [r["genus"] for r in targets if float(r["best_named_identity"] or 0) >= cut]
        x = M.main_test(t, table)
        L.append("%-26s %8d %7d %9.1f%% %9.1f%% %8.4f   %d (%.0f%%)" % (
            ("any" if args.results else "any (the locked test)") if not cut else "at %d%% or closer" % cut, x["on_list"], x["genera"], 100 * x["T"],
            100 * x["expected"], x["p"], x["floor"], 100 * x["floor"] / x["on_list"]))

    genera = [(r["genus"], int(r["listed_species"]), int(r["gap_species"]), int(r["targets"]))
              for r in R.read_tsv(os.path.join(res, "genera.tsv")) if int(r["targets"])]
    genera.sort(key=lambda r: (-r[3], r[0]))
    none = [r for r in genera if not r[2]]
    more = [r for r in genera if r[3] > r[1]]
    L += ["", "Genera with a target: %d, holding %d targets" % (len(genera), sum(r[3] for r in genera)),
          "  no gap species at all: %d genera, %d targets" % (len(none), sum(r[3] for r in none)),
          "  more targets than listed species of any kind: %d genera, %d targets, %d listed species"
          % (len(more), sum(r[3] for r in more), sum(r[1] for r in more)),
          "", "%-18s %8s %12s %12s" % ("genus", "targets", "gap species", "listed")]
    L += ["%-18s %8d %12d %12d" % (g, t, u, c) for g, c, u, t in genera if t > 10]
    L.append("%-18s %8d" % ("these together", sum(r[3] for r in genera if r[3] > 10)))
    text = "\n".join(L) + "\n"
    with open(args.out, "w", encoding="utf-8") as fh:
        fh.write(text)
    print(text)


if __name__ == "__main__":
    main()
