#!/usr/bin/env python3
"""
make_groups.py - sort the listed genera by lifestyle, using FungalTraits.

  git clone --depth 1 https://github.com/globalbioticinteractions/fungaltraits
  python3 make_groups.py \
      --species gap_results/species.tsv \
      --traits fungaltraits/polme2020-s1-fungal-traits-genera.tsv \
      --out genus_groups.tsv

Groups (from the primary lifestyle in FungalTraits, Polme et al. 2020):
  root_partner        ectomycorrhizal, arbuscular mycorrhizal
  ground_saprotroph   soil, litter, dung or unspecified saprotroph
  wood_saprotroph     wood saprotroph
  other               pathogens, lichens, parasites and everything else

Genera missing from FungalTraits get the group that at least two thirds of
their family has there. Those guesses, and genera with no answer at all, are
listed in <out>.check.tsv. To overrule any genus, make a tab-separated file with
the columns genus, group, reason and pass it with --decisions.

Python 3.8+, standard library only.
"""
import argparse
import csv
import os
import sys
from collections import Counter, defaultdict

GROUP = {
    "ectomycorrhizal": "root_partner", "arbuscular_mycorrhizal": "root_partner",
    "soil_saprotroph": "ground_saprotroph", "litter_saprotroph": "ground_saprotroph",
    "dung_saprotroph": "ground_saprotroph", "unspecified_saprotroph": "ground_saprotroph",
    "wood_saprotroph": "wood_saprotroph",
}
GROUPS = ["root_partner", "ground_saprotroph", "wood_saprotroph", "other"]
SECOND_TEST = {
    "Dothideomycetes", "Sordariomycetes", "Eurotiomycetes", "Leotiomycetes",
    "Pezizomycetes", "Glomeromycetes", "Tremellomycetes",
}
# Protocol section 4: lifestyles kept in the second test (dung is not one of them).
SECOND_KEEP = {
    "ectomycorrhizal", "arbuscular_mycorrhizal", "soil_saprotroph",
    "litter_saprotroph", "wood_saprotroph", "unspecified_saprotroph",
}


def read_tsv(path):
    with open(path, encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--species", required=True, help="gap_results/species.tsv")
    ap.add_argument("--traits", required=True, help="FungalTraits genus table (TSV)")
    ap.add_argument("--decisions", help="your own choices: genus, group, reason")
    ap.add_argument("--out", default="genus_groups.tsv")
    args = ap.parse_args()

    species = read_tsv(args.species)
    traits = read_tsv(args.traits)
    if not traits or "primary_lifestyle" not in traits[0] or "GENUS" not in traits[0]:
        sys.exit("ERROR: %s does not look like the FungalTraits genus table." % args.traits)

    by_genus, by_family = defaultdict(list), defaultdict(Counter)
    for t in traits:
        life = t["primary_lifestyle"].strip()
        if life:
            by_genus[t["GENUS"].strip()].append((t["Class"].strip(), life))
            by_family[t["Family"].strip()][GROUP.get(life, "other")] += 1

    decided = {}
    if args.decisions:
        for d in read_tsv(args.decisions):
            if d["group"] not in GROUPS:
                sys.exit("ERROR: unknown group %r for %s. Use one of: %s"
                         % (d["group"], d["genus"], ", ".join(GROUPS)))
            decided[d["genus"].strip()] = d["group"]

    listed = defaultdict(lambda: {"n": 0, "gap": 0})
    for s in species:
        g = listed[s["genus"]]
        g["class"], g["family"] = s["class"], s["family"]
        g["n"] += 1
        g["gap"] += s["status"] == "none" and s["genus_in_reference"] == "yes"
    unknown = sorted(set(decided) - set(listed))
    if unknown:
        sys.exit("ERROR: in --decisions but not on the list: " + ", ".join(unknown))

    rows, check = [], []
    for name in sorted(listed):
        g = listed[name]
        # A few genus names are used twice in FungalTraits: prefer the right class.
        hits = [l for c, l in by_genus.get(name, []) if c == g["class"]] \
            or [l for _, l in by_genus.get(name, [])]
        life = hits[0] if hits else ""
        if name in decided:
            group, source = decided[name], "decision"
        elif len({GROUP.get(l, "other") for l in hits}) == 1:
            group, source = GROUP.get(life, "other"), "FungalTraits"
        else:
            votes = by_family.get(g["family"], Counter())
            best, k = votes.most_common(1)[0] if votes else ("", 0)
            if votes and "incertae" not in g["family"].lower() and 3 * k >= 2 * sum(votes.values()):
                group, source = best, "family guess (%d of %d genera)" % (k, sum(votes.values()))
            else:
                group, source = "undecided", "no answer"
            check.append([name, g["class"], g["family"], g["n"], g["gap"], group, source])
        second = g["class"] in SECOND_TEST and (
            life in SECOND_KEEP or (not life and group not in ("other", "undecided")))
        rows.append([name, group, life, g["class"], g["family"], source,
                     "yes" if second else "no"])

    def write(path, header, body):
        with open(path, "w", encoding="utf-8", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(header)
            w.writerows(body)

    write(args.out, ["genus", "group", "primary_lifestyle", "class", "family", "source",
                     "in_second_test"], rows)
    check.sort(key=lambda r: (r[1] != "Agaricomycetes", r[5] != "undecided", -r[4], r[0]))
    check_path = os.path.splitext(args.out)[0] + ".check.tsv"
    write(check_path, ["genus", "class", "family", "listed_species", "gap_species", "group",
                       "source"], check)

    group_of = {r[0]: r[1] for r in rows}

    def table(title, keep):
        print(title)
        print("  %-18s %7s %8s %5s  %s" % ("group", "genera", "species", "gap", "gap share"))
        for group in GROUPS + ["undecided"]:
            names = [n for n in listed if keep(n) and group_of[n] == group]
            n = sum(listed[x]["n"] for x in names)
            k = sum(listed[x]["gap"] for x in names)
            if names:
                print("  %-18s %7d %8d %5d  %5.0f%%" % (group, len(names), n, k, 100.0 * k / n))
        print()

    in_second = {r[0] for r in rows if r[6] == "yes"}
    table("Main test: Agaricomycetes", lambda n: listed[n]["class"] == "Agaricomycetes")
    table("Second test: soil-type genera of the other classes", lambda n: n in in_second)
    main_check = [r for r in check if r[1] == "Agaricomycetes"]
    print("Agaricomycetes genera to check: %d (%d guessed from family, %d undecided)" % (
        len(main_check), sum(r[5] != "undecided" for r in main_check),
        sum(r[5] == "undecided" for r in main_check)))
    for r in main_check:
        print("  %-20s %-22s %d listed, %d gap   %s, %s" % (r[0], r[2], r[3], r[4], r[5], r[6]))
    print("\nWrote %s and %s" % (args.out, check_path))


if __name__ == "__main__":
    main()
