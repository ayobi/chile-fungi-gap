#!/usr/bin/env python3
"""
soil_names.py - species that ITSure named in the Chilean soil data and mycoBaseCL does not have.

  1. Picks the names: every species that ITSure identified at an error rate of 10% and that is in neither v1.0 nor v1.1 of the
     catalogue, in any record, nor a synonym that the main comparison found. This list was the input of new_records.py.
     If new_records/candidates.tsv is not the same list, it stops.
  2. Counts the answers of GBIF (new_records/new_records.tsv) for the manuscript.

Run it from ~/Downloads, after itsure_chile.py and new_records.py:   python3 soil_names.py
Writes soil_names/SOIL_NAMES.txt
"""
import argparse
import csv
import os
import sys
from collections import Counter, defaultdict

sys.dont_write_bytecode = True                  # leave the locked folder as it is
SAME_READS = "23ac86ad-cb17-45d3-8ed2-6ab79972f6a7"     # GBIF's copy of PRJEB19308, made by MGnify
BY_HAND = {"Hydrocina chaetocladia": "Tricladium chaetocladium"}   # sexual and asexual form (Webster et al. 1991), not in GBIF


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--locked", default="chile-fungi-gap")
    ap.add_argument("--clusters", default="second_look_fix/main_test/clusters.tsv")
    ap.add_argument("--names", default="itsure_chile/species_0.10.tsv")
    ap.add_argument("--catalogue", nargs="+", default=["mycoBaseCL_v1.0.tsv", "mycoBaseCL_v1.1_preliminary.tsv"])
    ap.add_argument("--gbif", default="new_records", help="folder of new_records.py")
    ap.add_argument("--out", default="soil_names")
    args = ap.parse_args()
    gb = lambda f: os.path.join(args.gbif, f)
    species = os.path.join(args.locked, "species.tsv")
    for f in (species, args.clusters, args.names, *args.catalogue, gb("candidates.tsv"), gb("new_records.tsv")):
        if not os.path.isfile(f):
            sys.exit("ERROR: %s is not here." % f)
    sys.path.insert(0, os.path.abspath(args.locked))
    import mycobase_gap_v3 as G
    csv.field_size_limit(10 ** 9)
    read = lambda f: list(csv.DictReader(open(f, encoding="utf-8"), delimiter="\t"))

    # ----- 1. the names -----
    listed = set()
    for f in args.catalogue:
        with open(f, encoding="utf-8") as fh:
            rows = csv.reader(fh, delimiter="\t", quoting=csv.QUOTE_NONE)
            at = next(rows).index("scientificName")
            listed |= {G.binomial(r[at]) for r in rows}
    for r in read(species):
        listed |= {G.binomial(m) for m in [r["species"], *r["matched_names"].split(" | ")] if m}
    named = [r for r in read(args.names) if r["outcome"] == "identified" and r["name"]]
    new = defaultdict(list)
    for r in named:
        if G.binomial(r["name"]) not in listed:
            new[G.binomial(r["name"])].append(r["sequence"])
    size = {r["cluster"]: (int(r["reads_D1"]), int(r["reads_D2"])) for r in read(args.clusters)}
    mine = {s: (len(q), sum(size[x][0] for x in q), sum(size[x][1] for x in q)) for s, q in new.items()}
    before = {r["species"]: (int(r["clusters"]), int(r["reads_D1"]), int(r["reads_D2"])) for r in read(gb("candidates.tsv"))}
    if mine != before:
        sys.exit("STOPPED: these are not the names in %s. Tell Claude." % gb("candidates.tsv"))

    # ----- 2. what GBIF says -----
    rows = read(gb("new_records.tsv"))
    if {r["species"] for r in rows} != set(mine):
        sys.exit("STOPPED: new_records.tsv does not have the same names. Tell Claude.")
    other = {r["species"]: r["on_the_list_as"] or BY_HAND.get(r["species"], "") for r in rows}
    left = [r for r in rows if not other[r["species"]]]
    group = Counter(r["group"] for r in left)
    dna = [r for r in left if r["group"] == "only DNA in Chile"]
    same = [r for r in dna if set(r["dna_datasets"].split()) == {SAME_READS}]
    L = ["Species named by ITSure (error rate 10%) in the Chilean soil data", "=" * 70, "",
         "  clusters with a species name                          %4d" % len(named),
         "  of these, the name is in mycoBaseCL v1.0 or v1.1      %4d" % (len(named) - sum(map(len, new.values()))),
         "  the name is in neither                                %4d, with %d names" % (sum(map(len, new.values())), len(new)), "",
         "  names on the list under another name                  %4d" % (len(rows) - len(left))]
    L += ["      %s, listed as %s" % (s, o) for s, o in sorted(other.items()) if o]
    L += ["  names left                                            %4d" % len(left), "",
          "  In GBIF, records from Chile:",
          "    a specimen, culture or sighting                     %4d" % group["specimen or sighting in Chile"],
          "    only DNA                                            %4d, of which %d only from PRJEB19308 itself" % (len(dna), len(same)),
          "    nothing                                             %4d" % group["nothing from Chile in GBIF"],
          "    name not in GBIF                                    %4d" % group["name not in GBIF"], "",
          "  Closest reference less than 98.5%% identical           %4d" % sum(float(r["best_identity"]) < 98.5 for r in left), "",
          "  With a specimen, culture or sighting: %s" % ", ".join(
              sorted(r["species"] for r in left if r["group"] == "specimen or sighting in Chile"))]
    os.makedirs(args.out, exist_ok=True)
    with open(os.path.join(args.out, "SOIL_NAMES.txt"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(L) + "\n")
    print("\n".join(L) + "\n\nThe names are the same as in %s. Wrote %s/SOIL_NAMES.txt" % (gb("candidates.tsv"), args.out))


if __name__ == "__main__":
    main()
