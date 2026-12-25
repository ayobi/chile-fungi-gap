#!/usr/bin/env python3
"""
rust_names.py - who described the rusts without a reference, and how many of them GenBank knows at all.

C. Riquelme's point: between about 1880 and 1920 it was common to describe a new rust for each host plant, as Spegazzini,
Dietel, Neger and the Sydows did. This counts how many of the listed Pucciniomycetes they described. The author counted is the
one who first described the species, which is the name in brackets when there is one.

NCBI Taxonomy holds names that have a sequence record. A rust that it does not know has no sequence of any gene there under
that name.

Run it from ~/Downloads:   python3 rust_names.py
Needs mycoBaseCL_v1.0.tsv and the folder chile-fungi-gap. Writes rust_names.txt
"""
import csv
import os
import re
import sys

sys.dont_write_bytecode = True
sys.path.insert(0, os.path.abspath("chile-fungi-gap"))
import mycobase_gap_v3 as G  # noqa: E402

FOUR = re.compile(r"Speg\.|Dietel|Neger|Syd\.")


def main():
    with open("chile-fungi-gap/species.tsv", encoding="utf-8", newline="") as fh:
        rusts = {r["species"]: r for r in csv.DictReader(fh, delimiter="\t") if r["class"] == "Pucciniomycetes"}
    author = {}
    with open("mycoBaseCL_v1.0.tsv", encoding="utf-8") as fh:
        rows = csv.reader(fh, delimiter="\t", quoting=csv.QUOTE_NONE)
        head = next(rows)
        for row in rows:
            d = dict(zip(head, row))
            name = G.binomial(d["scientificName"])
            if d["taxonRank"] == "species" and name in rusts:
                author.setdefault(name, d["scientificNameAuthorship"].strip())
    if set(author) != set(rusts):
        sys.exit("ERROR: no author for " + ", ".join(sorted(set(rusts) - set(author))[:5]))

    def first(name):
        m = re.match(r"\(([^)]*)\)", author[name])
        return m.group(1) if m else author[name]

    gap = [n for n, r in rusts.items() if r["status"] == "none" and r["genus_in_reference"] == "yes"]
    other = [n for n in rusts if n not in set(gap)]
    L = ["Listed rusts and relatives (Pucciniomycetes): %d" % len(rusts), "",
         "%-42s %6s %28s %24s" % ("", "", "first described by the four", "known to NCBI Taxonomy")]
    for label, names in (("without a reference, genus has one (gap)", gap), ("all others", other)):
        a = sum(bool(FOUR.search(first(n))) for n in names)
        b = sum(rusts[n]["in_ncbi_taxonomy"] == "yes" for n in names)
        L.append("%-42s %6d %20d (%3.0f%%) %17d (%3.0f%%)" % (
            label, len(names), a, 100 * a / len(names), b, 100 * b / len(names)))
    with open("chile-fungi-gap/species.tsv", encoding="utf-8", newline="") as fh:
        every = [r for r in csv.DictReader(fh, delimiter="\t") if r["status"] == "none" and r["genus_in_reference"] == "yes"]
    L += ["", "Gap species of all classes: %d, of which NCBI Taxonomy knows %d" % (
        len(every), sum(r["in_ncbi_taxonomy"] == "yes" for r in every))]
    L += ["", "The four: Spegazzini, Dietel, Neger, and the Sydows (counted once when they described a rust together)"]
    with open("rust_names.txt", "w", encoding="utf-8") as fh:
        fh.write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
