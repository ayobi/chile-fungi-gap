#!/usr/bin/env python3
"""
itsure_chile.py - ITSure on the 5,507 clusters from Chilean forest soil.

The study used the method of the IMA Fungus paper (its-novelty). This runs ITSure on the same clusters, against the same UNITE
release, and compares the two. It is a try-out made after the result was known. The locked answer of the study stands.

Written down before the run:

  A. Do the species names make sense for Chile? ITSure is not told where the samples come from. If its names are better than
     those of a plain 97% cutoff, more of them should be on the Chilean list. A cutoff of 97% gives 22%.
     Good: the 95% interval of the share for ITSure, at species rank and an error rate of 10%, lies above that of the cutoff.
  B. Do both methods name the same genus? Good: the same genus in at least 95% of the clusters that both name, both at 20%.
  C. Does the main test still say no with the genera from ITSure? This is described. Nothing is decided with it.

Genera that the study treats as one (genus_map_final.tsv) are treated as one here too. If all candidates of an unresolved
cluster belong to one such group, the cluster counts as identified.

Run it from ~/Downloads, in an environment that has ITSure 0.4.0:

  python3 itsure_chile.py --threads 32

It makes the UNITE 10.2 reference first, if itsure_chile/unite_10.2 is not there yet. That is the slow part.
Writes itsure_chile/ITSURE.txt and itsure_chile/clusters.tsv. Nothing else is changed.
"""
import argparse
import csv
import json
import os
import re
import shutil
import subprocess
import sys
import time
from collections import Counter, defaultdict

sys.dont_write_bytecode = True                  # leave the locked folder as it is
NEEDED = "0.4.0"
RUNS = (("genus", "0.10"), ("genus", "0.20"), ("species", "0.10"), ("species", "0.20"))


def wilson(k, n, z=1.96):
    """95% interval of a share."""
    if not n:
        return 0.0, 1.0
    p, d = k / n, 1 + z * z / n
    mid, half = (p + z * z / (2 * n)) / d, z * ((p * (1 - p) + z * z / (4 * n)) / n) ** 0.5 / d
    return mid - half, mid + half


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--locked", default="chile-fungi-gap")
    ap.add_argument("--results", default="second_look_fix/main_test", help="the repaired main test")
    ap.add_argument("--unite", default="rehearsal/general.ITS2.fasta", help="UNITE 10.2 general release, cut to ITS2")
    ap.add_argument("--out", default="itsure_chile")
    ap.add_argument("--threads", type=int, default=os.cpu_count() or 1)
    args = ap.parse_args()
    lk = lambda f: os.path.join(args.locked, f)
    res = lambda f: os.path.join(args.results, f)
    p = lambda f: os.path.join(args.out, f)
    for f in (lk("main_test/clusters.fasta"), res("clusters.tsv"), res("second_look.json"), res("RESULT.txt"), args.unite):
        if not os.path.isfile(f):
            sys.exit("ERROR: %s is not here." % f)
    if shutil.which("itsure") is None:
        sys.exit("ERROR: itsure is not on the PATH. Activate its environment first:  conda activate itsure")
    version = subprocess.run(["itsure", "--version"], capture_output=True, text=True).stdout.split()[-1]
    if version != NEEDED:
        sys.exit("ERROR: this is ITSure %s, and the comparison is for %s." % (version, NEEDED))
    sys.path.insert(0, os.path.abspath(args.locked))
    import main_test as M
    import mycobase_gap_v3 as G
    import rehearsal_v3 as R
    os.makedirs(args.out, exist_ok=True)

    def itsure(*a):
        r = subprocess.run(["itsure", *a, "--threads", str(args.threads)], capture_output=True, text=True)
        if r.returncode:
            sys.exit("ERROR: itsure %s stopped:\n%s" % (a[0], r.stderr))
        return r.stdout

    # ----- 1. run ITSure -----
    ref = p("unite_10.2")
    if not os.path.isfile(os.path.join(ref, "itsure.json")):
        print("Making the reference from %s (the slow part)" % args.unite, flush=True)
        itsure("build", args.unite, "--output", ref, "--name", "UNITE 10.2")
    clusters = []
    with open(p("clusters.fasta"), "w") as fh:
        for h, s in R.read_fasta(lk("main_test/clusters.fasta")):
            clusters.append(h.split(";")[0])
            fh.write(">%s\n%s\n" % (clusters[-1], s))
    table, limits, seconds = {}, {}, {}
    for rank, rate in RUNS:
        print("Identifying to %s, error rate %s" % (rank, rate), flush=True)
        f, start = p("%s_%s.tsv" % (rank, rate)), time.time()
        text = itsure("identify", p("clusters.fasta"), "--reference", ref, "--output", f, "--rank", rank,
                      "--error-rate", rate, "--candidates", "0")
        seconds[rank, rate] = time.time() - start
        limits[rank, rate] = [l for l in text.splitlines() if re.match(r"(Absent|Candidates):", l)]
        table[rank, rate] = {r["sequence"]: r for r in R.read_tsv(f)}

    # ----- 2. genus calls, with the joined genera of the study -----
    joins = {r["genus"].strip(): r["joined"].strip() for r in R.read_tsv(lk("genus_map_final.tsv"))}
    joined = lambda g: joins.get(g, g)
    seen = defaultdict(Counter)
    import gzip
    with gzip.open(os.path.join(ref, "taxonomy.tsv.gz"), "rt", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["genus"]:
                seen[joined(r["genus"])][r["class"]] += 1
    class_of = {g: c.most_common(1)[0][0] for g, c in seen.items()}

    def genus_call(r):
        if r["outcome"] == "identified":
            return "identified", joined(r["name"])
        if r["outcome"] == "unresolved" and r["n_candidates"] != "NA":
            g = {joined(c.rsplit(":", 1)[0]) for c in r["candidates"].split(",")}
            if len(g) == 1:
                return "identified", g.pop()
        return ("absent" if r["outcome"] == "absent" else "unresolved"), ""

    calls = {rate: {q: genus_call(table["genus", rate][q]) for q in clusters} for rate in ("0.10", "0.20")}
    old = {r["cluster"]: r for r in R.read_tsv(res("clusters.tsv"))}
    if set(old) != set(clusters):
        sys.exit("ERROR: the clusters of the two runs are not the same.")
    paper = {q: (r["genus_call"], r["genus"]) for q, r in old.items()}
    n = len(clusters)
    pct = lambda k, m: "%5.1f%%" % (100 * k / m) if m else "    -"
    counts = [c for c in old[clusters[0]] if c.startswith("reads_")]
    reads = {q: sum(int(r[c]) for c in counts) for q, r in old.items()}
    total = sum(reads.values())

    L = ["ITSure %s on the Chilean soil clusters (a try-out, not part of the locked study)" % version, "=" * 90, "",
         "  %-34s %17s %17s %17s %14s" % ("GENUS RANK, %s clusters" % format(n, ","), "identified", "unresolved", "absent",
                                           "reads named")]
    for label, c in (("ITSure, error rate 10%", calls["0.10"]), ("ITSure, error rate 20%", calls["0.20"]),
                     ("the paper's method, 20%", paper)):
        k = Counter(x[0] for x in c.values())
        L.append("  %-34s" % label + "".join("%10d %s" % (k[o], pct(k[o], n)) for o in ("identified", "unresolved", "absent"))
                 + "%14s" % pct(sum(reads[q] for q in clusters if c[q][0] == "identified"), total))
    for key in RUNS[:2]:
        L.append("  Limits at %s: %s" % (key[1], " ".join(limits[key])))

    # ----- 3. rule B -----
    both = [q for q in clusters if paper[q][0] == "identified" and calls["0.20"][q][0] == "identified"]
    same = [q for q in both if paper[q][1] == calls["0.20"][q][1]]
    good_b = bool(both) and len(same) >= 0.95 * len(both)
    more = [q for q in clusters if calls["0.20"][q][0] == "identified" and paper[q][0] != "identified"]
    less = [q for q in clusters if calls["0.20"][q][0] != "identified" and paper[q][0] == "identified"]
    L += ["", "B. SAME GENUS? Both name %d clusters, and give the same genus to %d (%s).  %s" % (
              len(both), len(same), pct(len(same), len(both)).strip(), "GOOD" if good_b else "NOT GOOD"),
          "   Only ITSure names %d more, only the paper's method names %d more." % (len(more), len(less))]
    L += ["     differ: %s: paper %s, ITSure %s (best match %s%%)" % (
        q, paper[q][1], calls["0.20"][q][1], table["genus", "0.20"][q]["best_identity"])
        for q in sorted(set(both) - set(same), key=lambda q: -reads[q])[:12]]

    # ----- 4. rule A -----
    species = R.read_tsv(lk("species.tsv"))
    on_list = {G.binomial(m) for r in species if r["status"] in ("exact", "synonym", "accession")
               for m in [r["species"], *r["matched_names"].split(" | ")] if m}
    chile = lambda s: G.binomial(s) in on_list
    given = {rate: {q: r["name"] for q, r in table["species", rate].items() if r["outcome"] == "identified" and r["name"]}
             for rate in ("0.10", "0.20")}
    cut = {c: {q: r["best_name"] for q, r in old.items() if r["best_name"] and float(r["best_named_identity"]) >= c}
           for c in (97.0, 98.5)}
    L += ["", "A. SPECIES NAMES, and how many are on the Chilean list", "  %-52s %7s %8s %7s   %s" % (
        "", "names", "on list", "share", "95% interval")]
    share = {}

    def names_line(label, names):
        k = sum(map(chile, names))
        share[label] = (k, len(names), *wilson(k, len(names)))
        L.append("  %-52s %7d %8d %7s   %.0f%% to %.0f%%" % (
            label, len(names), k, pct(k, len(names)).strip(), 100 * share[label][2], 100 * share[label][3]))

    names_line("best match, 97% cutoff", list(cut[97.0].values()))
    names_line("best match, 98.5% cutoff", list(cut[98.5].values()))
    names_line("ITSure, error rate 10%", list(given["0.10"].values()))
    names_line("ITSure, error rate 20%", list(given["0.20"].values()))
    names_line("97% cutoff gives it, ITSure (10%) agrees", [s for q, s in cut[97.0].items() if given["0.10"].get(q) == s])
    names_line("97% cutoff gives it, ITSure (10%) gives another", [
        s for q, s in cut[97.0].items() if q in given["0.10"] and given["0.10"][q] != s])
    names_line("97% cutoff gives it, ITSure (10%) withholds it", [s for q, s in cut[97.0].items() if q not in given["0.10"]])
    good_a = share["ITSure, error rate 10%"][2] > share["best match, 97% cutoff"][3]
    L += ["  Paper's method for comparison: 20 names, 14 on the list (70%)",
          "  Interval for ITSure at 10%% above that of the 97%% cutoff: %s" % ("GOOD" if good_a else "NOT GOOD")]
    k = Counter(r["outcome"] for r in table["species", "0.10"].values())
    L.append("  At species rank and 10%%: identified %d, unresolved %d, absent %d" % (
        k["identified"], k["unresolved"], k["absent"]))

    # ----- 5. the main test -----
    look = json.load(open(res("second_look.json"), encoding="utf-8"))
    groups = {r["genus"]: r["group"] for r in R.read_tsv(lk("genus_groups.tsv"))}
    tab = M.genus_table(species, groups, joined, lambda r: r["class"] == M.CLASS)
    result = open(res("RESULT.txt"), encoding="utf-8").read()
    before = M.main_test([r["genus"] for r in old.values() if r["target"] == "yes" and r["class"] == M.CLASS], tab)
    if M.line("Main test, Agaricomycetes", before) not in result:
        sys.exit("STOPPED: the main test does not come out as in RESULT.txt. Tell me.")
    L += ["", "C. THE MAIN TEST WITH GENERA FROM ITSURE",
          "  %-46s %7s %8s %7s %9s %9s %8s" % ("", "targets", "on list", "genera", "gap share", "by chance", "p"),
          M.line("the paper's method (the study)", before)]
    runs = {}
    for label, rate in (("ITSure, error rate 10%", "0.10"), ("ITSure, error rate 20%", "0.20")):
        t = [calls[rate][q][1] for q in clusters if calls[rate][q][0] == "identified" and q not in look
             and float(old[q]["best_named_identity"]) < M.CUTOFF and class_of.get(calls[rate][q][1]) == M.CLASS]
        runs[label] = (M.main_test(t, tab), Counter(t))
        L.append(M.line(label, runs[label][0]))
    for label, (r, _) in runs.items():
        L.append("  %s: at least %d of the %d on the list (%s) cannot be gap species" % (
            label, r["floor"], r["on_list"], pct(r["floor"], r["on_list"]).strip()))
    top = runs["ITSure, error rate 10%"][1]
    L.append("  Genera with most targets at 10%%: %s" % ", ".join("%s %d" % x for x in top.most_common(12)))

    # ----- 6. the biggest clusters -----
    L += ["", "THE 20 CLUSTERS WITH MOST READS", "  %-6s %8s %6s  %-26s %-26s %s" % (
        "", "reads", "best", "paper's method, 20%", "ITSure, 10%", "ITSure, species, 10%")]
    show = lambda c: c[1] or c[0]
    for q in sorted(clusters, key=lambda q: -reads[q])[:20]:
        g, s = table["genus", "0.10"][q], table["species", "0.10"][q]
        c = calls["0.10"][q]
        new = c[1] or (c[0] if c[0] == "absent" or not g["name"] else "%s (%s)" % (g["name"], g["rank"]))
        L.append("  %-6s %8d %6s  %-26s %-26s %s" % (
            q, reads[q], g["best_identity"], show(paper[q]), new[:26], s["name"] if s["outcome"] == "identified" else s["outcome"]))
    L += ["", "  Seconds for %d clusters with %d threads: %s" % (n, args.threads, ", ".join(
        "%s at %s %.0f" % (*k, v) for k, v in seconds.items()))]

    M.write_tsv(p("clusters.tsv"), ["cluster", "reads", "paper_call", "paper_genus", "itsure_10_call", "itsure_10_genus",
                                    "itsure_20_call", "itsure_20_genus", "itsure_10_shared_name", "itsure_10_species",
                                    "best_named_identity", "best_name"],
                [[q, reads[q], *paper[q], *calls["0.10"][q], *calls["0.20"][q], table["genus", "0.10"][q]["name"],
                  given["0.10"].get(q, ""), old[q]["best_named_identity"], old[q]["best_name"]]
                 for q in sorted(clusters, key=lambda q: -reads[q])])
    with open(p("ITSURE.txt"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(L) + "\n")
    print("\n" + "\n".join(L))
    print("\nWrote ITSURE.txt and clusters.tsv in %s/" % args.out)


if __name__ == "__main__":
    main()
