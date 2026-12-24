#!/usr/bin/env python3
"""
rehearsal_v3.py - the dress rehearsal of PROTOCOL.md, section 6 (R1 and R2).

Uses reference sequences only. No survey reads.

It takes Chilean Agaricomycetes species that DO have reference sequences, picks
up to three sequences of each from the full UNITE+INSD dataset (never ones that
are also in the general release), and asks two questions:

  R1  with the species left in the reference, how often is it wrongly called
      missing? (false alarms)
  R2  with the species taken out of the reference, how often does the sequence
      become a target cluster with the right genus? (sensitivity)

Version 3 fixes a bug in version 2: ITSx overwrote the file of test sequences,
so version 2 scored only 539 of the 1,774. Finished steps are now checked for
changes before they are reused, and a low ITS2 count stops the script.

New since version 1:
  - The second look (protocol 5.4, rule 3): a sequence is not a target if any
    named sequence in the full UNITE+INSD dataset is at least 98.5% identical.
    Version 1 left this out, so it counted too many false alarms.
  - --genus-map joins genera that are one lineage under two names (protocol 5.5).
  - A list of the genera most often confused, to help make that map.

In the second look a test sequence never counts itself, nor any record from the
same submission (accession numbers within 100 of its own). EUKARYOME is left out
here, because it can hold the test sequence itself under another ID.

Three definitions of "species missing" are compared, all with the same genus
call from its-novelty:

  absent     the three-outcome method says absent at species rank (protocol 5.4)
  below97    no named species in the reference is 97% identical or closer
  below98.5  the same at 98.5%

  python3 rehearsal_v3.py \\
      --its-novelty ~/repos/its-novelty \\
      --general sh_general_release_dynamic_20.11.2026.fasta \\
      --full UNITE_public_20.11.2026.fasta.gz \\
      --species gap_results/species.tsv \\
      --groups genus_groups.tsv \\
      --out rehearsal --threads 32

Use the same --out folder as before: the ITSx result for UNITE is reused.

Needs vsearch, ITSx and numpy. Finished steps are kept in --out, so if it stops
you can run the same command again and it carries on.
"""
import argparse
import csv
import gzip
import hashlib
import json
import os
import random
import re
import shutil
import subprocess
import sys
from collections import Counter, defaultdict

import numpy as np

STEP_VERSION = 3             # raise when a step changes, so old results are not reused
ALPHAS = (0.05, 0.10, 0.20)
MAIN_ALPHA = 0.10
CALIBRATIONS = 20            # random halves of the calibration set, averaged
MIN_COVER = 80.0             # same coverage rule as best_per_taxon.py
VSEARCH = ["--id", "0.5", "--maxaccepts", "0", "--maxrejects", "0", "--quiet",
           "--userfields", "query+target+id+qcov+tcov+ql+tl", "--userout", "/dev/stdout"]
CLASS = "Agaricomycetes"
SECOND_LOOK = 98.5
SAME_SUBMISSION = 100


def log(msg):
    print(msg, file=sys.stderr, flush=True)


def die(msg):
    sys.exit("ERROR: " + msg)


# ---------- files ----------

def open_text(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, encoding="utf-8", errors="replace")


def read_fasta(path):
    header, seq = None, []
    with open_text(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(seq)
                header, seq = line[1:].strip(), []
            else:
                seq.append(line.strip())
    if header is not None:
        yield header, "".join(seq)


def read_tsv(path):
    with open(path, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


class Steps:
    """Runs a step unless its output exists and was made from the same inputs."""

    def __init__(self, out):
        self.path = os.path.join(out, "steps.json")
        self.done = json.load(open(self.path)) if os.path.exists(self.path) else {}

    @staticmethod
    def stamp(inputs):
        parts = []
        for x in inputs:
            if isinstance(x, str) and os.path.isfile(x):
                st = os.stat(x)
                parts.append("%s:%d:%d" % (x, st.st_size, st.st_mtime_ns))
            else:
                parts.append(repr(x))
        return hashlib.sha256("|".join(parts).encode()).hexdigest()

    def run(self, name, inputs, outputs, action):
        stamp = self.stamp(inputs)
        old = self.done.get(name)
        if isinstance(old, str):              # written by version 1 or 2
            old = {"inputs": old, "outputs": self.stamp(outputs)}
        if old and all(os.path.isfile(o) for o in outputs) and old == {
                "inputs": stamp, "outputs": self.stamp(outputs)}:
            log("  %s: already done" % name)
            return
        log("  %s ..." % name)
        action()
        for o in outputs:
            if not os.path.isfile(o) or os.path.getsize(o) == 0:
                die("step '%s' did not produce %s" % (name, o))
        self.done[name] = {"inputs": stamp, "outputs": self.stamp(outputs)}
        with open(self.path, "w") as fh:
            json.dump(self.done, fh, indent=1)


# ---------- names ----------

SP_FORM = re.compile(r"(s__[A-Z][A-Za-z-]+_[a-z][a-z-]+)_sp(?=$|[|;])")
NOT_NAMES = {"sp", "cf", "aff", "nr", "var", "f", "subsp", "gen", "fam", "ord", "cls", "phy"}


def clean_header(header):
    """Genus_epithet_sp -> Genus_epithet (UNITE v10.2). Genus_sp is left alone."""
    m = SP_FORM.search(header)
    if m and m.group(1).split("_")[-1] not in NOT_NAMES:
        return header[:m.end(1)] + header[m.end():], True
    return header, False


def accession(header):
    """First field in the full dataset, second in the general release."""
    f = header.split("|")
    return (f[0] if len(f) > 1 and f[1].startswith("k__") else f[min(1, len(f) - 1)]).split(".")[0]


def same_submission(a, b):
    """True for the same record, or neighbours in one submission: AB1234 and AB1290."""
    if a == b:
        return True
    x, y = re.fullmatch(r"([A-Z]+)(\d+)", a), re.fullmatch(r"([A-Z]+)(\d+)", b)
    return bool(x and y and x.group(1) == y.group(1)
                and abs(int(x.group(2)) - int(y.group(2))) <= SAME_SUBMISSION)


def plain(name):
    return name.replace("_", " ").strip()


def count(fasta):
    return sum(1 for _ in read_fasta(fasta))


def itsx(fasta, prefix, threads):
    if fasta == prefix + ".full.fasta":
        die("ITSx would overwrite its own input, %s" % fasta)
    subprocess.run(["ITSx", "-i", fasta, "-o", prefix, "-t", "F", "--preserve", "T",
                    "--graphical", "F", "--save_regions", "ITS2", "--cpu", str(threads)],
                   check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    before, after = count(fasta), count(prefix + ".ITS2.fasta")
    if after < 0.8 * before:
        die("ITSx found ITS2 in only %d of %d sequences of %s" % (after, before, fasta))


# ---------- scoring ----------

def add_top2(top, taxon, ident):
    """Keep the two best taxa in top = [name, identity, name, identity]. That is all
    the identified / unresolved / absent decision needs, and it keeps memory small."""
    if taxon == top[0]:
        top[1] = max(top[1], ident)
    elif ident > top[1]:
        top[:] = [taxon, ident, top[0], top[1]]
    elif taxon == top[2]:
        top[3] = max(top[3], ident)
    elif ident > top[3]:
        top[2:] = [taxon, ident]


def calibrations(tiers, K, alpha):
    """(absence scores, width d) for each random halving, as --apply-best does."""
    out = []
    for seed in range(CALIBRATIONS):
        perm = np.random.default_rng(seed).permutation(len(K))
        half = len(K) // 2
        out.append(tiers.calibrate([K[i] for i in perm[:half]], [K[i] for i in perm[half:]],
                                   alpha / 2, alpha / 2))
    return out


def judge(tiers, best, top, true_genus, alpha, cal_s, cal_g, named):
    """Average over calibrations of: species missing (3 definitions), genus call.
    best = best identity to a named species, top = the two best genera, named = the
    second look found a close named sequence, so this cannot be a target."""
    q_g = tiers.Q({top[i]: top[i + 1] for i in (0, 2) if top[i] is not None})
    absent = np.mean([tiers.pvals(b, [best])[0] <= alpha / 2 for b, _ in cal_s])
    right = wrong = unresolved = gone = 0.0
    for b, width in cal_g:
        tier, _ = tiers.call(q_g, tiers.pvals(b, [q_g.best])[0], alpha / 2, width)
        if tier == "identified":
            ok = q_g.taxa[0] == true_genus
            right += ok
            wrong += not ok
        elif tier == "absent":
            gone += 1
        else:
            unresolved += 1
    n = len(cal_g)
    keep = 0.0 if named else 1.0
    return {"absent": keep * absent, "below97": keep * (best < 97), "below98.5": keep * (best < 98.5),
            "right": right / n, "wrong": wrong / n, "unresolved": unresolved / n, "gone": gone / n}


def by_species(rows, value):
    """Mean over species of the mean over that species' sequences."""
    groups = defaultdict(list)
    for r in rows:
        groups[r["species"]].append(value(r))
    return np.array([np.mean(v) for v in groups.values()])


def with_ci(x, rng):
    if len(x) == 0:
        return "    n/a"
    boot = rng.choice(x, (2000, len(x))).mean(1)
    lo, hi = np.quantile(boot, [0.025, 0.975])
    return "%5.1f%% (%.0f-%.0f)" % (100 * x.mean(), 100 * lo, 100 * hi)


# ---------- main ----------

def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--its-novelty", required=True, help="folder of the its-novelty repository")
    ap.add_argument("--general", required=True, help="UNITE general FASTA release for Fungi")
    ap.add_argument("--full", required=True, help="full UNITE+INSD FASTA for Fungi")
    ap.add_argument("--species", required=True, help="gap_results/species.tsv")
    ap.add_argument("--groups", required=True, help="genus_groups.tsv")
    ap.add_argument("--genus-map", help="table with columns genus, joined, reason")
    ap.add_argument("--out", default="rehearsal")
    ap.add_argument("--threads", type=int, default=os.cpu_count() or 1)
    ap.add_argument("--per-species", type=int, default=3)
    ap.add_argument("--seed", type=int, default=2026)
    args = ap.parse_args()

    repo = os.path.expanduser(args.its_novelty)
    split_py = os.path.join(repo, "code", "prep_split.py")
    best_py = os.path.join(repo, "code", "tiers", "best_per_taxon.py")
    tiers_py = os.path.join(repo, "code", "tiers", "conformal_tiers.py")
    for f in (split_py, best_py, tiers_py, args.general, args.full, args.species, args.groups):
        if not os.path.isfile(f):
            die("file not found: %s" % f)
    for tool in ("vsearch", "ITSx"):
        if shutil.which(tool) is None:
            die("%s is not on the PATH. Activate the environment that has it." % tool)
    sys.path[:0] = [os.path.dirname(split_py), os.path.dirname(tiers_py)]
    import conformal_tiers as tiers
    import prep_split

    join_to = {}
    if args.genus_map:
        for r in read_tsv(args.genus_map):
            join_to[r["genus"].strip()] = r["joined"].strip()
        chained = [g for g, j in join_to.items() if join_to.get(j, j) != j]
        if chained:
            die("--genus-map joins these to a genus that is itself joined elsewhere: "
                + ", ".join(chained))
    joined = lambda g: join_to.get(g, g)

    os.makedirs(args.out, exist_ok=True)
    p = lambda f: os.path.join(args.out, f)
    steps = Steps(args.out)
    py = sys.executable

    log("1. Reference")
    counts_path = p("clean_counts.json")

    def clean():
        n = changed = 0
        with open(p("general.clean.fasta"), "w") as out:
            for h, s in read_fasta(args.general):
                h, hit = clean_header(h)
                n += 1
                changed += hit
                out.write(">%s\n%s\n" % (h, s))
        json.dump({"sequences": n, "names_cleaned": changed}, open(counts_path, "w"))

    steps.run("clean names", [args.general], [p("general.clean.fasta"), counts_path], clean)
    steps.run("cut to ITS2 with ITSx (slowest step)", [p("general.clean.fasta")],
              [p("general.ITS2.fasta")],
              lambda: itsx(p("general.clean.fasta"), p("general"), args.threads))
    for mode in ("loo", "lso", "lgo"):
        steps.run("split " + mode, [p("general.ITS2.fasta"), split_py],
                  [p(mode + "/refs.fasta"), p(mode + "/queries.fasta"), p(mode + "/taxonomy.tsv")],
                  lambda m=mode: subprocess.run(
                      [py, split_py, "--input", p("general.ITS2.fasta"), "--out", p(m),
                       "--mode", m], check=True, stdout=subprocess.DEVNULL))

    def join():
        with open(p("backbone.fasta"), "w") as out:
            for f in ("lgo/refs.fasta", "lgo/queries.fasta"):
                with open(p(f)) as fh:
                    shutil.copyfileobj(fh, out)

    steps.run("backbone", [p("lgo/refs.fasta"), p("lgo/queries.fasta")], [p("backbone.fasta")], join)

    log("2. Test sequences")
    group_of = {r["genus"]: r["group"] for r in read_tsv(args.groups)}
    listed = {}                       # name used in UNITE -> (name on the list, lifestyle group)
    for r in read_tsv(args.species):
        if r["class"] == CLASS and r["status"] in ("exact", "synonym"):
            for name in r["matched_names"].split(" | "):
                listed.setdefault(name, (r["species"], group_of.get(r["genus"], "not in table")))
    if not listed:
        die("no covered %s species in %s" % (CLASS, args.species))

    def pick():
        used = {accession(h) for h, _ in read_fasta(args.general)}
        rng = random.Random(args.seed)
        kept, seen = defaultdict(list), Counter()
        for h, s in read_fasta(args.full):
            sid, ranks = accession(h), prep_split.parse_unite_header(clean_header(h)[0])[1]
            name = plain(ranks["s"])
            if name not in listed or ranks["c"] != CLASS or sid in used:
                continue
            seen[name] += 1           # reservoir sampling: every sequence equally likely
            if len(kept[name]) < args.per_species:
                kept[name].append((sid, ranks["g"], s))
            else:
                j = rng.randrange(seen[name])
                if j < args.per_species:
                    kept[name][j] = (sid, ranks["g"], s)
        with open(p("test_input.fasta"), "w") as fa, open(p("test.tsv"), "w") as tb:
            tb.write("seq_id\tspecies\tgenus\n")
            for name in sorted(kept):
                for sid, genus, s in kept[name]:
                    fa.write(">%s\n%s\n" % (sid, s))
                    tb.write("%s\t%s\t%s\n" % (sid, name, genus))

    steps.run("pick up to %d per species" % args.per_species,
              [args.full, args.general, args.species, args.per_species, args.seed],
              [p("test_input.fasta"), p("test.tsv")], pick)
    steps.run("cut test sequences to ITS2", [p("test_input.fasta")], [p("test.ITS2.fasta")],
              lambda: itsx(p("test_input.fasta"), p("test"), args.threads))

    log("3. Calibration searches")

    def calibrate_search(mode, rank):
        search = subprocess.Popen(
            ["vsearch", "--usearch_global", p(mode + "/queries.fasta"), "--db", p(mode + "/refs.fasta"),
             "--threads", str(args.threads)] + VSEARCH, stdout=subprocess.PIPE)
        subprocess.run([py, best_py, "--taxonomy", p(mode + "/taxonomy.tsv"), "--rank", rank,
                        "--queries", p(mode + "/queries.fasta"), "--out", p(mode + "_best.tsv")],
                       stdin=search.stdout, check=True, stdout=subprocess.DEVNULL)
        if search.wait() != 0:
            die("vsearch failed on the %s calibration set" % mode)

    for mode, rank in (("loo", "s"), ("lso", "g")):
        steps.run("search " + mode, [p(mode + "/queries.fasta"), p(mode + "/refs.fasta"), best_py],
                  [p(mode + "_best.tsv")], lambda m=mode, r=rank: calibrate_search(m, r))

    log("4. Search the test sequences")
    truth = {r["seq_id"]: dict(r, genus=joined(r["genus"])) for r in read_tsv(p("test.tsv"))}
    cut = [h.split()[0] for h, _ in read_fasta(p("test.ITS2.fasta"))]
    if len(cut) < 0.8 * len(truth):
        die("only %d of %d test sequences have ITS2" % (len(cut), len(truth)))
    tax = {}
    for r in read_tsv(p("lgo/taxonomy.tsv")):
        named = not prep_split.is_placeholder_species(r["s"])
        tax[r["seq_id"]] = (joined(r["g"]), r["s"] if named else None)
    in_ref = {plain(s) for _, s in tax.values() if s}
    species_of_genus = defaultdict(set)
    for g, s in tax.values():
        species_of_genus[g].add(plain(s) if s else "unnamed")
    hits_path = p("test_hits.json")

    def search_tests():
        # Per test sequence: best identity to a named species and the two best genera,
        # with everything in the reference and then without its own species.
        store = {q: [0.0, 0.0, [None, 0.0, None, 0.0], [None, 0.0, None, 0.0]] for q in cut}
        own = {q: truth[q]["species"].replace(" ", "_") for q in cut}
        proc = subprocess.Popen(["vsearch", "--usearch_global", p("test.ITS2.fasta"), "--db",
                                 p("backbone.fasta"), "--threads", str(args.threads)] + VSEARCH,
                                stdout=subprocess.PIPE, text=True)
        for line in proc.stdout:
            q, t, ident, qcov, tcov, ql, tl = line.split("\t")
            if float(tcov if int(tl) <= int(ql) else qcov) < MIN_COVER or q == t:
                continue
            genus, species = tax[t]
            ident = float(ident)
            r = store[q]
            add_top2(r[2], genus, ident)
            if species is not None and ident > r[0]:
                r[0] = ident
            if species != own[q]:
                add_top2(r[3], genus, ident)
                if species is not None and ident > r[1]:
                    r[1] = ident
        if proc.wait() != 0:
            die("vsearch failed on the test sequences")
        json.dump(store, open(hits_path, "w"))

    steps.run("search", [p("test.ITS2.fasta"), p("backbone.fasta"), p("test.tsv"), STEP_VERSION,
                         sorted(join_to.items())], [hits_path],
              search_tests)
    store = json.load(open(hits_path))

    log("5. Second look in the full dataset")
    named_path, look_path = p("named.fasta"), p("second_look.json")

    def collect_named():
        with open(named_path, "w") as out:
            for h, s in read_fasta(args.full):
                ranks = prep_split.parse_unite_header(clean_header(h)[0])[1]
                if ranks["c"] == CLASS and not prep_split.is_placeholder_species(ranks["s"]):
                    out.write(">%s;%s\n%s\n" % (accession(h), ranks["s"].replace(" ", "_"), s))

    def second_look():
        # [a close named sequence exists, one exists outside its own species]
        found = {q: [False, False] for q in cut}
        proc = subprocess.Popen(
            ["vsearch", "--usearch_global", p("test.ITS2.fasta"), "--db", named_path,
             "--id", str(SECOND_LOOK / 100), "--maxaccepts", "2000", "--maxrejects", "2000",
             "--threads", str(args.threads)] + VSEARCH[6:], stdout=subprocess.PIPE, text=True)
        for line in proc.stdout:
            q, t, ident, qcov, tcov, ql, tl = line.split("\t")
            if float(tcov if int(tl) <= int(ql) else qcov) < MIN_COVER:
                continue
            acc, species = t.split(";", 1)
            if float(ident) < SECOND_LOOK or same_submission(q, acc):
                continue
            found[q][0] = True
            if plain(species) != truth[q]["species"]:
                found[q][1] = True
        if proc.wait() != 0:
            die("vsearch failed in the second look")
        json.dump(found, open(look_path, "w"))

    steps.run("collect named sequences", [args.full, STEP_VERSION], [named_path], collect_named)
    steps.run("second look", [p("test.ITS2.fasta"), named_path, p("test.tsv"), SECOND_LOOK,
                              SAME_SUBMISSION, STEP_VERSION], [look_path], second_look)
    look = json.load(open(look_path))

    log("6. Score")
    tested = {r["species"] for r in truth.values()}

    def known(mode, rank):
        """Calibration queries, without the species being tested."""
        order, best = tiers.read_best(p(mode + "_best.tsv"))
        own = tiers.read_truth(p(mode + "/taxonomy.tsv"), rank)
        name = tiers.read_truth(p(mode + "/taxonomy.tsv"), "s")
        if rank == "g" and join_to:
            for q in order:
                merged = {}
                for g, v in best[q].items():
                    merged[joined(g)] = max(v, merged.get(joined(g), 0.0))
                best[q] = merged
            own = {q: joined(g) for q, g in own.items()}
        return [tiers.Q(best[q], own[q]) for q in order if plain(name[q]) not in tested]

    K_s, K_g = known("loo", "s"), known("lso", "g")
    if min(len(K_s), len(K_g)) < 100:
        die("too few calibration sequences (%d species rank, %d genus rank)" % (len(K_s), len(K_g)))

    results = {}
    cutoffs = {}
    for alpha in ALPHAS:
        cal_s, cal_g = calibrations(tiers, K_s, alpha), calibrations(tiers, K_g, alpha)
        cutoffs[alpha] = (
            np.median([np.quantile(b, alpha / 2) for b, _ in cal_s]),
            np.median([w for _, w in cal_g]))
        r1, r2 = [], []
        for q in cut:
            t = truth[q]
            best, best_without, top, top_without = store[q]
            row = {"seq": q, "species": t["species"], "group": listed[t["species"]][1]}
            if t["species"] in in_ref:
                r1.append(dict(row, **judge(tiers, best, top, t["genus"], alpha, cal_s, cal_g,
                                            look[q][0])))
            if species_of_genus[t["genus"]] - {t["species"]}:     # genus stays in the reference
                r2.append(dict(row, **judge(tiers, best_without, top_without, t["genus"], alpha,
                                            cal_s, cal_g, look[q][1])))
        results[alpha] = (r1, r2)

    rng = np.random.default_rng(args.seed)
    counts = json.load(open(counts_path))
    n_general = sum(1 for _ in read_fasta(p("general.ITS2.fasta")))
    n_picked = len(truth)
    r1, r2 = results[MAIN_ALPHA]
    L = ["Dress rehearsal, version 3 (PROTOCOL.md section 6)", "=" * 72,
         "Reference: %d sequences, %d names cleaned of the final _sp, %d with ITS2" % (
             counts["sequences"], counts["names_cleaned"], n_general),
         "Calibration: %d sequences at species rank, %d at genus rank" % (len(K_s), len(K_g)),
         "Test: %d sequences of %d species picked, %d with ITS2" % (n_picked, len(tested), len(cut)),
         "  R1 uses %d sequences of %d species, R2 uses %d sequences of %d species" % (
             len(r1), len({r["species"] for r in r1}), len(r2), len({r["species"] for r in r2})),
         "Second look: %.0f%% of R1 and %.0f%% of R2 sequences have a close named match" % (
             100 * np.mean([look[r["seq"]][0] for r in r1]),
             100 * np.mean([look[r["seq"]][1] for r in r2])),
         "Genus map: %s" % ("%d genera joined" % len(join_to) if join_to else "not used"),
         "Shares are averaged over species, with 95% intervals.", "",
         "R1. The species IS in the reference: how often is it called missing?",
         "    (false alarms; protocol K1 stops at more than 10%)",
         "  %-11s" % "definition" + "".join("  %-17s" % ("budget %.2f" % a) for a in ALPHAS)]
    DEFS = ("absent", "below97", "below98.5")
    for d in DEFS:
        L.append("  %-11s" % d + "".join(
            "  %-17s" % with_ci(by_species(results[a][0], lambda r: r[d]), rng) for a in ALPHAS))
    L += ["", "R2. The species is TAKEN OUT: how often does it become a target?",
          "  %-11s %-7s  %-17s %-17s  %s" % ("definition", "budget", "right genus", "wrong genus",
                                             "missing clusters needed for 100 targets")]
    for d in DEFS:
        for a in ALPHAS:
            right = by_species(results[a][1], lambda r: r[d] * r["right"])
            wrong = by_species(results[a][1], lambda r: r[d] * r["wrong"])
            total = right.mean() + wrong.mean()
            L.append("  %-11s %-7.2f  %-17s %-17s  %s" % (
                d, a, with_ci(right, rng), with_ci(wrong, rng),
                "%d" % round(100 / total) if total > 0 else "never"))
    L += ["", "Where the others go, R2 at budget %.2f:" % MAIN_ALPHA]
    for d in DEFS:
        L.append("  %-11s species not seen as missing %5.1f%%" % (
            d, 100 * by_species(r2, lambda r: 1 - r[d]).mean()))
    for k, text in (("right", "genus identified, right"), ("wrong", "genus identified, wrong"),
                    ("unresolved", "genus unresolved"), ("gone", "genus called absent")):
        L.append("  any         %-29s %5.1f%%" % (text, 100 * by_species(r2, lambda r: r[k]).mean()))
    L += ["", "By lifestyle, R2 at budget %.2f, target with the right genus:" % MAIN_ALPHA,
          "  %-18s %7s" % ("group", "species") + "".join("  %10s" % d for d in DEFS)]
    for g in sorted({r["group"] for r in r2}):
        sub = [r for r in r2 if r["group"] == g]
        L.append("  %-18s %7d" % (g, len({r["species"] for r in sub})) + "".join(
            "  %9.1f%%" % (100 * by_species(sub, lambda r: r[d] * r["right"]).mean()) for d in DEFS))
    L += ["", "What the method settled on (median over %d calibrations):" % CALIBRATIONS]
    for a in ALPHAS:
        L.append("  budget %.2f: species absent below about %.1f%% identity; genus set %.1f points wide"
                 % (a, cutoffs[a][0], cutoffs[a][1]))
    pairs = defaultdict(set)
    for r in r2:
        top = store[r["seq"]][3]
        if r["unresolved"] > 0.5 and top[2] is not None:
            pairs[tuple(sorted((top[0], top[2])))].add(r["species"])
    L += ["", "Genera most often confused, R2 at budget %.2f (species affected):" % MAIN_ALPHA]
    ranked = sorted(pairs.items(), key=lambda x: (-len(x[1]), x[0]))
    for (a, b), names in ranked[:25]:
        L.append("  %3d  %s / %s" % (len(names), a, b))
    summary = "\n".join(L) + "\n"
    with open(p("summary_v3.txt"), "w") as fh:
        fh.write(summary)
    with open(p("per_sequence_v3.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["test", "budget", "seq_id", "species", "group", *DEFS, "genus_right",
                    "genus_wrong", "genus_unresolved", "genus_absent"])
        for a in ALPHAS:
            for name, rows in zip(("R1", "R2"), results[a]):
                for r in rows:
                    w.writerow([name, a, r["seq"], r["species"], r["group"]] + [
                        "%.3g" % r[k] for k in (*DEFS, "right", "wrong", "unresolved", "gone")])
    with open(p("confused_genera.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["genus_1", "genus_2", "species_affected", "species"])
        for (a, b), names in ranked:
            w.writerow([a, b, len(names), "; ".join(sorted(names))])
    print(summary)
    log("Wrote %s and %s" % (p("summary_v3.txt"), p("per_sequence_v3.tsv")))


if __name__ == "__main__":
    main()
