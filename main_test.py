#!/usr/bin/env python3
"""
main_test.py - the main test of PROTOCOL.md (sections 5, 7, 8 and 9).

Do unnamed sequences from Chilean forest soil fall in the genera where Chile has
species without a reference sequence, more often than chance predicts?

Run it from the folder that lock_protocol.py made. It first checks that every
file still matches protocol_hashes.txt, and stops if anything has changed.

  python3 main_test.py --its-novelty ~/repos/its-novelty --data ~/Downloads --threads 32

--data is the folder that holds the UNITE and EUKARYOME files and the rehearsal
folder. Results go to main_test/. Finished steps are kept, so if it stops you
can run the same command again.

Needs curl, cutadapt, R with DADA2, itsxrust, vsearch and numpy.

What it does
  1. downloads the reads listed in samples.tsv
  2. removes the primers, in both read directions
  3. runs DADA2 with the settings of its-novelty
  4. cuts ITS2 with ITSxRust, merges identical sequences, drops those with
     fewer than 10 reads, and clusters the rest at 98.5% identity
  5. finds the targets (section 5.4)
  6. runs the test (section 7) and the secondary analyses (section 9)
"""
import argparse
import csv
import gzip
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import time
from collections import Counter, defaultdict

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ena_checks as E
import mycobase_gap_v3 as G
import prelock_check_v3 as P
import rehearsal_v3 as R

BUDGET = 0.20                  # genus call, chosen in section 6
CUTOFF = 98.5                  # species missing, and the second look
MIN_READS = 10
MIN_TARGETS = 100              # K3
SHUFFLES = 9999
SEED = 2026
CLASS = "Agaricomycetes"
SECOND = ("Dothideomycetes", "Sordariomycetes", "Eurotiomycetes", "Leotiomycetes",
          "Pezizomycetes", "Glomeromycetes", "Tremellomycetes")
DROP = {"Sugiyamaella castrensis"}         # a yeast listed under the wrong class
PRIMERS = {"D1": ("GTGARTCATCGARTCTTTG", "TCCTCCGCTTATTGATATGC"),      # gITS7 and fITS7, ITS4
           "D2": ("GCATCGATGAAGAACGCAGC", "TCCTCCGCTTATTGATATGC")}     # ITS3_2024F, ITS4_2409R
FALLBACK = (220, 180)          # read lengths kept if too few pairs pass the quality filter
IUPAC = str.maketrans("ACGTRYKMBVDHSWN", "TGCAYRMKVBHDSWN")
log, die = R.log, R.die


def rc(s):
    return s.translate(IUPAC)[::-1]


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def run(cmd, **kw):
    q = subprocess.run([str(c) for c in cmd], capture_output=True, text=True, **kw)
    if q.returncode:
        die("%s failed:\n%s" % (os.path.basename(str(cmd[0])), (q.stderr or q.stdout)[-1500:]))
    return q.stdout


def write_tsv(path, header, rows):
    with open(path, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


# ---------- the lock ----------

def check_lock(data):
    path = os.path.join(HERE, "protocol_hashes.txt")
    if not os.path.exists(path):
        die("no protocol_hashes.txt here. Lock the protocol first with lock_protocol.py, "
            "then run main_test.py from the folder it makes.")
    n = 0
    for line in open(path, encoding="utf-8"):
        if line.startswith("#") or not line.strip():
            continue
        want, where, name = line.rstrip("\n").split("  ", 2)
        f = os.path.join(HERE if where == "repo" else data, name)
        if not os.path.exists(f):
            die("%s is missing (listed in protocol_hashes.txt)" % f)
        if sha256(f) != want:
            die("%s has changed since the protocol was locked" % f)
        n += 1
    log("Protocol lock: %d files checked, none has changed" % n)


# ---------- reads ----------

def fetch(url, dest):
    """Download with several tries. ENA's servers often refuse a connection for a while."""
    if url.startswith("file:"):
        shutil.copy(url[5:], dest)
        return
    bare = re.sub(r"^\w+://", "", url)
    for attempt in range(12):
        for scheme in ("https", "http", "ftp"):
            q = subprocess.run(["curl", "-sSfL", "-C", "-", "--connect-timeout", "30", "--speed-limit",
                                "1000", "--speed-time", "60", "-o", dest + ".part",
                                scheme + "://" + bare], capture_output=True, text=True)
            if q.returncode == 0 and subprocess.run(["gzip", "-t", dest + ".part"],
                                                    capture_output=True).returncode == 0:
                os.replace(dest + ".part", dest)
                return
            if q.returncode in (0, 33, 36) and os.path.exists(dest + ".part"):
                os.remove(dest + ".part")          # complete but damaged, or cannot be resumed
        time.sleep(min(300, 15 * (attempt + 1)))
    die("could not download %s (%s)\nRun the same command again later: finished files are kept."
        % (url, q.stderr.strip()))


def count_reads(path):
    with gzip.open(path, "rb") as fh:
        return sum(b.count(b"\n") for b in iter(lambda: fh.read(1 << 22), b"")) // 4


def is_fungal(r1, r2, n=1000):
    """Do at least half of the first read pairs carry the conserved ends of ITS2?"""
    def seqs(p):
        with gzip.open(p, "rt") as fh:
            return [l.strip().upper() for i, l in zip(range(4 * n), fh) if i % 4 == 1]
    pairs = list(zip(seqs(r1), seqs(r2)))
    hit = sum(E.region(a + "N" * 25 + b.translate(E.COMP)[::-1]) in ("ITS2", "both") for a, b in pairs)
    return hit >= 0.5 * max(1, len(pairs))


def trim(name, sample, raw, out, threads):
    """Remove the primers. Libraries can hold both read directions, so each is kept apart."""
    fwd, rev = PRIMERS[name]
    r = [os.path.join(raw, "%s_%d.fastq.gz" % (sample, i)) for i in (1, 2)]
    for d in ("fwd", "rev", "asis", "tmp"):
        os.makedirs(os.path.join(out, d), exist_ok=True)
    t = lambda d, i: os.path.join(out, d, "%s_%s.fastq.gz" % (sample, i))
    base = ["cutadapt", "-j", threads, "--quiet", "-e", "0.1", "-m", "50:50"]
    left, kept = r, {}
    for d, (g1, g2) in (("fwd", (fwd, rev)), ("rev", (rev, fwd))):
        u = [t("tmp", "%s_left%d" % (d, i)) for i in (1, 2)]
        cut = [t("tmp", "%s_cut%d" % (d, i)) for i in (1, 2)]
        run(base + ["-O", "15", "-g", g1, "-G", g2, "--pair-filter=any", "--untrimmed-output", u[0],
                    "--untrimmed-paired-output", u[1], "-o", cut[0], "-p", cut[1]] + left)
        # a short ITS2 is read through into the other primer: remove it from the far end
        run(base + ["-O", "8", "-a", rc(g2), "-A", rc(g1), "-o", t(d, 1), "-p", t(d, 2)] + cut)
        kept[d] = count_reads(t(d, 1))
        left = u
    total = count_reads(r[0])
    for f in os.listdir(os.path.join(out, "tmp")):
        if f.startswith(sample + "_"):
            os.remove(os.path.join(out, "tmp", f))
    return total, kept["fwd"], kept["rev"]


def reads_to_asvs(name, samples, out, threads):
    """One dataset: raw reads to a table of sample, sequence, reads. Returns notes."""
    notes = []
    raw, trimmed = os.path.join(out, name, "raw"), os.path.join(out, name, "trimmed")
    os.makedirs(raw, exist_ok=True)
    use = []
    for s in samples:
        f = [os.path.join(raw, "%s_%d.fastq.gz" % (s["run"], i)) for i in (1, 2)]
        for url, dest in zip((s["url_1"], s["url_2"]), f):
            if not os.path.exists(dest):
                log("  downloading %s" % os.path.basename(dest))
                fetch(url, dest)
        if s["kind"] == "fungal" or is_fungal(*f):
            use.append(s["run"])
        else:
            notes.append("%s %s left out: its reads are not ITS2" % (name, s["run"]))
    if name == "D2" and len(use) != 6:
        die("D2 should give 6 fungal samples from native forest, but %d were found: %s" % (len(use), use))
    log("  %s: %d samples, removing primers" % (name, len(use)))
    counts = [trim(name, s, raw, trimmed, threads) for s in use]
    total, nf, nr = (sum(c[i] for c in counts) for i in range(3))
    share = (nf + nr) / max(total, 1)
    notes.append("%s: %d samples, %d read pairs, primers found in %.0f%% (%.0f%% the other way round)"
                 % (name, len(use), total, 100 * share, 100 * nr / max(total, 1)))
    if share >= 0.5:
        sets = [d for d, n in (("fwd", nf), ("rev", nr)) if n >= 0.01 * total]
    elif share < 0.05:
        notes.append("%s: primers were removed before the reads were deposited" % name)
        for s in use:
            for i in (1, 2):
                dest = os.path.join(trimmed, "asis", "%s_%d.fastq.gz" % (s, i))
                if not os.path.exists(dest):
                    os.symlink(os.path.abspath(os.path.join(raw, "%s_%d.fastq.gz" % (s, i))), dest)
        sets = ["asis"]
    else:
        die("%s: primers were found in %.0f%% of read pairs. The protocol expects at least 50%%, or "
            "fewer than 5%%. Stop and look at the reads." % (name, 100 * share))
    table = Counter()
    rscript = os.path.join(HERE, "dada2_main.R")
    for d in sets:
        src, dst = os.path.join(trimmed, d), os.path.join(out, name, "dada2_" + d)
        for f in os.listdir(src):                       # an empty file stops DADA2
            if f.endswith("_1.fastq.gz") and count_reads(os.path.join(src, f)) == 0:
                os.remove(os.path.join(src, f))
                os.remove(os.path.join(src, f.replace("_1.fastq", "_2.fastq")))

        def filtered():
            shutil.rmtree(dst, ignore_errors=True)
            run(["Rscript", rscript, "filter", src, dst, threads])
            rows = R.read_tsv(os.path.join(dst, "filter.tsv"))
            return sum(int(r["reads_out"]) for r in rows) / max(1, sum(int(r["reads_in"]) for r in rows))

        log("  %s %s: quality filter" % (name, d))
        passed = filtered()
        if passed < 0.25:
            notes.append("%s %s: only %.0f%% of pairs passed the filter, so reads were cut to %d and %d bases"
                         % (name, d, 100 * passed, *FALLBACK))
            short = os.path.join(trimmed, d + "_short")
            os.makedirs(short, exist_ok=True)
            for f in sorted(os.listdir(src)):
                run(["cutadapt", "-j", threads, "--quiet", "-l", FALLBACK[0 if "_1.fastq" in f else 1],
                     "-o", os.path.join(short, f), os.path.join(src, f)])
            src = short
            passed = filtered()
        notes.append("%s %s: %.0f%% of pairs passed the filter" % (name, d, 100 * passed))
        if passed < 0.01:
            die("%s %s: almost no read pairs pass the quality filter. Stop and look at the reads." % (name, d))
        log("  %s %s: DADA2 (slow)" % (name, d))
        run(["Rscript", rscript, "infer", dst, dst, threads])
        for r in R.read_tsv(os.path.join(dst, "asvs.tsv")):
            table[r["sample"], r["sequence"]] += int(r["reads"])
    write_tsv(os.path.join(out, name, "asvs.tsv"), ["sample", "sequence", "reads"],
              [(s, q, n) for (s, q), n in sorted(table.items())])
    json.dump(notes, open(os.path.join(out, name, "notes.json"), "w"))


def cut_its2(names, out, threads):
    """ITS2 of every ASV; identical ones merged; fewer than MIN_READS dropped."""
    reads = defaultdict(Counter)                 # amplicon -> reads per dataset
    for name in names:
        for r in R.read_tsv(os.path.join(out, name, "asvs.tsv")):
            reads[r["sequence"]][name] += int(r["reads"])
    order = sorted(reads)
    amp = os.path.join(out, "asvs.fasta")
    with open(amp, "w") as fh:
        for i, s in enumerate(order):
            fh.write(">a%d\n%s\n" % (i, s))
    tool = shutil.which("itsxrust")
    raw = os.path.join(out, "asvs.ITS2.fasta")
    if os.path.exists(raw):
        os.remove(raw)
    run([tool, "extract", "-i", amp, "-o", raw, "--region", "its2", "--hmm", E.find_hmm(tool, None),
         "--plain-ids", "--hmmer-cpu", threads])
    its2, cut = defaultdict(Counter), 0
    for h, s in R.read_fasta(raw):
        its2[s.upper()].update(reads[order[int(h.split()[0][1:])]])
        cut += 1
    keep = [(s, c) for s, c in its2.items() if sum(c.values()) >= MIN_READS]
    keep.sort(key=lambda x: (-sum(x[1].values()), x[0]))
    write_tsv(os.path.join(out, "its2.tsv"), ["id", "sequence"] + ["reads_" + n for n in names],
              [["s%d" % (i + 1), s] + [c[n] for n in names] for i, (s, c) in enumerate(keep)])
    with open(os.path.join(out, "its2.fasta"), "w") as fh:
        for i, (s, c) in enumerate(keep):
            fh.write(">s%d;size=%d\n%s\n" % (i + 1, sum(c.values()), s))
    json.dump({"asvs": len(order), "cut": cut, "its2": len(its2), "kept": len(keep)},
              open(os.path.join(out, "its2.json"), "w"))


def cluster(fasta, identity, prefix, threads):
    run(["vsearch", "--cluster_size", fasta, "--id", identity / 100, "--sizein", "--sizeout", "--quiet",
         "--threads", threads, "--centroids", prefix + ".fasta", "--uc", prefix + ".uc"])


def members(uc):
    """centroid -> all members (without ;size=)"""
    out = defaultdict(list)
    for line in open(uc):
        f = line.rstrip("\n").split("\t")
        if f[0] in "SH":
            me = f[8].split(";")[0]
            out[me if f[0] == "S" else f[9].split(";")[0]].append(me)
    return out


# ---------- the test ----------

def genus_table(species, groups, joined, wanted, extra_gap=()):
    """Per joined genus: listed species, gap species, lifestyle. wanted(row) picks the species."""
    C, U, names = Counter(), Counter(), defaultdict(list)
    for r in species:
        if r["species"] in DROP or not wanted(r):
            continue
        g = joined(r["genus"])
        C[g] += 1
        if (r["status"] == "none" or r["status"] in extra_gap) and r["genus_in_reference"] == "yes":
            U[g] += 1
            names[g].append(r["species"])
    genera = sorted(C, key=lambda g: (-C[g], g))
    missing = [g for g in genera if g not in groups]
    if missing:
        die("no lifestyle group for: " + ", ".join(missing[:10]))
    return {"genera": genera, "C": np.array([C[g] for g in genera]), "U": np.array([U[g] for g in genera]),
            "groups": [groups[g] for g in genera], "gap_names": names}


def main_test(targets, table, weighted=False):
    """targets: genus of each target cluster. Returns a dict of results (section 7)."""
    at = {g: i for i, g in enumerate(table["genera"])}
    hit = Counter(g for g in targets if g in at)
    n = np.array([hit[g] for g in table["genera"]], float)
    out = {"targets": len(targets), "on_list": int(n.sum()), "genera": int((n > 0).sum()),
           "floor": int(np.maximum(0, n - table["U"]).sum())}
    if not n.sum():
        return dict(out, T=float("nan"), expected=float("nan"), p=float("nan"))
    share = table["U"] / table["C"]
    null = P.shuffled(share, P.size_bins(table["C"], table["groups"]), SHUFFLES,
                      np.random.default_rng(SEED))
    w = n if weighted else (n > 0).astype(float)
    return dict(out, T=float(w @ share / w.sum()), expected=float((null @ w).mean() / w.sum()),
                p=float(P.p_value(w, share, null)))


def line(label, r):
    pct = lambda x: "-" if x != x else "%.1f%%" % (100 * x)          # x != x: no targets at all
    return "  %-46s %7d %8d %7d %9s %9s %8s" % (
        label, r["targets"], r["on_list"], r["genera"], pct(r["T"]), pct(r["expected"]),
        "-" if r["p"] != r["p"] else "%.4f" % r["p"])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--its-novelty", required=True)
    ap.add_argument("--data", required=True, help="folder with UNITE, EUKARYOME and rehearsal/")
    ap.add_argument("--general", default="sh_general_release_dynamic_20.11.2026.fasta")
    ap.add_argument("--full", default="UNITE_public_20.11.2026.fasta.gz")
    ap.add_argument("--eukaryome", default="eukaryome/General_EUK_ITS_v2.1.fasta")
    ap.add_argument("--rehearsal", default="rehearsal")
    ap.add_argument("--out", default="main_test")
    ap.add_argument("--threads", type=int, default=os.cpu_count() or 1)
    ap.add_argument("--made-up-data", action="store_true", help="for testing only: skip the lock check")
    args = ap.parse_args()
    data = os.path.expanduser(args.data)
    repo = os.path.expanduser(args.its_novelty)
    d = lambda f: os.path.join(data, f)
    reh = lambda f: os.path.join(data, args.rehearsal, f)
    tiers_dir, code = os.path.join(repo, "code", "tiers"), os.path.join(repo, "code")
    for f in (os.path.join(tiers_dir, "conformal_tiers.py"), d(args.full), d(args.eukaryome),
              reh("backbone.fasta"), reh("lso_best.tsv"), reh("loo_best.tsv"), reh("lgo/taxonomy.tsv")):
        if not os.path.exists(f):
            die("file not found: %s" % f)
    for tool in ("curl", "cutadapt", "Rscript", "itsxrust", "vsearch", "nhmmer"):
        if shutil.which(tool) is None:
            die("%s is not on the PATH. Activate the environment that has it." % tool)
    if subprocess.run(["Rscript", "-e", "library(dada2)"], capture_output=True).returncode:
        die("R cannot load DADA2")
    if not args.made_up_data:
        check_lock(data)
    sys.path[:0] = [code, tiers_dir]
    import conformal_tiers as tiers
    import prep_split

    out, th = args.out, args.threads
    os.makedirs(out, exist_ok=True)
    p = lambda f: os.path.join(out, f)
    steps = R.Steps(out)
    here = lambda f: os.path.join(HERE, f)
    samples = defaultdict(list)
    for r in R.read_tsv(here("samples.tsv")):
        samples[r["dataset"]].append(r)
    names = sorted(samples)

    log("1. Reads to sequences")
    for name in names:
        steps.run("%s: reads to ASVs" % name, [here("samples.tsv"), here("dada2_main.R")],
                  [p(name + "/asvs.tsv"), p(name + "/notes.json")],
                  lambda n=name: reads_to_asvs(n, samples[n], out, th))
    steps.run("cut to ITS2", [p(n + "/asvs.tsv") for n in names], [p("its2.tsv"), p("its2.fasta"), p("its2.json")],
              lambda: cut_its2(names, out, th))
    for ident, prefix in ((CUTOFF, "clusters"), (97.0, "clusters97")):
        steps.run("cluster at %g%%" % ident, [p("its2.fasta")], [p(prefix + ".fasta"), p(prefix + ".uc")],
                  lambda i=ident, x=prefix: cluster(p("its2.fasta"), i, p(x), th))

    log("2. Search the reference")
    joins = {r["genus"].strip(): r["joined"].strip() for r in R.read_tsv(here("genus_map_final.tsv"))}
    joined = lambda g: joins.get(g, g)
    # section 9, item 5: Dermocybe joined, and sequences named Amarrendia left out
    joins_alt = dict(joins, Dermocybe="Cortinarius")
    joined_alt = lambda g: joins_alt.get(g, g)
    tax, class_of = {}, {}
    for r in R.read_tsv(reh("lgo/taxonomy.tsv")):
        tax[r["seq_id"]] = (r["g"], r["s"], not prep_split.is_placeholder_species(r["s"]))
        for g in (joined(r["g"]), joined_alt(r["g"])):
            class_of.setdefault(g, Counter())[r["c"]] += 1
    class_of = {g: c.most_common(1)[0][0] for g, c in class_of.items()}

    def search():
        """Per sequence: best named species, two best species, two best genera (main and item 5)."""
        ids = [h.split(";")[0] for h, _ in R.read_fasta(p("clusters.fasta"))]
        ids += [h.split(";")[0] for h, _ in R.read_fasta(p("clusters97.fasta"))]
        blank = lambda: [None, 0.0, None, 0.0]
        store = {q: {"best": 0.0, "name": None, "s": blank(), "g": blank(), "g_alt": blank()} for q in ids}
        with open(p("queries.fasta"), "w") as fh:
            seen = set()
            for f in ("clusters.fasta", "clusters97.fasta"):
                for h, s in R.read_fasta(p(f)):
                    q = h.split(";")[0]
                    if q not in seen:
                        seen.add(q)
                        fh.write(">%s\n%s\n" % (q, s))
        proc = subprocess.Popen(["vsearch", "--usearch_global", p("queries.fasta"), "--db", reh("backbone.fasta"),
                                 "--threads", str(th)] + R.VSEARCH, stdout=subprocess.PIPE, text=True)
        for l in proc.stdout:
            q, t, ident, qcov, tcov, ql, tl = l.split("\t")
            if float(tcov if int(tl) <= int(ql) else qcov) < R.MIN_COVER:
                continue
            g, s, named = tax[t]
            ident, r = float(ident), store[q]
            R.add_top2(r["g"], joined(g), ident)
            if g != "Amarrendia":
                R.add_top2(r["g_alt"], joined_alt(g), ident)
            R.add_top2(r["s"], s, ident)
            if named and ident > r["best"]:
                r["best"], r["name"] = ident, s
        if proc.wait():
            die("vsearch failed on the clusters")
        json.dump(store, open(p("search.json"), "w"))

    steps.run("search", [p("clusters.fasta"), p("clusters97.fasta"), reh("backbone.fasta"),
                         reh("lgo/taxonomy.tsv"), here("genus_map_final.tsv")], [p("search.json")], search)
    store = json.load(open(p("search.json")))

    log("3. Genus and species calls")

    def calibrate(mode, rank, budget, name_of, drop=()):
        order, best = tiers.read_best(reh(mode + "_best.tsv"))
        own = tiers.read_truth(reh(mode + "/taxonomy.tsv"), rank)
        K = []
        for q in order:
            if own[q] in drop:
                continue
            m = {}
            for t, v in best[q].items():
                if t not in drop:
                    m[name_of(t)] = max(v, m.get(name_of(t), 0.0))
            K.append(tiers.Q(m, name_of(own[q])))
        return R.calibrations(tiers, K, budget)

    def call(top, cal, budget):
        """(tier, taxon) held by at least half of the calibrations; otherwise unresolved."""
        q = tiers.Q({top[i]: top[i + 1] for i in (0, 2) if top[i] is not None})
        votes = Counter(tiers.call(q, tiers.pvals(b, [q.best])[0], budget / 2, width)[0] for b, width in cal)
        for tier in ("identified", "absent"):
            if votes[tier] >= 0.5 * len(cal):
                return tier, (q.taxa[0] if tier == "identified" else None)
        return "unresolved", None

    cal_g = calibrate("lso", "g", BUDGET, joined)
    cal_alt = calibrate("lso", "g", BUDGET, joined_alt, drop=("Amarrendia",))
    cal_s = calibrate("loo", "s", 0.10, lambda s: s)
    calls = {q: {"genus": call(r["g"], cal_g, BUDGET), "genus_alt": call(r["g_alt"], cal_alt, BUDGET),
                 "species": call(r["s"], cal_s, 0.10)} for q, r in store.items()}

    log("4. Second look in the full datasets")

    def collect_named():
        """Every sequence with a species name: UNITE+INSD and EUKARYOME, all fungi."""
        with open(p("named_all.fasta"), "w") as fh:
            for h, s in R.read_fasta(d(args.full)):
                ranks = prep_split.parse_unite_header(R.clean_header(h)[0])[1]
                if not prep_split.is_placeholder_species(ranks["s"]):
                    fh.write(">%s;%s\n%s\n" % (R.accession(h), ranks["s"].replace(" ", "_"), s))
            n = 0
            for h, s in R.read_fasta(d(args.eukaryome)):
                hit = G.pick_parser(h)(h)
                if hit and hit[1].get("k") == "Fungi" and G.binomial(hit[1].get("s", "")):
                    fh.write(">%s;%s\n%s\n" % (hit[0], G.binomial(hit[1]["s"]).replace(" ", "_"), s))
                    n += 1
        if n == 0:
            die("no named sequences were read from EUKARYOME")

    steps.run("collect named sequences", [d(args.full), d(args.eukaryome)], [p("named_all.fasta")], collect_named)
    candidates = sorted(q for q, r in store.items() if r["best"] < CUTOFF and r["g"][0] is not None)

    def second_look():
        seq = {h.split(";")[0]: s for h, s in R.read_fasta(p("queries.fasta"))}
        with open(p("candidates.fasta"), "w") as fh:
            for q in candidates:
                fh.write(">%s\n%s\n" % (q, seq[q]))
        found = {}
        proc = subprocess.Popen(["vsearch", "--usearch_global", p("candidates.fasta"), "--db", p("named_all.fasta"),
                                 "--id", str(CUTOFF / 100), "--maxaccepts", "2000", "--maxrejects", "2000",
                                 "--threads", str(th)] + R.VSEARCH[6:], stdout=subprocess.PIPE, text=True)
        for l in proc.stdout:
            q, t, ident, qcov, tcov, ql, tl = l.split("\t")
            if float(tcov if int(tl) <= int(ql) else qcov) >= R.MIN_COVER and float(ident) >= CUTOFF:
                found.setdefault(q, t)
        if proc.wait():
            die("vsearch failed in the second look")
        json.dump(found, open(p("second_look.json"), "w"))

    steps.run("second look", [p("queries.fasta"), p("named_all.fasta"), json.dumps(candidates)],
              [p("second_look.json")], second_look)
    look = json.load(open(p("second_look.json")))

    log("5. The test")
    species = R.read_tsv(here("species.tsv"))
    group_rows = R.read_tsv(here("genus_groups.tsv"))
    groups = {r["genus"]: r["group"] for r in group_rows}
    second_ok = {r["genus"] for r in group_rows if r["in_second_test"] == "yes"}
    in_main = lambda r: r["class"] == CLASS
    in_second = lambda r: r["class"] in SECOND and r["genus"] in second_ok
    main_tab = genus_table(species, groups, joined, in_main)
    second_tab = genus_table(species, groups, joined, in_second)
    reads = {r["id"]: {n: int(r["reads_" + n]) for n in names} for r in R.read_tsv(p("its2.tsv"))}
    by_cluster = {"clusters": members(p("clusters.uc")), "clusters97": members(p("clusters97.uc"))}

    def is_target(q, key="genus"):
        tier, _ = calls[q][key]
        return store[q]["best"] < CUTOFF and tier == "identified" and q not in look

    def targets(which, classes, key="genus", only=None):
        out_ = []
        for q, mem in sorted(by_cluster[which].items()):
            if only and not sum(reads[m][only] for m in mem):
                continue
            if is_target(q, key) and class_of.get(calls[q][key][1]) in classes:
                out_.append(calls[q][key][1])
        return out_

    main_targets = targets("clusters", (CLASS,))
    res = main_test(main_targets, main_tab)

    rows = []
    for q, mem in by_cluster["clusters"].items():
        tier, g = calls[q]["genus"]
        n = {x: sum(reads[m][x] for m in mem) for x in names}
        rows.append([q, *[n[x] for x in names], "%.1f" % store[q]["best"], store[q]["name"] or "", tier, g or "",
                     class_of.get(g, ""), look.get(q, ""), "yes" if is_target(q) else "no",
                     "yes" if g in main_tab["genera"] else "no"])
    rows.sort(key=lambda r: -sum(r[1:1 + len(names)]))
    write_tsv(p("clusters.tsv"), ["cluster", *["reads_" + n for n in names], "best_named_identity", "best_name",
                                  "genus_call", "genus", "class", "second_look_match", "target",
                                  "genus_on_main_list"], rows)
    per_genus = Counter(main_targets)
    write_tsv(p("genera.tsv"), ["genus", "lifestyle", "listed_species", "gap_species", "gap_share", "targets"],
              sorted([[g, main_tab["groups"][i], main_tab["C"][i], main_tab["U"][i],
                       "%.3f" % (main_tab["U"][i] / main_tab["C"][i]), per_genus[g]]
                      for i, g in enumerate(main_tab["genera"])], key=lambda r: (-r[5], r[0])))

    counts = json.load(open(p("its2.json")))
    cl = by_cluster["clusters"]
    tier_n = Counter(calls[q]["genus"][0] for q in cl)
    enough = res["on_list"] >= MIN_TARGETS
    if not enough:
        answer = "NOT ENOUGH DATA: %d targets in genera on the list, and the protocol asks for %d (K3)." % (
            res["on_list"], MIN_TARGETS)
    elif res["p"] <= 0.05:
        answer = ("YES (p = %.4f). Unnamed sequences sit in genera with unsequenced Chilean species more often "
                  "than chance predicts." % res["p"])
    else:
        answer = "NO (p = %.4f). The list does not predict where unnamed sequences fall." % res["p"]
    L = ["Main test (PROTOCOL.md)" + ("   *** MADE-UP DATA, NOT A RESULT ***" if args.made_up_data else ""),
         "=" * 78]
    for n in names:
        L += ["  " + x for x in json.load(open(p(n + "/notes.json")))]
    L += ["", "ASVs %d, with ITS2 %d, distinct ITS2 %d, with at least %d reads %d" % (
              counts["asvs"], counts["cut"], counts["its2"], MIN_READS, counts["kept"]),
          "Clusters at 98.5%%: %d" % len(cl),
          "  genus identified %d, unresolved %d, absent %d" % (
              tier_n["identified"], tier_n["unresolved"], tier_n["absent"]),
          "  no named species in the reference at 98.5%% or closer: %d" % sum(store[q]["best"] < CUTOFF for q in cl),
          "  targets, all classes: %d" % sum(is_target(q) for q in cl), "", "ANSWER", "  " + answer, "",
          "  %-46s %7s %8s %7s %9s %9s %8s" % ("", "targets", "on list", "genera", "gap share", "by chance", "p"),
          line("Main test, Agaricomycetes", res),
          "  At least %d of the %d targets on the list cannot be gap species." % (res["floor"], res["on_list"])]
    if not enough:
        # K3 allows this as an exploratory look: every missing species goes to the genus of its best hit
        best_hit = [store[q]["g"][0] for q in by_cluster["clusters"]
                    if store[q]["best"] < CUTOFF and store[q]["g"][0] and q not in look
                    and class_of.get(store[q]["g"][0]) == CLASS]
        L += ["  The numbers above are shown for completeness. They are not a result.",
              line("Exploratory: genus of the best hit instead", main_test(best_hit, main_tab))]

    # ----- secondary results, section 9 -----
    alt_tab = genus_table(species, groups, joined_alt, in_main)
    wide_tab = genus_table(species, groups, joined, in_main, extra_gap=("name_issue", "weak_hint"))
    L += ["", "SECONDARY RESULTS (described, not used to decide anything)",
          "  %-46s %7s %8s %7s %9s %9s %8s" % ("", "targets", "on list", "genera", "gap share", "by chance", "p"),
          line("Second group of classes", main_test(targets("clusters", SECOND), second_tab)),
          line("Similar-name species added to the gap", main_test(main_targets, wide_tab)),
          line("Clusters at 97%", main_test(targets("clusters97", (CLASS,)), main_tab)),
          line("Each genus weighted by its targets", main_test(main_targets, main_tab, weighted=True))]
    for n in names:
        L.append(line("Dataset %s alone" % n, main_test(targets("clusters", (CLASS,), only=n), main_tab)))
    L.append(line("Dermocybe joined, Amarrendia left out",
                  main_test(targets("clusters", (CLASS,), key="genus_alt"), alt_tab)))

    on_list = {G.binomial(m) for r in species if r["status"] in ("exact", "synonym", "accession")
               for m in [r["species"], *r["matched_names"].split(" | ")] if m}
    chile = lambda s: G.binomial(s) in on_list
    given = {"best hit, 98.5% cutoff": [], "best hit, 97% cutoff": [], "three-outcome method": [],
             "97% cutoff gives it, the method agrees": [], "97% cutoff gives it, the method withholds it": []}
    for q in cl:
        s, ident = store[q]["name"], store[q]["best"]
        tier, called = calls[q]["species"]
        ok = tier == "identified" and not prep_split.is_placeholder_species(called)
        if ident >= 98.5:
            given["best hit, 98.5% cutoff"].append(s)
        if ident >= 97:
            given["best hit, 97% cutoff"].append(s)
            given["97% cutoff gives it, the method " + ("agrees" if ok and called == s else "withholds it")].append(s)
        if ok:
            given["three-outcome method"].append(called)
    L += ["", "  Species names given to clusters, and how many are on the Chilean list"]
    for k, v in given.items():
        L.append("  %-46s %7d %8d  %s" % (k, len(v), sum(map(chile, v)),
                                          "%.0f%%" % (100 * np.mean([chile(s) for s in v])) if v else "-"))
    if enough and res["p"] <= 0.05:
        short = [[g, per_genus[g], s] for g in sorted(per_genus, key=lambda g: (-per_genus[g], g))
                 for s in sorted(main_tab["gap_names"].get(g, []))]
        write_tsv(p("shortlist.tsv"), ["genus", "targets_in_genus", "gap_species"], short)
        L += ["", "  Gap species in genera with targets: %d, listed in shortlist.tsv" % len(short)]
    text = "\n".join(L) + "\n"
    with open(p("RESULT.txt"), "w", encoding="utf-8") as fh:
        fh.write(text)
    print("\n" + text)
    log("Wrote RESULT.txt, clusters.tsv and genera.tsv in %s/" % out)


if __name__ == "__main__":
    main()
