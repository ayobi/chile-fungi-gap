#!/usr/bin/env python3
"""
ena_checks.py - two checks to make before PROTOCOL.md is locked.

1. Saves the sample table of each dataset (names, places, library names).
   This is a list of samples only. No reads are downloaded.
2. Dataset D3: are the reads ITS2 or ITS1? Looks at the first 1,000 read pairs,
   100 from each of 10 runs. It only asks which region they cover. Nothing is
   compared with a reference and no fungus is named.

Example
  python3 ena_checks.py --out prelock

Needs vsearch and itsxrust for check 2 (both are on Bioconda). Without them it
still looks for the conserved ends of 5.8S and LSU, and says so.
Python 3.8+, standard library only.
"""
import argparse
import csv
import gzip
import io
import json
import os
import shutil
import subprocess
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

API = "https://www.ebi.ac.uk/ena/portal/api"
DATASETS = [("D1", "PRJEB19308"), ("D2", "PRJNA782644"), ("D3", "PRJNA970541")]
BASIC = ["run_accession", "library_name", "library_layout", "library_strategy", "read_count",
         "sample_alias", "sample_title", "fastq_ftp"]
MORE = ["experiment_title", "sample_description", "country", "location", "altitude", "collection_date"]

# conserved stretches of fungal rDNA, 5' to 3'
MOTIFS = {"5.8S start": "CTTTCAACAACGGATCTCTTG",   # just after ITS1
          "5.8S end": "AACGCACATTGCGCC",           # just before ITS2
          "LSU start": "GACCTCGGATCAGGTAG"}        # just after ITS2
COMP = str.maketrans("ACGTN", "TGCAN")


def die(msg):
    sys.exit("\nSTOPPED: " + msg)


def get(url, tries=3):
    for i in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=60) as r:
                return r.read().decode("utf-8")
        except urllib.error.HTTPError as e:
            if e.code < 500 and e.code != 429:
                raise
            err = e
        except OSError as e:
            err = e
        time.sleep(3 * (i + 1))
    die("no answer from %s (%s)" % (url.split("?")[0], err))


def run_table(api, accession):
    for fields in (BASIC + MORE, BASIC, ["run_accession", "fastq_ftp"]):
        url = "%s/filereport?%s" % (api, urllib.parse.urlencode(
            {"accession": accession, "result": "read_run", "fields": ",".join(fields),
             "format": "tsv", "limit": 0}))
        try:
            text = get(url)
        except urllib.error.HTTPError:
            continue                               # ENA refuses a list with a field it does not know
        rows = list(csv.DictReader(io.StringIO(text), delimiter="\t"))
        if rows:
            return rows
    die("ENA returned no runs for %s" % accession)


def first_reads(url, n):
    """The first n reads of a remote fastq.gz. Stops there, so the file is never downloaded."""
    url = url if url.startswith("http") else "https://" + url
    out = []
    with urllib.request.urlopen(url, timeout=60) as r, gzip.GzipFile(fileobj=r) as gz:
        for _ in range(n):
            rec = [gz.readline().decode().rstrip("\n") for _ in range(4)]
            if not rec[0]:
                break
            out.append(rec)
    return out


def has(seq, motif, allowed=2):
    k = len(motif)
    for i in range(len(seq) - k + 1):
        bad = 0
        for a, b in zip(seq[i:i + k], motif):
            if a != b:
                bad += 1
                if bad > allowed:
                    break
        else:
            return True
    return False


def region(seq):
    """ITS1, ITS2, both or unclear, from the conserved stretches, in either direction."""
    best = set()
    for s in (seq, seq.translate(COMP)[::-1]):
        found = {name for name, m in MOTIFS.items() if has(s, m)}
        if len(found) > len(best):
            best = found
    its1, its2 = "5.8S start" in best, bool(best & {"5.8S end", "LSU start"})
    return "both" if its1 and its2 else "ITS1" if its1 else "ITS2" if its2 else "unclear"


def count_fasta(path):
    if not os.path.exists(path):
        return 0
    with open(path) as fh:
        return sum(1 for l in fh if l.startswith(">"))


def find_hmm(rust, given):
    """The HMM file: the one given, or the one Bioconda installs next to itsxrust."""
    if given:
        if not os.path.isfile(given):
            die("no such file: " + given)
        return given
    prefix = os.path.dirname(os.path.dirname(os.path.realpath(rust)))
    for d, _, files in os.walk(os.path.join(prefix, "share", "itsxrust")):
        for f in sorted(files):
            if f.endswith(".hmm"):
                return os.path.join(d, f)
    die("I can't find itsxrust's HMM file. Add --hmm with the path to it "
        "(it is in the ITSxRust repository, and in share/itsxrust of a Bioconda install)")


def check_d3(rows, args):
    vsearch, rust = shutil.which(args.vsearch), shutil.which(args.itsxrust)
    hmm = find_hmm(rust, args.hmm) if vsearch and rust else None      # find out before downloading
    paired = [r for r in rows if len([u for u in r["fastq_ftp"].split(";") if u]) >= 2]
    if not paired:
        die("no paired files are listed for D3, so I can't check it")
    step = max(1, len(paired) // args.runs)
    chosen = paired[::step][:args.runs]
    per_run = max(1, args.reads // len(chosen))
    print("\nD3: reading the first %d pairs of %d runs" % (per_run, len(chosen)))
    work = os.path.join(args.out, "d3_check")
    os.makedirs(work, exist_ok=True)
    pairs = []
    for r in chosen:
        urls = [u for u in r["fastq_ftp"].split(";") if u]
        r1 = next((u for u in urls if u.endswith("_1.fastq.gz")), urls[0])
        r2 = next((u for u in urls if u.endswith("_2.fastq.gz")), urls[-1])
        try:
            a, b = first_reads(r1, per_run), first_reads(r2, per_run)
        except OSError as e:
            print("  %s could not be read (%s), skipped" % (r["run_accession"], e))
            continue
        n = min(len(a), len(b))
        pairs += list(zip(a[:n], b[:n]))
        print("  %s  %s  %d pairs" % (r["run_accession"], r.get("library_name", ""), n))
    if not pairs:
        die("no reads could be read for D3")

    tally = {}
    for a, b in pairs:
        k = region(a[1].upper() + "N" * 25 + b[1].upper().translate(COMP)[::-1])
        tally[k] = tally.get(k, 0) + 1
    n = len(pairs)
    lines = ["D3 (PRJNA970541): which region do %d read pairs cover?" % n, "",
             "Conserved ends of 5.8S and LSU"]
    lines += ["  %-8s %5d  %3.0f%%" % (k, tally.get(k, 0), 100 * tally.get(k, 0) / n)
              for k in ("ITS1", "ITS2", "both", "unclear")]

    cut = merged = None
    if vsearch and rust:
        for i, name in ((0, "R1.fastq"), (1, "R2.fastq")):
            with open(os.path.join(work, name), "w") as fh:
                for j, p in enumerate(pairs):
                    fh.write("@r%d\n%s\n+\n%s\n" % (j, p[i][1], p[i][3]))
        w = lambda x: os.path.join(work, x)
        q = subprocess.run([vsearch, "--fastq_mergepairs", w("R1.fastq"), "--reverse", w("R2.fastq"),
                            "--fastq_allowmergestagger", "--fastaout", w("merged.fasta")],
                           capture_output=True, text=True)
        if q.returncode:
            die("vsearch failed:\n" + q.stderr[-800:])
        merged = count_fasta(w("merged.fasta"))
        cut = 0
        if merged:
            if os.path.exists(w("its2.fasta")):
                os.replace(w("its2.fasta"), w("its2.previous.fasta"))
            q = subprocess.run([rust, "extract", "-i", w("merged.fasta"), "-o", w("its2.fasta"),
                                "--region", "its2", "--hmm", hmm],
                               capture_output=True, text=True)
            if q.returncode:
                die("itsxrust failed:\n" + (q.stderr or q.stdout)[-800:])
            cut = count_fasta(w("its2.fasta"))
        lines += ["", "ITSxRust", "  pairs merged             %5d" % merged,
                  "  ITS2 cut out of them     %5d  %3.0f%%" % (cut, 100 * cut / max(merged, 1))]
    else:
        lines += ["", "ITSxRust was not run: %s not found." % " and ".join(
            x for x, y in ((args.vsearch, vsearch), (args.itsxrust, rust)) if not y)]

    its1, its2 = tally.get("ITS1", 0) / n, tally.get("ITS2", 0) / n
    if its1 >= 0.5:
        verdict = "DROP D3. The reads are ITS1."
    elif cut is not None and cut >= 0.5 * n:
        verdict = "KEEP D3. The reads are ITS2 and ITSxRust can cut them."
    elif its2 >= 0.5 and cut is None:
        verdict = "The reads look like ITS2. Run again with vsearch and itsxrust to confirm."
    else:
        verdict = "NOT CLEAR. Send me this file before deciding."
    lines += ["", "Rule: keep D3 if ITSxRust cuts ITS2 out of at least half of the pairs;",
              "drop it if at least half are ITS1.", verdict]
    text = "\n".join(lines) + "\n"
    with open(os.path.join(args.out, "d3_region.txt"), "w") as fh:
        fh.write(text)
    print("\n" + text)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default="prelock")
    ap.add_argument("--reads", type=int, default=1000)
    ap.add_argument("--runs", type=int, default=10)
    ap.add_argument("--vsearch", default="vsearch")
    ap.add_argument("--itsxrust", default="itsxrust")
    ap.add_argument("--hmm", help="itsxrust's HMM file, if it is not found by itself")
    ap.add_argument("--api", default=API, help=argparse.SUPPRESS)
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)

    tables = {}
    for name, acc in DATASETS:
        rows = tables[name] = run_table(args.api, acc)
        path = os.path.join(args.out, "%s_samples.tsv" % name)
        with open(path, "w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
        print("%s  %s  %d runs, sample table saved to %s" % (name, acc, len(rows), path))
    check_d3(tables["D3"], args)


if __name__ == "__main__":
    main()
