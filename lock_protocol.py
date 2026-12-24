#!/usr/bin/env python3
"""
lock_protocol.py - fixes PROTOCOL.md before any survey read is opened (section 12).

It checks that everything section 10 asks for is in place, copies the protocol,
scripts and tables into one folder, records the SHA-256 of every file (and of the
large reference files, which stay where they are), and commits and tags it all.

Look at prelock/handcheck_50_filled.tsv first. Then:

  cd ~/Downloads
  python3 lock_protocol.py --checked-by "Aaron O'Brien" \\
      --has-its "Hyphoderma obtusum; Cortinarius steglichii" \\
      --open "Agaricus codiophorus; Corticium microscopicum; Sclerotium dothideoides"

Species you do not name are recorded as "no". Species under --open count as "yes"
for the limit of 10, to be on the safe side. If you filled in has_its_yes_no in
the table yourself, leave --has-its and --open out.

Python 3.8+ with numpy, and git. Nothing is sent anywhere.
"""
import argparse
import csv
import hashlib
import os
import re
import shutil
import subprocess
import sys

NEEDED = """PROTOCOL.md main_test.py dada2_main.R lock_protocol.py ena_checks.py handcheck_helper.py
mycobase_gap_v3.py make_groups.py prelock_check_v3.py rehearsal_v3.py
genus_map_final.tsv genus_groups.tsv genus_decisions.tsv
gap_results/species.tsv gap_results/summary.txt gap_results/by_group.tsv gap_results/genus_gaps.tsv
prelock/handcheck_50.tsv prelock/handcheck_50_filled.tsv prelock/D1_samples.tsv prelock/D2_samples.tsv
prelock/D3_samples.tsv prelock/d3_region.txt prelock/power_v3.txt
rehearsal/summary_v3.txt""".split()
WANTED = """rehearsal.py rehearsal_v2.py rehearsal/summary.txt rehearsal/summary_v2.txt
rehearsal/summary_v3_nomap.txt rehearsal/summary_v3_map18.txt rehearsal/confused_genera.tsv""".split()
BIG = """sh_general_release_dynamic_20.11.2026.fasta UNITE_public_20.11.2026.fasta.gz
eukaryome/General_EUK_ITS_v2.1.fasta rehearsal/backbone.fasta rehearsal/lgo/taxonomy.tsv
rehearsal/lso_best.tsv rehearsal/lso/taxonomy.tsv rehearsal/loo_best.tsv rehearsal/loo/taxonomy.tsv""".split()
MAP_SHA = "9a26dd6015f13cb10c3b4f9699a23fa79ecf0d46a780ccf88010bea8c2c3117f"
LIMIT = 10
README = """# Which of Chile's fungi still lack a reference sequence?

Protocol, scripts and tables for a comparison of the Chilean fungal catalogue mycoBaseCL with public
reference sequences, and for a pre-specified test on Chilean forest soil.

- `PROTOCOL.md` was fixed before any survey read was opened. `protocol_hashes.txt` lists the SHA-256 of every
  file it depends on. `main_test.py` refuses to run if any of them has changed.
- Species names come from mycoBaseCL v1.0 (Riquelme 2026, doi:10.5281/zenodo.19702115).
- `samples.tsv` lists the soil samples used.
"""


def die(msg):
    sys.exit("\nNOT LOCKED: " + msg)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def read_tsv(path):
    with open(path, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path, rows):
    with open(path, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def names(text):
    return {n.strip() for n in (text or "").split(";") if n.strip()}


def hand_check(args):
    rows = read_tsv("prelock/handcheck_50_filled.tsv")
    yes, unsure = names(args.has_its), names(args.open)
    unknown = (yes | unsure) - {r["species"] for r in rows}
    if unknown:
        die("not among the 50 species: " + ", ".join(sorted(unknown)))
    typed = [r for r in rows if r["has_its_yes_no"].strip()]
    if typed and (yes or unsure):
        die("the table already has answers in it. Leave out --has-its and --open.")
    if not typed:
        if not yes:
            die("the hand check has no answers yet. See --help.")
        for r in rows:
            r["has_its_yes_no"] = "yes" if r["species"] in yes else "open" if r["species"] in unsure else "no"
    blank = [r["species"] for r in rows if r["has_its_yes_no"].strip().lower() not in ("yes", "no", "open")]
    if blank:
        die("no yes, no or open for: " + ", ".join(blank))
    for r in rows:
        r["checked_by"] = args.checked_by
    n = sum(r["has_its_yes_no"].strip().lower() != "no" for r in rows)
    print("Hand check: %d of %d have an ITS sequence or are open (limit %d)" % (n, len(rows), LIMIT))
    if n > LIMIT:
        die("the hand check fails (K2). The names have to be fixed and counted again.")
    return rows


def samples():
    """D1: every run. D2: the fungal samples from native forest (codes RSN and BSN)."""
    out = []

    def add(name, r, kind):
        urls = [u for u in r["fastq_ftp"].split(";") if u]
        one = [u for u in urls if u.endswith("_1.fastq.gz")]
        two = [u for u in urls if u.endswith("_2.fastq.gz")]
        if len(one) != 1 or len(two) != 1:
            die("%s %s does not have two read files" % (name, r["run_accession"]))
        label = next((r[k] for k in ("sample_alias", "library_name", "sample_title") if r.get(k)), "")
        out.append({"dataset": name, "run": r["run_accession"], "label": label, "kind": kind,
                    "url_1": one[0], "url_2": two[0]})

    d1 = read_tsv("prelock/D1_samples.tsv")
    if len(d1) != 37:
        die("D1 should have 37 runs, but the table has %d" % len(d1))
    for r in d1:
        add("D1", r, "fungal")
    d2 = read_tsv("prelock/D2_samples.tsv")
    text = lambda r: " ".join(v or "" for k, v in r.items() if k not in ("fastq_ftp", "run_accession"))
    native = [r for r in d2 if re.search("RSN|BSN", text(r))]
    fungal = [r for r in native if re.search(r"\bITS|ITS\d?\b|[Ff]ung", text(r)) and not re.search("16S|[Bb]acter", text(r))]
    if len(native) == 6 or len(fungal) == 6:
        for r in (native if len(native) == 6 else fungal):
            add("D2", r, "fungal" if len(fungal) == 6 else "check")
    elif len(native) == 12:
        for r in native:
            add("D2", r, "check")
    else:
        print("\nD2 runs as ENA describes them:")
        for r in d2:
            print("  %s  %s" % (r["run_accession"], text(r)[:150]))
        die("I expected 6 or 12 native-forest runs in D2 (codes RSN and BSN) and found %d. "
            "Paste this list to Claude." % len(native))
    return out


def check_counts():
    """Build the two lists the test will use, so that a gap in the tables shows up now and not after the run."""
    try:
        import main_test as M
    except ImportError as err:
        die("%s. Activate the environment that has numpy." % err)
    joins = {r["genus"].strip(): r["joined"].strip() for r in read_tsv("genus_map_final.tsv")}
    groups, second = {}, set()
    for r in read_tsv("genus_groups.tsv"):
        groups[r["genus"]] = r["group"]
        if r["in_second_test"] == "yes":
            second.add(r["genus"])
    species = read_tsv("gap_results/species.tsv")
    for label, wanted in (("Agaricomycetes", lambda r: r["class"] == M.CLASS),
                          ("second group", lambda r: r["class"] in M.SECOND and r["genus"] in second)):
        t = M.genus_table(species, groups, lambda g: joins.get(g, g), wanted)
        print("List for %s: %d genera, %d species, %d gap species" % (
            label, len(t["genera"]), t["C"].sum(), t["U"].sum()))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--checked-by", required=True, help="who looked at the 50 species")
    ap.add_argument("--has-its", help="species that have an ITS sequence, separated by ;")
    ap.add_argument("--open", help="species you could not settle, separated by ;")
    ap.add_argument("--out", default="chile-fungi-gap")
    args = ap.parse_args()

    missing = [f for f in NEEDED + BIG if not os.path.isfile(f)]
    if missing:
        die("these files are not here:\n  " + "\n  ".join(missing))
    for key, example in (("user.name", "Your Name"), ("user.email", "you@example.org")):
        if not subprocess.run(["git", "config", key], capture_output=True, text=True).stdout.strip():
            die('git does not know who you are. Run: git config --global %s "%s"' % (key, example))
    if os.path.exists(args.out):
        die("the folder %s already exists. If the protocol is already locked, leave it alone." % args.out)
    if sha256("genus_map_final.tsv") != MAP_SHA:
        die("genus_map_final.tsv is not the version used in the deciding run")
    if "21 genera joined" not in open("rehearsal/summary_v3.txt", encoding="utf-8").read():
        die("rehearsal/summary_v3.txt is not the deciding run (21 genera joined)")
    if "Version 1.0" not in open("PROTOCOL.md", encoding="utf-8").read()[:600]:
        die("PROTOCOL.md is not version 1.0")
    check_counts()
    checked, chosen = hand_check(args), samples()
    print("Samples: %d from D1, %d from D2" % tuple(
        sum(s["dataset"] == d for s in chosen) for d in ("D1", "D2")))
    for s in chosen:
        if s["dataset"] == "D2":
            print("  %s  %s%s" % (s["run"], s["label"], "" if s["kind"] == "fungal" else
                                  "  (fungal or bacterial: decided from its first 1,000 read pairs)"))

    os.makedirs(args.out)
    repo = lambda f: os.path.join(args.out, f)
    for f in NEEDED + [w for w in WANTED if os.path.isfile(w)]:
        os.makedirs(os.path.dirname(repo(f)) or ".", exist_ok=True)
        shutil.copy2(f, repo(f))
    shutil.copy2("gap_results/species.tsv", repo("species.tsv"))       # where main_test.py looks for it
    write_tsv(repo("samples.tsv"), chosen)
    write_tsv(repo("prelock/handcheck_50_final.tsv"), checked)
    with open(repo("README.md"), "w") as fh:
        fh.write(README)
    with open(repo(".gitignore"), "w") as fh:
        fh.write("__pycache__/\nmain_test/*\n!main_test/*.txt\n!main_test/*.tsv\n")
    print("Recording checksums (the reference files take a minute)")
    lines = ["# SHA-256, where the file is (repo = this folder, data = the --data folder), name"]
    for folder, _, files in sorted(os.walk(args.out)):
        for f in sorted(files):
            path = os.path.join(folder, f)
            lines.append("%s  repo  %s" % (sha256(path), os.path.relpath(path, args.out)))
    lines += ["%s  data  %s" % (sha256(f), f) for f in BIG]
    with open(repo("protocol_hashes.txt"), "w") as fh:
        fh.write("\n".join(lines) + "\n")

    def git(*a):
        q = subprocess.run(["git", "-C", args.out, *a], capture_output=True, text=True)
        if q.returncode:
            die("git %s failed: %s" % (a[0], q.stderr.strip()))
        return q.stdout.strip()

    git("init", "-q")
    git("symbolic-ref", "HEAD", "refs/heads/main")
    git("add", "-A")
    git("commit", "-q", "-m", "Lock protocol v1.0 before any survey read is opened")
    git("tag", "-a", "protocol-v1.0", "-m", "Protocol v1.0, locked before any survey read is opened")
    print("\nLOCKED. Folder %s, commit %s, tag protocol-v1.0" % (args.out, git("rev-parse", "--short", "HEAD")))
    print("PROTOCOL.md SHA-256: %s" % sha256(repo("PROTOCOL.md")))


if __name__ == "__main__":
    main()
