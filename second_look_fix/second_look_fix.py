#!/usr/bin/env python3
"""
second_look_fix.py - repeats the main test and the trial with a repaired second look.

What went wrong. A target must not match any named sequence at 98.5% or more (PROTOCOL.md, section 5.4, rule 3).
vsearch counts the letter N as a match to anything. A few named records hold long runs of N, so they "matched"
clusters they have nothing to do with. One lichen-like record alone took out hundreds of clusters. Found on
25 December 2026, after the result was known.

What this does
  1. Copies the named references with every run of 10 or more unclear letters cut out. The pieces on either side are
     kept if they have at least 100 letters. Pieces with more than 5% unclear letters are left out.
  2. Runs the locked main_test.py again, unchanged, with those references. Only the second look is repeated. The reads,
     clusters, searches and genus calls are taken from the finished run.
  3. Does the same for the trial (rehearsal_v3.py), because its error rates used the same kind of search.

The rules, cutoffs and seeds stay as they are, and nothing in the locked folder or in rehearsal/ is changed. The locked
result is still reported. This one is reported next to it.

Run it from ~/Downloads with the maintest environment:

  python3 second_look_fix.py --its-novelty ~/repos/its-novelty --threads 32

Writes second_look_fix/SUMMARY.txt (old and new side by side), and under second_look_fix/ the folders main_test and
rehearsal with the full results.
"""
import argparse
import hashlib
import json
import os
import re
import shutil
import sys
import types
from collections import Counter, defaultdict

sys.dont_write_bytecode = True                          # leave the locked folder as it is
RUN, PIECE, UNCLEAR = 10, 100, 0.05
GAP = re.compile("[^ACGTU]{%d,}" % RUN)
REDO = ("collect named sequences", "second look")
# files the two scripts write anew; everything else is linked from the finished runs
NEW_MAIN = {"named_all.fasta", "candidates.fasta", "second_look.json", "clusters.tsv", "genera.tsv", "RESULT.txt",
            "shortlist.tsv", "steps.json"}
NEW_TRIAL = {"named.fasta", "second_look.json", "summary_v3.txt", "per_sequence_v3.tsv", "confused_genera.tsv",
             "steps.json"}


def digest(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def clean(R, src, dst, name_of):
    """Copy a FASTA without runs of unclear letters. Returns records cut, records gone, and the longest run in each."""
    cut, gone, longest = 0, 0, {}
    with open(dst + ".part", "w") as out:
        for h, s in R.read_fasta(src):
            s = s.upper()
            runs = [len(x) for x in GAP.findall(s)]
            pieces = [x for x in GAP.split(s) if len(x) >= PIECE] if runs else [s]
            good = [x for x in pieces if x and sum(map(x.count, "ACGTU")) >= (1 - UNCLEAR) * len(x)]
            if runs:
                cut += 1
                longest[name_of(h)] = max(runs)
            gone += not good
            for x in good:
                out.write(">%s\n%s\n" % (h, x))
    os.replace(dst + ".part", dst)
    return cut, gone, longest


def link(src, dst, new):
    """Point to every file of a finished run, except those that will be written again."""
    for folder, _, files in os.walk(src):
        rel = os.path.relpath(folder, src)
        if rel.split(os.sep)[-1] in ("raw", "trimmed", "filtered") or "/raw" in rel or "/trimmed" in rel:
            continue
        os.makedirs(os.path.join(dst, rel), exist_ok=True)
        for f in files:
            to = os.path.join(dst, rel, f)
            if f not in new and not os.path.lexists(to):
                os.symlink(os.path.abspath(os.path.join(folder, f)), to)


def trial_table(path):
    """{(definition, budget): (false alarms, right genus, wrong genus)} from a summary of rehearsal_v3.py."""
    budgets, out, alarm = ("0.05", "0.10", "0.20"), {}, {}
    for l in open(path, encoding="utf-8"):
        w = l.split()
        if not w or w[0] not in ("absent", "below97", "below98.5"):
            continue
        pct = [float(x) for x in re.findall(r"([\d.]+)%", l)]
        if len(pct) == 3 and w[0] not in alarm:
            alarm[w[0]] = dict(zip(budgets, pct))
        elif len(w) > 2 and w[1] in budgets and len(pct) == 2 and (w[0], w[1]) not in out:
            out[w[0], w[1]] = (alarm[w[0]][w[1]], *pct)
    if len(out) != 9:
        sys.exit("ERROR: could not read the nine combinations in " + path)
    return out


def rule(table):
    """The rule of PROTOCOL.md, section 6."""
    ok = {k: v for k, v in table.items() if v[0] <= 10 and v[2] <= 0.1 * (v[1] + v[2])}
    if not ok:
        return None
    best = max(ok, key=lambda k: ok[k][1])
    safe = ("absent", "0.10")
    return safe if safe in ok and ok[best][1] - ok[safe][1] <= 2 else best


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--its-novelty", required=True)
    ap.add_argument("--data", default=".")
    ap.add_argument("--locked", default="chile-fungi-gap")
    ap.add_argument("--general", default="sh_general_release_dynamic_20.11.2026.fasta")
    ap.add_argument("--full", default="UNITE_public_20.11.2026.fasta.gz")
    ap.add_argument("--eukaryome", default="eukaryome/General_EUK_ITS_v2.1.fasta")
    ap.add_argument("--out", default="second_look_fix")
    ap.add_argument("--threads", type=int, default=os.cpu_count() or 1)
    ap.add_argument("--made-up-data", action="store_true", help="for testing only")
    ap.add_argument("--no-trial", action="store_true", help="main test only")
    args = ap.parse_args()
    data, locked, out = (os.path.abspath(os.path.expanduser(x)) for x in (args.data, args.locked, args.out))
    d = lambda f: os.path.join(data, f)
    need = [d(args.full), d(args.eukaryome), d(args.general), os.path.join(locked, "main_test", "RESULT.txt"),
            d("rehearsal/summary_v3.txt")]
    for f in need:
        if not os.path.exists(f):
            sys.exit("ERROR: not here: " + f)
    sys.path.insert(0, locked)
    import main_test as M
    import rehearsal_v3 as R

    class OnlySecondLook(R.Steps):
        def run(self, name, inputs, outputs, action):
            if name in REDO:
                return super().run(name, inputs, outputs, action)
            for o in outputs:
                if not os.path.isfile(o):
                    sys.exit("ERROR: %s is missing, so '%s' would have to run again. Send me this line." % (o, name))
            M.log("  %s: taken from the finished run" % name)

    keep = [os.path.join(locked, "main_test", f) for f in ("RESULT.txt", "clusters.tsv", "genera.tsv", "second_look.json")]
    keep += [d("rehearsal/" + f) for f in ("summary_v3.txt", "second_look.json", "backbone.fasta")]
    before = [digest(f) for f in keep]
    os.makedirs(out, exist_ok=True)

    print("Cleaning the named references", flush=True)
    clean_full, clean_euk = os.path.join(out, "unite_clean.fasta"), os.path.join(out, "eukaryome_clean.fasta")
    longest, notes = {}, []
    for name, src, dst, name_of in (("UNITE", d(args.full), clean_full, R.accession),
                                    ("EUKARYOME", d(args.eukaryome), clean_euk, lambda h: re.split("[;| ]", h)[0])):
        note = dst + ".json"
        if not (os.path.exists(dst) and os.path.exists(note)):
            json.dump(clean(R, src, dst, name_of), open(note, "w"))
        cut, gone, runs = json.load(open(note))
        longest.update(runs)
        notes.append("  %s: %d records with runs of %d or more unclear letters cut, %d records left out" % (
            name, cut, RUN, gone))
        print(notes[-1], flush=True)

    R.Steps = OnlySecondLook
    # the trial script stops if ITSx is not installed, but the cutting is not repeated here
    R.shutil = types.SimpleNamespace(**dict(vars(shutil), which=lambda t: shutil.which(t) or ("" if t == "ITSx" else None)))
    print("\nMain test", flush=True)
    new_main = os.path.join(out, "main_test")
    link(os.path.join(locked, "main_test"), new_main, NEW_MAIN)
    sys.argv = ["main_test.py", "--its-novelty", args.its_novelty, "--data", data, "--full", clean_full,
                "--eukaryome", clean_euk, "--out", new_main, "--threads", str(args.threads)]
    sys.argv += ["--made-up-data"] if args.made_up_data else []
    M.main()

    if not args.no_trial:
        print("\nTrial with known sequences", flush=True)
        new_trial = os.path.join(out, "rehearsal")
        link(d("rehearsal"), new_trial, NEW_TRIAL)
        sys.argv = ["rehearsal_v3.py", "--its-novelty", os.path.expanduser(args.its_novelty), "--general", d(args.general),
                    "--full", clean_full, "--species", os.path.join(locked, "species.tsv"),
                    "--groups", os.path.join(locked, "genus_groups.tsv"),
                    "--genus-map", os.path.join(locked, "genus_map_final.tsv"), "--out", new_trial,
                    "--threads", str(args.threads)]
        R.main()

    if [digest(f) for f in keep] != before:
        sys.exit("ERROR: a file of the locked run changed. Stop and tell me.")

    old_main = os.path.join(locked, "main_test")
    with open(os.path.join(new_main, "RESULT.txt"), encoding="utf-8") as fh:
        text = fh.read()
    with open(os.path.join(new_main, "RESULT.txt"), "w", encoding="utf-8") as fh:
        fh.write("REPEATED WITH THE REPAIRED SECOND LOOK (second_look_fix.py). Not the locked result.\n\n" + text)

    def lines(folder):
        t = open(os.path.join(folder, "RESULT.txt"), encoding="utf-8").read().splitlines()
        a = next(i for i, l in enumerate(t) if l.strip() == "ANSWER")
        return [next(l for l in t if "targets, all classes" in l)] + [l for l in t[a + 1:a + 7] if l.strip()]

    old, new = (json.load(open(os.path.join(x, "second_look.json"))) for x in (old_main, new_main))
    L = ["The second look, repaired", "=" * 78] + notes
    L += ["", "  %d clusters had a named match before, %d have one now. %d lost it, %d are new." % (
        len(old), len(new), len(set(old) - set(new)), len(set(new) - set(old)))]
    blame = Counter(t for q, t in old.items() if q not in new)
    L += ["", "RECORDS WHOSE MATCHES WERE FALSE (first match kept by the old run)",
          "  %8s  %18s  %s" % ("clusters", "unclear in a row", "record")]
    L += ["  %8d  %18s  %s" % (n, longest.get(t.split(";")[0], "none"), t) for t, n in blame.most_common(25)]
    if len(blame) > 25:
        L.append("  and %d more records with %d clusters" % (len(blame) - 25, sum(blame.values()) - sum(
            n for _, n in blame.most_common(25))))
    classes = defaultdict(set)
    for r in R.read_tsv(os.path.join(new_main, "clusters.tsv")):
        if r["second_look_match"] and r["class"]:
            classes[r["second_look_match"]].add(r["class"])
    left = sorted(t for t, c in classes.items() if len(c) > 1)
    L += ["", "Records that still match clusters of two or more classes: %s" % (", ".join(left) or "none")]
    L += ["", "MAIN TEST, LOCKED"] + lines(old_main) + ["", "MAIN TEST, REPAIRED"] + lines(new_main)
    if not args.no_trial:
        before_t, after_t = trial_table(d("rehearsal/summary_v3.txt")), trial_table(os.path.join(new_trial, "summary_v3.txt"))
        L += ["", "TRIAL WITH KNOWN SEQUENCES (false alarms / right genus / wrong genus)",
              "  %-10s %-7s %26s %26s" % ("", "budget", "before", "repaired")]
        show = lambda v: "%5.1f%% %6.1f%% %5.1f%%" % v
        L += ["  %-10s %-7s %26s %26s" % (*k, show(before_t[k]), show(after_t[k])) for k in before_t]
        for word, t in (("before", before_t), ("repaired", after_t)):
            pick = rule(t)
            L.append("  The rule of section 6 gives, %s: %s" % (word, "%s at %s" % pick if pick else "no setting (K1)"))
    with open(os.path.join(out, "SUMMARY.txt"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(L) + "\n")
    print("\n" + "\n".join(L))
    print("\nThe files of the locked run are unchanged. Wrote %s" % os.path.join(args.out, "SUMMARY.txt"))


if __name__ == "__main__":
    main()
