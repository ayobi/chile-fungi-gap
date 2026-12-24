#!/usr/bin/env python3
"""
handcheck_helper.py - looks up the 50 species of the hand check (PROTOCOL.md, R3).

For each species it
  1. asks GBIF for the current name and all synonyms, and
  2. asks GenBank for ITS sequences under any of those names.

It writes a new table with what it found and a suggestion. The decision stays
with you: fill in has_its_yes_no after looking. Your original table is not changed.

Example
  python3 handcheck_helper.py --table prelock/handcheck_50.tsv

About 250 small requests, so a few minutes. If it stops, run it again and it
carries on where it was. Python 3.8+, standard library only.

What it can miss
  - a sequence under a name that GBIF does not list as a synonym
  - a sequence whose GenBank title does not say ITS or 5.8S (a genome, say)
"""
import argparse
import csv
import json
import os
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

GBIF = "https://api.gbif.org/v1"
NCBI = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
RANK = {"VARIETY": "var.", "FORM": "f.", "SUBSPECIES": "subsp."}
ITS = ('("internal transcribed spacer"[Title] OR "ITS1"[Title] OR "ITS2"[Title] OR '
       '"ITS region"[Title] OR "5.8S"[Title])')
LIMIT = 10          # protocol K2


class Web:
    def __init__(self, cache_path, email):
        self.path, self.email, self.last = cache_path, email, 0.0
        self.cache = json.load(open(cache_path)) if os.path.exists(cache_path) else {}

    def json(self, url, data=None):
        key = url + "|" + json.dumps(data, sort_keys=True)
        if key in self.cache:
            return self.cache[key]
        body = urllib.parse.urlencode(data).encode() if data else None
        err = None
        for i in range(5):
            time.sleep(max(0.0, self.last + 0.4 - time.time()))     # GenBank allows 3 a second
            self.last = time.time()
            try:
                req = urllib.request.Request(url, body, {"User-Agent": "mycobase-handcheck/1.0"})
                with urllib.request.urlopen(req, timeout=60) as r:
                    got = json.loads(r.read().decode("utf-8"), strict=False)
                if "error" in got or "ERROR" in got.get("esearchresult", {}):
                    raise ValueError(str(got)[:200])
                self.cache[key] = got
                return got
            except urllib.error.HTTPError as e:
                if e.code == 404:
                    self.cache[key] = {}
                    return {}
                err = e
            except (OSError, ValueError) as e:
                err = e
            time.sleep(2 * (i + 1))
        self.save()
        sys.exit("\nSTOPPED: no good answer from %s (%s).\nRun the same command again to carry on."
                 % (url.split("?")[0], err))

    def save(self):
        with open(self.path + ".tmp", "w") as fh:
            json.dump(self.cache, fh)
        os.replace(self.path + ".tmp", self.path)


def full_name(rec):
    """Binomial, or trinomial with its rank: 'Agaricus foo var. bar'. '' for anything else."""
    parts = (rec.get("canonicalName") or "").split()
    if rec.get("rank") == "SPECIES" and len(parts) == 2:
        return " ".join(parts)
    if rec.get("rank") in RANK and len(parts) == 3:
        return "%s %s %s %s" % (parts[0], parts[1], RANK[rec["rank"]], parts[2])
    return ""


def names_for(web, gbif, species):
    """(current name, every name to search, note)"""
    m = web.json("%s/species/match?%s" % (gbif, urllib.parse.urlencode(
        {"name": species, "rank": "SPECIES", "kingdom": "Fungi"})))
    kind = m.get("matchType", "NONE")
    if kind not in ("EXACT", "FUZZY") or m.get("rank") != "SPECIES":
        return "", [species], "not in GBIF: look it up in Index Fungorum"
    note = "" if kind == "EXACT" else "GBIF spells it %s: check" % m.get("canonicalName")
    key = m.get("acceptedUsageKey") or m["usageKey"]
    accepted = web.json("%s/species/%s" % (gbif, key))
    current = full_name(accepted) or accepted.get("canonicalName", "")
    names, offset = [species, full_name(m), full_name(accepted)], 0
    while True:
        page = web.json("%s/species/%s/synonyms?limit=100&offset=%d" % (gbif, key, offset))
        names += [full_name(r) for r in page.get("results", [])]
        if page.get("endOfRecords", True) or not page.get("results"):
            break
        offset += 100
    return current, sorted({n for n in names if n}, key=lambda n: (n != species, n)), note


def its_records(web, ncbi, names):
    """[(accession, name it is under, length)] for ITS records that really carry one of the names."""
    hits = {}
    who = {"tool": "mycobase_handcheck"}
    if web.email:
        who["email"] = web.email
    for i in range(0, len(names), 12):
        chunk = names[i:i + 12]
        term = "(%s) AND %s" % (" OR ".join('"%s"[Organism] OR "%s"[Title]' % (n, n) for n in chunk), ITS)
        r = web.json(ncbi + "/esearch.fcgi", dict(who, db="nuccore", term=term, retmode="json", retmax=100))
        ids = r.get("esearchresult", {}).get("idlist", [])
        if not ids:
            continue
        s = web.json(ncbi + "/esummary.fcgi", dict(who, db="nuccore", id=",".join(ids), retmode="json"))
        for uid in s.get("result", {}).get("uids", []):
            d = s["result"][uid]
            text = " %s | %s " % (d.get("organism", ""), d.get("title", ""))
            for n in chunk:
                # the whole name, and not a variety of it when the plain species was asked for
                tail = r"(?!\s+(?:var|f|subsp|ssp)\.)" if len(n.split()) == 2 else ""
                if re.search(r"(?<![\w-])%s(?![\w-])%s" % (re.escape(n), tail), text, re.I):
                    hits[d.get("accessionversion") or d.get("caption", uid)] = (n, int(d.get("slen") or 0))
                    break
    return sorted((a, n, l) for a, (n, l) in hits.items())


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--table", default="prelock/handcheck_50.tsv")
    ap.add_argument("--email", default="", help="optional; GenBank likes to know who is asking")
    ap.add_argument("--gbif", default=GBIF, help=argparse.SUPPRESS)
    ap.add_argument("--ncbi", default=NCBI, help=argparse.SUPPRESS)
    args = ap.parse_args()

    with open(args.table, encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    base = os.path.splitext(args.table)[0]
    web = Web(base + "_cache.json", args.email)
    out, yes, unknown = [], [], []
    for i, r in enumerate(rows, 1):
        sp = r["species"].strip()
        current, names, note = names_for(web, args.gbif, sp)
        hits = its_records(web, args.ncbi, names)
        web.save()
        if hits:
            guess = "probably yes"
            yes.append(sp)
        elif note:
            guess = "check by hand"
            unknown.append(sp)
        else:
            guess = "probably no"
        shown = "; ".join("%s (%s, %d bp)" % h for h in hits[:5])
        out.append({"species": sp, "family": r.get("family", ""),
                    "in_ncbi_taxonomy": r.get("in_ncbi_taxonomy", ""), "current_name": current,
                    "other_names": "; ".join(n for n in names if n not in (sp, current)),
                    "its_accession_found": shown + (" and %d more" % (len(hits) - 5) if len(hits) > 5 else ""),
                    "suggestion": guess, "has_its_yes_no": "", "notes": note,
                    "genbank_link": "https://www.ncbi.nlm.nih.gov/nuccore/?term=" + urllib.parse.quote_plus(
                        " OR ".join('"%s"[Organism]' % n for n in ([hits[0][1]] if hits else names[:8])))})
        print("%2d/%d  %-38s %-14s %s" % (i, len(rows), sp, guess, shown[:70]), flush=True)
    path = base + "_filled.tsv"
    if os.path.exists(path) and any(x.get("has_its_yes_no") for x in csv.DictReader(
            open(path, encoding="utf-8", newline=""), delimiter="\t")):
        path = base + "_filled_new.tsv"            # never write over answers you have typed in
    with open(path, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(out)
    print("\n%d of %d probably have an ITS sequence already, %d need a look by hand, %d probably have none."
          % (len(yes), len(rows), len(unknown), len(rows) - len(yes) - len(unknown)))
    print("The protocol stops at more than %d of 50. These are suggestions: check them, then fill in\n"
          "has_its_yes_no in %s" % (LIMIT, path))


if __name__ == "__main__":
    main()
