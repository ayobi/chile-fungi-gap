#!/usr/bin/env python3
"""
cristian_checks.py - checks the points Cristian Riquelme raised about the gap list.

  1. Linked sequences. Gap species that the catalogue links to a GenBank record: is it ITS or another gene?
  2. Matthew Smith's group. Their ITS sequences from Chile and Argentina: how many are in UNITE, and do any
     carry the name of a gap species?
  3. Synonyms. Every gap species is looked up in GBIF. Does a reference hold it under another name?
  4. Rusts. A list for Cristian to go through, with hosts and the other rusts on the same host genus.

It does not touch the locked test. Run it from ~/Downloads:

  python3 cristian_checks.py --species gap_results/species.tsv --species gap_results_v11/species.tsv \\
      --catalogue mycoBaseCL_v1.0.tsv --catalogue mycoBaseCL_v1.1_preliminary.tsv \\
      --unite UNITE_public_20.11.2026.fasta.gz \\
      --eukaryome eukaryome/General_EUK_ITS_v2.1.fasta

A few thousand small requests to GBIF and GenBank. If it stops, run it again and it carries on.
Needs mycobase_gap_v3.py and handcheck_helper.py next to it. Python 3.8+, standard library only.
"""
import argparse
import csv
import json
import os
import re
import sys
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor

import handcheck_helper as H
import mycobase_gap_v3 as G

STAGES = {"Aecidium", "Caeoma", "Peridermium", "Roestelia", "Uredo"}      # names given to one spore stage of a rust
IS_ITS = re.compile(r"internal transcribed spacer|\bITS[12]?\b|5\.8S", re.I)
SMITH = "(Smith ME[Author] OR Truong C[Author]) AND Fungi[Organism] AND (Chile[All Fields] OR Argentina[All Fields]) AND "


class Net:
    """GET or POST, JSON back. Every answer is kept on disk, so a second run does not ask again."""

    def __init__(self, path):
        self.lock, self.last, self.cache = threading.Lock(), defaultdict(float), {}
        if os.path.exists(path):
            for l in open(path, encoding="utf-8"):
                try:
                    self.cache.update([json.loads(l)])
                except ValueError:
                    pass                                                  # a line cut short when the script was stopped
        self.fh = open(path, "a", encoding="utf-8")

    def wait(self, host):
        gap = 0.4 if "ncbi" in host else 0.05                             # GenBank allows 3 a second
        with self.lock:
            at = max(time.time(), self.last[host] + gap)
            self.last[host] = at
        time.sleep(max(0.0, at - time.time()))

    def json(self, url, data=None):
        key = url + "|" + json.dumps(data, sort_keys=True)
        if key in self.cache:
            return self.cache[key]
        body = urllib.parse.urlencode(data).encode() if data else None
        err = None
        for i in range(6):
            self.wait(urllib.parse.urlparse(url).netloc)
            try:
                req = urllib.request.Request(url, body, {"User-Agent": "chile-fungi-gap/1.0"})
                with urllib.request.urlopen(req, timeout=60) as r:
                    got = json.loads(r.read().decode("utf-8"), strict=False)
                if "error" in got or "ERROR" in got.get("esearchresult", {}):
                    raise ValueError(str(got)[:200])
                break
            except urllib.error.HTTPError as e:
                if e.code == 404:
                    got = {}
                    break
                err = e
            except (OSError, ValueError) as e:
                err = e
            time.sleep(2 * (i + 1))
        else:
            raise RuntimeError("no good answer from %s (%s)" % (url.split("?")[0], err))
        with self.lock:
            self.cache[key] = got
            self.fh.write(json.dumps([key, got]) + "\n")
            self.fh.flush()
        return got


def read_tsv(path):
    with open(path, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def genbank(net, ncbi, term):
    """All records for a search: accession, title, organism, length, country."""
    ids, total = [], None
    while total is None or len(ids) < min(total, 9999):
        r = net.json(ncbi + "/esearch.fcgi", dict(db="nuccore", term=term, retmode="json", retmax=5000,
                                                  retstart=len(ids), tool="chile_fungi_gap"))["esearchresult"]
        total = int(r["count"])
        if not r["idlist"]:
            break
        ids += r["idlist"]
    out = []
    for i in range(0, len(ids), 200):
        s = net.json(ncbi + "/esummary.fcgi", dict(db="nuccore", id=",".join(ids[i:i + 200]), retmode="json",
                                                   tool="chile_fungi_gap"))["result"]
        for uid in s["uids"]:
            d = s[uid]
            extra = dict(zip(d.get("subtype", "").split("|"), d.get("subname", "").split("|")))
            out.append({"accession": d.get("caption", uid), "title": d.get("title", ""), "organism": d.get("organism", ""),
                        "length": d.get("slen", ""), "country": extra.get("geo_loc_name") or extra.get("country", "")})
    return out, total or 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--species", action="append", required=True, help="species.tsv of a gap run; repeat for more")
    ap.add_argument("--catalogue", action="append", required=True,
                    help="catalogue as TSV; repeat for more, newest last (the hosts come from the last one)")
    ap.add_argument("--unite", required=True, help="full UNITE+INSD FASTA")
    ap.add_argument("--eukaryome", required=True)
    ap.add_argument("--out", default="cristian_checks")
    ap.add_argument("--gbif", default=H.GBIF, help=argparse.SUPPRESS)
    ap.add_argument("--ncbi", default=H.NCBI, help=argparse.SUPPRESS)
    args = ap.parse_args()
    for f in [*args.species, *args.catalogue, args.unite, args.eukaryome]:
        if not os.path.isfile(f):
            sys.exit("ERROR: file not found: " + f)
    os.makedirs(args.out, exist_ok=True)
    p = lambda f: os.path.join(args.out, f)
    net = Net(p("cache.jsonl"))
    log = lambda m: print(m, flush=True)
    text = []
    say = lambda m="": (text.append(m), log(m))

    gap, runs = {}, []
    for f in args.species:
        rows = {r["species"]: r for r in read_tsv(f)}
        here = {s for s, r in rows.items() if r["status"] == "none" and r["genus_in_reference"] == "yes"}
        runs.append((f, here))
        gap.update({s: rows[s] for s in here})
    linked = defaultdict(set)
    for f in args.catalogue:
        cat, _ = G.read_catalogue(f, True)
        for s in gap:
            linked[s] |= cat[s]["accessions"] if s in cat else set()

    log("Reading the references (a minute or two)")
    unite_acc, euk_acc, where = set(), set(), defaultdict(set)
    with G.open_text(args.unite) as fh:
        for l in fh:
            if l[0] == ">":
                acc, ranks = G.parse_unite(l[1:].strip())
                unite_acc.add(acc.split(".")[0])
                name = G.binomial(ranks.get("s", ""))
                if name:
                    where[name].add("UNITE")
    with G.open_text(args.eukaryome) as fh:
        euk_acc = {re.split(r"[;.]", l[1:].strip(), maxsplit=1)[0] for l in fh if l[0] == ">"}
    in_ref = lambda a: " and ".join(n for n, have in (("UNITE", unite_acc), ("EUKARYOME", euk_acc)) if a in have) or "no"
    for name in G.read_reference(args.eukaryome, set())["names"]:
        where[name].add("EUKARYOME")
    not_gap = defaultdict(list)

    # ----- 1. linked sequences -----
    want = {a: s for s in gap for a in linked[s]}
    accs, found = sorted(want), {}
    for i in range(0, len(accs), 40):
        recs, _ = genbank(net, args.ncbi, " OR ".join("%s[Accession]" % a for a in accs[i:i + 40]))
        found.update({r["accession"].split(".")[0]: r for r in recs})
    rows = []
    for a in sorted(accs, key=lambda a: (want[a], a)):
        r = found.get(a, {})
        its = "yes" if IS_ITS.search(r.get("title", "")) else "no" if r else "record not found"
        rows.append([want[a], gap[want[a]]["class"], a, its, r.get("organism", ""), r.get("length", ""),
                     in_ref(a), r.get("title", "")])
        if its == "yes":
            not_gap[want[a]].append("linked ITS record %s" % a)
    G.write_tsv(p("linked_sequences.tsv"), ["species", "class", "accession", "is_ITS", "name_in_GenBank", "length",
                                            "in_reference", "title"], rows)
    its_sp = {r[0] for r in rows if r[3] == "yes"}
    say("1. LINKED SEQUENCES")
    for f, here in runs:
        have = {s for s in here if linked[s]}
        say("   %s: %d of %d gap species have a linked sequence, %d of them an ITS one"
            % (f, len(have), len(here), len(have & its_sp)))

    # ----- 2. Smith -----
    recs, total = genbank(net, args.ncbi, SMITH + H.ITS)
    rows = []
    for r in recs:
        name = G.binomial(r["organism"])
        hit = name if name in gap else ""
        rows.append([r["accession"], r["organism"], r["country"], r["length"],
                     in_ref(r["accession"].split(".")[0]), hit, r["title"]])
        if hit:
            not_gap[hit].append("ITS record %s by Smith or Truong" % r["accession"])
    G.write_tsv(p("smith_sequences.tsv"), ["accession", "name_in_GenBank", "country", "length", "in_reference",
                                           "gap_species", "title"], rows)
    chile = [r for r in rows if r[2].startswith("Chile")]
    say("\n2. MATTHEW SMITH'S GROUP (GenBank ITS records by M. E. Smith or C. Truong that mention Chile or Argentina)")
    n_in = lambda rr: "in UNITE %d, in EUKARYOME %d" % (sum("UNITE" in r[4] for r in rr), sum("EUK" in r[4] for r in rr))
    say("   records %d%s: %s" % (total, " (first %d read)" % len(rows) if total > len(rows) else "", n_in(rows)))
    say("   collected in Chile %d: %s, with a species name %d" % (
        len(chile), n_in(chile), sum(bool(G.binomial(r[1])) for r in chile)))
    say("   gap species with a record here: %s" % (", ".join(sorted({r[5] for r in rows if r[5]})) or "none"))

    # ----- 3. synonyms -----
    todo = sorted(gap)
    log("\nLooking up %d gap species in GBIF" % len(todo))
    done = [0]

    def look(s):
        got = H.names_for(net, args.gbif, s)
        done[0] += 1
        if done[0] % 200 == 0:
            log("   %d of %d" % (done[0], len(todo)))
        return s, got

    with ThreadPoolExecutor(4) as pool:
        names = dict(pool.map(look, todo))
    rows, seen_as = [], {}
    for s in todo:
        current, others, note = names[s]
        hits = [n for n in others if n != s and len(n.split()) == 2 and n in where] if not note else []
        seen_as[s] = (current, note)
        if hits or note:
            rows.append([s, gap[s]["class"], current, "; ".join("%s (%s)" % (n, ", ".join(sorted(where[n]))) for n in hits),
                         note])
        if hits:
            not_gap[s].append("GBIF synonym %s" % hits[0])
    rows.sort(key=lambda r: (not r[3], r[1], r[0]))
    G.write_tsv(p("synonyms_gbif.tsv"), ["species", "class", "current_name_in_GBIF", "in_reference_as", "note"], rows)
    say("\n3. SYNONYMS IN GBIF (suggestions, for Cristian to confirm)")
    for f, here in runs:
        say("   %s: %d of %d gap species are in a reference under a GBIF synonym, %d could not be looked up"
            % (f, sum(bool(r[3]) and r[0] in here for r in rows), len(here), sum(bool(names[s][2]) for s in here)))
    say("   by class: " + ", ".join("%s %d" % x for x in Counter(r[1] for r in rows if r[3]).most_common(8)))

    # ----- 4. rusts -----
    hosts, year = defaultdict(set), {}
    with open(args.catalogue[-1], encoding="utf-8", newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE):
            s = G.binomial(r["scientificName"])
            if r["class"] == "Pucciniomycetes" and r["taxonRank"] == "species" and s:
                hosts[s] |= {" ".join(h.split()[:2]) for h in re.findall(r'host(?:ed by)?":"([^"]+)"', r["associatedTaxa"] or "")}
                y = [int(x) for x in re.findall(r"\((1[89]\d\d|20[012]\d)[a-z]?\)", r["associatedReferences"] or "")]
                year[s] = max(y) if y else ""
    on = defaultdict(set)
    for s, hh in hosts.items():
        for h in hh:
            on[h.split()[0]].add(s)
    rows = []
    for s in sorted(hosts):
        if s in gap:
            same = set().union(*(on[h.split()[0]] for h in hosts[s])) - {s} if hosts[s] else set()
            rows.append([s, "yes" if s.split()[0] in STAGES else "", "; ".join(sorted(hosts[s])), year[s],
                         "" if seen_as[s][0] == s else seen_as[s][0], "; ".join(sorted(same)), "", ""])
    rows.sort(key=lambda r: (not r[5], r[2], r[0]))
    G.write_tsv(p("rusts_for_cristian.tsv"),
                ["gap_species", "spore_stage_genus", "hosts_in_catalogue", "latest_reference", "other_current_name_in_GBIF",
                 "other_listed_rusts_on_same_host_genus", "same_species_as (please fill in)", "comment"], rows)
    say("\n4. RUSTS")
    say("   gap species for Cristian to go through: %d, of which %d share a host genus with another listed rust"
        % (len(rows), sum(bool(r[5]) for r in rows)))
    say("   in a genus used for one spore stage: %d.  Another current name in GBIF: %d.  Dated, and nothing cited since "
        "1990: %d of %d" % (sum(bool(r[1]) for r in rows), sum(bool(r[4]) for r in rows),
                            sum(bool(r[3]) and r[3] < 1990 for r in rows), sum(bool(r[3]) for r in rows)))

    G.write_tsv(p("not_gap.tsv"), ["species", "class", "why"],
                [[s, gap[s]["class"], "; ".join(sorted(set(w))[:3])] for s, w in sorted(not_gap.items())])
    say("\nIN ALL, gap species that may have a reference after all:")
    for f, here in runs:
        say("   %s: %d of %d" % (f, len(here & set(not_gap)), len(here)))
    with open(p("SUMMARY.txt"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(text) + "\n")
    log("\nWrote SUMMARY.txt and five tables in %s/" % args.out)


if __name__ == "__main__":
    try:
        main()
    except RuntimeError as err:
        sys.exit("\nSTOPPED: %s.\nRun the same command again to carry on." % err)
