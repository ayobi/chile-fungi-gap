#!/usr/bin/env python3
"""Which species that ITSure named in the Chilean soil data are missing from mycoBaseCL, and are they known from Chile?

    python3 new_records.py

Needs Python 3 and the internet, nothing else. For each name in candidates.tsv it asks GBIF for:
  1. other names of the same species, and whether mycoBaseCL has it under one of them
  2. records from Chile: specimens and sightings apart from DNA samples
  3. specimens and sightings from Argentina
Writes new_records.tsv and RESULT.txt. If it stops, run it again and it carries on.
"""
import argparse, collections, concurrent.futures as cf, csv, json, os, threading, time
import urllib.error, urllib.parse, urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
MIN_ID, MIN_READS = 98.5, 20


class Net:
    def __init__(self, path):
        self.lock, self.cache = threading.Lock(), {}
        if os.path.exists(path):
            for line in open(path, encoding="utf-8"):
                try:
                    k, v = json.loads(line)
                    self.cache[k] = v
                except ValueError:
                    pass
        self.fh = open(path, "a", encoding="utf-8")

    def get(self, url):
        if url in self.cache:
            return self.cache[url]
        err = None
        for i in range(6):
            try:
                req = urllib.request.Request(url, headers={"User-Agent": "chile-fungi-gap/1.0"})
                with urllib.request.urlopen(req, timeout=60) as r:
                    got = json.loads(r.read().decode("utf-8"))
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
            raise SystemExit("GBIF did not answer (%s). Run me again and I carry on." % err)
        with self.lock:
            self.cache[url] = got
            self.fh.write(json.dumps([url, got]) + "\n")
            self.fh.flush()
        return got


def two(name):
    return " ".join((name or "").split()[:2])


def look(net, api, r, listed):
    q = urllib.parse.urlencode
    out = dict(r, gbif_name="", on_the_list_as="", chile_specimens=0, chile_dna=0, argentina_specimens=0,
               chile_examples="", dna_datasets="", note="")
    m = net.get(api + "/species/match?" + q({"name": r["species"], "rank": "SPECIES", "kingdom": "Fungi"}))
    if m.get("matchType") not in ("EXACT", "FUZZY") or m.get("rank") != "SPECIES":
        out["note"] = "name not in GBIF"
        return out, {}
    if m["matchType"] == "FUZZY":
        out["note"] = "GBIF spells it %s" % m.get("canonicalName")
    key = m.get("acceptedUsageKey") or m["usageKey"]
    acc = net.get("%s/species/%s" % (api, key))
    out["gbif_name"] = two(acc.get("canonicalName"))
    names, offset = {two(m.get("canonicalName")), out["gbif_name"]}, 0
    while True:
        page = net.get("%s/species/%s/synonyms?%s" % (api, key, q({"limit": 100, "offset": offset})))
        names |= {two(s.get("canonicalName")) for s in page.get("results", []) if s.get("rank") == "SPECIES"}
        if page.get("endOfRecords", True) or not page.get("results"):
            break
        offset += 100
    out["on_the_list_as"] = " | ".join(sorted(n for n in names if n in listed))

    def basis(country):
        d = net.get(api + "/occurrence/search?" + q([("taxonKey", key), ("country", country), ("limit", 0),
                                                     ("facet", "basisOfRecord"), ("facetLimit", 20)]))
        c = {x["name"]: x["count"] for f in d.get("facets", []) for x in f["counts"]}
        if sum(c.values()) != d.get("count", 0):
            raise SystemExit("GBIF's counts for %s do not add up. Tell Claude." % r["species"])
        return c

    cl, ar = basis("CL"), basis("AR")
    out["chile_dna"] = cl.get("MATERIAL_SAMPLE", 0)
    out["chile_specimens"] = sum(cl.values()) - out["chile_dna"]
    out["argentina_specimens"] = sum(ar.values()) - ar.get("MATERIAL_SAMPLE", 0)
    data = {}
    if out["chile_dna"]:
        d = net.get(api + "/occurrence/search?" + q([("taxonKey", key), ("country", "CL"), ("limit", 0), ("basisOfRecord",
                    "MATERIAL_SAMPLE"), ("facet", "datasetKey"), ("facetLimit", 50)]))
        data = {x["name"]: x["count"] for f in d.get("facets", []) for x in f["counts"]}
        out["dna_datasets"] = " ".join(sorted(data))
    if out["chile_specimens"]:
        d = net.get(api + "/occurrence/search?" + q([("taxonKey", key), ("country", "CL"), ("limit", 5)] +
                    [("basisOfRecord", b) for b in sorted(cl) if b != "MATERIAL_SAMPLE"]))
        out["chile_examples"] = " ; ".join(", ".join(str(x) for x in (
            o.get("basisOfRecord"), o.get("scientificName"), o.get("year"), o.get("institutionCode"), o.get("locality"),
            "https://www.gbif.org/occurrence/%s" % o.get("key")) if x) for o in d.get("results", []))
        out["chile_examples"] = " ".join(out["chile_examples"].split())
    return out, data


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gbif", default="https://api.gbif.org/v1", help=argparse.SUPPRESS)
    ap.add_argument("--out", default=HERE, help=argparse.SUPPRESS)
    a = ap.parse_args()
    listed = set(open(os.path.join(HERE, "names_on_the_list.txt"), encoding="utf-8").read().split("\n")) - {""}
    todo = list(csv.DictReader(open(os.path.join(HERE, "candidates.tsv"), encoding="utf-8"), delimiter="\t"))
    net = Net(os.path.join(a.out, "gbif_answers.jsonl"))
    print("Looking up %d names in GBIF" % len(todo), flush=True)
    rows, dna = [], collections.Counter()
    with cf.ThreadPoolExecutor(4) as ex:
        for i, (o, d) in enumerate(ex.map(lambda r: look(net, a.gbif, r, listed), todo), 1):
            reads = int(o["reads_D1"]) + int(o["reads_D2"])
            o["evidence"] = "strong" if float(o["best_identity"]) >= MIN_ID and reads >= MIN_READS else "weak"
            o["group"] = ("already on the list, other name" if o["on_the_list_as"] else
                          "name not in GBIF" if not o["gbif_name"] else
                          "specimen or sighting in Chile" if o["chile_specimens"] else
                          "only DNA in Chile" if o["chile_dna"] else "nothing from Chile in GBIF")
            rows.append(o)
            dna.update(d)
            if i % 20 == 0:
                print("  %d of %d" % (i, len(todo)), flush=True)
    cols = ["species", "group", "evidence"] + [c for c in rows[0] if c not in ("species", "group", "evidence")]
    with open(os.path.join(a.out, "new_records.tsv"), "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    say = ["%d species named by ITSure that mycoBaseCL does not have under that name" % len(rows),
           "strong = best match %s%% or more and %d reads or more" % (MIN_ID, MIN_READS), ""]
    n = collections.Counter((o["group"], o["evidence"]) for o in rows)
    for g in ("already on the list, other name", "specimen or sighting in Chile", "only DNA in Chile",
              "nothing from Chile in GBIF", "name not in GBIF"):
        say.append("%-34s %3d strong  %3d weak" % (g, n[g, "strong"], n[g, "weak"]))
    say += ["", "Where the DNA records from Chile come from:"]
    for k, c in dna.most_common(8):
        say.append("  %5d  %s" % (c, net.get("%s/dataset/%s" % (a.gbif, k)).get("title", k)))
    with open(os.path.join(a.out, "RESULT.txt"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(say) + "\n")
    print("\n" + "\n".join(say) + "\n\nWrote new_records.tsv and RESULT.txt")


if __name__ == "__main__":
    main()
