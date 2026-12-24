#!/usr/bin/env python3
"""
mycobase_gap_v3.py - how many of Chile's catalogued fungi have a reference ITS?

Compares the species names in mycoBaseCL with the names in one or more ITS
reference FASTA files (UNITE general release, full UNITE+INSD, EUKARYOME).
Python 3.8+, standard library only.

Example
  python3 mycobase_gap_v3.py \
      --catalogue mycoBaseCL.tsv \
      --ref unite_full=UNITE_public_20.11.2026.fasta \
      --ref eukaryome=General_EUK_ITS_v2.1.fasta \
      --taxdump taxdump.tar.gz \
      --out gap_results

Each species gets one status per reference, and one overall (the best of them):
  exact        the same name is in the reference
  synonym      NCBI Taxonomy says a name in the reference is the same species
               (only with --taxdump)
  accession    a sequence the catalogue links to this species is in the
               reference, but under another name
  name_issue   no match, but the reference has a near-identical name: a
               one-letter difference in the same genus, or the same epithet in
               another genus of the same family. Probably a rename; check it.
  weak_hint    same epithet in another genus of the same ORDER only. Common
               epithets (australis, chilensis) land here by chance.
  none         nothing like it in the reference

What this does NOT tell you
  - It compares names, not sequences. A name in the reference can be wrong,
    and "exact" does not mean the sequence came from Chile.
  - "none" means not in the files you gave it, not "never sequenced".
"""
import argparse
import csv
import gzip
import hashlib
import os
import re
import sys
import tarfile
import unicodedata
from collections import Counter, defaultdict

STATUSES = ["exact", "synonym", "accession", "name_issue", "weak_hint", "none"]
COVERED = ("exact", "synonym", "accession")
RANK = {s: i for i, s in enumerate(STATUSES)}
NOT_EPITHETS = {
    "sp", "spp", "cf", "aff", "nr", "gen", "fam", "ord", "cls", "phy", "var",
    "subsp", "f", "ssp", "group", "complex", "agg", "incertae", "uncultured",
    "unidentified", "unclassified", "fungus", "endophyte", "isolate",
}
SYNONYM_CLASSES = {
    "scientific name", "synonym", "equivalent name", "genbank synonym",
    "misspelling", "basionym", "anamorph", "teleomorph", "authority",
}
AUTHOR_PARTICLES = {"de", "von", "van", "da", "du", "le", "la", "ex", "den", "der"}
ACC_RE = re.compile(r"nuccore/([A-Z]{1,6}_?\d+)")


# ---------- names ----------

def fold(text):
    """Remove accents so that Zignoella and its accented spelling match."""
    text = unicodedata.normalize("NFKD", text)
    return "".join(c for c in text if not unicodedata.combining(c))


def binomial(text):
    """Return 'Genus epithet', or '' if text is not a proper species name."""
    text = fold(text or "").replace("_", " ")
    text = re.sub(r"[\[\]'\"]", "", text)
    words = text.split()
    if len(words) < 2:
        return ""
    genus, epithet = words[0], words[1]
    if not re.fullmatch(r"[A-Z][a-z-]+", genus):
        return ""
    if not re.fullmatch(r"[a-z][a-z-]+", epithet) or epithet in NOT_EPITHETS:
        return ""
    return genus + " " + epithet


def has_sp_suffix(text):
    """True for names like Peniophora_albobadia_sp, which UNITE uses for some
    sequences. They carry a full species name but also say 'sp'."""
    words = (text or "").replace("_", " ").split()
    return len(words) > 2 and words[2].rstrip(".") == "sp"


def stem(epithet):
    """Drop the gender/genitive ending: citrina, citrinus, citrinum -> citrin."""
    s = re.sub(r"(us|um|is|os|on|ii|a|e|i)$", "", epithet)
    return s if len(s) >= 4 else epithet


def one_edit(a, b):
    """True if a and b differ by exactly one added, dropped or changed letter."""
    if a == b or abs(len(a) - len(b)) > 1:
        return False
    if len(a) > len(b):
        a, b = b, a
    i = 0
    while i < len(a) and a[i] == b[i]:
        i += 1
    return a[i + 1:] == b[i + 1:] if len(a) == len(b) else a[i:] == b[i + 1:]


# ---------- catalogue ----------

def value(row, key):
    v = (row.get(key) or "").strip()
    return "" if v == "null" else v


def read_catalogue(path, keep_dubious):
    """One entry per species. The GloBI TSV has no header on its last column
    (taxonRemarks), so that name is put back here."""
    with open(path, encoding="utf-8", newline="") as fh:
        reader = csv.reader(fh, delimiter="\t", quoting=csv.QUOTE_NONE)
        header = next(reader)
        if "scientificName" not in header:
            sys.exit("ERROR: no scientificName column in %s. Use mycoBaseCL.tsv." % path)
        if "taxonRemarks" not in header:
            header.append("taxonRemarks")
        rows = []
        for line in reader:
            if len(line) > len(header):
                sys.exit("ERROR: line %d has more columns than expected." % reader.line_num)
            rows.append(dict(zip(header, line)))

    counts = Counter(rows=len(rows))
    species = {}
    for row in rows:
        if value(row, "taxonRank") != "species":
            counts["below_species"] += 1
            continue
        if value(row, "taxonRemarks") == "dubious record":
            counts["dubious"] += 1
            if not keep_dubious:
                continue
        name = binomial(value(row, "scientificName"))
        if not name:
            counts["unreadable"] += 1
            continue
        alt = binomial(value(row, "genus") + " " + value(row, "specificEpithet"))
        regions = {r.strip() for r in value(row, "locality").split("|") if r.strip()}
        accs = set(ACC_RE.findall(value(row, "associatedSequences")))
        if name in species:
            counts["merged"] += 1
            species[name]["regions"] |= regions
            species[name]["accessions"] |= accs
            species[name]["names"] |= {n for n in (name, alt) if n}
            continue
        species[name] = {
            "names": {n for n in (name, alt) if n},
            "phylum": value(row, "phylum"), "class": value(row, "class"),
            "order": value(row, "order"), "family": value(row, "family"),
            "genus": name.split()[0], "regions": regions, "accessions": accs,
        }
    counts["species"] = len(species)
    return species, counts


# ---------- references ----------

def open_text(path):
    low = path.lower()
    if low.endswith((".tgz", ".tar.gz", ".zip", ".7z", ".tar")):
        sys.exit("ERROR: %s is an archive. Extract it and give me the FASTA inside." % path)
    if low.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, encoding="utf-8", errors="replace")


def parse_unite(header):
    """General:  name|accession|SH|refs|k__Fungi;...;s__Genus_epithet
       Full:     accession|k__Fungi;...;s__Genus_epithet|SH"""
    parts = header.split("|")
    lineage = next((p for p in parts if p.startswith("k__")), None)
    if lineage is None:
        return None
    ranks = {f[0]: f[3:].strip() for f in lineage.split(";") if f[1:3] == "__"}
    accession = parts[0] if parts[1].startswith("k__") else parts[1]
    return accession, ranks


def parse_eukaryome(header):
    """EUKid:...:kingdom:phylum:class:order:family:genus:epithet, where '.'
    means not identified. Same reading of the header as EMITS."""
    parts = [p.strip() for p in header.split(":")]
    if len(parts) < 8:
        return None
    tax = ["" if not p.strip(".") else p for p in parts[-7:]]
    ranks = dict(zip("kpcofgs", tax))
    genus, epithet = ranks["g"], ranks["s"]
    if genus and epithet and not epithet.startswith(genus):
        ranks["s"] = genus + " " + epithet
    return parts[0], ranks


def parse_eukaryome_v2(header):
    """EUKARYOME 2.1:  EUKid;k__Fungi;...;g__Genus;s__epithet
    Unknown ranks are 'unclassified' or placeholders such as
    Densosporales.fam14.gen02, which are not accepted as species names."""
    parts = [p.strip() for p in header.split(";")]
    ranks = {p[0]: p[3:].strip() for p in parts[1:] if p[1:3] == "__"}
    if "k" not in ranks or "s" not in ranks:
        return None
    genus, species = ranks.get("g", ""), ranks["s"]
    if species and species[0].islower():          # epithet only, so add the genus
        ranks["s"] = genus + " " + species
    return parts[0], ranks


def pick_parser(header):
    if "|" in header and "k__" in header:
        return parse_unite
    return parse_eukaryome_v2 if ";k__" in header else parse_eukaryome


def real_rank(name):
    low = name.lower()
    return bool(name) and not any(
        w in low for w in ("incertae", "unidentified", "unclassified"))


def read_reference(path, wanted_accessions):
    """Collect the names in a reference. Sequences themselves are skipped."""
    names, genera = {}, Counter()
    accessions = {}
    n = fungi = named = bad = n_sp = 0
    parser = None
    with open_text(path) as fh:
        for line in fh:
            if not line.startswith(">"):
                continue
            n += 1
            header = line[1:].strip()
            if parser is None:
                parser = pick_parser(header)
            try:
                hit = parser(header)
            except IndexError:
                hit = None
            if hit is None:
                bad += 1
                if n == bad == 100:               # stop early, not after 2 million
                    sys.exit("ERROR: could not read any of the first 100 headers in %s, "
                             "for example:\n  >%s" % (path, header))
                continue
            accession, r = hit
            if r.get("k") != "Fungi":
                continue
            fungi += 1
            genus = fold(r.get("g", ""))
            if real_rank(genus):
                genera[genus] += 1
            name = binomial(r.get("s", ""))
            if name:
                named += 1
                if name not in names:
                    names[name] = [r.get("f", ""), r.get("o", ""), 0, 0]
                names[name][2] += 1
                if has_sp_suffix(r.get("s", "")):
                    n_sp += 1
                else:
                    names[name][3] += 1      # seen at least once without 'sp'
            accession = accession.split(".")[0]
            if accession in wanted_accessions:
                accessions[accession] = name or "(no species name)"
    if n == 0:
        sys.exit("ERROR: no FASTA headers in %s" % path)
    if bad > 0.01 * n:
        sys.exit("ERROR: could not read %d of %d headers in %s. The format may have "
                 "changed; send me a few header lines." % (bad, n, path))
    if not names:
        sys.exit("ERROR: found no fungal species names in %s." % path)

    by_epithet, by_genus = defaultdict(list), defaultdict(list)
    for name in names:
        g, e = name.split()
        by_epithet[stem(e)].append(name)
        by_genus[g].append(name)
    return {"names": names, "genera": genera, "accessions": accessions,
            "by_epithet": by_epithet, "by_genus": by_genus,
            "stats": (n, fungi, named, len(names), bad),
            "examples": list(names)[:3],
            "sp_form": (n_sp, sum(v[3] == 0 for v in names.values()))}


# ---------- NCBI synonyms ----------

def plain_species(text):
    """'Genus epithet' or 'Genus epithet Author, 1900' -> 'Genus epithet'.
    Varieties, forms and strains return '', so they are not mistaken for the
    species itself."""
    words = text.split()
    if len(words) > 2:
        rest = " ".join(words[2:])
        if words[2][0].islower() and words[2] not in AUTHOR_PARTICLES:
            return ""
        if re.search(r"\b(var|subsp|ssp|forma|strain)\b|\bf\. (sp\.|[a-z])", rest):
            return ""
    return binomial(text)


def read_taxdump(path, relevant):
    """Map each relevant species name to its NCBI taxid(s)."""
    taxids = defaultdict(set)

    def scan(stream):
        for raw in stream:
            f = raw.decode("utf-8", "replace").rstrip("\n").split("\t|")
            if len(f) < 4 or f[3].strip() not in SYNONYM_CLASSES:
                continue
            name = plain_species(f[1])
            if name in relevant:
                taxids[name].add(f[0].strip())

    if path.endswith((".tar.gz", ".tgz")):
        with tarfile.open(path) as tar:
            member = next((m for m in tar if os.path.basename(m.name) == "names.dmp"), None)
            if member is None:
                sys.exit("ERROR: no names.dmp inside %s" % path)
            scan(tar.extractfile(member))
    else:
        with open(path, "rb") as fh:
            scan(fh)
    if not taxids:
        sys.exit("ERROR: no matching names in %s. Is it NCBI's taxdump?" % path)
    return taxids


# ---------- matching ----------

def match(entry, ref, taxids, ref_by_taxid):
    """Return (status, the reference names behind it)."""
    exact = sorted(entry["names"] & ref["names"].keys())
    if exact:
        return "exact", exact
    ids = set().union(*(taxids.get(n, set()) for n in entry["names"])) if taxids else set()
    syn = sorted({m for i in ids for m in ref_by_taxid.get(i, ())})
    if syn:
        return "synonym", syn
    linked = sorted({ref["accessions"][a] for a in entry["accessions"] if a in ref["accessions"]})
    if linked:
        return "accession", linked
    strong, weak = set(), set()
    for name in entry["names"]:
        genus, epithet = name.split()
        for other in ref["by_genus"].get(genus, ()):
            e2 = other.split()[1]
            if stem(e2) == stem(epithet) or (len(epithet) >= 6 and one_edit(epithet, e2)):
                strong.add(other)
        for other in ref["by_epithet"].get(stem(epithet), ()):
            if other.split()[0] == genus:
                continue
            family, order = ref["names"][other][:2]
            if real_rank(family) and family == entry["family"]:
                strong.add(other)
            elif real_rank(order) and order == entry["order"]:
                weak.add(other)
    if strong:
        return "name_issue", sorted(strong)
    if weak:
        return "weak_hint", sorted(weak)
    return "none", []


# ---------- output ----------

def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 22), b""):
            h.update(block)
    return h.hexdigest()


def write_tsv(path, header, rows):
    with open(path, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def pct(a, b):
    return "%5.1f%%" % (100.0 * a / b) if b else "   n/a"


def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--catalogue", required=True, help="mycoBaseCL.tsv")
    ap.add_argument("--ref", required=True, action="append", metavar="LABEL=FASTA",
                    help="reference FASTA (plain or .gz); repeat for more than one")
    ap.add_argument("--taxdump", help="NCBI taxdump.tar.gz or names.dmp, for synonyms")
    ap.add_argument("--keep-dubious", action="store_true",
                    help="keep species the catalogue marks as dubious records")
    ap.add_argument("--out", default="gap_results", help="output folder")
    args = ap.parse_args()

    ref_paths = {}
    for item in args.ref:
        label, sep, path = item.partition("=")
        if not sep or not label or not path:
            ap.error("--ref must look like LABEL=FILE, got %r. If nothing follows the "
                     "'=', the file was not found." % item)
        if label in ref_paths:
            ap.error("--ref label %r used twice" % label)
        ref_paths[label] = path
    for path in [args.catalogue, args.taxdump, *ref_paths.values()]:
        if path and not os.path.isfile(path):
            ap.error("file not found: %s" % path)

    def log(msg):
        print(msg, file=sys.stderr, flush=True)

    log("Reading catalogue")
    species, cat = read_catalogue(args.catalogue, args.keep_dubious)
    wanted = set().union(*(s["accessions"] for s in species.values()))
    refs = {}
    for label, path in ref_paths.items():
        log("Reading %s" % label)
        refs[label] = read_reference(path, wanted)
    taxids = {}
    if args.taxdump:
        log("Reading NCBI names")
        relevant = set().union(*(s["names"] for s in species.values()),
                               *(r["names"] for r in refs.values()))
        taxids = read_taxdump(args.taxdump, relevant)
    for r in refs.values():
        r["by_taxid"] = defaultdict(set)
        for name in r["names"]:
            for i in taxids.get(name, ()):
                r["by_taxid"][i].add(name)

    log("Matching %d species" % len(species))
    labels = list(refs)
    for name, s in species.items():
        s["per_ref"] = {l: match(s, refs[l], taxids, refs[l]["by_taxid"]) for l in labels}
        s["status"] = min((st for st, _ in s["per_ref"].values()), key=RANK.get)
        s["matches"] = sorted({m for st, ms in s["per_ref"].values()
                               if st == s["status"] for m in ms})
        s["genus_in_ref"] = any(refs[l]["genera"].get(g) for l in labels
                                for g in {n.split()[0] for n in s["names"]})
        s["ncbi"] = any(n in taxids for n in s["names"])
        hits = [refs[l]["names"][m] for l in labels
                for m in s["per_ref"][l][1] if s["per_ref"][l][0] in ("exact", "synonym")]
        s["sp_only"] = bool(hits) and all(h[3] == 0 for h in hits)

    os.makedirs(args.out, exist_ok=True)
    out = lambda f: os.path.join(args.out, f)
    yn = lambda b: "yes" if b else "no"

    write_tsv(out("species.tsv"),
              ["species", "phylum", "class", "order", "family", "genus", "regions",
               "status", "matched_names", "genus_in_reference", "in_ncbi_taxonomy",
               "sequence_linked_in_catalogue", "matched_only_by_sp_form"] + ["status_" + l for l in labels],
              [[n, s["phylum"], s["class"], s["order"], s["family"], s["genus"],
                " | ".join(sorted(s["regions"])), s["status"], " | ".join(s["matches"]),
                yn(s["genus_in_ref"]), yn(s["ncbi"]) if taxids else "not checked",
                yn(s["accessions"]), yn(s["sp_only"])] + [s["per_ref"][l][0] for l in labels]
               for n, s in sorted(species.items())])

    write_tsv(out("names_to_check.tsv"),
              ["species", "family", "status", "similar_names_in_reference"],
              [[n, s["family"], s["status"], " | ".join(s["matches"])]
               for n, s in sorted(species.items(), key=lambda x: (RANK[x[1]["status"]], x[0]))
               if s["status"] in ("name_issue", "weak_hint")])

    def table(groups):
        rows = []
        for key, members in groups.items():
            c = Counter(species[m]["status"] for m in members)
            rows.append(list(key) + [len(members)] + [c[s] for s in STATUSES]
                        + ["%.1f" % (100.0 * sum(c[s] for s in COVERED) / len(members))])
        return rows

    genus, group = defaultdict(list), defaultdict(list)
    for n, s in species.items():
        genus[(s["genus"], s["family"], yn(s["genus_in_ref"]))].append(n)
        group[("phylum", s["phylum"])].append(n)
        group[("class", s["class"])].append(n)
        for region in s["regions"] or {"(no region given)"}:
            group[("region", region)].append(n)
    tail = ["species"] + STATUSES + ["percent_covered"]
    write_tsv(out("genus_gaps.tsv"), ["genus", "family", "genus_in_reference"] + tail,
              sorted(table(genus), key=lambda r: (-r[9], r[0])))
    write_tsv(out("by_group.tsv"), ["group", "name"] + tail,
              sorted(table(group), key=lambda r: (r[0], -r[2], r[1])))

    acc_rows, acc_counts = [], Counter()
    for n, s in sorted(species.items()):
        for a in sorted(s["accessions"]):
            for l in labels:
                found = refs[l]["accessions"].get(a)
                if found is None:
                    continue
                if found in s["names"]:
                    verdict = "same"
                elif found.startswith("("):
                    verdict = "unnamed"
                elif any(taxids.get(x, set()) & taxids.get(found, set()) for x in s["names"]):
                    verdict = "synonym"
                else:
                    verdict = "different"
                acc_rows.append([n, a, l, found, verdict])
                acc_counts[verdict] += 1
    write_tsv(out("accession_check.tsv"),
              ["species", "accession", "reference", "name_in_reference", "verdict"], acc_rows)

    total = len(species)
    c = Counter(s["status"] for s in species.values())
    covered = sum(c[s] for s in COVERED)
    none = [s for s in species.values() if s["status"] == "none"]
    usable = sum(s["genus_in_ref"] for s in none)
    L = ["mycoBaseCL reference gap", "=" * 60,
         "Catalogue rows: %d" % cat["rows"],
         "  below species rank, left out: %d" % cat["below_species"],
         "  dubious species records, %s: %d" % (
             "kept" if args.keep_dubious else "left out", cat["dubious"]),
         "  rows merged into a species already listed: %d" % cat["merged"],
         "  names I could not read: %d" % cat["unreadable"],
         "Species compared: %d" % total, "", "References"]
    for l in labels:
        n, f, nm, u, bad = refs[l]["stats"]
        L.append("  %s: %d sequences, %d fungal, %d with a species name, "
                 "%d distinct species (%d unreadable headers)" % (l, n, f, nm, u, bad))
        L.append("    written like Genus_epithet_sp: %d sequences; %d species appear only "
                 "that way" % refs[l]["sp_form"])
        L.append("    first names read: " + ", ".join(refs[l]["examples"]))
    L += ["  NCBI synonyms: %s" % ("used" if taxids else "NOT used, so coverage is too low"),
          "", "Result, all references together"]
    text = {"exact": "same name found", "synonym": "found under a synonym",
            "accession": "linked sequence is there",
            "name_issue": "similar name found, check it",
            "weak_hint": "weak hint only", "none": "nothing found"}
    for s in STATUSES:
        L.append("  %-11s %-30s %6d  %s" % (s, text[s], c[s], pct(c[s], total)))
    L += ["", "Covered (first three rows):     %6d  %s" % (covered, pct(covered, total)),
          "Not covered, lowest estimate:   %6d  %s   (none)" % (c["none"], pct(c["none"], total)),
          "Not covered, highest estimate:  %6d  %s   (none + both kinds of hint)" % (
              total - covered, pct(total - covered, total)),
          "Of the covered, matched only by a Genus_epithet_sp name: %d"
          % sum(s["sp_only"] for s in species.values()),
          "", "THE NUMBER FOR THE MAIN IDEA",
          "Species with nothing found whose genus IS in a reference: %d" % usable,
          "  (these are the ones an 'absent' sequence could point to)",
          "Species with nothing found and no genus either: %d" % (len(none) - usable)]
    if taxids:
        L.append("Of those with nothing found, name known to NCBI: %d" % sum(s["ncbi"] for s in none))
    L += ["", "By reference (" + " / ".join(STATUSES) + ")"]
    for l in labels:
        k = Counter(s["per_ref"][l][0] for s in species.values())
        L.append("  %s: %s" % (l, " / ".join(str(k[s]) for s in STATUSES)))
    L += ["", "Catalogue accessions found in the references: %d of %d"
          % (len({r[1] for r in acc_rows}), len(wanted))]
    if acc_rows:
        L.append("  name there is: " + ", ".join(
            "%s %d" % (v, acc_counts[v]) for v in ("same", "synonym", "different", "unnamed")))
    L += ["", "Input files (sha256)"]
    for path in [args.catalogue, *ref_paths.values(), args.taxdump]:
        if path:
            L.append("  %s  %s" % (sha256(path), os.path.basename(path)))
    summary = "\n".join(L) + "\n"
    with open(out("summary.txt"), "w", encoding="utf-8") as fh:
        fh.write(summary)
    print(summary)
    log("Wrote results to %s/" % args.out)


if __name__ == "__main__":
    main()
