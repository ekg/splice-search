#!/usr/bin/env python3
"""Resolve every citation in data/sources/sources.csv against Europe PMC and cache the abstract.

Why: the report's claims must be traceable to a resolvable identifier. This script
turns the hand-written registry into a machine-checked table (resolved.csv) and
stores one abstract file per source. Anything that does not resolve is flagged
NOT_FOUND and must be dealt with in notes/errata.md rather than silently trusted.

Usage: python3 scripts/fetch_sources.py
Outputs:
  data/sources/resolved.csv
  data/sources/abstracts/<key>.txt
"""
import csv, json, os, sys, time, urllib.parse, urllib.request

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC = os.path.join(ROOT, "data", "sources", "sources.csv")
OUT = os.path.join(ROOT, "data", "sources", "resolved.csv")
ABS = os.path.join(ROOT, "data", "sources", "abstracts")
EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
S2 = "https://api.semanticscholar.org/graph/v1/paper/DOI:"


def lookup_s2(doi, timeout=30):
    """Fallback for records Europe PMC does not index (conference abstracts, supplements)."""
    url = S2 + doi + "?fields=title,abstract,year,venue,externalIds"
    try:
        with urllib.request.urlopen(url, timeout=timeout) as fh:
            d = json.load(fh)
    except Exception:
        return None
    if not d.get("title"):
        return None
    return d


def query(q, timeout=30):
    url = f"{EPMC}?query={urllib.parse.quote(q)}&format=json&resultType=core&pageSize=3"
    with urllib.request.urlopen(url, timeout=timeout) as fh:
        return json.load(fh)


def lookup(row):
    t, v = row["id_type"], row["id"]
    if t == "DOI":
        q = f'DOI:"{v}"'
    elif t == "PMID":
        q = f"EXT_ID:{v} AND SRC:MED"
    elif t == "PMCID":
        q = f"PMCID:{v}"
    else:
        return None, "manual/URL - resolve by hand"
    try:
        d = query(q)
    except Exception as e:  # network, not-found, shape change
        return None, f"query error: {e}"
    hits = d.get("resultList", {}).get("result", [])
    if hits:
        return hits[0], ""
    # fallback: conference abstracts and supplement DOIs are often absent from Europe PMC
    if t == "DOI":
        s2 = lookup_s2(v)
        if s2:
            return {"__s2__": True, "pmid": "", "doi": v, "pmcid": "",
                    "journalTitle": s2.get("venue", ""), "pubYear": str(s2.get("year") or ""),
                    "title": s2.get("title", ""),
                    "abstractText": s2.get("abstract") or "NO ABSTRACT IN RECORD",
                    "pubTypeList": {"pubType": ["conference-abstract"]}}, \
                   "verified via Semantic Scholar; not indexed in Europe PMC"
    return None, "NOT_FOUND"


def notices(rec):
    """Retraction / correction / expression-of-concern flags from Europe PMC core."""
    flags = []
    for item in (rec.get("commentCorrectionList") or {}).get("commentCorrection", []):
        flags.append(f"{item.get('type')}:{item.get('id') or item.get('note') or ''}".strip(":"))
    for key in ("isRetracted", "isCorrection"):
        if rec.get(key):
            flags.append(key)
    return "; ".join(sorted(set(flags)))


def main():
    os.makedirs(ABS, exist_ok=True)
    rows = list(csv.DictReader(open(SRC)))
    out, nfound, nmiss = [], 0, 0
    for row in rows:
        rec, note = lookup(row)
        entry = {
            "key": row["key"], "short_cite": row["short_cite"],
            "registry_id_type": row["id_type"], "registry_id": row["id"],
            "evidence_grade": row["evidence_grade"],
            "resolved": "no", "pmid": "", "doi": "", "pmcid": "", "journal": "",
            "year": "", "title": "", "pub_types": "", "notices": "", "note": note,
        }
        if rec:
            nfound += 1
            entry.update({
                "resolved": "yes",
                "pmid": rec.get("pmid", ""),
                # Europe PMC records sometimes omit the DOI (abstracts, supplements); keep the
                # registry's DOI in that case so identifiers are never silently lost.
                "doi": rec.get("doi", "") or (row["id"] if row["id_type"] == "DOI" else ""),
                "pmcid": rec.get("pmcid", ""), "journal": rec.get("journalTitle", ""),
                "year": rec.get("pubYear", ""), "title": rec.get("title", ""),
                "pub_types": ";".join(rec.get("pubTypeList", {}).get("pubType", []) or []),
                "notices": notices(rec),
            })
            body = [
                f"# {row['key']}",
                f"short_cite: {row['short_cite']}",
                f"pmid: {rec.get('pmid','')}",
                f"doi: {rec.get('doi','')}",
                f"pmcid: {rec.get('pmcid','')}",
                f"journal: {rec.get('journalTitle','')} {rec.get('pubYear','')}",
                f"title: {rec.get('title','')}",
                f"pub_types: {entry['pub_types']}",
                f"notices: {entry['notices']}",
                f"europepmc_query: {row['id_type']}:{row['id']}",
                "",
                "## Abstract (verbatim, Europe PMC)",
                (rec.get("abstractText") or "NO ABSTRACT IN RECORD").strip(),
                "",
            ]
            with open(os.path.join(ABS, f"{row['key']}.txt"), "w", encoding="utf-8") as fh:
                fh.write("\n".join(body))
        else:
            nmiss += 1
            if note != "manual/URL - resolve by hand":
                print(f"  !! {row['key']}: {note}", file=sys.stderr)
        out.append(entry)
        time.sleep(0.15)

    with open(OUT, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0].keys()))
        w.writeheader()
        w.writerows(out)
    print(f"resolved {nfound}/{len(rows)}; unresolved {nmiss} -> {OUT}")


if __name__ == "__main__":
    main()
