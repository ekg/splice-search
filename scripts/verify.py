#!/usr/bin/env python3
"""Self-consistency check for the committed record. Exits non-zero on failure."""
import csv, json, os, sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = lambda *p: os.path.join(ROOT, *p)
fail = []

rows = list(csv.DictReader(open(D("data", "sources", "resolved.csv"))))
unresolved = [r["key"] for r in rows if r["resolved"] != "yes" and r["registry_id_type"] != "URL"]
print(f"sources: {len(rows)} rows; {len(unresolved)} unresolved non-URL")
if unresolved:
    fail.append(f"unresolved sources: {unresolved}")

# A row may carry a retraction notice either as isRetracted or as "Retraction in:<pmid>".
# Rows graded EXCLUDED exist precisely so the notice is on record without being relied on.
cited = [r for r in rows if r["evidence_grade"] != "EXCLUDED"]
retracted_cited = [r["key"] for r in cited
                   if "isRetracted" in (r["notices"] or "") or "Retraction in" in (r["notices"] or "")]
excluded_retracted = [r["key"] for r in rows if r["evidence_grade"] == "EXCLUDED"
                      and "Retraction in" in (r["notices"] or "")]
print(f"retracted sources cited: {len(retracted_cited)}; retraction notices on excluded rows: {len(excluded_retracted)}")
if retracted_cited:
    fail.append(f"retracted sources cited: {retracted_cited}")

expected_abstracts = [r["key"] for r in rows if r["resolved"] == "yes"]
missing = [k for k in expected_abstracts if not os.path.exists(D("data", "sources", "abstracts", f"{k}.txt"))]
print(f"abstracts present: {len(expected_abstracts) - len(missing)}/{len(expected_abstracts)}")
if missing:
    fail.append(f"missing abstract files: {missing}")

for nct in ("NCT05859334", "NCT02824133", "NCT05267106", "NCT05544552", "NCT05614739"):
    if not os.path.exists(D("data", "trials", f"{nct}.json")):
        fail.append(f"missing trial record {nct}")

rep = open(D("reports", "2026-11-11_FGFR3-TACC3_candidate-inhibitors.md")).read()
for anchor in ("Search date: 11 November 2026", "NCBI Gene 10460", "NCBI Gene 6866",
               "Kp,uu", "FIGHT-209", "NCT05859334"):
    if anchor not in rep:
        fail.append(f"report anchor missing: {anchor!r}")
print(f"report: {len(rep)} chars, key anchors present: {6 - sum(1 for f in fail if f.startswith('report'))}/6")

if fail:
    print("\nFAIL:")
    for f in fail:
        print("  -", f)
    sys.exit(1)
print("\nOK: record is self-consistent")
