#!/usr/bin/env python3
"""Pull the primary registry/regulatory records that the report depends on.

Everything is re-fetchable: this script is the audit trail for every trial status,
every label pharmacokinetic number and every molecular weight used in the
unbound-exposure arithmetic.

Usage: python3 scripts/fetch_registry_data.py
Outputs:
  data/trials/<NCT>.json            full ClinicalTrials.gov v2 study record
  data/trials/trials_summary.csv    status/phase/enrollment/why-stopped table
  data/labels/<BRAND>.json          openFDA label, trimmed to cited sections
  data/compounds/pubchem.json       MW/formula/CID for each compound
  data/sources/gene_ids.json        TACC3 vs TAC3 identity check
  data/sources/url_checks.csv       HTTP status for URL-only sources
"""
import csv, json, os, time, urllib.parse, urllib.request

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = lambda *p: os.path.join(ROOT, "data", *p)

NCTS = {
    "NCT05859334": "erdafitinib phase 2, recurrent IDH-WT FGFR-TACC glioma (dedicated F3T3 trial)",
    "NCT02824133": "TARGET: fexagratinib (AZD4547) phase I/II, FGFR-TACC glioma",
    "NCT05267106": "FIGHT-209: pemigatinib phase 2, FGFR-altered glioma (stopped for futility)",
    "NCT05544552": "SURF301: dabogratinib (TYRA-300)",
    "NCT05614739": "FORAGER-1: vepugratinib (LY3866288/LOXO-435)",
    "NCT04083976": "RAGNAR: erdafitinib tumour-agnostic basket (glioma cohort)",
    "NCT02365597": "BLC2001: erdafitinib urothelial (registration trial)",
    "NCT04424966": "infigratinib phase 0 CNS penetration (terminated: drug unavailable)",
    "NCT01975701": "BGJ398/infigratinib phase 2 recurrent GBM (context)",
    "NCT03210714": "NCI-COG Pediatric MATCH arm B: erdafitinib in FGFR-altered paediatric tumours",
    "NCT02465060": "NCI-MATCH platform (FGFR arms, incl. erdafitinib subprotocol K2)",
}
BRANDS = {"BALVERSA": "erdafitinib", "PEMAZYRE": "pemigatinib", "LYTGOBI": "futibatinib"}
LABEL_SECTIONS = ["clinical_pharmacology", "pharmacokinetics", "dosage_and_administration",
                  "boxed_warning", "indications_and_usage", "adverse_reactions"]
COMPOUNDS = ["erdafitinib", "pemigatinib", "futibatinib", "infigratinib", "AZD4547",
             "Debio 1347", "TYRA-300", "LOXO-435"]


def get(url, timeout=60):
    req = urllib.request.Request(url, headers={"accept": "application/json"})
    with urllib.request.urlopen(req, timeout=timeout) as fh:
        return json.load(fh)


def trials():
    os.makedirs(D("trials"), exist_ok=True)
    rows = []
    for nct, why in NCTS.items():
        try:
            d = get(f"https://clinicaltrials.gov/api/v2/studies/{nct}")
        except Exception as e:
            rows.append({"nct": nct, "why": why, "fetch_error": str(e)})
            continue
        with open(D("trials", f"{nct}.json"), "w", encoding="utf-8") as fh:
            json.dump(d, fh, indent=1)
        p = d.get("protocolSection", {})
        idm, st = p.get("identificationModule", {}), p.get("statusModule", {})
        de, cm = p.get("designModule", {}), p.get("conditionsModule", {})
        am = p.get("armsInterventionsModule", {})
        rows.append({
            "nct": nct, "why": why,
            "title": idm.get("briefTitle", ""),
            "status": st.get("overallStatus", ""),
            "why_stopped": (st.get("whyStopped") or "").replace("\n", " "),
            "phases": ";".join(de.get("phases", []) or []),
            "enrollment": (de.get("enrollmentInfo") or {}).get("count", ""),
            "enrollment_type": (de.get("enrollmentInfo") or {}).get("type", ""),
            "start": (st.get("startDateStruct") or {}).get("date", ""),
            "primary_completion": (st.get("primaryCompletionDateStruct") or {}).get("date", ""),
            "conditions": ";".join(cm.get("conditions", []) or []),
            "interventions": ";".join(i.get("name", "") for i in am.get("interventions", []) or []),
            "has_results": "yes" if d.get("resultsSection") else "no",
        })
        time.sleep(0.3)
    with open(D("trials", "trials_summary.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)
    print(f"trials: {len(rows)} records -> data/trials/")


def labels():
    os.makedirs(D("labels"), exist_ok=True)
    for brand, generic in BRANDS.items():
        q = urllib.parse.quote(f'openfda.brand_name:"{brand}"')
        try:
            d = get(f"https://api.fda.gov/drug/label.json?search={q}&limit=1")
            rec = d["results"][0]
        except Exception as e:
            print(f"  !! label {brand}: {e}"); continue
        keep = {k: rec.get(k) for k in LABEL_SECTIONS if k in rec}
        keep["_source"] = {"query": f"https://api.fda.gov/drug/label.json?search={q}&limit=1",
                           "brand": brand, "generic": generic,
                           "effective_time": rec.get("effective_time")}
        with open(D("labels", f"{brand}.json"), "w", encoding="utf-8") as fh:
            json.dump(keep, fh, indent=1)
    print("labels -> data/labels/")


def compounds():
    os.makedirs(D("compounds"), exist_ok=True)
    out = {}
    for name in COMPOUNDS:
        q = urllib.parse.quote(name)
        try:
            d = get(f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{q}/property/MolecularWeight,MolecularFormula,CanonicalSMILES/JSON")
            pr = d["PropertyTable"]["Properties"][0]
            out[name] = {"cid": pr.get("CID"), "mw": pr.get("MolecularWeight"),
                         "formula": pr.get("MolecularFormula")}
        except Exception as e:
            out[name] = {"error": str(e)}
        time.sleep(0.2)
    with open(D("compounds", "pubchem.json"), "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=1)
    print(f"compounds: {len(out)} -> data/compounds/pubchem.json")


def genes():
    """Nomenclature control: TACC3 (4p16.3) vs TAC3 (12q13.3) are different genes."""
    out = {}
    for sym in ("TACC3", "TAC3"):
        try:
            e = get(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=gene&term={sym}[sym]+AND+human[orgn]&retmode=json")
            gid = e["esearchresult"]["idlist"][0]
            s = get(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=gene&id={gid}&retmode=json")
            v = s["result"][gid]
            out[sym] = {"gene_id": gid, "name": v.get("name"), "description": v.get("description"),
                        "chromosome": v.get("chromosome"), "maplocation": v.get("maplocation"),
                        "aliases": v.get("otheraliases")}
        except Exception as e:
            out[sym] = {"error": str(e)}
        time.sleep(0.2)
    with open(D("sources", "gene_ids.json"), "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=1)
    print("genes -> data/sources/gene_ids.json")


def url_checks():
    rows = list(csv.DictReader(open(D("sources", "sources.csv"))))
    out = []
    for r in rows:
        if r["id_type"] != "URL":
            continue
        status, note = "", ""
        try:
            req = urllib.request.Request(r["id"], headers={"user-agent": "Mozilla/5.0 (research record)"})
            with urllib.request.urlopen(req, timeout=30) as fh:
                status = fh.status
        except urllib.error.HTTPError as e:
            status = e.code
            note = "publisher blocks scripted access; record still resolvable interactively" if e.code in (403, 406) else ""
        except Exception as e:
            note = f"error: {e}"
        out.append({"key": r["key"], "url": r["id"], "http_status": status, "note": note})
        time.sleep(0.2)
    with open(D("sources", "url_checks.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["key", "url", "http_status", "note"])
        w.writeheader(); w.writerows(out)
    print(f"url checks: {len(out)} -> data/sources/url_checks.csv")


if __name__ == "__main__":
    trials(); labels(); compounds(); genes(); url_checks()
