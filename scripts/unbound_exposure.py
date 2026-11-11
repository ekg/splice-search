#!/usr/bin/env python3
"""Derive unbound plasma concentrations from label total exposure x protein binding.

This is the arithmetic behind the "unbound Cmax / unbound trough" column in the
report. It is deliberately naive and its assumptions are listed below, because the
whole point is that these numbers are order-of-magnitude anchors, not measurements.

Inputs (verbatim from US prescribing information, cached in data/labels/*.json):
  erdafitinib 8 mg QD : Cmax 1399 ng/mL, Cmin 936 ng/mL, fu = 1 - 0.997
  pemigatinib 13.5 mg : Cmax 236 nM, AUC 2620 nM*h, fu = 1 - 0.906
  futibatinib 20 mg   : Cmax 144 ng/mL, AUC 790 ng*h/mL, fu = 1 - 0.95

Assumptions (all of which can make the true unbound concentration LOWER than computed):
  1. protein binding is concentration-independent (true for pemigatinib in vitro;
     not established for erdafitinib, which binds alpha-1-acid glycoprotein and is
     therefore sensitive to inflammation and tumour burden);
  2. no active uptake or efflux at the target tissue;
  3. no displacement by co-administered drugs;
  4. plasma unbound concentration is a valid surrogate for tumour interstitial
     unbound concentration (it is not, in brain).

Usage: python3 scripts/unbound_exposure.py
Output: data/derived/unbound_exposure.csv
"""
import csv, json, os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "data", "derived", "unbound_exposure.csv")
MW = {k: float(v["mw"]) for k, v in json.load(open(os.path.join(ROOT, "data", "compounds", "pubchem.json"))).items()
      if v.get("mw")}

# compound, dose, fu, Cmax (ng/mL), Cmin/Ctrough (ng/mL or None), AUC (ng*h/mL or None), MW, note
ROWS = [
    ("erdafitinib", "8 mg QD", 1 - 0.997, 1399, 936, 29268, MW["erdafitinib"],
     "fu from 99.7% binding (BALVERSA 12.3), mainly AAG -> free fraction may fall with inflammation"),
    ("pemigatinib", "13.5 mg QD", 1 - 0.906, 236, None, None, MW["pemigatinib"],
     "label gives molar units: Cmax 236 nM, AUC 2620 nM*h; converted to mass with PubChem MW for consistency"),
    ("futibatinib", "20 mg QD", 1 - 0.95, 144, None, 790, MW["futibatinib"],
     "t1/2 2.9 h so trough is far below Cmax; covalent binding decouples PD duration from PK"),
]

out = []
for name, dose, fu, cmax_ngml, cmin_ngml, auc_nghml, mw, note in ROWS:
    if name == "pemigatinib":
        # keep label-native molar values, avoid a needless round-trip through MW
        cmax_nM, auc_nMh = 236.0, 2620.0
    else:
        cmax_nM = cmax_ngml / mw * 1000.0
        auc_nMh = (auc_nghml / mw * 1000.0) if auc_nghml else None
    cmin_nM = (cmin_ngml / mw * 1000.0) if cmin_ngml else None
    out.append({
        "compound": name, "dose": dose, "fu": round(fu, 4),
        "cmax_total_nM": round(cmax_nM, 1),
        "cmin_total_nM": round(cmin_nM, 1) if cmin_nM else "",
        "auc_total_nM_h": round(auc_nMh, 1) if auc_nMh else "",
        "cmax_unbound_nM": round(cmax_nM * fu, 2),
        "cmin_unbound_nM": round(cmin_nM * fu, 2) if cmin_nM else "",
        "auc_unbound_nM_h": round(auc_nMh * fu, 1) if auc_nMh else "",
        "mean_unbound_nM": round(auc_nMh * fu / 24.0, 2) if auc_nMh else "",
        "mw": mw,
        "assumptions": "linear binding; no transporter effects at tissue; plasma unbound != brain unbound",
        "note": note,
    })

os.makedirs(os.path.dirname(OUT), exist_ok=True)
with open(OUT, "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0].keys()))
    w.writeheader(); w.writerows(out)

print(f"{'compound':14}{'fu':>8}{'Cmax_u nM':>11}{'Cmin_u nM':>11}{'mean_u nM':>11}")
for r in out:
    print(f"{r['compound']:14}{r['fu']:>8}{r['cmax_unbound_nM']:>11}{r['cmin_unbound_nM']:>11}{r['mean_unbound_nM']:>11}")
print(f"\n-> {OUT}")

# Sanity check against the report's stated anchors.
anchors = {"erdafitinib": (9.4, 6.3), "pemigatinib": (22.2, None), "futibatinib": (17.2, None)}
for r in out:
    a = anchors[r["compound"]]
    ok = abs(r["cmax_unbound_nM"] - a[0]) < 0.6 and (a[1] is None or abs(r["cmin_unbound_nM"] - a[1]) < 0.6)
    print(f"anchor check {r['compound']}: {'PASS' if ok else 'MISMATCH'} "
          f"(report ~{a[0]} nM Cmax{' / %.1f nM Cmin' % a[1] if a[1] else ''})")
