#!/usr/bin/env python3
"""Render data/raw/tool-calls.jsonl into a human-readable audit trail of the research session."""
import json, os, textwrap

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC = os.path.join(ROOT, "data", "raw", "tool-calls.jsonl")
OUT = os.path.join(ROOT, "notes", "search_log.md")

def brief(args, n=240):
    a = args or {}
    for k in ("queries", "query", "url", "urls", "command", "path", "id"):
        if k in a:
            v = a[k]
            s = json.dumps(v, ensure_ascii=False) if not isinstance(v, str) else v
            s = " ".join(s.split())
            return f"{k}={s[:n]}{'…' if len(s) > n else ''}"
    s = " ".join(json.dumps(a, ensure_ascii=False).split())
    return s[:n]

rows = [json.loads(l) for l in open(SRC) if l.strip()]
lines = [
    "# Search and retrieval log",
    "",
    "Auto-generated from `data/raw/tool-calls.jsonl` by `scripts/make_search_log.py`.",
    "Each line is one tool invocation with a truncated argument summary and the size of the",
    "returned payload. Full arguments and full results are in the JSONL. This log covers the",
    "research phase only; it was exported before the packaging phase began.",
    "",
    f"Total tool calls: **{len(rows)}**",
    "",
    "| # | time (UTC) | tool | arguments (truncated) | payload | error |",
    "|---:|---|---|---|---:|:--:|",
]
for r in rows:
    ts = (r.get("timestamp") or "")
    ts = ts[:19].replace("T", " ") if ts else ""
    n = len(r.get("result") or "")
    err = "Y" if r.get("is_error") else ""
    arg = brief(r.get("arguments")).replace("|", "\\|")
    lines.append(f"| {r.get('seq')} | {ts} | `{r.get('tool')}` | {arg} | {n} chars | {err} |")
lines += [
    "",
    "## Notes on source access",
    "",
    "- Publisher sites (AACR, ASCO, Oxford Academic, NEJM, Nature) block scripted fetches (HTTP 403/406).",
    "  Where that happened, content was taken from search-provider extracted text, Semantic Scholar",
    "  metadata, or Europe PMC full text, and is labelled accordingly in the report.",
    "- Europe PMC full text (REST `fullTextXML`) was the reliable route for open-access primary papers;",
    "  `pmc.ncbi.nlm.nih.gov` HTML is JavaScript-rendered and did not fetch.",
    "- Conference abstracts (ASCO/SNO/AACR) are not indexed in Europe PMC; they were verified by DOI",
    "  through the Semantic Scholar API and are marked `verified via Semantic Scholar` in",
    "  `data/sources/resolved.csv`.",
]
open(OUT, "w", encoding="utf-8").write("\n".join(lines) + "\n")
print(f"{len(rows)} calls -> {OUT}")
