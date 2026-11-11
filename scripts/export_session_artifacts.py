#!/usr/bin/env python3
"""Export the report text and the tool-call evidence log from a pi session jsonl.

Usage: python3 scripts/export_session_artifacts.py [session.jsonl]
Default session: the pi session for this repo (auto-detected by cwd slug).
Writes:
  reports/2026-11-11_FGFR3-TACC3_candidate-inhibitors.md  (verbatim assistant text)
  data/raw/tool-calls.jsonl                               (every tool call + result)
  data/raw/session-provenance.json                        (ids, hashes, model)
"""
import json, glob, hashlib, os, sys

CWD = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SLUG = "--" + CWD.strip("/").replace("/", "-") + "--"
SESS_DIR = os.path.expanduser(f"~/.pi/agent/sessions/{SLUG}")
REPORT = os.path.join(CWD, "reports", "2026-11-11_FGFR3-TACC3_candidate-inhibitors.md")
RAW = os.path.join(CWD, "data", "raw")

src = sys.argv[1] if len(sys.argv) > 1 else sorted(glob.glob(f"{SESS_DIR}/*.jsonl"))[-1]
rows = [json.loads(l) for l in open(src) if l.strip()]

# 1. report: the longest assistant text block (the final deliverable)
best = (0, None)
for i, r in enumerate(rows):
    if r.get("type") != "message" or r["message"].get("role") != "assistant":
        continue
    for p in r["message"].get("content", []):
        if p.get("type") == "text" and len(p.get("text", "")) > best[0]:
            best = (len(p["text"]), (i, p["text"]))
length, (idx, text) = best
os.makedirs(os.path.dirname(REPORT), exist_ok=True)
with open(REPORT, "w", encoding="utf-8") as fh:
    fh.write(text if text.endswith("\n") else text + "\n")

# 2. tool call log (call args joined to result text)
calls, results = {}, {}
for r in rows:
    if r.get("type") != "message":
        continue
    m = r["message"]
    for p in m.get("content", []) or []:
        if p.get("type") == "toolCall":
            calls[p["id"]] = (r.get("timestamp"), p.get("name"), p.get("arguments"))
    if m.get("role") == "toolResult":
        body = "\n".join(c.get("text", "") for c in m.get("content", []) if isinstance(c, dict))
        results[m.get("toolCallId")] = (m.get("toolName"), body, m.get("isError"))

os.makedirs(RAW, exist_ok=True)
n = 0
with open(os.path.join(RAW, "tool-calls.jsonl"), "w", encoding="utf-8") as fh:
    for cid, (ts, name, args) in calls.items():
        rname, body, err = results.get(cid, (None, None, None))
        fh.write(json.dumps({
            "timestamp": ts, "seq": n, "tool": name, "arguments": args,
            "result_tool": rname, "is_error": err, "result": body,
        }, ensure_ascii=False) + "\n")
        n += 1

# 3. provenance
sha = hashlib.sha256(open(src, "rb").read()).hexdigest()
with open(os.path.join(RAW, "session-provenance.json"), "w", encoding="utf-8") as fh:
    json.dump({
        "session_file": src,
        "session_id": rows[0].get("id"),
        "cwd": rows[0].get("cwd"),
        "session_started": rows[0].get("timestamp"),
        "session_sha256": sha,
        "records": len(rows),
        "model_changes": [{"ts": r.get("timestamp"), "provider": r.get("provider"),
                           "model": r.get("modelId")}
                          for r in rows if r.get("type") == "model_change"],
        "report_message_index": idx,
        "report_chars": length,
        "tool_calls_exported": n,
        "exported_at_utc": "2026-11-11",
    }, fh, indent=2)

print(f"report  -> {REPORT} ({length} chars, session record {idx})")
print(f"log     -> {RAW}/tool-calls.jsonl ({n} calls)")
print(f"session -> {src} sha256={sha[:16]}…")
