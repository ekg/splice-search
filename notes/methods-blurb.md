# Methods blurb: what we actually did

Short, precise, no jargon padding. Written to be pasted into an email or lifted into a methods section.

---

We took every read pair from the April femur tumour and its matched blood — 1.03 billion and 1.28 billion pairs — and pushed each read through a syncmer index of the reference pangenome, without aligning anything. The index answers one question per k-mer: where does this exact word occur? In a normal read the answers walk in order along one reference path. In a junction-bearing read they jump: one arm lands somewhere, the other somewhere else, and no single path contains both. That disagreement is the only thing we treat as an observation — two anchored ends and the bases the read itself supplies between them. No caller, no annotation, no gene list.

We then made two decisions that turned out to matter. First, the junction is identified by its **sequence**, not by its coordinates, so the same join seen from either end collapses to one object. Second, we stopped requiring each arm to be uniquely placed. The first version did require that, and it silently discarded everything in repeat-rich regions — zinc fingers, immunoglobulins — because those words occur many times. Instead we keep up to 32 placements per arm and require the *pair* to resolve to a single coordinate combination. Satellites and mobile elements still drop out, because their placement counts are in the thousands, but an ordinary duplicated region no longer disqualifies itself. That change alone recovered a real, blood-negative chromosome-19 junction supported by 94 read templates that our earlier census had missed entirely.

Specificity comes from four independent things: the junction recurs on at least three distinct molecules; it appears on zero molecules in the matched blood; it is absent from the population panels; and where we have it, an orthogonal RNA assay sees the same sequence. The panel test is worth describing carefully, because it has a boundary condition. A sparse 63-mer index can prove that a sequence *is* present and can never prove it is absent. Probing with the isolated 62–92 base junction word mostly fails for a boring reason — such a short word often contains no stored syncmer at all. Probing with the **whole read** fixes it: ~88 windows per read means most reads carry a seed, and with 3.6 molecules per junction the union is near-certain. Coverage went from 15% of junctions to 83%. All panel results are therefore reported as "found" or "not found", never "absent", and the exhaustive statement we can make is limited to the four haplotypes we searched base-for-base.

On the RNA side the same primitive runs over 15.1 million Iso-Seq molecules, junctions are frozen as sequences, and those sequences are then counted in eight unfiltered short-read libraries by exact match within a single Q20 mate, one vote per fragment, divided by usable pairs. That count is deliberately dumb — nothing is filtered before counting — which is why our per-million figures aren't directly comparable to a caller's without reconciling denominators.

What none of it does: convert molecules into cells, or show protein.

---

## Numbers referenced above, for checking

| Claim | Value | Where it comes from |
|---|---|---|
| Tumour / blood pairs scanned | 1,025,285,993 / 1,276,345,458 | full re-scan of both libraries, chunked, zero failed chunks |
| Arm placements retained | up to 32 per axis | atlas build and scan cap; hyper nodes above the cap carry counts only |
| chr19 junction support | 51 split + 77 mate-pair = 94 distinct templates | targeted re-test at the read-derived cut; 0 in matched blood |
| Recurrence threshold | ≥3 distinct templates | per-role template union |
| Junction words, tumour-only | 23,332 promotable | 6.03M distinct words; 1.04M recurrent; 46,480 blood-free |
| Panel coverage, word-level → read-level | 14.5% → 82.6% of words seeded | `panel-presence` vs `panel-reads` over the 466-haplotype index |
| RNA molecules | 15,112,246 | full Iso-Seq library, 16.6 Gb |
| Short-read libraries | 8 | 809,746,951 original pairs, 803,509,590 usable |
