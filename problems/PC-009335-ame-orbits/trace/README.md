# Research provenance

[events.jsonl](events.jsonl) is a partial redacted export of timestamped Codex events for PC-9335. It includes literature searches, progress reports, the proof in stages, the search program and its initial results, the independent check-writing event and the selected witness output. Infrastructure, unrelated tasks, identifiers and private information are omitted. Some calls use session helpers. Earlier drafts are superseded by the [proof](../proof.md), in particular the zero-sum case was completed after the nonzero-sum argument.

[discovery.py](discovery.py) is the two-target search with seed 17. It can be run with CPython 3.12. The search uses four-element-field elimination whereas the [standalone verifier](../check.py) uses binary elimination with fixed input. No random choices are needed for verification. See also the [chronology](../log.md).
