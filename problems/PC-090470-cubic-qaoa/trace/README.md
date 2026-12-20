# Development record for PC-90470

[development.jsonl](development.jsonl) contains 85 command records and 29 file edits selected from the two Codex development turns on 19 December 2026. The export preserves commands, captured outputs where available, durations where available and patch text. The timestamps on each record are the start and end of its **enclosing turn**. The export interface does not supply individual command wall times. Commands can overlap, so the order in which output becomes available can differ from launch order.

The first turn covers the spin-history expansion, numerical angles, short cycles and the restricted graph families. The second covers the global interpolation check, cone enumeration, the search for charges and the final certificate. Failed attempts and provisional constants occur in the file. Use the released sources in the parent directory for the final proof. The [written discovery notes](../RESEARCH.md) describe why the argument changed.

This is a scoped export. Personal paths, machine identifiers, load information, transfer metadata and unrelated work are omitted or masked. Some commands that mixed projects or exposed infrastructure details have been left out. It does not include a full chat transcript. Commands in the export use historical filenames and redaction placeholders. Use [verify.sh](../verify.sh) for reproduction.

Original timestamps also occur in [the restricted cases](../verify.log), [first global runs](../global.log), [final tree run](../tree-cert.log), [charge check](../allcert.log), [independent enumeration](../coverage.log), [instrumented build](../cleancheck.log) and [graph sanitizer run](../graph-ubsan.log). [The December 20 check](../check_output.txt) is a separate later run.
