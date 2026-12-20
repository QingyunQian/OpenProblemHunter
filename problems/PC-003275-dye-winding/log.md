# PC-3275 · Work record

[Setup](trace/start.txt) and [CPU output](check_output.txt). We use the after-drive circulation diagnostic. The pump is scalar real gain. The field receives no coherent seed phase from the drive. The rotating step is removed before testing for a stable winding.

The program tests the two senses of rotation, a nonrotating control, a uniform-reservoir control, a static potential able to couple the two directions, three initial seeds, finite gain response, two angular truncations and two integration tolerances. The root count uses actual mode amplitudes. The sampled dominance margin is separate from the analytic stability proof. We do not infer a spontaneous noise escape rate from these deterministic runs.

[Proof](proof.md). A resonant selection argument gives a preparation protocol. The post-drive wave is treated by an independent stability argument, including a weak static obstacle.

[Partial execution trace](trace/development.jsonl) records selected commands and outputs with timestamps. Host alias and path are generalized. A full native session export is unavailable.
