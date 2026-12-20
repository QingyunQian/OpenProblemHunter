# Record for PC-3294

20 December 2026 UTC. We checked the reference literature on Ehrenfest+R, Maxwell–electronic structure coupling and helium data. An initial attempt to obtain an external quantum chemistry package was abandoned due to transfer speed. The implementation here uses only general numerical libraries, with the two-electron basis and integrals implemented directly.

The [start marker](trace/start.txt) is at 11:57:09. [Electronic calculation](atom.txt) at 11:57:50–11:57:51 tested expansion orders two through six with length and velocity matrix elements. [Propagation](check_output.txt) at 12:01:13–12:01:16 tested both bands, free and returning fields, energy conservation, timestep and coupling strength. [The 16-member ensemble](ensemble.txt) ran at 12:02:14. The atomic outputs, radiation outputs, phase diagnostic, CSV and plot reproduced in a separate directory. Inputs are stated in [the paper](proof.md).

[Partial trace](trace/development.jsonl) includes selected command events, code and outputs, with host and working-directory identifiers masked. The separate figure development and exploratory package checks are omitted. Codex, paper searches, GitHub CLI and a remote CPU were used. The supplied scripts are authoritative.
