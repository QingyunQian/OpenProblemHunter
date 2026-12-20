# Work record for PC-90485

See [start](trace/start.txt), [selected command events](trace/development.jsonl) and [successful run](check_output.txt) for UTC anchors and raw output. The command excerpt is partial. Host aliases and working directories were redacted. It contains intermediate code and an interrupted run.

1. Checked the occupied-face restriction, the symmetry reduction and the qutrit benchmarks from #3616. The proposal requires a matching converse. A net of pure-state costs alone does not give that.
2. Replaced rounding of probabilities by independently rounded complex amplitudes. For a Weyl basis the covariance term is exactly white. Grading the mesh quadratically at zero, and pricing coordinate deletion at an active column, controls negative dual coefficients. An extra projection penalty extends each certificate outside the face.
3. Used row-normalized finite nets to select an exact optimal decomposition in a prescribed order. Separately derived the two-label result by averaging powers of cosines and the qutrit triangle by the determinant and purity.
4. An early shell trial used floating weights after quoting stripped the string delimiters. The saved verifier passes fraction strings from a file and checks the barycenter exactly. A general ball eigensolver stalled on diagonal degeneracies. Stopped the run, read diagonal entries directly for clock labels, put a precision guard on the general branch and reran. The last examples cover a tiny probability and a degenerate spectrum.

The small grid intervals can be wide. The qutrit triangle values are obtained analytically. They are not extrapolations of the LP outputs.
