# PC-2265 · Verification history

* [Start](trace/start.txt). Investigated exact local fusion obstructions for a fundamental Wilson loop with a hard link cutoff. The energy range requires a separate construction because a fully saturated spin network only gives a special energy.
* [Recorded commands](trace/development.jsonl). The first exact run checked the local zero and lower-channel controls and both seeds for the transition columns. An assertion on the second fully frozen example failed. The example had three half-integer wall spins crossing a vertical-flux test and thus negative parity in that direction. We corrected the expected parity to account for the number of wall columns and added an eight-column positive-parity example at the same cutoff. The two-wall proof uses separately adjustable transition columns.
* [Successful run](check_output.txt). The deposited [script](verify.py) includes the corrected sector check. The displayed Clebsch–Gordan control amplitudes use the stated singlet convention, with overall link factors dropped. They test nonvanishing only.
* [Proof](proof.md). The energy-shell argument uses ordered eigenvalue comparison twice and only a surface loss of states. The calculation of Haar preparation fluctuations is separate from the sharp worst-case comparison.

The command trace is partial, including an earlier version of the test. The path and machine alias are generalized. Times in the captured output are from the remote CPU. There is no full native chat export.
