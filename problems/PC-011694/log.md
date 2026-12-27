# Work log for PC-11694

I used the moment defect to identify a closed group of nearly deterministic observables. For composite dimensions, the small commutator estimate holds for every power of each phase, forcing exact commutation. A largest character sector gives a rounded projector. A stabilizer purification turns recovery into a subgroup-index test. The sweep eliminates a possible global phase contradiction. Circuit locality transfers the resulting agreement, including a joint estimate for separated windows.

Run `python3 verify.py` with Python 3.10 or later. Exact checks cover 514 isotropic three-qubit spaces, 114,776 collar splits, 24 rational mixtures and 174 qudit Weyl subgroups, including 11 noncyclic ones. Both remote CPU runs agreed. These finite checks supplement the proofs and do not simulate the string-net circuit.

[Recorded events](trace/events.jsonl) · [Proof](proof.md) · [References](README.md)
