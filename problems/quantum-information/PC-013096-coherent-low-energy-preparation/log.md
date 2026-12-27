# Work log for PC-13096

I filtered a maximally mixed input by powers of a shifted Hamiltonian. Counting path pairs gives access to the unsigned purification probabilities. A single signed flag controls cancellation without a pointwise lower bound on nonzero amplitudes.

Run `python3 verify.py`. Tests cover 16 diagonal sign gauges, path sums, prefix ratios and a frustrated cycle. The counting lemma and the error analysis provide the asymptotic guarantee. The finite tests do not emulate a search oracle.

[Recorded events](trace/events.jsonl) · [Proof](proof.md) · [References](README.md)
