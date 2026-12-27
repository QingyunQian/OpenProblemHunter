# Work log for PC-8898

The prior quadratic comparison permits test operators outside the Stinespring image. The key issue with a spectral partition was summing infinitely many receiver and environment slices. Reversing the cross term according to the order of the indices supplies geometric decay. Retaining the discarded mass in Cauchy–Schwarz gives a normal approximation with the bath variance.

Run `python3 verify.py`. Remote CPU checks gave log2(23/8) = 1.523561956, strictly below the twisted 2.392317423 and assisted 1.632074330 bounds at the example. There were 800 nonzero finite compression tests on 12 complex vectors with noncommuting projectors, plus checks of the refined Hölder factor and the geometric variance. These checks use finite-support matrix elements. They do not prove the infinite-dimensional input lemma. Independently, (S180) fixes the purifier, (S196) allows general positive trace-class inputs, and the dyadic estimates are summed before taking any code-size limit.

[Recorded events](trace/events.jsonl) · [Proof](proof.md) · [References](README.md)
