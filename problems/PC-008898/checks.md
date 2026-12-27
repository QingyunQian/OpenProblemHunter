# Independent checks and limitations

Run `python3 verify.py`. Remote CPU checks gave log2(23/8) = 1.523561956, strictly below the twisted 2.392317423 and assisted 1.632074330 bounds at the example. There were 800 nonzero finite compression tests on 12 complex vectors with noncommuting projectors, plus checks of the refined Hölder factor and the geometric variance. These checks use finite-support matrix elements. They do not prove the infinite-dimensional input lemma. Independently, (S180) fixes the purifier, (S196) allows general positive trace-class inputs, and the dyadic estimates are summed before taking any code-size limit.

The remaining noisy interval is open here. The second-order statement is a converse only. The unbounded-energy result uses the analytic trace-class comparison, and no input or output typical subspace for the transmitted state.
