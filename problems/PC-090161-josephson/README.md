# PC-90161 • Finite-temperature Josephson nonlinearity

**Partial result** by Qingyun Qian, The Hong Kong University of Science and Technology (Guangzhou).

For the sharp constant in [PC-90161](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90161), I obtain
$0.0206399051 < A_* \le 0.08543$.
The [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/1897) gave $0.02063885 < A_* \le 0.0857$. The endpoints still differ.

See the [derivation and sources](proof.md), [rational table](weights.txt), [research record](log.md) and [search files](trace). The upper certificate uses a weighted analytic interpolation bound. The lower certificate uses a single 34-orbital Hamiltonian.

## Reproduce

From this folder run the following two standalone certificates with Python 3.12.3, standard library only.

~~~sh
python3 -B upper.py
python3 -B lower.py
~~~

Compare with [upper.txt](upper.txt) and [lower.txt](lower.txt). The upper program checks the scalar signs and exact table conditions in the proof. The lower program encloses the finite-temperature moment ratio with integer arithmetic. Neither checker calls an optimizer.

For a second continuous comparison check and a separate spectral diagnostic, install python-flint 0.9.0 and mpmath 1.3.0 and run

~~~sh
python3 -B cross.py
python3 -B spectrum.py
~~~

Outputs are in [cross.txt](cross.txt) and [spectrum.txt](spectrum.txt). These are author-supplied checks. The official problem uses expert review.

The proof credits Akhmerov and the proposal by Xinglang Zhang and Zhiqing Cui. OpenAI Codex assisted in search, proof development, programming and writing. The search began at the numerical example in that proposal. The original text and data here are licensed under CC BY 4.0 and original code under Apache-2.0. External work remains under its own terms.
