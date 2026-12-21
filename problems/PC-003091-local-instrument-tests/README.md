# PC-3091 · Exact dual tests for prescribed instruments with restricted Fewster-Verch readout

For fixed normal scattering data we give a readout criterion using known POVM duality. The new result is a quantitative obstruction for two massive Klein–Gordon fields with a specified compact bilinear coupling in 1+1 dimensions. A local readout receives a signal from one coupling region. For an independent mixture of two coherent preparations every such readout annihilates a particular unitary input on each branch, although the prescribed branches do not. The total channel and both effects are simultaneously realizable. Over this family the best branch map error can approach 1/2, the sharp coin upper bound.

See the comparison with decision theory and the two-site obstruction in [the proof](proof.md). Run python3 -B bounds.py for the rational inequalities. The field result is analytic.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

For any fixed normal scattering data we give necessary and sufficient inequalities for the entire instrument. Binary outcomes require only trace-norm tests on the local probe predual. A sharp record in the minimal dilation is accessible exactly when the local supports of its outcome subspaces are orthogonal.

The tests remove the readout search even for infinite local von Neumann algebras. Selecting which compact coupling can supply the required total channel and local information is a separate inverse problem.

[Proof](proof.md) · [Research log](log.md) · [Selected tool records](trace/events.jsonl)

## Verification

Read the proof for the general result. A finite example checks an invisible sharp record with the same total channel and the same effects as a realizable instrument. Use Python 3.10 or later with assertions enabled.

~~~sh
python3 -B verify.py > actual.txt
diff -u check_output.txt actual.txt
~~~

## Sources

- [PC-3091](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3091)
- [Fewster and Verch, measurement in curved spacetimes](https://arxiv.org/abs/1810.06512)
- [Causality and realizability of local operations](https://arxiv.org/abs/2607.12976)
- [Measurement and preparation protocols](https://arxiv.org/abs/2508.21426)

Original text and data under CC BY 4.0. Original code under Apache-2.0.
