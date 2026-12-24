## Research record for PC-90312

The preliminary 62-dimensional estimate was invalid because the compression has a quadratic term. I discarded it. The revised proof keeps that term in G, compares the spectral projections before and after tangent replacement, and uses d minus r exterior rows. The earlier exploration in the activity record includes a failed rank-three diagnostic and a superseded estimate. Neither is used in the theorem. The final rational certificate is cutoffs.py. The separate finite-difference tests include a negative control that omits G.

The scoped [activity record](trace/activity.jsonl) contains UTC records of the comparison with earlier work, the development of the argument, computational checks and manuscript preparation. Times refer to recording on the research server. It is an excerpt from a multi-problem project. Private material and unrelated tasks are omitted. No claim of formal verification or independent expert review is made.

OpenAI Codex (GPT-6) assisted with literature and prior-result checks, mathematical development, code and writing. The certificate uses standard-library rational arithmetic. For the separate numerical tests run `python3 -B submission/matrixcheck.py` with NumPy. Tests used Python 3.12 on CPU.
