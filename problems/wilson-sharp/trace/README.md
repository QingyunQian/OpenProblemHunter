# Selected execution records

Edited excerpts from the Codex session on 17 December 2026. Private paths and connection details removed. These are selected tool records. A full native export is not included.

The question and earlier numerical certificate were retrieved from [proposal #2133](https://github.com/OpenRSI-Foundation/physics-commons/issues/2133) and its [pinned package](https://github.com/DelicateNorman/pc-open-questions-20261216/tree/69ebd4dd758c175cccdfca1662ab0e73c9f5b938/wilson). Web lookup of [Theorem 1.1](https://arxiv.org/pdf/1102.0713) confirmed the interior result for $1<p<2$ used with $p=3/2$.

~~~text
$ python3 bounds.py
Squared bounds at stage one 1 32/15
$ python3 bounds.py --tolerance 1/2
Area bounds 1 191443/131072
$ python3 -S poly.py
pieces 1440 degree 8 support radius 18
folded squared norm >= 399070546874988938221477688481177716281387/399070546875000000000000000000000000000000
area <= 1.0203726701839951
$ python3 -IS audit.py
norm defect below 1e-7 True
quadrature verifies J < 1.020372670184
~~~

The long exact squared rational printed by the first verifier is included in [the complete check output](../output.txt).

## Refined certificates, UTC

Selected outputs, with the long integer vectors omitted. The earlier upper bound above is retained as a record of the first pass.

~~~text
07:03  python3 search.py 110 5
orbit sizes 15 sum of absolute coefficients 1.0773568195188459
07:06  python3 -IS spectral.py
Hermite dimension 110 nodes 57 minimum squared margin in 1e-22 units 21738050
07:06  python3 search.py 146 6
orbit sizes 20 sum of absolute coefficients 1.0773568247014964
07:08  python3 -IS spectral.py
excluded absolute scale parameters from 141/1000000000000 onward
Hermite dimension 146 nodes 68 minimum squared margin in 1e-26 units 11846
Subsequent independent check with python3 -I ball.py
central lower [1.02037267018399506700025856 +/- 2.47e-28]
complex ball audit passed for 68 nodes
~~~

[Final exact upper and lower outputs](../output.txt).
