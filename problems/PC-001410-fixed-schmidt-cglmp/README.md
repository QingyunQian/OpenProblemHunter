# PC-1410 · The fixed-spectrum CGLMP maximum

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [QingyunQian](https://github.com/QingyunQian)

[Full proof](proof.md) · [Research log](log.md) · [Selected timed events](trace/README.md)

Equations (1) and (2) give a finite algebraic answer for any prescribed pure two-qudit input and a monotone series with uniform error bounds. The matrices can be extremely large. A separate dimension-uniform estimate proves that the maximum excess over two has the order of the Schmidt mass outside the largest component. It uses an ordered pair construction and a classical slack identity valid for arbitrary measurement bases.

## Reproduction

Run with Python 3.12 and assertions enabled. The checker uses only the standard library.

~~~sh
python3 -IB check.py
~~~

The supplement checks deterministic conventions, the slack identity using rational Householder bases, a scalar stationary reduction and the window estimates. It does not construct the large general matrices. Compare with [the recorded output](check_output.txt).

Text and data CC BY 4.0. Code Apache-2.0. AI-assisted research with OpenAI Codex.
