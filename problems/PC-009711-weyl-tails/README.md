# PC-9711 · Exactly when the planar Weyl coefficient holds

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [QingyunQian](https://github.com/QingyunQian)

[Full proof](proof.md) · [Research log](log.md) · [Selected timed events](trace/README.md)

For every nonpositive integrable potential on the plane, the limit in the problem is equivalent to a uniform dyadic determinant test involving only logarithmic integrals of the high and distant tails. This resolves the unrestricted nonpositive option. No angular regularity, form closedness or symmetry assumption is needed.

The proof also gives a sharp sequence criterion and the exact excess coefficient for a family of concentrated, nonradial potentials outside local $L\log L$. The general test involves unbounded orders of integration. No characterization for sign-changing potentials is claimed.

## Reproduction

Run with Python 3.12 and assertions enabled. The checker uses only the standard library.

~~~sh
python3 -IB check.py
~~~

The supplement checks determinant normalizations by ordered atomic integration and tests noncommuting trace derivatives by exact rational arithmetic. The infinite-dimensional result is proved analytically. Compare with [the recorded output](check_output.txt).

Text and data CC BY 4.0. Code Apache-2.0. AI-assisted research with OpenAI Codex.
