# PC-9711 · Logarithmic integral criterion and singular-spike excess for the planar Weyl coefficient (Partial Result)

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [QingyunQian](https://github.com/QingyunQian)

[Full proof](proof.md) · [Research log](log.md) · [Selected timed events](trace/README.md)

For every nonpositive integrable potential $V = -W \le 0$ ($`W \in L^1(\mathbb{R}^2)`$) on the plane, this **partial result** proves that the Weyl coefficient holds if and only if a uniform dyadic determinant test $`n\,d_n(\nu_R)^{1/(2n)} \to 0`$ vanishes on the high and distant tails $`\nu_R = \mathbf{1}_{\{|x|>R\}\cup\{W>R\}} W\,dx`$ (without angular regularity, form closedness, or symmetry assumptions). Equivalently, since $`d_n(\nu_R) = e_n(\lambda_1(C_R)^2, \lambda_2(C_R)^2, \dots)`$ are the elementary symmetric functions of the squared eigenvalues of the tail Birman–Schwinger operator $`C_R`$, the determinant criterion reformulates the Birman–Solomyak weak-$`\ell^1`$ condition $`\lim_{R\to\infty}\sup_j j\lambda_j(C_R) = 0`$ in terms of explicit multiple logarithmic integrals of $W$, rather than yielding an elementary single-variable function-space criterion on $W$ (which remains open in full generality, in contrast to Theorem 1.1 of [Laptev–Solomyak, `arXiv:1201.3074`](https://arxiv.org/abs/1201.3074) under mixed angular $`L_1(\mathbb{R}_+, L_p(\mathbb{S}^1))`$ regularity).

The proof also gives a sharp closed-form sequence criterion ($`j a_j \to 0`$) and the exact excess coefficient $`c + L/(2\pi)`$ for a concrete family of concentrated nonradial potentials outside local $L\log L$ and outside every mixed-norm space $`L_1(\mathbb{R}_+, L_p(\mathbb{S}^1))`$ ($`p > 1`$). No characterization for sign-changing potentials is claimed.

## Reproduction

Run with Python 3.12 and assertions enabled. The checker uses only the standard library.

~~~sh
python3 -IB check.py
~~~

The supplement checks determinant normalizations by ordered atomic integration and tests noncommuting trace derivatives by exact rational arithmetic. The infinite-dimensional result is proved analytically. Compare with [the recorded output](check_output.txt).

Text and data CC BY 4.0. Code Apache-2.0. AI-assisted research with OpenAI Codex.
