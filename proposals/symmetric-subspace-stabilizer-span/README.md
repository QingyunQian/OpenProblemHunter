# Minimum stabilizer span of the symmetric subspace

[Physics Commons proposal #2000](https://github.com/OpenRSI-Foundation/physics-commons/issues/2000) asks for one number, $\gamma_{\rm sym}=\lim_{n\to\infty}(\log_2 r_n)/n$. Here $r_n$ counts stabilizer states whose complex span contains the entire symmetric subspace. Submultiplicativity gives the limit.

## Status of the estimates

Without relying on the tensor-spectrum or rectangular tightness inputs, we use $0\le\gamma_{\rm sym}\le1/2$. The lower bound $r_n=\Omega(n^2/\log n)$ alone gives no strictly positive exponent. The upper bound follows from the generic rank estimate of Lovitz and Steffan.

Liu and Zhou's Theorem 1 assumes their Theorem A. Their Proposition A.1 uses Theorem B for the symbolic bound and Theorem C for the numerical evaluation. The program evaluates the associated scalar expressions only. An upper bound on the square matrix multiplication exponent cannot serve as the lower bound needed in that argument. Public manuscript links are included for readers to inspect the hypotheses. No conditional constant enters the question.

## Numerical controls

Run with Python 3 and NumPy, with assertions enabled.

~~~sh
python3 verify.py
python3 verify.py --check-span candidate.json
~~~

[Program](verify.py) · [Example output](verification_output.txt) · [Original work record](trace/session_trajectory_redacted.jsonl). The second command accepts a JSON object with integer n and a vectors array of complex amplitudes encoded as [real, imaginary] pairs. The finite tests use numerical tolerances. A proof based on a finite spanning set should supply exact stabilizer descriptions and an exact linear-algebra certificate. The program cannot certify an asymptotic lower bound.

## References

- [Lovitz and Steffan, *New techniques for bounding stabilizer rank*](https://arxiv.org/abs/2110.07781), Fact 5.1 and Propositions 5.2–5.3.
- [Sinha and Lovitz, *Improved bounds on stabilizer extent and Clifford rank*](https://arxiv.org/abs/2610.06819), Corollary 6.4 at zero error.
- [Liu and Zhou, *Exponential lower bounds on exact stabilizer rank of magic states*](https://arxiv.org/abs/2612.02236v1), Theorem 1 and Proposition A.1, with inputs A, B and C distinguished in the text.
- [Li, *Semidirect sums of tensors and the matrix multiplication exponent*](https://arxiv.org/abs/2611.04175), Theorem 2.8 and the direction of the square exponent estimate.
- [OpenAI, *Euclidean geometry in the asymptotic spectrum of tensors*](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/intro.tex), statement of the Euclidean prices theorem.
- [Vassilevska Williams, *The exponents for rectangular matrix multiplication are also tight*](https://people.csail.mit.edu/virgi/rectangularmultopt.pdf), Corollary 2.

The original proposal was prepared with Antigravity. OpenAI Codex assisted with this revision in response to [the review](https://github.com/OpenRSI-Foundation/physics-commons/issues/2000#issuecomment-7797096582).
