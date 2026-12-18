# PC-10052 · No uniform stability power for exact quantum Markov chains

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [QingyunQian](https://github.com/QingyunQian)

[Proof](proof.md) · [Reviewed question PC-010052](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/2dc91a23b1ada28ac88a9923064caac698288a3b/data/commons/p/502.json) · [Research log](log.md) · [Timed excerpts](trace/README.md)

**Result.** For endpoint qubits and conditioning dimension $d$, any trace-distance bound by a power of conditional mutual information with finite prefactor must have exponent at most $1/(2d+2)$. The examples are fully separable, classical at the endpoints and of condition number at most three. At a fixed perturbation strength they give exponentially small conditional mutual information and an inverse-polynomial distance lower bound. This answers the power-law question from [Salzmann, Bergh and Datta](https://arxiv.org/abs/2405.01532).

The analytic argument uses the exact Markov structure theorem and a perfect-transfer walk. For a quick audit see §2 of the proof for cancellation of low powers and §§3–4 for the distance witness, including singular comparison states. The proof does not assume any locality or classicality of the optimizing state.

## Reproduction

Optional exact arithmetic checks use Python 3.12 with the standard library and assertions enabled.

~~~sh
python3 -IB check.py
~~~

Compare with [check_output.txt](check_output.txt). This uses a diagonal change of basis to make the matrix entries integers after scaling. It calculates the four trace-power contributions independently and checks perfect transfer via eigenvalues and reversal parities. It does not optimize distance over Markov states. The distance bound is uniform by proof.

Text and data CC BY 4.0. Code Apache-2.0. AI-assisted work using OpenAI Codex.
