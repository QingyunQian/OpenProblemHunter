# PC-11798 · Operator-front fluctuations in one-dimensional Haar brickwork

[Qingyun Qian](https://github.com/QingyunQian) · The Hong Kong University of Science and Technology (Guangzhou)

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11798) · [Proof](proof.md) · [Research log](log.md) · [Timed excerpts](trace/README.md)

The microscopic Haar gate splits the right-endpoint mass by a random fraction. Its conditional mean is known. Its conditional variance is strictly below the Bernoulli variance, uniformly over incoming operator amplitudes at each fixed local dimension. That strict gap makes the sum of return contributions in (3) contractive. Evaluating the same local function at the identity gives the matching lower bound on accumulated noise.

* The internal width is asymptotic to $2q\sqrt{t}/(q^2+1)$ almost surely. The diffusively rescaled profile is Gaussian, with moment convergence.
* The centre standard deviation lies between two positive $q$-dependent multiples of $t^{1/4}$.
* The local velocity noise is uncorrelated in space and time. The weak continuum evolution includes its first random order. The limiting bracket on diffusive windows is comparable to the square of the heat profile.

This addresses the scaling question for every fixed $q\ge2$. No unique limiting law for the rescaled fluctuations, exact centre prefactor, or constant noise intensity is claimed. The proof treats the usual almost-sure meaning of a circuit realization. Exceptional deterministic gate choices need not spread.

## Checking the claim

Sections 1–4 suffice for the exact lattice law and both exponents. Sections 5–7 specify the coarse-grained equation and its noise. The proof is analytical.

The optional `check.py` uses NumPy and Python 3. It compares two separate computations, partial traces of a directly evolved six-site operator and the local reduced-amplitude current rule, including the identity/traceless split at each pair. It covers three layers at $q=2,3$ with a fixed seed. It does not establish the asymptotics.

Research, analysis, drafting and checks used OpenAI GPT-6 in Codex. Original text and data CC BY 4.0. Original code Apache-2.0.
