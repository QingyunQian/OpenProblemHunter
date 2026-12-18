# PC-90274 · Sharp probabilities of individual sparse jamming patterns

[Qingyun Qian](https://github.com/QingyunQian) · The Hong Kong University of Science and Technology (Guangzhou)

[Question #2661](https://github.com/OpenRSI-Foundation/physics-commons/issues/2661) · [Earlier result #2752](https://github.com/OpenRSI-Foundation/physics-commons/issues/2752) · [Proof](proof.md) · [Work log](log.md) · [Session excerpts](trace/README.md)

**Partial result.** The probability of an individual jammed configuration on the square torus has a sharp exponential upper envelope for every density from $1/5$ to $1/3$. The negative log probability per site is bounded below, up to a vanishing error, by the line joining the perfect-code and diagonal-stripe rates. Mixtures attain the line asymptotically. This gives an exact limit on what a configuration-by-configuration argument can prove.

Using the static pressure estimate of Zhang and Cui, this extends the requested exponential lower-tail comparison from $0.297$ through $0.2973$. The remaining lower-tail band is $(0.2973,0.3311)$. The earlier result covers the whole upper tail. Section 7 shows how one exponential moment inequality would finish the comparison. That inequality is a target only.

## Review guide

* In §§1–2 keep the affinity in the parity decomposition. The true chain norm can replace a fourth spectral moment on paths. Pure finite cycles require further work.
* Section 3 uses a minor integral to bound the affinity against any product distribution for a pair sharing a straight vertex.
* In §4 short cycles have either a nearby high-degree factor paying the loss or enough straight vertices to extract separated pairs. The factor $1/6$ includes the cost of selecting just one parity class.
* In §5 the stripe pairs appear twice. Completing a cut path with extra factors gives a lower bound on its probability.
* Sections 6–7 explicitly identify the inputs from #2752. Its static transfer certificate has not been independently rerun here. The sharp individual bound and construction are analytic.

Research and drafting used OpenAI GPT-6 via Codex. Original text and data CC BY 4.0.
