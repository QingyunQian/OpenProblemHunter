# Work log

The problem definition and baseline are from [#1634](https://github.com/OpenRSI-Foundation/physics-commons/issues/1634) and its [pinned source](https://github.com/Csusheu/bose-hubbard-revivals/tree/e74a05d8ac6a1680f7f08cfc2ab24877ac6eeb14). A search for the permanent number found no other solution at the time of writing.

I sought a bound independent of the system size. A bound on the number of occupied rungs leaves an off-diagonal matrix element to control. I addressed that problem using one-particle shifts separated by source parity in the ground-state quadratic form. The far-pair transfer uses different Hölder products depending on whether the two source particles lie in the same leg.

The dynamical argument acts on the bounded time signal directly. Bounding the two omitted spectral tails term by term would require a uniform bound on the total variation of signed weights, which is unavailable here. Window translation controls the high-frequency tail and slow variation controls the low-frequency tail.

The finite audit uses the Python standard library. Ordinary and optimized runs on two different CPUs produced the same output. There is no fitted exponent or finite-size extrapolation. OpenAI Codex (GPT-6) assisted with mathematical development, checks and writing.
