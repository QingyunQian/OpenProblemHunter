# The weak port attains the lossless leading coefficient

[PC-90421](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90421) · [Prior result #3993](https://github.com/OpenRSI-Foundation/physics-commons/issues/3993) · [Earlier materials](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-contributions/tree/main/solutions/PC-090421/i3993)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

Fix 0<η<1/2 and any fixed positive Bob budget. At Alice budget E tending to zero, the maximum Alice rate is E log₂(1/E) + O(E log log(1/E)). The leading coefficient 1 is attainable even while Bob's rate tends to g((1−η)N_B). This sharpens the Fock-helper coefficient in #3993. We also give a finite-budget inner region. The full finite-energy boundary remains open.

## Argument

Write $q=1-\eta$, and let g be thermal entropy in bits. All positions below are ordinary uses of the same unassisted channel. The key is to spend some of Bob's uses delivering the purification of his inputs in other uses. The reference transmission can be noisy globally with vanishing trace error. It need not be supplied as a resource.

## A finite-energy region

Choose $N>0$, $0<R<1-2\eta$ and $h>g(N)/R$. Let $\alpha>0$, $\beta=1-\alpha(1+2h)>0$, $B=N_B-\alpha(N+h)\ge0$. The following rates belong to the closure:
$$
 R_A=\alpha g\left(\frac{\eta(N+1)}{1+\eta N}\frac{E}{\alpha}\right),\qquad
 R_B=\beta g(q B/\beta).
$$
Use l signal slots, $\lceil hl\rceil$ dual-rail pairs, and the remaining slots for Bob alone, with l/n tending to $\alpha$ from below. Allow arbitrarily small slack for integer rounding and energy. Alice is vacuum outside the signal slots. Bob's signal and rail inputs are fixed independently of both messages. His remaining inputs carry his own message by ordinary coherent coding, as in [Yen and Shapiro](https://arxiv.org/abs/quant-ph/0506171).

Consider first an ideal resource. For each signal Bob prepares a two-mode squeezed vacuum of mean N per mode, with signal input b and reference f available to Charlie. In terms of independent vacuum modes v,w,
$$
 b=\sqrt{N+1}\,v+\sqrt N\, w^\dagger,\qquad
 f=\sqrt{N+1}\,w+\sqrt N\, v^\dagger.
$$
For received mode $c=\sqrt\eta\,a+\sqrt q\,b$, extract the canonical mode $(c-\lambda f^\dagger)/\sqrt{1-\lambda^2}$ by a local two-mode squeezer, with $\lambda=\sqrt{qN/(N+1)}$. The creation term cancels and the resulting channel from a is pure loss of transmissivity $T=\eta(N+1)/(1+\eta N)$. Coherent coding attains the stated Alice rate.

## Realizing the resource inside the same block

With Alice sending vacuum, a single photon in two Bob rails transmits a qubit with a flagged erasure of probability $\eta$, costing one Bob photon exactly. Use the erasure achievability rate below $1-2\eta$ ([Bennett, DiVincenzo and Smolin](https://arxiv.org/abs/quant-ph/9701015)). For clarity, random stabilizer coding suffices even for the nonuniform reference source here. For m dual-rail pairs encoding k qubits the probability over a uniform stabilizer code that a fixed nonidentity Pauli lies in its normalizer is $(2^{m+k}-1)/(4^m-1)$ by symplectic transitivity. A union bound over fewer than $4^j$ nonidentity Paulis on j erased qubits vanishes exponentially for $2j+k<m-\Omega(m)$, meaning a positive linear slack. Outside this bad event exact erasure correction follows from scalar compression of all operators there. Binomial concentration and averaging give deterministic codes with vanishing bad-mask probability, uniformly for inputs entangled with other systems.

Compress the l f modes onto occupation strings of total at most $l(N+\delta)$, with $\delta>0$ small enough that $g(N+\delta)<hR$. The discarded probability tends to zero by the law of large numbers. The dimension is $\binom{l+\lfloor l(N+\delta)\rfloor}{l}$, fitting into the erasure code by Stirling. Map the overflow to a fixed legal vector by a trace-preserving fallback. The joint state after decompression differs from the ideal in trace norm by at most twice the square root of overflow probability plus that probability and twice the bad-mask probability, by pure-state projection and the triangle inequality. Compression does not change the unconditional signal marginal. Bob pays lN there and one photon per rail pair. Signal transmission commutes with operations on the reference and contracts trace distance. Thus the same decoder works with vanishing additional error, uniformly in Alice's message. All reference preparation and encoding is a single allowed intra-Bob block state. The receiver operates jointly after reception. There is no preshared entanglement, communication between senders, feedback or adaptive channel use.

## The corner

For each fixed small E first take the coding limit. Set $L=\ln(1/E)$, $N=L$, $h=2g(L)/R$ and $\alpha=L^{-2}$. Then $T=1-O(1/L)$, $\beta\to1$, $B\to N_B$, and the stated rates give the asserted simultaneous limits. By Fano, data processing with Bob's independent average state, subadditivity and thermal maximal entropy, Alice can never exceed $g(E)$ bits per channel use. This matches the leading coefficient. Interchange the users when Bob is the weaker port. This construction needs a strictly positive erasure-code rate and does not cover equality of port weights. It uses non-Gaussian reference coding and thus does not contradict the fixed Gaussian displacement converse of [#3993](https://github.com/OpenRSI-Foundation/physics-commons/issues/3993).

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
