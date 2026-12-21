# Optimal screen for an imbalanced released two-packet Leggett–Garg test

Sequential negative measurements followed by binary time-of-flight detection with arbitrary slit envelope.

For disjoint translated packets with imbalance $z$ and effective contrast $v$, the exact attainable Leggett–Garg excess over one, optimized over all periodic binary screen masks, is the mean absolute value of $1-z+v\sqrt{1-z^2}\cos u$ minus $1-z$. This gives an explicit positive disturbance allowance for a released sphere. Experimental implementation remains open.

## Sequence

Start with a definite preparation value $Q_1=+1$. The first correlation label is deterministic, so no intervention is needed there. At time two take $Q_2$ to be the occupied side of a double packet. Use translated copies of one envelope of support width strictly below the center spacing $D$ (the diameter), placed on opposite sides of zero. The two weights are $(1\pm z)/2$ and the off-diagonal has magnitude $\sqrt{1-z^2}/2$ times a coherence factor. An imbalanced preparation can use a displaced input or calibrated differential attenuation before random probe selection.

On the probed runs choose the blocked side by a fair coin, keep nulls and infer the other side. With ideal detectors the null rate is half independently of the path. Use these trials for $C_{12}$ and $C_{23}$. On a random independent control arm omit the path readout for $C_{13}$. At the screen use a common binary rule $F$ giving $Q_3$. Definite paths with noninvasive measurements imply $K=C_{12}+C_{23}-C_{13}\le1$ by pointwise substitution.

## Exact finite-time calculation

Just before flight of duration $T$ apply a lens phase $-mx^2/(2\hbar T)$ cancelling the input quadratic phase in the free propagator. The output intensity is the Fourier intensity at wave number $k=mx_{\rm screen}/(\hbar T)$. Under either individual slit the wrapped coordinate $u=kD$ modulo $2\pi$ is exactly uniform. Indeed all its nonconstant integer Fourier coefficients are envelope autocorrelations at nonzero multiples of $D$, hence vanish. Without the probe the law is multiplied by $1+v\sqrt{1-z^2}\cos u$ after aligning the phase origin. Independent translation-invariant screen error preserves uniformity and multiplies the interference harmonic by the modulus of its first characteristic coefficient, included in $v$.

Writing a bar for uniform average,

$$K=z+\overline{F(u)[z-1-v\sqrt{1-z^2}\cos u]}.$$

Choose the sign of the bracket pointwise. With $a=1-z,\ b=v\sqrt{1-z^2}$ the excess is zero for $b\le a$, otherwise

$$K-1=\frac{2}{\pi}(b\sin\theta-a\theta),\qquad\theta=\arccos(a/b).$$

Thus equal paths give no violation in this particular protocol. A biased splitter opens a region of strict violation for every nonzero contrast.

For $z=.8,v=.9$ the allowed total penalty exceeds .16. If independent controls bound the total variation of each observed pair law from a common undisturbed macrorealist model by $d_{ij}$ including false-null bias, the classical ceiling increases by at most $2\sum d_{ij}$. For example .02 per pair leaves a positive design margin. These are assumptions on pair histories, stronger than absence of signaling in the final histogram. Lens errors, deviations from translated copies and statistical errors must fit the remaining margin. Smoothed compact envelopes have finite kinetic energy, and exact Gaussian tails are unnecessary.

## Sources

[Physics Commons PC-11376](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11376) · [Frozen statement](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/4836638b38cae1f5a3b3a03133e96dcbc83e678f/data/commons/p/568.json)

Background abstract — Leggett-Garg tests for macrorealism: interference experiments and the simple harmonic oscillator (https://arxiv.org/abs/2009.03856)
