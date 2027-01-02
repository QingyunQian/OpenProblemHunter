# Shell cancellation and a sign-changing helicity split for ABC sidebands

PC-3960 · [Short-time decorrelation of large-scale velocity modes in forced helical 3D turbulence](https://openrsi.foundation/openrsi-physics/commons/p/PC-003960/) · **partial result**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

For an isotropic solenoidal sideband covariance without off-diagonal correlations, the six-mode contribution to shell-averaged acceleration variance is identical for ABC and CBA at any separation. Yet ABC alone gives a signed acceleration imbalance of −r/(1+r²) in the axial shell for flat sideband power, reversing sign at leading order on the body diagonal. I give the exact missing terms needed to test persistence.

A conditional second-moment result. Actual sideband statistics, other triads and their interference, and shell energies must be measured to decide the large-box limit. The split concerns accelerations, not directly times.

Isolate the effect on short-time curvature of a triad containing one of the six strong forced modes. Test whether forcing polarization alone can explain different ABC and CBA shell times.

## A polarization null test at finite separation

For $0<|k|<K=k_f$ no pair of forced modes sums to $k$. Following the sparse-forcing distinction in the source, separate out all interactions containing one coherent forced velocity coefficient $f_e$ at $Ke$, $e$ a signed coordinate axis. Normalize each coefficient to unit norm. For each sideband $v_e=u_{k-Ke}$, apart from $-i|k|$ the acceleration contribution is
$$
 w_e=P_n[(n\cdot f_e)v_e+(n\cdot v_e)f_e],\quad n=k/|k|.
$$
This includes both orders in the convolution. Take the coherent coefficients fixed. Suppose the sidebands have diagonal second moments $C(|k-Ke|)P_{k-Ke}$ and zero cross moments between distinct sidebands (conjugating the second factor). No Gaussianity is needed.

The quadratic form $\mathbb E|w_e|^2$ in the two transverse components of $f_e$ is real symmetric since the projector and all other inputs are real. Sum over a complete cubic shell of $k$. Its invariance under a quarter turn around $e$ makes the real symmetric form scalar. Consequently linear and circular polarization give exactly the same shell sum at every $K$. This remains true with arbitrary radial sideband power and different forced-axis weights if matched between experiments. It need not hold for a selected direction.

## A helical asymmetry survives

For positive curl choose coordinates $e=\hat z$, $n=(s,0,c)$ with $s^2=1-c^2$, $r=|k|/K$, $D^2=1-2rc+r^2$, $f=(1,i,0)/\sqrt2$. A transverse sideband basis is $((1-rc),0,rs)/D$ and $\hat y$. In the output basis $(c,0,-s),\hat y$ their images are
$$
 \frac{s}{\sqrt2 D}(2c-r,i),\qquad \frac{s}{\sqrt2}(0,1).
$$
Therefore total and signed helical power in units of $C(KD)$ are respectively
$$
 T=\frac{s^2}2[1+((2c-r)^2+1)/D^2],\qquad
 J=\frac{s^2(2c-r)}{D^2}.
$$
The sign is the expectation of $i n\times$ on the output. Linear polarization has zero signed contribution. For flat sideband power sum over both orientations of each axis. In the first shell only four $c=0$ terms contribute, yielding $J_{\rm sum}/T_{\rm sum}=-r/(1+r^2)$. In general the first-order signed coefficient per orientation after pairing is $(1-c^2)(4c^2-1)$, with zeroth-order total $(1-c^2)(1+2c^2)$. The body diagonal thus gives $+r/5+O(r^3)$, while the face diagonal cancels to first order. If $C$ has bounded log slope near $K$, the signed fraction is still $O(r)$ as $r\to0$ because opposite axes cancel the leading term.

## What the measured times would require

Write $F$ for the six-mode acceleration sum with its dimensional factor, and $R=\dot u_k-F$ for the rest, including viscosity. At equal shell velocity energy the reported time ratio 1.2 requires the ABC acceleration power to be $1/1.2^2$ of CBA. If the common-sideband null holds, this entire deficit, about 30.6% of CBA power, has to be supplied by differences of $\langle|R|^2+2\operatorname{Re}F^*R\rangle$. At unequal energies multiply the target ratio by the measured ABC/CBA energy ratio. The helical times require their individual energy numerators as well. Compare the measured $F$ against the diagonal prediction before interpreting a short-time anomaly as modified equilibrium.

## Verification

The NumPy check constructs three-dimensional projected matrices directly for six integer shells and two forcing wavenumbers, sums both signs and checks the trace identity. It uses no helical formula for the signed output.

Codex for research, derivation and writing. GitHub and literature checks. Remote CPU, `python3 sidebands.py`.

## Sources

[Official statement for PC-3960](https://openrsi.foundation/openrsi-physics/commons/p/PC-003960/)

- [Alexakis and Brachet, sparse forcing and interacting triads, section 4.1](https://arxiv.org/pdf/1812.06294)
