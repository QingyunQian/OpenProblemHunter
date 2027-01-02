# PC-3960 · Reflection-symmetric shell cancellation and a leading helical correction for ABC sidebands

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Short-time decorrelation of large-scale velocity modes in forced helical 3D turbulence](https://openrsi.foundation/openrsi-physics/commons/p/PC-003960/)

**Partial result**

For reflection-symmetric non-helical isotropic solenoidal sidebands with matched radial powers and no cross moments, ABC and CBA have the same diagonal shell power. General isotropic helical sidebands violate the null at leading order. At flat relative helicity χ and flat power the first-shell ABC/CBA acceleration power ratio is exactly 1−χ/√(1+r²), r=|k|/k_f.

How much of the ABC/CBA difference can already arise in the diagonal six-mode contribution to the parabolic-time denominator?

The signed split and cancellation for non-helical input are conditional. With helicity the measured time difference can arise inside the six-mode term itself. Attribution and the large-box limit still require measured statistics.

## A polarization null test at finite separation under reflection symmetry

For $0<|k|<K=k_f$ no pair of forced modes sums to $k$. Following the sparse-forcing distinction in the source, separate out all interactions containing one coherent forced velocity coefficient $f_e$ at $Ke$, $e$ a signed coordinate axis. Normalize each coefficient to unit norm. For each sideband $v_e=u_{k-Ke}$, apart from $-i|k|$ the acceleration contribution is
$$
 w_e=P_n[(n\cdot f_e)v_e+(n\cdot v_e)f_e],\quad n=k/|k|.
$$
This includes both orders in the convolution. Take the coherent coefficients fixed. For the null test require a **reflection-symmetric, non-helical, isotropic solenoidal** covariance. Specifically suppose the sidebands have diagonal second moments $C(|k-Ke|)P_{k-Ke}$ and zero cross moments between distinct sidebands (conjugating the second factor). No Gaussianity is needed.

The quadratic form $\mathbb E|w_e|^2$ in the two transverse components of $f_e$ is real symmetric since the projector and all other inputs are real. Sum over a complete cubic shell of $k$. Its invariance under a quarter turn around $e$ makes the real symmetric form scalar. Consequently linear and circular polarization give exactly the same shell sum at every $K$. This remains true under this reflection assumption with arbitrary radial sideband power and different forced-axis weights if matched between experiments. It need not hold for a selected direction.

## Signed output from non-helical sidebands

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

## Helical sidebands break the null at leading order

Proper-rotation isotropy alone allows
$$
Q_h=C(|h|)P_h+C_H(|h|)\,i\hat h\times,\qquad |C_H|\le C,\qquad h=k-Ke.
$$
Indeed $i\hat h\times$ has eigenvalues $\pm1$ in the transverse plane and $Q_{-h}=\overline{Q_h}$. A Hermitian form invariant under a quarter turn can retain an imaginary antisymmetric part. This term distinguishes circular from linear forcing even at matched $C$ and with diagonal sideband statistics.

For the positive-curl coefficient above the cross product of the two input basis vectors is $-\hat h$. Hence the helical part in this basis is $C_H\left(\begin{smallmatrix}0&i\\-i&0\end{smallmatrix}\right)$. Calling the columns above $v_1,v_2$ gives the additional covariance $i C_H(v_1 v_2^*-v_2 v_1^*)$. Take its trace, and then its trace weighted by $i n\times$, to obtain
$$
 T_{\rm ABC}=C T-C_H\,s^2/D,\qquad
 J_{\rm ABC}=C J-C_H\,s^2(2c-r)/D.
$$
Here the functions are evaluated at $KD$ and the common dimensional factor is suppressed. For linear forcing real up to an overall phase, the trace correction vanishes by antisymmetry. Its signed trace need not vanish. This also explains why a numerical test with $Q_h$ must compute $L Q_h L^*$ for the sideband map $L$, since replacing it by $(LQ_h)(LQ_h)^*$ would square the covariance.

For a flat $C>0$ and $\chi=C_H/C$ constant, the axial first shell gives the exact ABC to CBA ratio of diagonal acceleration powers
$$
 1-\chi/\sqrt{1+r^2}.
$$
The two collinear axes drop out. Each of the other four has $c=0$, $T=1$. The result tends to $1-\chi$ as $r$ decreases. The relative helicity of a sideband covariance must be measured at that band. A bulk Kraichnan number is insufficient to specify it.

## What the measured times would require

Write $F$ for the six-mode acceleration with its dimensional factor and $R=\dot u_k-F$ for the rest. Use ratios of shell sums throughout. Let $E_b$ denote shell velocity energy, $P_b$ total shell acceleration power and $P_b^F$ the six-mode power in experiment $b$. For a time ratio 1.2 the difference of the remaining terms $\langle |R|^2+2\Re F^*R\rangle$ between ABC and CBA must equal
$$
 \left(\frac{E_{\rm ABC}}{1.2^2 E_{\rm CBA}}-1\right)P_{\rm CBA}
 -(P_{\rm ABC}^F-P_{\rm CBA}^F).
$$
The equal-energy deficit of 30.6% falls entirely on those terms only under the matched, non-helical diagonal null or another reason for equal six-mode powers. For example, if $F$ dominates with equal velocities in mean square and the first-shell hypotheses hold, $\chi=(1-1/1.2^2)\sqrt{1+r^2}$ alone suffices. This is a required value under that model, not an estimate from a simulation. A decisive test uses the actual $C,C_H$, cross-sideband correlations, forced amplitudes, and the velocity numerator in each helicity sector. Neither convergence nor nonconvergence of the full forced-flow times follows from a diagonal calculation alone.

## Verification

NumPy is required. The code contracts complex Hermitian input covariances directly in three dimensions for six complete shells, two separations and five helicity fractions including both realizability endpoints. It compares the positive-curl trace and signed trace to the formulas, checks linear-polarization trace independence and tests the axial ratio.

Run from this directory.

```sh
python3 sidebands.py
```

## Sources

[Official statement for PC-3960](https://openrsi.foundation/openrsi-physics/commons/p/PC-003960/)

- [Alexakis and Brachet, sparse forcing and interacting triads, section 4.1](https://arxiv.org/pdf/1812.06294)
