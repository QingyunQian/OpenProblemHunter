# A collinear boundary check and adjacency failure for the projected six-gluon modulus square

## Revised result

This projection reduces to the exclusive modulus square. The shuffle produces a forbidden adjacent pair there. The two-loop amplitude is taken from the published bootstrap. Neither the radiation-inclusive cross section nor a genuinely interleaved observable is reconstructed.

### Scope and corrected boundary constants

With $z^1$, ordering 123456 and the helicity projection below, conservation fixes the last momentum. Stripping $`\delta^+(p_6^2)`$ leaves neither a phase-space integral nor an unobserved-state sum. The resulting object is $`|E_6^{\rm MHV}|^2`$. Setting $z=1$ would restore other multiplicities. See [the interleaved case, §2.1](https://arxiv.org/abs/2310.12199) and [the exclusive result, eq. (15) and §IV item 3](https://arxiv.org/abs/1609.00669).

Put $`L=L_2^v=(\log^2v+\log^2(u/(1-u)))/2`$. For $`x>0`$, $`\mathrm{Li}_2(-x)+\mathrm{Li}_2(-1/x)=-\zeta_2-\log^2(x)/2`$, by differentiation and evaluation at one. The $u,1-u$ terms therefore supply one constant and the large negative argument from $v$ supplies another. At leading power $`F_{\rm coll}=-L-2\zeta_2`$. With $`\zeta_2^2=5\zeta_4/2`$ the corrected limits are

$$
B_{\rm coll}=\tfrac12 L^2+4\zeta_2 L+15\zeta_4,\qquad
P^{(2)}_{\rm coll}=2L^2+12\zeta_2 L+40\zeta_4
$$

on the equal Euclidean sheet. Indeed $`P^{(2)}=2B+F^2`$ there. Using only one constant in $F$ loses $`\zeta_2 L+35\zeta_4/4`$ and $`4\zeta_2 L+25\zeta_4`$ respectively. These discrepancies have vanishing maximal symbol, so the adjacency test alone cannot catch them.

There is a distinction between words on a given side of an inclusive cut and the words of the projected modulus square. We exhibit a forbidden **first pair** in the latter and reconstruct the coefficient, including the terms invisible in its symbol. The only two-loop amplitude input needed for uniqueness is a published finite-dimensional hexagon bootstrap result.

## Observable and subtraction

Prepare gluons 1,2 in the past. Detect three distinct narrow gluon modes 3,4,5 in the future. In the generating expectation

$$
 \langle12,\mathrm{in}| b_3^\dagger b_4^\dagger b_5^\dagger
 z^{N_{\rm out}} b_5 b_4 b_3 |12,\mathrm{in}\rangle
$$

the $`b`$'s are out oscillators and $`N_{\rm out}`$ counts remaining particles of all species. Use generic separated momenta with no forward spectators. Take the coefficient of $z$ before removing the regulator. This projects onto a single missing-one-particle density, differential in the three detections. Choose the diagonal leading-colour cyclic ordering 123456. In all-outgoing conventions choose leg 1 negative, 2 through 5 positive. For a nonzero supersymmetric amplitude the minimum Grassmann degree is eight. The missing leg must supply four, hence is a negative gluon. Momentum conservation determines it, and we take the density multiplying the positive-energy missing-mass delta function. Equivalently form packets first and disintegrate the one-particle phase space. No product of coincident momentum deltas is required.

Divide by the tree density and remove the BDS-like factor separately from each amplitude, including its finite prescription, with no extra constant normalization. This defines a subtracted coefficient, not an infrared-safe jet cross section. Completeness gives **exactly**

$$
 P={\cal E}^+{\cal E}^-,\qquad {\cal E}=1+g^2 F+g^4 H+\cdots,\qquad
 P^{(2)}=H^++H^-+F^+F^- .                                      \tag{1}
$$

Here $`g^2=\lambda/(16\pi^2)`$ and the two boundary values use physical and conjugate prescriptions. The product in (1) comes from one loop on each side. The two genuine two-loop terms are indispensable. The measurement uses a multiplicity projection, so it is not a prediction for the sum over **all** unresolved multiplicities at $z=1$. For the wider class of asymptotic observables see [Crossing beyond scattering amplitudes](https://arxiv.org/abs/2310.12199).

## Letters and a forbidden pair

Set $`X=s_{123},Y=s_{234},Z=s_{345}`$ and use

$$
 u=s_{12}s_{45}/(XZ),\quad v=s_{23}s_{56}/(YX),\quad
 w=s_{34}s_{61}/(ZY).
$$

The weight-four alphabet can be taken to be

$$
 x,\quad 1-x,\quad y_x=(x-z_+)/(x-z_-),\qquad x=u,v,w,\qquad
 2z_\pm=u+v+w-1\pm\sqrt{(1-u-v-w)^2-4uvw}.
$$

This follows from the [two-loop hexagon representation](https://arxiv.org/abs/1308.2276) and the shuffle product. The two-loop double-pentagon sector retains the parity-paired square-root letters. The product of one-loop functions is rational-letter only and cannot remove those terms. At top weight both boundary values have the same symbol on the common complexified invariants, since continuation adds periods times lower weights. Interchanging the two roots is immaterial for the parity-even amplitude. In particular conjugation does **not** put a minus sign on the symbol of $F$.

By [eqs. (2.19)–(2.21)](https://arxiv.org/pdf/1903.10890),

$$
 F=\sum_x {\rm Li}_2(1-1/x),\qquad
 {\cal S}F=\sum_x x\otimes d_x,\qquad d_x=(1-x)/x .
$$

Expand letters multiplicatively into momentum-twistor factors before testing compatibility. Write $`D_X`$ for projecting the first letter onto the exponent of the **unfrozen Plücker factor** of $X$ and deleting that slot. The factors for $X,Y$ are $\langle6134\rangle,\langle1245\rangle$. Under $`\mathrm{Gr}(4,6)\simeq\mathrm{Gr}(2,6)`$ their complements are the crossing diagonals 25 and 36. They cannot be in one cluster. Infinity-twistor denominators in individual invariant masses cancel in the cross ratios. This is the polygon compatibility test, see the [cluster review](https://arxiv.org/abs/2005.06735).

With $`[a]`$ denoting a weight-one symbol, $`D_X{\cal S}F=-[d_u]-[d_v]`$, $`D_Y{\cal S}F=-[d_v]-[d_w]`$. Each $`d_x`$ has zero valuation at either generic channel divisor. For example, when $v$ has a pole, $`d_v`$ tends to $-1$. Both $`H`$'s obey the overlapping-channel Steinmann relation in this normalization. The only surviving shuffles must pick the first two slots from different sides. Thus

$$
 \boxed{D_YD_X{\cal S}P^{(2)}
 =2([d_u]+[d_v])\mathbin{\shuffle}([d_v]+[d_w])\ne0.}            \tag{2}
$$

Indeed the coefficient of $`[d_u]\otimes[d_w]`$ is two in this independent three-letter subspace. The reverse ordering also fails. This is a symbol calculation, not a claim about the sign of a sequential physical absorptive part on two opposite sheets.

## Reconstruction at function level

No choice of boundary values can fix an ansatz imposing ordinary adjacency on $`P^{(2)}`$. A modified prescription is sufficient. First remove the independently measured or computed $F^+F^-$ of (1). Require a common real Euclidean germ $H$ for the two remaining sides, with hexagon first entries, integrability, regularity away from physical cuts, Steinmann, parity and dihedral symmetry. On $v\to0,\ w\to1-u$ use the leading-power coefficients of $`\exp[(\Gamma_{\rm cusp}/4) F_{\rm coll}]`$ and its cyclic images. Here
$`F_{\rm coll}=-\tfrac12\log^2 v-\tfrac12\log^2(u/(1-u))-2\zeta_2`$
by dilogarithm reflection, so the required $g^4$ boundary value is $`\tfrac12 F_{\rm coll}^2-2\zeta_2 F_{\rm coll}`$.

For clarity the finite linear algebra input is the weight-four zero-kernel result in [Caron-Huot et al., Application to two loops, eqs. (13)–(15)](https://arxiv.org/pdf/1609.00669). In **their function space**, a difference obeying these three homogeneous collinear limits vanishes. This uses function-level data, including constants. In their $K,\Omega$ basis, write $C$ for cyclic permutation and define

$$
 B=(1+C+C^2)\left(\Omega^{(2)}-K^u_{1,2,1}
 -4K^u_{1,1,1,1}-\zeta_2 K^u_{1,1}\right)+8\zeta_4 .
$$

The resulting answer is $`P^{(2)}=2\,\mathrm{Re}\,B^++|F^+|^2`$ on the physical slice. Use continuation from the Euclidean germ before taking the real part. A classical-polylog representation of the remainder is also available in [Goncharov et al., eq. (3)](https://arxiv.org/pdf/1006.5703). On equal Euclidean sheets the limit of our answer is $`2F_{\rm coll}^2-4\zeta_2 F_{\rm coll}`$, as obtained by squaring the collinear exponential. Dropping the shuffled term would fail even this check.

The known failure of the Steinmann space to be a ring and the individual amplitude bootstrap are prior results. The measurement projection, the explicit incompatible pair with its multiplicity, and the separation needed to apply that bootstrap to the fixed-multiplicity density are the points of this example. It makes no general claim about adjacency of genuinely interleaved amplitudes.

[Revision checks](revision_check.py) · [Expected output](revision_output.txt) · [Revision record](trace/revision.jsonl)

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
