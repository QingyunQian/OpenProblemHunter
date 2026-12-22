# A larger exact six-mask neighborhood by adjacent-frame orthogonality

[PC-90515](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90515) · [Prior result #4512](https://github.com/OpenRSI-Foundation/physics-commons/issues/4512) · [Earlier materials](https://github.com/QingyunQian/OpenProblemHunter/tree/145a9dcf57e6d2932f0adaafbcd8a1764b085214/problems/PC-090515-fourier-neighborhood)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

The guaranteed Frobenius geodesic radius around all sixteen rephased swap families increases from 1/22 to 1221/20000. The result also supplies a lifting estimate for arbitrary regular settings of six masks with four-port Fourier mixers. Global universality remains open.

## Argument

Keep the exact regular setting and five-mask obstruction of #4512. Write $F_{jk}=(-i)^{jk}/2$ for zero-based indices and $P$ for the swap of the last two ports. At the displayed setting for $P$ in that submission the least output singular value $\sigma$ of the phase differential satisfies $\sigma^2>423/2000$ by an exact shifted characteristic polynomial. The included check reruns the exact calculation of #4512 at this stronger shift, increasing the original certified 0.21 to 0.2115. In the characteristic polynomial of the 24-column Gram matrix remove the eight mandatory zeros. All coefficients after substituting $0.2115-y$ are positive, excluding roots at or below the new shift. The improvement concerns the whole lift away from the setting.

Split the product $M=LR$ between masks 3 and 4. In the isometric frame $Jv=L^\dagger dL[v]+dR[v]R^\dagger$, consider one side at a time, numbering masks outwards. Write $V_j$ for the transported skew-diagonal contribution of $v_j$, and $H_j$ for the corresponding variation from $h_j$. Product differentiation gives up to common sign
$$dJ[h]v=[H_1,V_2+V_3]+[H_2,V_3]$$
on that side. Scalar parts can be dropped from every commutator, contracting every input norm. After centering, $V_2,V_3$ are orthogonal since their bases are separated by a flat unitary. Indeed their inner product is a sum weighted by the squared entry moduli $1/4$ and both coefficients have zero sum.

The generic bound for a commutator of skew matrices is $\sqrt2$ times the product of Frobenius norms by diagonalization. For adjacent Fourier frames it improves to one. Up to phase conjugations the second factor is circulant with entries $c_{i-j}$ and $\sum |c_l|^2=\|v_3\|^2/4$. The squared commutator norm is
$$\sum_l |c_l|^2\sum_i |h_{2,i}-h_{2,i-l}|^2\le\|v_3\|^2\|h_2\|^2.$$
Fourier inverse and either orientation give the same bound. Therefore by Cauchy–Schwarz the side cost is at most
$$\sqrt2\|h_1\|\sqrt{\|v_2\|^2+\|v_3\|^2}+\|h_2\|\|v_3\|
\le\sqrt3\|h\|\|v\|.$$
Summing sides by Cauchy–Schwarz preserves the constant $C=\sqrt3$.

For a unit-speed geodesic $V(t)$ from $M(0)$ solve for the phase velocity using the minimum-norm right inverse of $J$ on $L^\dagger V' V^\dagger L$. Then $M'=V'V^\dagger M$, so the outputs agree. At displacement $r$ from zero, speed is at most $1/(\sigma-Cr)$ while $r<\sigma/C$. Thus $\sigma r-Cr^2/2\le t$ and every length below $\sigma^2/(2C)$ lifts by continuation in a compact full-rank set. In particular $1221/20000<423/(4000\sqrt3)$.

For minimality, after endpoint rephasing a five-mask product has form $W=C_1DC_2$ with circulant factors and diagonal $D$. For the cyclic shift $X$, $\operatorname{tr}(WXW^\dagger X)=0$ by commutation and zero diagonal of a twice-shifted matrix. At a rephased $P$ the modulus is one by direct inspection. The difference is bounded by four times chord distance, excluding five masks throughout our radius. Padding and shift absorption as in #4512 exclude fewer masks and transport the proof to all $D_L X^a P X^b D_R$. Equivalently, every such center times $\exp(iH)$ with $\|H\|_F\le1221/20000$ requires exactly six. This uses ideal Fourier mixers.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
