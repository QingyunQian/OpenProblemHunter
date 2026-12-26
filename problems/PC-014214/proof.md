# A microscopic echo test of both faces of the OTO cone

The sign of a local integrand in a functional integral is not assumed. I prove the bound for a static connected matching hypothesis, in particular applicable when the exchange-free static formula (C16) of [Theory of Out-of-Time-Ordered Transport](https://arxiv.org/pdf/2512.11198) holds in the smeared sense specified below. The microscopic inequality is unconditional. The passage to the two Wilson coefficients has a genuine hypothesis.

## Finite experiment

Use real scalar sources on the four legs proportional to
$$
 (F+G,F-G,-F-G,-F+G)
$$
times a common real amplitude $u$. These span the two plus and minus source directions with zero alternating and average components. Rescalings or exchange of the two source names are harmless. The two functions may be independently shaped. In the interaction picture the unitary word $V=U_4^\dagger U_3U_2^\dagger U_1$ has zero first variation by the alternating sum. If either profile is absent the word cancels identically. Work in finite volume with bounded probes, or assume the following four derivatives exist in thermal mean with the unitary identities valid. Write
$$
 V=1+iu^2 B+u^3 C+u^4 H+o(u^4).
$$
Here $B$ is Hermitian and bilinear in $F,G$, $C$ is anti-Hermitian and $H+H^\dagger=-B^2$. Consequently
$$
 [u^4]\operatorname{Re}\log\operatorname{Tr}(\rho V)
 =-\tfrac12\big(\langle B^2\rangle-\langle B\rangle^2\big)\le0. \tag{1}
$$
This is exactly the connected mixed coefficient. In particular it has no terms of degrees $(3,1)$ or $(1,3)$ in the real part. An entirely microscopic observable for it is the sum $\sum_{a,b}p_a|\langle b|B-\langle B\rangle|a\rangle|^2$ in a thermal eigenbasis, where $B=V''(0)/(2i)$. No classical probability on histories is needed.

## Matched static limit

Use long plateaux and collinear spatial Fourier modes of wavevectors $\epsilon k$ in one direction, $k$ a nonzero integer. Take $F=f'$, $G=g'$ in the dimensionless periodic coordinate, for real trigonometric polynomials $f,g$ of mean zero. Normalize the logarithm per space-time volume and multiply by $\epsilon^2$. Assume the resulting mixed fourth coefficient tends, as the plateau and thermodynamic limits allow static response followed by $\epsilon\downarrow0$, to the contraction of the following kernel, up to a **positive** constant independent of the profiles:
$$
 {4\lambda_1(k_1 k_2+k_3 k_4)
       -\lambda_2(k_1+k_2)(k_3+k_4)\over k_1 k_2 k_3 k_4},
 \qquad \sum k_i=0. \tag{2}
$$
The first two sources are $F$ and the last two $G$. This is precisely the static (C16) matching, absorbing the factor $1/(\beta D^2)$, the positive combinatorial factor and source normalizations. Four source derivatives in the convention of (C13) have $i^4=1$. This assumption concerns **connected source data** including momenta with vanishing pair sums, not just a bare vertex at generic momenta. It can be used in higher dimensions whenever the same longitudinal restriction holds. It makes no sign assumption about the coefficients.

The four derivatives in $F,F,G,G$ cancel the denominator. Summing the first momentum product gives $-\int (f'g)^2$ with normalized circle measure. The other product gives $-\int(fg')^2$. The remaining term gives $+\lambda_2\int(f^2)'(g^2)'$. By (1) the microscopic variance therefore tends in the same normalization to a positive common factor $K$ times
$$
 Q(f,g)=\int [\lambda_1((f'g)^2+(fg')^2)-\lambda_2 f'g\,fg']\ge0. \tag{3}
$$
No localization of an off-shell field or independent assignment of its jets has been used.

## Sharpness of the available two tests

With $f=g=\sin x$, (3) implies $2\lambda_1-\lambda_2\ge0$. The opposite test requires care: smooth real periodic functions of zero mean cannot simply be nonzero reciprocals everywhere.

Inside a proper subinterval take a nonconstant smooth bump $h$. Choose a smooth cutoff $b$ equal to one on a neighbourhood of its support, supported in a slightly larger proper subinterval. Start with $f=b e^{Lh}$ and $g=b e^{-Lh}$. Give each its own compensating bump of the requisite integral on two disjoint unused intervals. There the other function is identically zero. Thus both means vanish and no compensation contributes to (3). On the support of $h$ the products are $Lh'$ and $-Lh'$. On the cutoff shoulders they are both $bb'$. At **each fixed** $L$ the test is legal by $C^1$ Fourier approximation preserving the zero means, since (3) is continuous in that norm. Hence
$$
 0\le L^2(2\lambda_1+\lambda_2)\int(h')^2+
 (2\lambda_1-\lambda_2)\int(bb')^2 .
$$
Letting $L$ grow proves the other face. There is no simultaneous large-source and hydrodynamic limit. In particular (2) and microscopic unitarity imply $\lambda_1\ge|\lambda_2|/2$.

## A sufficient spectral asymmetry and the remaining gap

Normalize the sine variance by $\int(\sin x\cos x)^2$, and the compensated variance by $L^2\int(h')^2$ with the iterated limits above. The two limits are $K(2\lambda_1-\lambda_2)$ and $K(2\lambda_1+\lambda_2)$. A microscopic sufficient condition for strict nonzero cross coupling is that the first normalized centered echo generator have vanishing thermal squared norm in the scaling limit and the second have positive liminf, or vice versa. More generally disjoint upper and lower bounds on the two spectral sums suffice. These tests can be imposed on matrix elements before fitting either coefficient. Positive norms alone do not force a difference. In the one-null case one obtains saturation with nonzero cross coupling.

The source paper uses particle-hole symmetry in giving (C16). Without it there are exchange diagrams from (C7) and (C8). Subtracting their contribution from a nonnegative variance need not preserve its sign. In particular a scalar alternating source of second order chosen to cancel a density response also enters the covariant time derivative multiplying the two gradients in (C8). I have not justified (2) in this general case or proved a sign for the exchange subtraction. Equation (1) then constrains the total mixed source response. The general coefficient-only conjecture remains open.
