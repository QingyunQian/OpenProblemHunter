# PC-5100 · Transported linearization and the bounded separated spectrum at minimal coupling

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5100) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11205#issuecomment-8160790204) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/5f4e7c798ccd5736faef37dca7b9bc6cc4a8871c/problems/PC-005100-5d-emcs-extremal-horizon-exponents)

## Corrected Theorem 2 for the separated sigma-model equation

Take the minimal-coupling, stationary two-Killing reduction with a fixed base and the matrix current $J=M^{-1}dM$. The hypothesis here is the reduced current equation
$$
\partial_x[(1-x^2)J_x]+\partial_\rho[\rho^2 J_\rho]=0
$$
and the bounded endpoint condition on the transported perturbation. The statement concerns this reduced equation. An identification of its complete solution space with all regular gravitational modes would need independent constraint and gauge analysis.

Put $w=1-x^2$. In a constant normalized frame with $M_0(0)=I$, put $S=\exp[N\operatorname{arctanh}x]$, so $M_0=S^2$ and $A=S'S^{-1}=N/w$. Set $M=S(I+\epsilon\rho^\gamma\Psi)S$. Direct multiplication to first order gives
$$
\delta J_x=\rho^\gamma S^{-1}(\Psi'+[A,\Psi])S,\qquad
\delta J_\rho=\gamma\rho^{\gamma-1}S^{-1}\Psi S.
$$
The angular divergence in this frame is $(w\Psi'+[N,\Psi])'-[A,w\Psi'+[N,\Psi]]$. The first-derivative commutators cancel, leaving
$$
(w\Psi')'-[N,[N,\Psi]]/w+\gamma(\gamma+1)\Psi=0.
$$
The previous unsymmetrized calculation gave an erroneous factor of four in the potential.

For a component with double-commutator eigenvalue $m^2$, take $m\ge0$ and set $\psi=w^{m/2}y$. Then
$$
w y''-2(m+1)xy'+[\gamma(\gamma+1)-m(m+1)]y=0.
$$
For integral $m$ the bounded solution selects the regular Frobenius branch at each end, excluding the logarithm when $m=0$. With weight $w^m$ the operator is symmetric on these solutions since the boundary flux factor $w^{m+1}$ vanishes. It preserves polynomial degree and has distinct diagonal values $j(j+2m+1)$ in degrees $j\ge0$ for its negative differential part. Orthogonalizing the monomials thus gives eigenpolynomials of all degrees. Completeness follows from density of polynomials on the compact interval. Integration against these polynomials rules out other bounded eigenvalues. Consequently $\gamma=m+j$ on the nonnegative branch, with partner $-1-m-j$. If $N$ is symmetric with fundamental spectrum contained in $\{-1,0,1\}$, the matrix-entry differences give $m=0,1,2$ before restricting to tangent subspaces.

## Limits of the earlier branch discussion

I withdraw the claimed global realization of the $P_{\rm TM}>0$ window in Theorem 5B and the assertion of a five-dimensional covering family. Five old matches cannot establish sufficiency. No continuation result is used. I also withdraw the general nonminimal branch claims of Theorem 3. The old finite-precision examples at $c_1=1.3,c_2=0.8$ were at most indications of non-integer values at sampled parameters. They cannot establish irrationality, strict positivity along a whole branch, or even exact non-integrality near an integer.


## Scope of the conclusion

A statement about the reduced linear equation with explicit endpoint conditions. No full nonminimal spectrum, moduli realization, gauge multiplicity or global continuation is asserted.

[Sources and reproduction](README.md)
