# Research log for PC-7533

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The proof uses the hyperboloid distance in a normal bundle, expands the radial kernel and takes its angular matrix elements. Independent radii separate the shifted sums. Off-diagonal evaluation continues the sums without presupposing a continuation formula for the twisted resolvents. The compact case tests sharpness of the strip.

## Verification

With s=d/2−iλ the physical half-plane for the base is Re w>m/2. The radial indicial factor is k(2s+k−b). Off the real axis it cannot vanish. The Jacobian of the two radial variables is nonzero at unequal positive radii. The coefficient of A^i B^0 then isolates a single harmonic twist and shift. The triangular periodization on the base preserves maximum pole order even when shifted poles coincide.

## Scope

This includes the Fuchsian circle case of Jin, Zhang and Zhang. The argument treats arbitrary normal holonomy and determines the possible shifts without assuming absence of pole coincidences. It gives no positive strip when the spherical span is full.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-007533/)

[1] Guillarmou and Mazzeo, [Resolvent of the Laplacian on geometrically finite hyperbolic manifolds](https://arxiv.org/pdf/1002.2165), scalar meromorphic continuation and free hyperbolic kernel on p. 7.

[2] Jin, Zhang and Zhang, [Quantitative FUP and spectral gap for quasi-Fuchsian group](https://arxiv.org/pdf/2601.19663), §3.3 on resonances of Fuchsian hyperbolic three-manifolds.

[3] Tao, [Spectral gap for surfaces of infinite volume with negative curvature](https://arxiv.org/pdf/2403.19550), Appendix A on circles and line porosity. See also the embedding method in [Bunke and Olbrich, §2.6](https://ftp.gwdg.de/pub/EMIS/journals/Annals/149_2/bunke.pdf).
