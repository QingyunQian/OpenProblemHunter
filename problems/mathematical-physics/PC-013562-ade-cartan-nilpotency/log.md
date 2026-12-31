# Research log for PC-13562

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

I followed the rank conjecture to the proposed Jacobian presentation, then located Arakawa–Yan's proof and used their precise Hessian equation. The remaining task was to control the highest nonzero power, since a relation by itself gives only an upper bound. Section 3 uses a lowering operator to do this on the Cartan. Section 4 uses the alternating product of the Levi roots to transfer the obstruction to a slice. I checked the BRST conformal vector and the Coulomb dimensions separately, and limited the claim to the stated families.

## Verification

For A1 the restricted gradient ideal is (x^p), while differentiation on the principal slice in u=x² gives (u^((p-1)/2)). This recovers the two indices differing by one. In general the commutator contributes 2ℓ−4(p/h)|Φ⁺|=−4R. Applying B to the first zero of Q^j b therefore forces j=R−d+1. In the upper bound the lifting argument is used only for the affine ring. For a proper Levi the map to the test ring goes in the direction needed for nonvanishing only.

## Scope

The Jacobian presentation is due to Arakawa and Yan. The new step is to detect the exact surviving quadratic powers by a lowering identity and a Levi alternating polynomial. The VOA theorems are algebraic. The applications use the stated 4d/2d dictionary. The universal rank conjecture remains open.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-013562/)

1. [Deb, Meneghelli and Rastelli, The Nilpotency Index for 4d N=2 SCFTs, Conjecture 1](https://arxiv.org/abs/2503.05975).
2. [Arakawa and Yan, Polynomial twisted periods and affine vertex algebras, Theorems 1–2 and equations (2)–(3)](https://arxiv.org/pdf/2611.20659).
3. [Infinitely many 4d N=2 SCFTs with a=c and beyond, equations (2.13)–(2.14)](https://arxiv.org/pdf/2106.12579).
4. [Song, Xie and Yan, Vertex operator algebras of Argyres-Douglas theories from M5-branes, §2 and the VOA identification](https://arxiv.org/pdf/1706.01607).
5. [Kang, Lawrie and Song, One ring to rule them all](https://arxiv.org/abs/2610.33151) and [Kang, Critical schemes, jet syzygies, and twisted periods](https://arxiv.org/pdf/2611.14631).
6. [Kac and Wakimoto, Quantum reduction and representation theory of superconformal algebras, equation (2.2)](https://arxiv.org/pdf/math-ph/0304011).
