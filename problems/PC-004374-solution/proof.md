# A weighted scattering criterion for off-shell Bogoliubov crossing

There is a sufficient condition that needs exponential control at **only one time end**. It also controls the internal momentum integral needed to pass from a retarded response to vacuum-normalized time-ordered amplitudes. I give a local quantum-field background realizing two-sided control below.

Take $`p\cdot x=p^0t-\mathbf p\cdot\mathbf x`$, and use $`(\partial_t^2+h^2)\phi=J\phi`$ with $`h=\sqrt{-\nabla^2+m^2}`$, $`m>0`$. A change of sign of the coupling just replaces $`J`$ by $`-J`$. Work in three spatial dimensions in the Gaussian probe theory. As in [the source, Eqs. (3.6)–(3.15)](https://arxiv.org/pdf/2603.17903), the first leg is on shell, and the second spatial momentum is real and fixed throughout.

## Sufficient hypotheses

Let $`J`$ be real and regular enough for the linear evolution, for example smooth, and let $`\|J_t\|_p`$ denote spatial norms. For some $`a>0`$, $`b\ge0`$ assume

```math
\int_{\mathbb R}\|J_t\|_\infty\,dt<\infty,\qquad
 \int_{\mathbb R}e^{a(-t)_++b(t)_+}
          (\|J_t\|_1+\|J_t\|_2)\,dt<\infty. \tag{1}
```

For $`z=p_2^0`$ the subtracted retarded response is holomorphic in

```math
-b<\operatorname{Im}z<a
```

and continuous up to the real axis when $`b=0`$. The same holds for the time-ordered amplitudes if the in/out map is implementable on the probe Fock space and its vacuum phase is fixed. The criterion is sufficient, with no assertion of maximality. An arbitrarily shallow upper arc from $`E_2`$ to $`-E_2`$ suffices provided the segment and arc are within the effective theory's validity. The other endpoint is $`-\widetilde p_2`$ with $`\widetilde p_2=(E_2,-\mathbf p_2)`$. The path is off shell.

## Retarded response

After one LSZ reduction, the incoming mode is $`u_k(x)=\langle{\rm in}|a(k)\phi_H(x)|{\rm in}\rangle`$, a negative-frequency incoming plane wave $`u_k^0=e^{ik\cdot x}`$ in invariant normalization. The reduced Fourier integral is

```math
R(k,z,\mathbf p_2)=i\int dt\,d^3x\,
       e^{izt-i\mathbf p_2\cdot\mathbf x}J(t,\mathbf x)u_k(t,\mathbf x). \tag{2}
```

This uses the equation of motion **after** reducing leg one, so the pole-free source in (2) already has the free forward part removed. One can carry out that reduction first for packets by Green's identity on finite time slices and then take the scattering limits. The following estimates justify those limits.

Write $`u_k=u_k^0+w`$. The exact Volterra equation is

```math
w(t)=\int_{-\infty}^t \frac{\sin h(t-s)}h J_s(u_k^0+w)(s)\,ds .
```

Since $`\|\sin(hs)/h\|\le 1/m`$, iteration or Gronwall gives

```math
\sup_t\|w(t)\|_2\le C=
 m^{-1}\left(\int\|J_s\|_2ds\right)
             \exp\left(m^{-1}\int\|J_s\|_\infty ds\right).
```

In particular $`\|J_tu_k\|_1\le\|J_t\|_1+C\|J_t\|_2`$ and $`\|J_tu_k\|_2\le\|J_t\|_2+C\|J_t\|_\infty`$. The second bound is integrable, allowing the sine integral to split into outgoing free waves with vanishing remainder. The first gives absolute convergence of (2), including the prescribed real boundary values. On a compact substrip the remaining exponential slack controls arbitrary powers of $`t`$ in complex differentiation. This proves holomorphy. The sign of the weight follows from $`|e^{izt}|=e^{-t\operatorname{Im}z}`$. Retardation of a two-time kernel alone controls a relative time, whereas here the Fourier variable couples to an absolute time.

Denote the invariant one-particle space by $`\mathcal H=L^2(d\Phi_k)`$ with $`d\Phi_k=d^3k/((2\pi)^3 2E_k)`$. For incoming packet coefficients $`f\in\mathcal H`$, Plancherel gives $`\|u_f^0(t)\|_2\le (2m)^{-1/2}\|f\|_{\mathcal H}`$. The same Volterra estimate now gives $`\sup_t\|u_f(t)\|_2\le C_m\|f\|_{\mathcal H}`$, with $`C_m`$ finite. Hence the pairing of (2) with $`f`$ is bounded by

```math
C_m\|f\|_{\mathcal H}\int dt\,e^{-t\operatorname{Im}z}\|J_t\|_2 .
```

It follows by duality, with the same estimates on derivatives, that $`R(\cdot,z,\mathbf p_2)`$ is a holomorphic **Hilbert-space column**. This stronger conclusion will control crossing of the in-out amplitudes. On shell the standard endpoint reductions give

```math
R(k,p_2)=\beta(p_2,k),\qquad
 R(k,-\widetilde p_2)=\delta_\Phi(k-\widetilde p_2)-\alpha(\widetilde p_2,k)^* .
```

The difference on the right is one object. A momentum delta by itself has not been continued.

## Time ordering and the intermediate integral

Write $`b=\alpha a+\beta a^\dagger`$, $`v=\langle{\rm out}|{\rm in}\rangle`$, and $`W(p,k)=\langle{\rm out}|b(p)a^\dagger(k)|{\rm in}\rangle`$. Use the bounded bosonic symplectic transformation from the scattering evolution. Boundedness in the free one-particle norm follows also by passing to the interaction picture, whose generator blocks have norm at most $`\|J_t\|_\infty/(2m)`$. Canonical commutation relations give $`\alpha^\dagger\alpha\ge I`$, $`\alpha\alpha^\dagger\ge I`$, so $`\alpha`$ has bounded inverse. The in-out hypothesis makes $`W`$ meaningful and gives $`|v|>0`$ for the implemented homogeneous linear bosonic transformation. In fact

```math
W=v(\alpha^\dagger)^{-1}.
```

To see this, $`\langle{\rm out}|bb|{\rm in}\rangle=W\beta^T`$. Using the inverse transformation for $`a^\dagger`$ then gives $`W=v\alpha-W\beta^T\bar\beta`$, and $`I+\beta^T\bar\beta=\alpha^\dagger\alpha`$.

Since $`\phi_H|{\rm in}\rangle`$ is an incoming one-particle vector after smearing, the one-leg reduction of the time-ordered product in Eq. (3.12) of the source gives exactly

```math
T(\cdot,z,\mathbf p_2)=W R(\cdot,z,\mathbf p_2). \tag{3}
```

Boundedness and the column estimate prove convergence in packets. Even for fixed $`p_1`$, the row of $`(\alpha^\dagger)^{-1}-I=-(\alpha^\dagger-I)(\alpha^\dagger)^{-1}`$ belongs to $`\mathcal H`$. Indeed the column of $`\alpha-I`$ for a single plane wave is square integrable by the outgoing mode expansion above and the integrable $`L^2`$ bound on $`J_tu_k`$ (or its conjugate). Projection onto free coefficients involves a bounded $`h^{-1/2}`$ in flat momentum measure. Thus the nonidentity piece of (3) converges by Cauchy–Schwarz and the identity piece is (2). The positive endpoint is the pair amplitude $`W\beta^T`$. The crossed endpoint is $`W-W\alpha^\dagger=W-vI`$, exactly the one-to-one amplitude with the vacuum-weighted forward term subtracted. Dividing by $`v`$ gives the corresponding normalized statement.

## An infinite-time QFT-generated example

Take four independent free real massless background fields $`\chi_j`$ in coherent shifts of the vacuum with profiles

```math
\langle\chi_j\rangle=A g^{-1/4}\exp[-\lambda(t-\mathbf n_j\cdot\mathbf x)^2],
 \qquad \lambda>0 ,
```

where the $`\mathbf n_j`$ are unit tetrahedral directions. These are exact wave-equation solutions. The plane-front shifts can be defined as states on the local free-field algebra by c-number translation. They have finite local energy density, with infinite transverse extent individually. No assumption of finite total background energy in a single vacuum Fock vector is being made. For the local Wick product $`f=:\!\chi_1\chi_2\chi_3\chi_4\!:`$ the Gaussian-probe limit gives

```math
J=g\langle f\rangle=A^4\exp[-4\lambda(t^2+|\mathbf x|^2/3)] .
```

Here $`\sum\mathbf n_j=0`$ and $`\sum\mathbf n_j\mathbf n_j^T=4I/3`$. Couplings to terms with $`j`$ fluctuation fields scale as $`g^{j/4}`$ at fixed background profile, in the sense of fixed smeared observables. This is a local unitary free background sector with an effective probe coupling. The example satisfies (1) for arbitrary finite $`a,b`$ and the probe transforms are entire within the mathematical Gaussian model.

For clarity one can verify implementability in this example. In flat momentum normalization the free interaction-picture blocks are proportional, up to free phases and conjugations, to $`B=h^{-1/2}J_t h^{-1/2}`$. They are integrable in Schatten class four. Indeed in $`\operatorname{Tr}(B^4)`$ the four Gaussian kernels depend on momentum differences. Integrate first over the common momentum. Hölder bounds the product of the four translated $`E^{-1}`$ factors by $`\|E^{-1}\|_4^4<\infty`$ in three dimensions. The remaining three difference integrals converge and the time factor is Gaussian. Every Dyson term of order at least two is therefore Hilbert–Schmidt by Schatten Hölder, with a summable ordered exponential bound. The first-order off-diagonal kernel is proportional to

```math
\widehat J(E_p+E_k,\mathbf p+\mathbf k)/\sqrt{E_p E_k},
```

which is square integrable by the Gaussian energy decay. Thus $`\beta`$ is Hilbert–Schmidt, the [bosonic implementation criterion](https://arxiv.org/abs/2204.13407). An overall vacuum phase can be chosen for the implementer and cancels in normalized amplitudes. This example gives both continuations without compact temporal support. The argument supplies sufficient conditions and does not infer exponential time localization from microscopic unitarity alone.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
