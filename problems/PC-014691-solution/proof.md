# Positive invariant exclusion radius is incompatible with two-particle Dirac evolution

**Result.** For $`\alpha>0`$ there is no such smooth quantum evolution, in particular in three spatial dimensions. The obstruction uses common Cauchy surfaces only. It does not require independently chosen surfaces for the particles, exchange symmetry, a pointwise ansatz for the boundary condition, or Lorentz covariance of that condition. The dimension-one negative result in the source used characteristics specific to that case. Here the transverse Dirac derivatives are retained as operators and estimated weakly.

## Precise scope

We use the usual meaning of a well-posed smooth two-particle wave-function evolution.

1. The solutions form a linear space (even real linearity suffices), smooth up to the boundary near the equal-time slice. Time evolution admits smooth compactly supported data in the strict interior on a flat Cauchy slice. The same holds with fermionic antisymmetry imposed. Only data **vanishing on an entire collar** of the exclusion boundary will be tested. The initial time may be chosen freely, as for a Cauchy evolution, or one can use time-translation invariance. We only need solutions on the short windows used below, as provided by evolution on the domain in the question.
2. Probability is the integrated Dirac tensor current of these two particles, with no extra boundary measure or other particle sector. It has the same value on all common spacelike Cauchy surfaces. Flat slices and arbitrarily small smooth compactly supported changes of them suffice.

Thus this is a no-go for the standard quantum problem. It does not rule out selecting a special subspace by nonlocal constraints on data far from the boundary, adding new state variables carrying probability, or abandoning superposition. In fact the same obstruction applies to a nonlinear prescription differentiable at the vacuum with smooth linearized solutions and norm convergence on the surfaces: apply the proof to its derivative. The vacuum itself is zero by probability conservation, and dividing the norm identity for data $`\epsilon f`$ by $`\epsilon^2`$ gives the identity for the derivative.

## 1. A necessary boundary identity from disjoint variations

Let $`A^0=I`$ and $`A^i`$ be the Hermitian Dirac velocity matrices, with $`\{A^i,A^j\}=2\delta_{ij}I`$ for spatial indices. Use subscripts 1 and 2 for tensor factors. Write


```math
j^{\mu\nu}=\psi^\dagger A_1^\mu A_2^\nu\psi,\qquad
 Q=|x-y|^2-(t_1-t_2)^2-\alpha^2 .
```


The two divergences vanish separately in the interior. For a graph $`t=T(x)`$ the future surface covector times area is $`(1,-\nabla T)\,dx`$. Integrate the contraction with both such covectors over $`Q>0`$ at $`t_1=T(x),t_2=T(y)`$.

Fix a flat slice $`t_0`$. Vary it to $`T=t_0+\epsilon f+\eta g`$, where $`f,g`$ are supported in small **disjoint** spatial balls $`U,V`$. These are Cauchy surfaces for small parameters. Form the rectangular difference of probabilities (both changes minus each singly plus neither). Only $`U\times V`$ and $`V\times U`$ contribute. On $`U\times V`$ combine them by using the doubled spinor


```math
\Psi(t_1,x,t_2,y)=\big(\psi(t_1,x,t_2,y),\
 S\psi(t_2,y,t_1,x)\big)
```


with $`S`$ interchanging the two spin factors. All matrices now act on both summands, and $`J`$ denotes the summed current. This handles the fact that the surface is common even for distinguishable particles.

Put $`L^{\mu\nu}=\mathbf 1_{Q>0}J^{\mu\nu}`$. Taking the mixed derivative at zero and integrating the spatial derivatives of $`f,g`$ by parts yields


```math
0=\int f(x)g(y)\,
 \left[\partial_{1\mu}\partial_{2\nu}L^{\mu\nu}\right]_{t_1=t_2=t_0}\,dx\,dy. \tag{1}
```


In detail, before integration by parts the terms are $`fg\,\partial_{t_1}\partial_{t_2} L^{00}`$, $`-f_i g\,\partial_{t_2} L^{i0}`$, $`-f g_j\,\partial_{t_1}L^{0j}`$ and $`f_i g_j L^{ij}`$, with subscripts denoting derivatives. These distributional operations are legitimate using any smooth local extension of the interior trace: the spatial defining function has nonzero gradient at $`Q=0`$ near the flat slice. Equivalently take $`Q`$ as one integration coordinate there. The rectangular difference localizes before differentiation, so no derivative at spatial infinity is needed.

Product tests separate distributions on $`U\times V`$. The only coefficient of $`\delta'(Q)`$ in (1) is
$`(\partial_{1\mu}Q)(\partial_{2\nu}Q)J^{\mu\nu}`$, which must vanish on the boundary. Indeed in the $`Q`$ coordinate test with a factor $`Q`$ to isolate this leading term from surface deltas (the interior double divergence vanishes). At equal times both time derivatives of $`Q`$ vanish. With $`n=(x-y)/|x-y|`$, define $`A=A_1\cdot n`$ and $`B=A_2\cdot n`$. As $`\alpha>0`$ permits disjoint balls about **every** boundary pair, we obtain


```math
\boxed{\Psi^\dagger AB\Psi=0\quad\text{at equal times and } |x-y|=\alpha.} \tag{2}
```


The multiplier in (1) here is $`-4\alpha^2`$. A test using only parallel flat slices would miss (2).

## 2. Characteristic and propagating traces

Use the equal-time doubled spinor $`u(t,s,z)`$, where $`s=|x-y|-\alpha\ge0`$ and $`z`$ denotes center $`(x+y)/2`$ and local angular coordinates of $`n`$. In a compact patch and small collar the physical volume is uniformly comparable with $`ds\,dz`$. The two free equations summed at equal time give


```math
\partial_t u + M(z)\partial_s u + L(s,z,\partial_z)u=0,\qquad M=A-B . \tag{3}
```


Here $`L`$ is first order tangential with smooth coefficients up to $`s=0`$: the center term is $`(A_1+A_2)\cdot\nabla_{\rm center}/2`$ in vector notation, and the angular term comes with $`1/(\alpha+s)`$. Let $`P_0,P_-,P_+`$ be the smooth orthogonal projections onto speeds $`0,-2,2`$ of $`M`$. Since $`A,B`$ are commuting involutions,


```math
P_0=(I+AB)/2,\qquad P_\mp=(I\mp A)(I\pm B)/4 .
```


Both signs occur for a single particle for $`d>1`$ by anticommutation with a transverse matrix. In particular the speed $`-2`$ space is nonzero. Write the trace at $`s=0`$ as $`Z=P_0 u`$ and $`R=(P_-+P_+)u`$. Identity (2) is exactly


```math
|Z|^2=|R|^2. \tag{4}
```


We give the local consequence of superposition carefully. At each $`(t,z)`$ consider the finite-dimensional subspace of doubled traces of **all** solutions. Pick a point of maximal dimension and choose solutions giving a basis there. On a smaller open spacetime patch their traces remain independent, hence span at every point. Both projections of this basis are independent by (4) for all linear combinations. Smooth left inverses of the two projected matrices, for instance via their Gram matrices, give fixed smooth matrices $`N,H`$ on the patch such that for **every** solution


```math
R=N(t,z)Z,\qquad Z=H(t,z)R . \tag{5}
```


For a real linear space use real and imaginary coordinates. If the maximal rank is zero both maps can be zero. In particular no smooth dependence of a postulated boundary operator is being assumed. Project (3) onto the zero speed at the boundary. There is no normal derivative in that equation. Substituting $`u|_{s=0}=(I+H)R`$ gives


```math
\partial_t Z=\mathcal B(t,z,\partial_z)R \tag{6}
```


for a fixed smooth first-order tangential operator. Choose initial time inside this patch, relabel it 0 and work on a smaller precompact patch. All constants below are independent of the initial packet and of the short time $`T`$.

## 3. Two weak estimates

Normalize the original initial datum to have norm one. Conservation on flat slices bounds the doubled $`L^2`$ norm by $`\sqrt2`$ at every time. We use Euclidean $`ds\,dz`$ locally, absorbing the smooth volume comparison into constants. For a smooth test $`h(t,z)`$ compact in the smaller spatial patch, suppose for $`0\le t\le T`$ that


```math
|h|+|\nabla_z h|\le C T,\qquad |\partial_t h|\le C .
```


Then


```math
\left|\int_0^T\!\!\int h^\dagger R\,dz\,dt\right|\le C' T^{3/2}. \tag{7}
```


Indeed test (3) on $`s>0`$ against
$`\chi(s/T) M h/4`$, with smooth $`\chi(0)=1`$ supported in $`[0,1)`$ on the half-line. The normal boundary term is the desired pairing up to sign since $`M^2/4=P_-+P_+`$. The test has spatial $`L^2`$ norm $`O(T^{3/2})`$, including at both endpoint times. Each derivative has spatial norm $`O(\sqrt T)`$ uniformly in time. Integrating by parts and using just the bulk norm bound proves (7). No estimate of solution derivatives or of strong trace norms is being used.

For data supported away from the boundary $`Z(0)=0`$. For **any** smooth test $`a_T(t,z)`$ with the same compact spatial support and uniformly bounded spatial derivatives through order two, (5)–(6) give


```math
\int_0^T\!\!\int a_T^\dagger R\,dz\,dt
 =\int_0^T\!\!\int
 \left[\mathcal B(\tau)^*
 \int_\tau^T N(t,z)^* a_T(t,z)\,dt\right]^\dagger R(\tau,z)\,dz\,d\tau . \tag{8}
```


Here $`*`$ on the differential operator means the formal spatial adjoint. This is integration in time from the zero initial trace followed by exchanging the integrals. The bracket satisfies all test bounds for (7), since differentiating the lower endpoint costs only a bounded spatial test. Thus the left side of (8) is $`O(T^{3/2})`$ **without** the small factor $`T`$ in its test. Use real pairings throughout if necessary.

## 4. An incoming packet contradicts (8)

Take a nonzero smooth compactly supported spinor $`p(z)`$ of speed $`-2`$ on a still smaller patch, obtained by projecting a fixed vector and applying a cutoff. Choose the patch disjoint from its exchange image. Use $`p`$ in the first summand of the doubled test and zero in the other. Let $`f`$ be a nonzero real smooth bump supported in $`(1/4,3/4)`$. For the original first component prescribe initial data


```math
u_{\rm first}(0,s,z)=c_T T^{-1/2} f(s/(2T))p(z)
```


on the patch and zero elsewhere, with the exchanged copy outside the patch if antisymmetry is required. The normalizing $`c_T`$ is bounded above and below by positive constants by the volume comparison. These are compatible compact interior data for every $`T>0`$ small.

Test (3) now with $`W=f((s+2t)/(2T))p(z)`$ in that summand. It vanishes at $`t=T`$ and satisfies $`(\partial_t+M\partial_s)W=0`$ exactly. Only the tangential adjoint contributes in the bulk after integration by parts. It has spatial norm $`O(\sqrt T)`$ since the differentiated variable is $`z`$, so that bulk term is $`O(T^{3/2})`$. With $`a_T=W|_{s=0}`$ and $`M W=-2W`$ we obtain


```math
2\int_0^T\!\!\int a_T^\dagger R\,dz\,dt
 =\int W(0,s,z)^\dagger u(0,s,z)\,ds\,dz+O(T^{3/2}).
```


The right side has leading term $`2c_T\sqrt T\int f^2\int |p|^2`$, strictly bounded below by a positive constant times $`\sqrt T`$. The left side is $`O(T^{3/2})`$ by (8). This is impossible as $`T\downarrow0`$.

The obstruction occurs before specifying how to reflect the incoming wave. It uses both the positive distance separating the two surface variations and the bounded angular coefficients at that distance. Neither step transfers to a coincidence-boundary model by simply substituting $`\alpha=0`$.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
