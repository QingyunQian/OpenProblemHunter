# A slow-field counterexample to the smeared restricted focusing condition

**No, with the smearing convention in the question.** The future inequality fails even in three spacetime dimensions, with a free minimally coupled scalar in a coherent state. This disproves the proposed pair. It does not require a failure of the companion inequality on its own.

The distinction that matters is between a zero of the **average** and vanishing on every generator of the averaging patch. I exhibit a zero of the average with strictly positive averaged derivative. The construction works for smooth nonnegative compactly supported even kernels, at lengths much larger than the higher-curvature scale and much smaller than the variation scale of the data. It also works for a kernel of fixed proper width transported with its center.

## 1. Null evolution

Use Jordan-frame metric gravity with the renormalized tree action
$$
 \frac{1}{16\pi G}\int\sqrt{-g}\, f(R),\qquad
 f(R)=R+\alpha R^2,\quad \alpha>0,\quad F=f'(R)=1+2\alpha R .
$$
Take this specific function, with no independent cubic or other tree couplings. We will keep the square of a correction. Truncating a general theory at first order in $\alpha$ would not suffice. Choose $F>0$. The additional scalar has positive kinetic term and positive mass squared around the flat background.

The geometric entropy is $\int F\,ds/(4G)$ on the edge, including for nonstationary cuts, since there is no extrinsic term for $f(R)$ in [Dong, §3.3.1](https://arxiv.org/pdf/1310.5713). Let $k$ be the outgoing affine null tangent, primes denote differentiation along it, and $\theta$ denote the ordinary geometric expansion. A transverse curve has no shear. For the geometric part,
$$
 \Theta_g=F\theta+F',\quad
 F R_{kk}-F''=8\pi G\langle T_{kk}\rangle,\quad
 \theta'=-\theta^2-R_{kk}.
$$
Consequently
$$
             \Theta_g'=-F\theta^2+\theta F'-8\pi G\langle T_{kk}\rangle .
                                                                    \tag{1}
$$
These formulas use the expansion per unit Jordan area specified in the question. Dividing it by an extra factor of $F$ before testing the inequality would change the test.

Write $\Phi=\sqrt{8\pi G}\,\langle\phi\rangle$ for the rescaled classical profile of the massless scalar. At leading semiclassical order $8\pi G\langle T_{kk}\rangle=(k\Phi)^2$. Section 4 addresses the entropy and the semiclassical expansion. We first give exact classical Cauchy data.

## 2. An admissible cut

Use a local patch in units in which the macroscopic scale is one. At a cut with proper coordinate $y$ prescribe
$$
 F=1,\quad F'=p(y)=-4\alpha\epsilon^2 y,\qquad k\Phi=0,\quad
 \theta=b p(y),\qquad b=1/6 .                                      \tag{2}
$$
The small parameter $\epsilon$ controls source amplitude. These are compatible with the gravitational constraints and the slowly varying branch of the scalar curvature. The details below are useful since arbitrarily exciting the heavy extra scalar near the cutoff could otherwise mimic this effect.

Use the equivalent Einstein variables $\hat g=F^2 g$ in dimension three. In units of $1/(16\pi G)$ the Lagrangian is
$$
 \sqrt{-\hat g}\left[\hat R-2(\hat\nabla\log F)^2
       -\frac{(F-1)^2}{4\alpha F^3}-F^{-1}(\hat\nabla\Phi)^2\right].
$$
This follows by introducing $F R-(F-1)^2/(4\alpha)$ and conformally rescaling. In this second-order Einstein system we can specify the two scalar fields and their normal derivatives independently. Choose a spacelike initial surface with metric $dx^2+B(x,y)^2dy^2$, unit future normal $n$, and extrinsic curvature $K=\frac12{\cal L}_n\hat q$ in Gaussian coordinates. Let $u=(t-x)/\sqrt2$, $v=(t+x)/\sqrt2$ in those coordinates. Specify the values and first $t$ derivatives on $t=0$ by the polynomials
$$
 \Phi=\epsilon\psi,\qquad F=1+2\alpha\epsilon^2 T,\qquad
 \psi=u+v^2 y/2,\qquad T=-2vy+v^4/4 .                              \tag{3}
$$
These are initial data only. Set $K_{xx}=0$ and prescribe at $x=0$
$$
       B=1,\quad B_x=0,\quad K_{xy}=0,\quad
                      K_{yy}=\sqrt2(1+b)p(y).
$$

For completeness, the Einstein Hamiltonian and two momentum constraints locally determine the remaining functions. The scalar curvature of the initial metric is $-2B_{xx}/B$. The other terms in the Hamiltonian constraint involve only $B,K$ and the scalar data. In the momentum constraint $\hat D_j K^j{}_i-\partial_i\operatorname{tr}K$ the $x$ equation contains $-B^{-2}\partial_x K_{yy}$, and the $y$ equation contains $\partial_x K_{xy}$. Other terms involve no normal-to-the-cut derivatives of the unknown $K$ components. The sources use the assigned field data. With $B_x$ as another unknown this is a first-order analytic Cauchy system in $x$, with tangential first derivatives allowed. Cauchy–Kowalevski gives a solution near the cut. At zero amplitude it is flat. The initial-data equations are regular uniformly for small $\alpha$, since the potential on the initial data is $O(\alpha\epsilon^4)$. One can thus use a fixed smaller neighborhood. Local Einstein–scalar Cauchy evolution gives the spacetime, or restrict to a globally hyperbolic development of a smaller open initial patch. Only an interior subarc is tested. The cut $x=t=0$ bounds the side $x<0$ of the initial surface.

Take $k=(n+\partial_x)/\sqrt2$ at the cut and extend by Jordan affine geodesics. There $F=1$, $kF=p$, $k\Phi=0$, and the Einstein expansion is $(K_{yy}+B_x)/\sqrt2=(1+b)p$. Since the transverse Einstein length is $F$ times the Jordan length, $\theta=\hat\theta-k\log F=bp$ there. This proves (2) exactly.

### Long wavelengths

In these units choose $\sqrt\alpha\ll1$. At fixed $\alpha$ the small-amplitude solution has metric $\eta+O(\epsilon^2)$ and $\Phi=\epsilon\psi+O(\epsilon^3)$ on a smaller macroscopic patch, since $\Box_\eta\psi=0$. The trace of the Jordan equation gives
$$
          (1-8\alpha\Box)R-\alpha R^2=(\nabla\Phi)^2 .
$$
In flat coordinates $ds^2=-2du\,dv+dy^2$ we have $(\nabla\psi)^2=T$ and **$\Box_\eta T=0$**. Thus $R=\epsilon^2 T+O_\alpha(\epsilon^4)$ by (3) and uniqueness in the linearized trace equation. In particular there is no free massive oscillation in the leading curvature. The leading Ricci tensor is also slow, since it is given by the scalar gradients and the second derivatives of this curvature in the metric equations. In three dimensions it determines all the curvature.

More precisely, for each fixed positive $\alpha$, small-data local hyperbolic evolution about the flat solution exists on any fixed smaller domain of dependence for sufficiently small $\epsilon$, with smooth dependence in each required finite derivative norm. This follows by ordinary wave energy estimates in harmonic gauge for the Einstein system with smooth positive target metric near $F=1$. Constants may depend on $\alpha$. Thus for any prescribed finite number of derivatives we can take $\epsilon$ so small that the higher-order remainder in the curvature and those derivatives is smaller than $\epsilon^2$ in macroscopic units. One may let that number increase as $\alpha$ decreases. All geometric scales can be made long in the derivative expansion. The violation uses only the exact initial jets (2), with the leading nonzero order coming entirely from smooth polynomials. It uses no cutoff-scale initial profiles or large derivatives of a heavy oscillation.

## 3. Smearing

Choose the hierarchy
$$
           \sqrt\alpha\ \lesssim\ \ell_{\rm cut}\ll w\ll 1 .
$$
The gravitational couplings are fixed independently of the Planck scale, which can be taken much shorter still. Use a normalized smooth even nonnegative kernel supported in $|y|<w$, with positive second moment $\mu_2$. Denote its average by brackets. Move the cut with unit affine speed in a neighborhood containing the support. It can taper off nonnegatively on the macroscopic scale. Start slightly to the past so the cuts tested are at positive deformation parameters. Write $\lambda=0$ locally for the cut in (2).

At leading semiclassical order
$$
         \Theta=(1+b)p,\qquad \Theta'=b(1-b)p^2 .
$$
Hence
$$
         \langle\Theta\rangle=0,\qquad
         \langle\Theta'\rangle
                 =\tfrac5{36}(4\alpha\epsilon^2)^2\mu_2>0.           \tag{4}
$$
This directly violates the inequality for smeared quantities, using the same smearing for the hypothesis and conclusion. It also gives the derivative of the average with fixed generator labels and initial weights.

If the kernel is held fixed in proper distance on each displaced cut, let $Y(\lambda,y)$ be signed distance from the central generator. At zero, $Y=y$ and
$$
       \partial_\lambda Y=\int_0^y\theta(z)\,dz .
$$
The derivative at fixed $Y$ therefore gives
$$
        \Theta'-(\partial_y\Theta)\int_0^y\theta(z)\,dz
          =\left[b(1-b)-\frac{b(1+b)}2\right]p^2
          =\tfrac1{24}p^2 .                                       \tag{5}
$$
This again has strictly positive average. A fixed label kernel with evolving normalized area measure would add $\langle\theta\Theta\rangle$ at the zero, also positive. No choice among these averaging conventions removes the sign in this example.

## 4. Semiclassical interpretation and exact zero

Take a free, minimally coupled massless quantum scalar in a regular Gaussian Hadamard state with a coherent displacement by the classical solution $\Phi/\sqrt{8\pi G}$. In the free theory the stress expectation splits into the classical stress and the reference expectation, assuming zero reference mean. The entropy is independent of the coherent displacement on **each** cut. With a regulator the translation on Cauchy data factors into translations on the two sides, or one may use that the restricted Gaussian covariance is unchanged. State-independent local subtractions are unchanged too. See [Varadarajan](https://arxiv.org/pdf/1602.00106). Local profiles can be extended away from the tested patch, or defined as coherent shifts of the local free field algebra.

Work in the usual semiclassical expansion of the question, with fixed renormalized tree couplings and a fixed number of matter fields. Take $\alpha,w,\epsilon$ first, then $G$ small. The rescaled quantum expansion and its smeared derivative differ from the tree values by $O(G)$, including stress and metric response. In detail, the residual renormalized stress is order one on the fixed background and enters the gravitational equation multiplied by $G$. The leading coherently displaced field already solves its classical equation with backreaction. At the next order one solves the linearized Einstein–scalar equations in the above variables with the conserved residual source. There is no factor $1/G$ in that linearized initial-value problem. The entropy term and its differentiable smeared variations are also order one before the explicit $4G$. All such order statements are local at fixed macroscopic data and cutoff. The differentiability of the smeared entropy variations is the regular semiclassical setting in which the proposed inequalities are defined. The positive effect may be small, but it is of order $G^0$ and cannot be canceled by any finite next-order coefficient.

In particular the zero is not required to persist at exactly the same coordinate cut. For fixed initial weights, (4) is a **simple zero** of the averaged expansion as a function of the cut parameter. The same holds for proper-width averaging by (5). The zero moves by $O(G)$ under a regular semiclassical correction by the implicit function theorem, or can be imposed order by order since the leading derivative is nonzero. At that zero the smeared derivative remains strictly positive. This is a counterexample at leading order in semiclassical gravity and persists under regular small corrections. It makes no assumption of a nonperturbative completion of semiclassical gravity.

## Scope

The example is specific to the listing's requirement of a smeared zero. In the same model, at a pointwise geometric zero one has $F'=-F\theta$, and the first two terms of (1) then sum to $-2F\theta^2$. There is no contradiction with this pointwise observation, or with a hypothesis requiring pointwise zeros throughout the smearing support. The mixed term survives because large positive and negative contributions to $\Theta$ may average to zero even with slowly varying data.

For the original proposal see [Shahbazi-Moghaddam](https://arxiv.org/abs/2212.03881). The earlier [challenge on this listing](https://github.com/OpenRSI-Foundation/physics-commons/issues/7255) concerned an unsmeared Gauss–Bonnet obstruction. The present three-dimensional matter-supported example uses neither that obstruction nor sub-cutoff resolution. For context see the [quadratic-gravity cutoff analysis](https://arxiv.org/abs/2405.01296) and [recent work on subleading state dependence](https://arxiv.org/abs/2612.39793).
