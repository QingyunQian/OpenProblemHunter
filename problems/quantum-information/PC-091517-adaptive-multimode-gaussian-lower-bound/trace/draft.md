# First draft of sections 1–3

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## 1. Statement and strategy

The answer is **yes**. For example, take any fixed $0<\epsilon<1/2$. Along the sequences of the question, protocols with at most
$$
 N=\lfloor n\log\log(E)/64\rfloor
$$
copies have average success probability tending to zero for the prior below. This suffices for the worst-case lower bound. All logarithms are natural.

The one-mode result of Chen et al. controls the growth of information by averaging a single measurement over a hidden rotation. Here the hidden variable is a real symmetric **matrix**. A direct iteration over adaptive measurements would lose the desired factor of $n$. Instead group consecutive batches into blocks. Even inside a block the chosen seed and batch size may use all previous classical outcomes.

For each measurement we have a positive matrix quantifying sensitivity, with a bounded scalar primitive for its trace in any data-independent positive direction. We will integrate its derivative against a history density. In a block with fewer than $n$ copies, a matrix perturbation which annihilates every earlier latent position vector in the block costs nothing in those earlier likelihoods. This controls sensitivity on the orthogonal complement of their span. We then omit one earlier batch at a time from the annihilation requirement. The cost of this omission is bounded by the **first** estimate. The resulting projections control all directions, with a random factor that has a polynomial second moment. Using a fractional moment avoids having to differentiate that random factor.

## 2. Prior and observation law

Set $\delta=n/E<1$ and take a real symmetric $n\times n$ matrix $H$ with independent upper-triangular coordinates of density $n f(nh)$, where $f$ is the probability density proportional to $(1-u^2)^2$ on $[-1,1]$ and zero off it. Write $\pi$ for this prior. Its log derivative has polynomial first absolute moment, since $\int |f'|<\infty$. Also $\|H\|_{\mathrm{op}}\le1$. Here $H$ denotes the unknown matrix, distinct from the energy operator in the question. Take the pure state with position wavefunction
$$
 \psi_H(q)=(\delta/\pi_{\rm circ})^{n/4}
 \exp(-\delta |q|^2/2+i q^\top H q/2),
$$
where $\pi_{\rm circ}$ is the circle constant. Its centered Wigner law, after multiplying both position and momentum coordinates by $\sqrt{2\delta}$, is
$$
 (x,Hx+\delta z),\qquad x,z\ {\rm independent}\ N(0,I_n).
$$
This follows either by the Gaussian Fourier integral or by the momentum shear of a squeezed vacuum. The energy is $(n+\operatorname{tr} H^2+n\delta^2)/(4\delta)\le E$.

We use the joint Gaussian measurement convention of Chen et al., §4, with position coordinates ordered first and copies grouped inside each half. In these units the observation on $m$ copies is the concatenated Wigner sample plus independent Gaussian noise of covariance $M$ satisfying $M+i\delta\mathcal J\succeq0$, with $\mathcal J$ the standard symplectic matrix. Thus the covariance convention in the reference, in which vacuum covariance is the identity, becomes $M=\delta W$ for their seed $W$. Known translations and changes of output coordinates can be undone or simulated classically. It suffices to consider finite pure seeds. Indeed by Williamson reduction every finite seed dominates a pure one, and the difference is independent classical noise. All auxiliary randomness can be drawn in advance and fixed for the proof. Ideal homodyne limits are addressed in §8.

Let $d=nm,\ F=I_m\otimes H,\ L=\binom{I_d}{F},\ J=\binom{0}{I_d}$. For a batch write
$$
 Y=Lx+\eta,\quad x\sim N(0,I_d),\quad \eta\sim N(0,Q),\quad
 Q=M+\delta^2 JJ^\top,\quad C=LL^\top+Q.                      \tag{1}
$$
Here $x$ stacks the $m$ latent positions and is independent of $\eta$. Neither variable is given to the protocol. At each node $d$ and the whole seed may depend measurably on the outcome history. Conditional on $H$ and this history, $Y\sim N(0,C)$. Precision about the distinction between $Q$ and $C$ will be important.

Write a pure seed as
$$
 M=\begin{pmatrix}P&P Z\\ ZP& ZPZ+\delta^2P^{-1}\end{pmatrix},
 \qquad P\succ0,\quad Z=Z^\top .
$$
The parametrization follows from $M\mathcal J M=\delta^2\mathcal J$ by taking the upper-left block to be $P$. In particular, $P,Z$ need not be block diagonal across copies. Set $D=P(I+P)^{-1}$. The Schur complement of the upper-left block in $C$ is
$$
 S=(F-Z)D(F-Z)+\delta^2 D^{-1},\qquad J^\top C^{-1}J=S^{-1}.    \tag{2}
$$
For instance the noise-free part of the momentum is $Z$ times the observed position plus $(F-Z)x$, and the conditional covariance of $x$ given the observed position is $D$.

For a real symmetric $K$ put $K^{[m]}=I_m\otimes K$ and
$$
 R(K)=\operatorname{tr}(S^{-1}K^{[m]}),\qquad R=R(I_n).
$$
This is positive on positive semidefinite matrices and $R\le d/\delta^2$. For a projection $K$, the Frobenius norm squared of $C^{-1/2}J K^{[m]}$ equals $R(K)$. The key primitive is
$$
 \Phi(H)=\operatorname{tr}\arctan\big(D^{1/2}(F-Z)D^{1/2}/\delta\big).
$$
For fixed seed,
$$
 |\Phi|\le \pi_{\rm circ}d/2,\qquad \partial_K\Phi=\delta R(K).    \tag{3}
$$
Indeed differentiate the trace of a scalar spectral function and cycle the two square roots around the inverse of $I+(D^{1/2}(F-Z)D^{1/2}/\delta)^2$. The result is (2) times $\delta$ with $S$ inverted. This identity is valid at repeated eigenvalues as well. Here $\partial_K$ means the derivative under $H\mapsto H+tK$, in symmetric coordinates. No transposed copies occur. The repeated perturbation $I_m\otimes K$ is positive for positive $K$.

## 3. Two ways to charge a history derivative

In estimates below $\mathcal P$ denotes an upper bound by a polynomial in $n,N+1$ with absolute coefficients and degree, independent of $\delta$, the protocol and the block number. It may increase from one inequality to the next. We specify the iteration separately to keep polynomial factors under control.

Fix a prefix of observations and consider the density at these **fixed** outcomes. Thus no derivative ever acts on the measurement choices. For each earlier batch $i$ write $x_i,Y_i,R_i$ etc. for (1)–(3) and put $z_i=C_i^{-1/2}Y_i$. Its conditional law given $H$ and the preceding history is standard normal. If we use the marginal density of $Y_i$, the absolute log derivative in any direction $\|K\|_{\rm op}\le1$ is bounded by
$$
 (|z_i|^2+\sqrt{d_i})\sqrt{R_i}.                              \tag{4}
$$
Indeed $L_i'=J_i K^{[m_i]}=:A$, $C_i'=AL_i^\top+L_i A^\top$. In the Gaussian log derivative the two terms after symmetry are a quadratic form and a trace of $C_i^{-1/2}AL_i^\top C_i^{-1/2}$. Use $\|L_i^\top C_i^{-1/2}\|_{\rm op}\le1$ and $\|C_i^{-1/2}A\|_F\le\sqrt{R_i}$. The trace bound uses rank at most $d_i$.

Alternatively retain $x_i$ in the density. Then it is a product of the standard normal density at $x_i$ and the $Q_i$-density at $Y_i-L_ix_i$. If $K$ annihilates all $m_i$ columns of the $n\times m_i$ position matrix obtained by unstacking $x_i$, the $H$ derivative of this factor is zero. If we must pay for one such batch, we take $K$ an orthogonal projection independent of $H,x_i$ at fixed outcomes and fixed other latent vectors. Use the vector field with components
$$
 \dot H=K,\qquad \dot x_i=u=-L_i^\top C_i^{-1}A x_i .            \tag{5}
$$
The divergence against the joint density divided by that density (including the ordinary divergence of $u$) is
$$
 \begin{aligned}
 &-x_i^\top u+(Y_i-L_i x_i)^\top Q_i^{-1}(A x_i+L_i u)
                      -\operatorname{tr}(L_i^\top C_i^{-1}A)\\
 &\hspace{1cm}=Y_i^\top C_i^{-1}A x_i-\operatorname{tr}(L_i^\top C_i^{-1}A).
 \end{aligned}                                                \tag{6}
$$
This uses $I-L_i L_i^\top C_i^{-1}=Q_i C_i^{-1}$. Its absolute value is at most
$$
 (|z_i|\,|x_i|+\sqrt{d_i})\sqrt{R_i(K)}.                       \tag{7}
$$
In particular we get the **marginal** sensitivity in this cost despite retaining the latent vectors. The trace in (6) is necessary.
