# The sharp square-root coefficient is a transverse drift minimum

Write $`Q_k=I-P_k` and use the Hilbert–Schmidt norm on matrices. All probes have unit norm. We give a geometry-only coefficient, a finite-error radial formula, a matching family of channels and an elementary specialization to two qubit probes.

[Mayer and Knill](https://arxiv.org/abs/1805.04491) give the small-loss estimate and the original fidelity optimization. The [scaling transition](https://www.trureturing.org/research/mayer-knill-infidelity-scaling/) and [Lin and Li](https://arxiv.org/abs/2611.40682) motivate the use of operators invisible to the transverse probe tests. The problem here is the optimal constant under individual constraints in the singular regime.

## 1. A fixed geometric invariant

Form the **complex linear space**


```math
\mathcal V=\{L:\mathrm{tr}\,L=0,\quad Q_k L\psi_k=0\ \text{for all }k\}.
```


Take lists $`L_j` in $`\mathcal V` with $`\sum_j\|L_j\|_2^2=d`, and put $`T=\sum_j L_j^\dagger L_j`. Allow all traceless Hermitian $`H`. Define


```math
\gamma=\min_{T,H}\max_k\|Q_k(-T/2+iH)\psi_k\|.
```


This is a small convex geometry problem. In an orthonormal basis $`F_a` of $`\mathcal V` use $`T=\sum_{ab}G_{ab}F_b^\dagger F_a` where $`G\succeq0` has trace $`d`. Indeed, factor $`G=\sum_j l_jl_j^\dagger` and take $`L_j=\sum_a (l_j)_a F_a`. At most $`\dim\mathcal V` jumps suffice. The remaining constraints are Euclidean norm bounds. Only a basis of eigenoperators and the rays enter this formula.

**Theorem.** For the spanning, connected probes in PC-15822 with $`\mathcal V\ne0`,


```math
0<\gamma<\infty,\qquad 1-F_{\min}(\varepsilon)=\gamma^{-1}\sqrt\varepsilon+o(\sqrt\varepsilon).
```


Thus the limsup is a limit. This optimization has no small parameter or channel variables.

For existence, a Hermitian matrix with every probe an eigenvector is scalar by connectedness and spanning. The maximum transverse norm therefore controls the size of traceless $`H` in finite dimension. The possible $`T` form a compact set, so bounded objective values suffice to bound $`H`.

Here is the rigidity used for strict positivity. Suppose $`D+D^\dagger=-T`, $`\operatorname{Im}\mathrm{tr}\,D=0`, and all $`D,L_j` preserve the probe lines. This argument also allows arbitrary jump normalization. Write $`D\psi_k=z_k\psi_k` and let $`\lambda_k` be the column of jump eigenvalues. Dividing matrix elements of the drift equation by the overlaps gives


```math
\overline{z_l}+z_k=-\lambda_l^\dagger\lambda_k
```


on every edge and on the diagonal. Comparing real parts with the two diagonal equations gives $`\|\lambda_l-\lambda_k\|^2=0`. Connectivity and spanning make all jumps scalar, hence zero by tracelessness. Then $`D` is skew-Hermitian with the same eigenlines and zero imaginary trace, hence zero too. This contradicts trace $`d` for $`T` if the minimum were zero.

## 2. Why arbitrary channels cannot do worse

Set $`t=\sqrt\varepsilon`. Use at most $`d^2` Kraus operators, padded with zeros. Unitarily mix their list so that only $`K_0` has possibly nonzero trace, real and nonnegative. Write $`K_0=I+\Delta`. Then


```math
\begin{aligned}
\Delta+\Delta^\dagger&=-\Delta^\dagger\Delta-\sum_{j>0}K_j^\dagger K_j,\\
e_k&=\|Q_k\Delta\psi_k\|^2+\sum_{j>0}\|Q_kK_j\psi_k\|^2,\\
1-F_e&=\frac1d\left(\|\Delta-(\mathrm{tr}\Delta/d)I\|_2^2+\sum_{j>0}\|K_j\|_2^2\right).
\end{aligned}
```


The loss identity uses trace preservation and $`F_e=\sum_j|\mathrm{tr}\,K_j|^2/d^2`. In this gauge $`\Delta,K_{j>0}\to0`. Indeed every limit point is a channel fixing the rays. Its Kraus eigenvalue columns are unit vectors with inner product 1 along edges by trace preservation, so all operators are scalar and the gauge fixes the limit. Compactness follows from the sum of squared Kraus norms being $`d`.

We claim $`h=\max(\|\Delta\|_2,\sum_{j>0}\|K_j\|_2^2)=O(t)` uniformly. Otherwise along a sequence $`h/t\to\infty`, take limits of $`\Delta/h` and $`K_j/\sqrt h` on a subsequence. The transverse parts vanish by the loss identity for each probe. Dividing the first equation by $`h` gives the rigidity equations of Section 1, since $`\|\Delta\|_2^2/h\to0`. At least one limiting quantity has unit norm or unit total squared norm, contradicting rigidity.

Now pass to subsequential limits $`D=\lim\Delta/t`, $`L_j=\lim K_j/\sqrt t`. The jumps lie in $`\mathcal V`, the drift obeys $`D+D^\dagger=-\sum L_j^\dagger L_j` with zero imaginary trace, and $`\max_k\|Q_kD\psi_k\|\le1`. The limiting infidelity divided by $`t` is $`a=\sum_j\|L_j\|_2^2/d`. If $`a>0`, rescale the jumps by $`1/\sqrt a` and the drift by $`1/a`. Section 1 gives $`\gamma\le1/a`, proving the upper bound for every subsequence.

## 3. Attainment to leading order

Choose a minimizing pair and its jumps from Section 1. For small $`u>0` use


```math
K_0=e^{iuH}\sqrt{I-uT},\qquad K_j=\sqrt u\, L_j.
```


Trace preservation is exact. The jumps contribute no transverse loss and $`K_0=I+u(-T/2+iH)+O(u^2)`. Thus the maximum square root of a probe loss is $`\gamma u+O(u^2)` and the process infidelity is $`u+O(u^2)`. For example take $`u=(t/\gamma)(1-\sqrt t)` for all sufficiently small $`t`. This proves the matching lower bound.

## 4. Exact bound at arbitrary positive error

There is also an exact radial envelope which eliminates all coherent variables by a real least-norm solve. Use an orthonormal basis of the **whole traceless space** instead of $`\mathcal V`. Vary only $`G\succeq0` of trace $`d` in this space and form $`T` and jumps as in Section 1. Define


```math
\ell_k(G)=\sum_j\|Q_k L_j\psi_k\|^2,\qquad
\beta(G)=\min_z\left\{\sum_j|z_j|^2:\sum_j(z_jL_j+\bar z_j L_j^\dagger)=I-T\right\}.
```


Use $`+\infty` for inconsistency. Equivalently take the squared norm of the real Moore–Penrose solution with columns $`L_j+L_j^\dagger,i(L_j-L_j^\dagger)`. Isometric mixing of a minimal factorization leaves both functions unchanged. For any $`\varepsilon>0` the tight bound is


```math
1-F_{\min}(\varepsilon)=\max_G\min\left\{\frac1{1+\beta(G)},\frac{\varepsilon}{\max_k\ell_k(G)}\right\}.
```


A zero loss denominator gives infinity in the second slot. At zero error the answer is zero infidelity.

To prove this, expand each Kraus operator as $`a_j I+\sqrt{\tau}L_j` with traceless remainder, where $`\tau=1-F_e>0`. Trace preservation gives $`\sum|a_j|^2=1-\tau`, $`\sum\|L_j\|_2^2=d`, and the displayed real equation with $`z_j=\bar a_j/\sqrt\tau`. Thus $`\tau\le(1+\beta)^{-1}` and each loss is $`\tau\ell_k`. Conversely for any allowed positive radius $`\tau`, take a least-norm solution and the Kraus list


```math
\sqrt{\tau}(L_j+\bar z_j I),\qquad \sqrt{1-\tau(1+\beta)}\,I.
```


Direct summation verifies the channel, fidelity and losses, even at a singular $`G`. Attainment follows also by starting with an optimal channel, which exists by compactness. This is a finite-error variational formula for a scalar envelope with an explicit channel at each radius. It does not require extrapolating an error-dependent SDP to extract the coefficient.

## 5. Two nonorthogonal qubit rays

Choose phases and a basis so $`\psi_\pm=(c,\pm s)^T`, with $`c>s>0`, $`c^2+s^2=1`, $`r=c^2-s^2=|\langle\psi_+,\psi_-\rangle|`. The only traceless eigenoperators are multiples of


```math
L=\begin{pmatrix}0&c/s\\ s/c&0\end{pmatrix}.
```


Thus $`T=A\,\mathrm{diag}(s^2/c^2,c^2/s^2)` where $`A=2/(s^2/c^2+c^2/s^2)`. Average the drift first with its conjugation by $`\mathrm{diag}(1,-1)`, then with its entrywise conjugate. These symmetries preserve the constraints and cannot increase the convex objective. The result is $`-T/2`, giving $`\gamma=Ar/(2cs)`. Consequently


```math
\boxed{\gamma^{-1}=\frac{1+r^2}{r\sqrt{1-r^2}}}.
```


For $`|0\rangle,|+\rangle` this is 3. The apparent singularities at both endpoints correspond to failure of the identifying assumptions.

There is an elementary two-real-parameter finite-error envelope as well. Average the channel with the same symmetries (conjugate both input and output). Its Choi matrix is real and splits into even and odd parity blocks. Take real Kraus operators separately diagonal with entries $`a_j,b_j` and antidiagonal with upper and lower entries $`u_j,v_j`. For $`x=\|v\|^2,y=\|u\|^2` in $`[0,1]` put $`A_0=\sqrt{1-x},B_0=\sqrt{1-y}`. These are the required norms of $`a,b`. The process fidelity and both identical losses are


```math
F_e=(A_0^2+B_0^2+2h)/4,\qquad e=c^2s^2(A_0^2+B_0^2-2h)+\|c^2v-s^2u\|^2,\qquad h=a^Tb.
```


Align $`v,u` to minimize loss at fixed fidelity. Set $`w=(c^2\sqrt x-s^2\sqrt y)^2` and choose


```math
h_*=\max\left\{-A_0B_0,\frac{A_0^2+B_0^2-(\varepsilon-w)/(c^2s^2)}2\right\}.
```


Keep exactly the points with $`h_*\le A_0B_0`. Minimize the displayed $`F_e` with $`h=h_*` over those points. The formula is exact because any such scalar product is attained by two real vectors of the specified lengths, including zero lengths. Thus at most two diagonal and one antidiagonal operator are needed in this case.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
