# Robust spectral rigidity above three quarters of the qubit Singleton dimension

[PC-90412](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90412) · [Prior result #3922](https://github.com/OpenRSI-Foundation/physics-commons/issues/3922) · [Earlier materials](https://github.com/QingyunQian/OpenProblemHunter/tree/7ebacf1bdbb7f0549e3cad7571d9a4de3d09d287/problems/PC-090412)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

The operator identity of #3922 has a dimension-independent approximate version. Above the same strict dimension threshold, approximate single-site detection forces the determinants of all one-site reference states within O(error) without an assumed spectral floor. The seven-qubit existence question remains open.

## Argument

Let $D=2^{n-2}$, $n\ge3$, and let $V$ isometrically encode dimension $K>3D/4$. Suppose for each site $i$ there is a qubit density $\rho_i$ such that for all single-site matrices $M$ of norm at most one,
$$\|V^\dagger M_i V-\operatorname{tr}(\rho_i M)I\|\le\epsilon.$$
For two sites write $p,q$ for the eigenvalue vectors. Then
$$|\det\rho_i-\det\rho_j|\le 2\epsilon.$$
In particular the difference of the unordered eigenvalue lists in maximum norm is at most $\sqrt{2\epsilon}$, by the formula for the smaller eigenvalue. The conclusion concerns arbitrary isometric encoders.

In the eigenbases write the four blocks as $V_{ab}$ mapping into dimension $D$. First suppose both smaller probabilities are positive. Define $A_i$ on two copies of the logical space by blocks $(A_i)_{ba}=V_{ab}/\sqrt{p_a}$. Then
$$\|A_i^\dagger A_i-I\|\le\delta_i=\epsilon\sum_a1/p_a=\epsilon/\det\rho_i.$$
Indeed each $(a,c)$ block has norm at most $\epsilon/\sqrt{p_ap_c}$ after subtraction, and the scalar matrix of bounds has the stated norm. The same holds for $j$. If both $\delta$'s are less than one, the exact range projector $\Pi_i$ satisfies
$$(1-\delta_i)\Pi_i\le A_i A_i^\dagger\le(1+\delta_i)I,$$
and has rank $2K$. The complement has rank $2D-2K<D/2$. Hence a common unit vector $z$ exists with both $|b\rangle z$ in the range, by intersecting the kernels of the two complementary column restrictions. The positive operator $T=\sum_{ab}V_{ab}V_{ab}^\dagger/(p_a q_b)$ has largest eigenvalue between $(1\pm\delta_i)/\det\rho_j$ by taking weighted diagonal blocks and testing $z$ for the lower bound. Switching sites gives the other interval. Multiplying both by the product of determinants proves the claim.

There is a one-sided argument when a determinant is small. Suppose $d_i=\det\rho_i\le\epsilon$ and $d_j=\det\rho_j>\epsilon$. Use the lower estimate from $j$ and the upper from $i$, which still holds regardless of rank. The lower estimate from $j$ after multiplication is $d_j-\epsilon$, and the upper from $i$ is $d_i+\epsilon$, giving the desired inequality. If both are small it is immediate. Finally replace each singular reference by $(1-\lambda)\rho+\lambda I/2$, using error $\epsilon+2\lambda$, then take $\lambda\downarrow0$. This removes any invertibility hypothesis. The argument also explains why the rank threshold is strict.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
