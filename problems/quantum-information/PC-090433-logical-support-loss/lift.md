# Exact second-order lifting on the full intersection

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

This strengthens [Section 4 of the support proof](support.md). The weaker dimension estimate suffices there. The [argument for arbitrary supports](cubic.md) uses the full intersection proved here. In fact the lift (6) can be taken for **every** $x\in W_E\cap V_R$. Thus the common binary kernel in that proof contains the entire intersection after extension, for every permissible choice of $R$.

Keep the notation $P,Y,R'$ and $I$ of that section. The symbol of $P-Y$ in $\operatorname{Sym}^2 Z_E$ is already known to be a square modulo $\operatorname{Sym}^2W_E+V_{R'}Z_E$. To show the remaining square class is zero, it suffices to pair against $y\otimes y$ for every linear functional $y$ annihilating $W_E+V_{R'}$. Indeed pure squares of a basis modulo this subspace are separated by squaring the corresponding dual basis evaluations.

Use the coefficient ring modulo four and define a linear functional on the augmentation ideal by
$$
                      L_y(X_z)=[y(z)]^2\pmod4,
$$
where the brackets are multiplicative scalar lifts. On $X_v X_w=X_{v+w}-X_v-X_w$ the result is $2y(v)y(w)$ in $2\mathcal O_2$, since two lifts of the same residue have equal squares modulo four. This formula is bilinear in $v,w$ over the binary field, so $L_y$ kills $I^3$. On the symbol in $I^2/I^3$ it therefore gives exactly twice the evaluation by $y\otimes y$.

The functional kills $P$ since $y$ annihilates $W_E$. For $j\in R$ consider $P_j(z)$ from the support proof. In the original scalar action,
$$
                       y(\lambda z)=\sum_{u\notin R'} c_u\lambda^{2^u}.
$$
Its lifted square modulo four is obtained by squaring $\sum_{u\notin R'}[c_u][\lambda]^{2^u}$, again because the residue suffices. A term of character $2^j$ would require $2^u+2^v=2^j\bmod(2^a-1)$, hence $u=v=j-1$ cyclically. This is impossible since $j-1\in R'$. Thus $L_y(P_j(z))=0$ by the character projection, and $L_y(Y)=0$ follows by linearity. All the indicated evaluations of the obstruction vanish. This proves the exact lift.

The earlier dimension bound on the number of addressable bits still follows even without this refinement. Here the improvement concerns the subspace on which all the linear forms determining the addresses must vanish.

OpenAI Codex assisted with research, proof development and verification.
