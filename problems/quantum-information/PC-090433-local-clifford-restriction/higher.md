# Checking the common-basis condition beyond generalized semi-Cliffords

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Use the notation and geometry of the [common-basis theorem](frame.md). The test is imposed on
$$
            K_{x,y} P K_{x,y}^\dagger,\qquad
            K_{x,y}=[U P_x U^\dagger,P_y],
$$
where $P$ ranges through the physical single-site Paulis. We give a direct level-four argument and an example beyond that level. These tests concern the physical gates. As in the theorem, the **total** unitary needs bounded propagation and must carry the input code onto a stabilizer code.

## 1. Fourth level

Define level one as the Paulis up to phase, and level $j+1$ by sending every Pauli into level $j$ by conjugation. Left or right multiplication by Paulis preserves each level by induction. If $U$ is in the fourth level, $U P_x U^\dagger$ belongs to the third, $K_{x,y}$ is Clifford and the tested operators are Pauli. Take any stabilizer basis. This gives the Clifford conclusion without needing a normal form for the fourth level.

## 2. An example strictly beyond the generalized semi-Clifford condition

Consider the five-qubit gate from [de Silva and Lautsch, Theorem 8.1](https://arxiv.org/pdf/2609.11903#page=27). We use their result that this particular gate belongs to level five and is not generalized semi-Clifford. Below we verify that the tested operators still preserve one common system of stabilizer rays. Thus the common-basis criterion covers a gate outside the class of monomial gates sandwiched between arbitrary Cliffords.

The gate applies a Clifford $C_c=B^{c_0}A^{c_1}$ on three targets, controlled by the two-bit string $c=(c_0,c_1)$. In the authors' target ordering the [specific Cliffords](https://arxiv.org/pdf/2609.11903#page=26) are $B=\operatorname{CX}_{2\to3}\operatorname{CX}_{1\to2} H_1$ and $A=\operatorname{CX}_{2\to3}\operatorname{CZ}_{2,3}$, with the rightmost factor acting first. In the rest of the calculation use the same letters for the binary symplectic actions on target Pauli labels. Use the ordered basis
$$
   (e_0,e_1,e_2,e_3,e_4,e_5)
      =(Y_3,Z_2,Z_1,Y_1 X_2 X_3,X_2,X_3).
$$
These are unsigned labels with the usual binary symplectic form. In these coordinates $B e_i=e_i+e_{i+1}$ for $i<5$, $Be_5=e_5$, and
$$
        J v=v+[v,e_0]e_0,\qquad A=J B J^{-1}B^{-1}.
$$
Here $J$ is the symplectic transvection of the Pauli rotation in the construction. Since $e_0$ and $B e_0$ are symplectically orthogonal, the two transvections in $A$ commute and $A^2=I$.

Write $a,b$ for the control flips of $P_x,P_y$. The unitary $U P_x U^\dagger$ translates the controls by $a$ and its target Clifford on input sector $c$ has matrix
$$
               D_a(c)=C_{c+a} C_c^{-1}.
$$
This expression is independent of $c_1$ because $A^2=I$ on labels. Define $R_a=D_a(1,0)D_a(0,0)^{-1}$. The commutator $K_{x,y}$ preserves the control string and has target matrix
$$
                    F(c)=D_a(c+a) D_a(c+a+b)^{-1}.
$$
To see this, follow the control string from the rightmost $P_y^\dagger$ in the commutator. The inverse of $U P_x U^\dagger$ uses the inverse of the matrix for the control string immediately after that inverse step. Target Paulis and control phases do not affect the symplectic action. Thus $F(c)$ is identity when $b_0=0$, and otherwise alternates between $R_a$ and $R_a^{-1}$ as $c_0$ changes.

Conjugating a physical Pauli of control flip $h$ by $K_{x,y}$ now gives a translation by $h$ with target matrix $F(c+h)F(c)^{-1}$. This is identity or $R_a^{\pm2}$. All the latter preserve the target Lagrangian
$$
                    L=\langle X_1,X_2,X_3\rangle .
$$
For a direct calculation, the table gives the six columns of $R_a^2-I$ evaluated on the ordered $e_i$. Encode a target label $(x,z)$ by the integer with bits $x_1,x_2,x_3,z_1,z_2,z_3$ from least to most significant. Addition is binary XOR.

| $a_0$ | $a_1$ | $e_0$ | $e_1$ | $e_2$ | $e_3$ | $e_4$ | $e_5$ |
|---|---|---|---|---|---|---|---|
| 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| 1 | 0 | 2 | 4 | 0 | 0 | 0 | 0 |
| 0 | 1 | 0 | 0 | 0 | 0 | 0 | 0 |
| 1 | 1 | 54 | 48 | 0 | 0 | 6 | 6 |

Indeed $X_2=e_4$, $X_3=e_5$ and $X_1=e_2+e_3+e_4+e_5$. Thus the two Z axes on the controls and the three X axes on the targets give the required common stabilizer basis. Different phases of the sector Cliffords are harmless since each basis ray is confined to one sector. The [finite check](check_higher.py) verifies the table and enumerates all 135 target Lagrangians. Fifteen work for the squares $R_a^2$, while none works simultaneously for the original $C_c$.

The criterion is stable under taking tensor products, using the direct sum of the Lagrangians. It is also stable under Clifford factors on the input and output if the condition is checked for all physical Pauli labels as here. The input Clifford permutes the choices for $x$. The output Clifford conjugates the chosen basis and relabels the other Paulis. A Pauli on several sites poses no extra test since its conjugate is a product of the one-site conjugates. These observations give gate families of increasing size, subject as always to the total propagation condition.

This example does not establish the criterion for the whole fifth level.

OpenAI Codex assisted with proof development and finite checks.
