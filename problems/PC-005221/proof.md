# Obstructions to sparse Singer brickwork and the first 128 minima

Using the characteristic polynomial of [the circuit](https://arxiv.org/abs/2611.22391), I obtain
\[
 m_L=0\ \Longleftrightarrow\ L\in\{1,3\},\qquad
 m_L\ge2\quad (3\mid L,\ L>3).
\]
The [exact census](trace/check.txt) finds $m_L\le2$ for every $1\le L\le128$. Thus the second bound is attained throughout this range. Boundedness for arbitrarily large sizes is open.

## Necessary conditions

Write $S$ for the chosen gate indices. With $S$ empty the polynomial divides $t^{3L}+1$ by the geometric sum identity. Hence $2^L+1$ must divide $3L$, leaving only 1 and 3. In those cases the polynomials are the third and ninth cyclotomic polynomials, irreducible since 2 has orders 2 and 6 modulo 3 and 9 respectively.

For $L\ge4$ no common divisor $g>1$ of $L$ and every index in $S$ is possible. Even $g$ gives a square. For an odd prime divisor $g$, the $g$-th power of a desired root would satisfy an equation of degree $2L/g$ and have order at least $(2^L+1)/g$, greater than $2^{2L/g}-1$. Indeed $2^{L(1-2/g)}>g$ for $g=3,L\ge6$ and for $g\ge5,L\ge g$.

If $3\mid L$, substitute a primitive cube root of unity. The three central and endpoint terms sum to one. Each gate with index nonzero modulo three contributes one. Thus the number of such gates must be even. With one gate this forces a common divisor of three. With two gates **both** indices must be nonzero modulo three.

There is also a parity check. For a root $\alpha$ of order $2^L+1$ set $y=\alpha+\alpha^{-1}$. Then $y$ has degree $L$ since Frobenius to the $L$-th power inverts $\alpha$, which has degree $2L$ for a valid circuit. The polynomial of $y$ is
\[
 1+D_L(Y)+\sum_{i\in S}D_{L-i}(Y),
 \quad D_0=0,\ D_1=Y,\ D_{j+1}=YD_j+D_{j-1},
\]
by dividing the original polynomial by $\alpha^L$. It is monic of degree $L$, constant term one and linear coefficient $L+\sum_{i\in S}(L-i)$ modulo two. That coefficient is the absolute trace of $1/y$ by the elementary symmetric functions. It equals one because $X^2+yX+1$ must be irreducible over $\mathbb F_{2^L}$. Dividing by $y^2$ reduces to the image of $z\mapsto z^2+z$, which is precisely the trace-zero hyperplane, and squaring preserves trace. In particular a lone successful index must be odd. None of these filters are needed for completeness of the scan.

## Exact verification

The program tests support sizes 0,1,2,3 in order and stops at the first successful tuple in lexicographic order for each size parameter $L$. It checks that the residue of $t$ has period $M=2^L+1$ by testing equality at $M$ and inequality at $M/p$ for every prime divisor $p$. At this point $t^{2^{2L}}\equiv t$ since $M$ divides $2^{2L}-1$. For each prime divisor $q$ of $2L$ the program checks the polynomial gcd with $t^{2^{2L/q}}-t$ is one. The first congruence gives a square-free product of irreducibles of degrees dividing $2L$. The gcd checks remove all proper divisors of that degree. The total degree is $2L$, so exactly one irreducible remains.

SymPy supplies divisor lists. The program rechecks the products and recursively certifies primality. For each proposed prime $p$ and each certified prime $q\mid p-1$, a witness has $(p-1)$st power one and its $((p-1)/q)$th power differs from one modulo every prime dividing $p$. Thus for every such prime divisor $r$ of $p$, the full $q$-part of $p-1$ divides $r-1$. This holds for each $q$, forcing $r=p$. The recursion ends at 2. A failure to find a witness raises an exception, never a false negative about a circuit.

Read the recorded lines as $L$ followed by the minimum and the first working tuple. The bare swap is a primitive gate as in the question. The count does not charge the endpoint operation.
