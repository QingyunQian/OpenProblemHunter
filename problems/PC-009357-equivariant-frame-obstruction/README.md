# PC-9357 | Equivariance alone does not make the regulator coaction frame independent

**Negative answer under the stated frame hypotheses.** There is an order-two obstruction. It works over **any** beyond-polylogarithmic master family with the lifts assumed in the question, without assuming the conjectural answer for that family. The issue is a period-valued constant change of master basis. Equivariance controls monodromy in the kinematic variables. It places no corresponding restriction on the motivic coaction of such constants.

We use the notation and tensor convention of [2611.26679, (9)–(18)](https://arxiv.org/pdf/2611.26679). In particular the entries of a superscript-v matrix are in the unipotent de Rham slot alone. Scalar entries in opposite slots commute, but matrix products remain ordered. The distinction between an independently lifted Feynman period and a proposed formula for it is important beyond polylogarithms, cf. the [sunrise coaction](https://arxiv.org/abs/2303.17534).

## A family construction within the hypotheses

Let $V(y,\epsilon)$ be the transport of any admitted non-MPL family with base point $y_0$, in its equivariant gauge. We need only $V(y_0)=1$, also in the lifted versions. Take its products with two one-loop massless bubble sectors, with Euclidean squared momenta $1$ and $x$ in a common reference unit. This is a scalar Feynman family: append an independent integration momentum $k$ with denominators $k^2,(k+p)^2,(k+q)^2$ and take the two bubble subsectors $p^2=1,q^2=x$. They form a closed subsystem. Equivalently one can multiply each integrand by the indicated bubble using disjoint loop variables. Their only lower massless tadpoles are scaleless. The common normalization of the two bubbles can be divided out, or retained as a central boundary factor. Indeed scaling $k$ in $4-2\epsilon$ dimensions gives the ratio $x^{-\epsilon}$.

The resulting transport is $\operatorname{diag}(1,f)\otimes V$ with $f=x^{-\epsilon}$, based at $(1,y_0)$. Now take the constant gauge

$$
 C=1+\epsilon L E_{12},\qquad L=\log 2,\qquad
 U=(C\operatorname{diag}(1,f) C^{-1})\otimes V
 =\begin{pmatrix}1&\epsilon L(f-1)\\0&f\end{pmatrix}\otimes V .
$$

This is an actual linear combination of the master integrals. It does not change the integration cycles. Its inverse is obtained by reversing the sign in $C$. The original non-MPL transport appears as the upper diagonal block. Thus the family remains beyond MPLs. Its lifts are obtained by tensor product, multiplication and the elementary Kummer logarithm. The construction requires no extra conjecture on the non-MPL factor beyond the hypothesis that one starts with an admitted family.

The reductive action on the two copies is identical and commutes with $C\otimes1$. The scale monodromy is pro-unipotent in the regulator. The change is independent of both kinematic variables and conjugates the connection. It preserves flatness, logarithmic poles, independent letters (the new $d\log x$ is independent by the product) and the pronilpotent filtration. The factor at the base point becomes

$$
 M'=C\otimes M_V
$$

up to a common scalar bubble factor. This has constant term one and the added period is an MPL at an algebraic point. Even the identity $\Delta C^{\rm m}=C^{\rm v}C^{\rm m}$ holds by primitivity of the logarithm and $E_{12}^2=0$. Hence imposing (17) on the boundary factors does not eliminate the test.

## Two evaluations of the same coefficient

Restrict only $y$ to the regular base point. Equivalently take the constant Taylor coefficient there. For a tangential base point one can instead take the normalized constant term of the transported factor. The spectator matrices $M_V^{\rm v}$ cancel in the proposed expression. Put $X=\log x$. We suppress the identity on the spectator index.

The $12$ entry starts at $-\epsilon^2 LX$. With independent motivic lifts the actual coefficient of its coaction is

$$
 -L^{\rm m}X^{\rm m}
 -L^{\rm m}X^{\rm v}
 -X^{\rm m}L^{\rm v}
 -L^{\rm v}X^{\rm v}. \tag{1}
$$

This follows just by multiplying the two primitive logarithm coactions. Primitivity here can also be read off from the upper triangular two-by-two Kummer period matrices with unit diagonal after removing Tate factors.

On the proposed side $U^{\rm v}_{12}=-\epsilon^2 L^{\rm v}X^{\rm v}+O(\epsilon^3)$. Conjugating $U^{\rm m}$ by $C^{\rm v}$ adds $\epsilon L^{\rm v}(f^{\rm m}-1)$ in the $12$ entry. Thus

$$
 [\epsilon^2]\left(U^{\rm v}M'^{\rm v}U^{\rm m}(M'^{\rm v})^{-1}\right)_{12}
 =-L^{\rm m}X^{\rm m}-X^{\rm m}L^{\rm v}-L^{\rm v}X^{\rm v}. \tag{2}
$$

The missing tensor is $-L^{\rm m}\otimes X^{\rm v}$. It is nonzero. For example specialize $x=3$. The first factor has nonzero real period $\log2$, and the second is the nonzero Kummer class of $3$ in the unipotent logarithm space $\mathbb Q^\times\otimes_{\mathbb Z}\mathbb Q$ (detected by the 3-adic valuation). No numerical period-injectivity assumption enters. Already a mismatch in the restriction disproves a germ identity. In fact replacing the second-order off-diagonal entry of $U^{\rm v}$ by a different **purely de Rham** entry could only change a tensor with first factor one at this order. It cannot supply the missing mixed tensor.

## Scope of the obstruction

For a general constant basis change the correct rule is always

$$
 \Delta(C^{\rm m}V^{\rm m}(C^{\rm m})^{-1})
 =(\Delta C^{\rm m})(\Delta V^{\rm m})(\Delta C^{\rm m})^{-1}.
$$

Discarding the motivic part of a frame transformation inside the de Rham transport is unsafe when matrices fail to commute. The obstruction uses the freedom to mix masters by constants with nontrivial motivic lifts. If one requires a preferred algebraic de Rham frame, or requires all basis constants to be coaction invariant, this change is excluded. We make no counterclaim about the formula in such a restricted frame. Merely defining the resummed coaction coefficientwise would also miss the independent-lift comparison asked for here.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
