# Verification notes

1. When $W=L$ the amplitude numerator equals one. The procedure never queries a zero probability. At a one-unit interval the new real width is bounded by $1.5(\sqrt{9/7}-1)<1$, giving a unique integer.
2. A verifier with $T=0$ has the same effect on every table. At $R=0$ the estimate is zero and there are no outgoing downward edges. At $R$ strictly between zero and one the count above the upper threshold must vanish.
3. If many eigenvalues lie at $b$, the power ramp contributes zero there. At $a$ the largest allowed slope is $k/g$. The eigenvector averaging uses squared overlaps, so degeneracies and rotations of an eigenspace do not change the proof.
4. In a one-bit search instance many neighbors may increase the answer from zero. Counting these against the zero endpoint fails. Counting at the larger endpoint and using the smaller trace mass for differing classical responses handles this example.
5. Average over seeds only after fixing the query string and a history without it. A cached answer cannot cause the first disagreement in a common block. Amplification is with respect to the algorithm's coins, conditional on a fixed valid table.
