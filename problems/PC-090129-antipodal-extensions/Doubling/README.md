# PC-90129 · Antipodal spectra for arbitrary order-four Hadamard doublings

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

For any two complex Hadamard matrices $A,B$ of order four, **at least 2048 distinct row permutations** admit row phases giving an antipodal spectrum for

$$
U=\frac{1}{\sqrt8}\begin{pmatrix} A & B \\ A & -B\end{pmatrix}.
$$

The two matrices may be chosen independently. The theorem includes the transposes and all left and right monomial equivalents. It is a partial result for the [three-qubit problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/1725). Neither a general complex Hadamard classification in dimension eight nor universality on $U(8)$ is assumed.

The unrestricted existence claim also follows from a symmetric-factor construction. We prove that phases alone suffice in two prescribed five-parameter normal forms. They produce 1024 permutations disjoint from a further 1024 available by the symmetric-factor argument. The [proof](proof.md) derives a seven-split winding criterion using closed equal-length polygons. On each of the two five-phase normal forms, six splits have explicit pairings allowing both endpoint coefficients to vanish. The last split uses equality of two mean squares. All the parameter identities are exact.

## Verification

Use Python 3.10 or later with assertions enabled. The verifier uses only standard-library integer arithmetic. Run in this directory.

~~~sh
sha256sum -c SHA256SUMS
python3 -BIS verify.py | cmp - verification.txt
~~~

The [verifier](verify.py) proves the finite identities in §4 of the proof by Laurent polynomial arithmetic in all five variables. The [output](verification.txt) gives the pairings and polynomial term counts. The topological argument and order-four classification are in the proof.

[Development log](log.md) · Original code under Apache-2.0 · Text and calculation outputs under CC BY 4.0. OpenAI GPT-6 via Codex assisted with the proof, experiments, implementation and writing.
