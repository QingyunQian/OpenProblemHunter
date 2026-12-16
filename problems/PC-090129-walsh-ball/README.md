# PC-90129 · Four phases suffice on the radius-1/9 Walsh ball

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

[Problem and sources](https://github.com/OpenRSI-Foundation/physics-commons/issues/1725) · [Proof](proof.md) · [Work log](log.md)

For an eight-dimensional unitary within operator norm 1/9 of the normalized Walsh matrix, any of the eight binary translations of its rows works with suitable row phases. This includes the unchanged ordering. The statement transports to the two-sided monomial orbit of the Walsh matrix. The radius is a factor 170/9 larger than the sufficient radius in [Ma's pinned theorem](https://github.com/giugame/qmiep-unitaries/blob/fcc740455176377b66c8f41c4eb807994668d25a/paper/main.tex). Neither optimality of this radius nor universality on U(8) is claimed.

The exact finite test verifies a boundary inequality. An odd map on the boundary of a five-dimensional box then gives a zero of the first and third traces for every unitary in the ball. The [argument](proof.md) explains this analytic step.

## Reproduction

Use Python 3.10 or later. The primary verifier uses only standard-library integer arithmetic. Keep assertions enabled.

~~~sh
sha256sum -c SHA256SUMS
python3 -IS verify.py
~~~

Compare with [verification.txt](verification.txt). An independent route uses a C++17 compiler with GMP and its C++ bindings on a system with 64-bit long.

~~~sh
g++ -O3 -std=c++17 crosscheck.cpp -lgmpxx -lgmp -o crosscheck
./crosscheck < faces.txt
~~~

The [independent audit](crosscheck.md) and [second replay](crosscheck.txt) use real symmetric matrices, power traces and characteristic-polynomial signs. It also rejects an intentionally reversed direction.

The [optional generator](generate.py) uses NumPy to propose directions and writes `faces.new`. Run `python3 -B generate.py` from here. Depending on the eigensolver or rounding, a new certificate can have different bytes. The exact verifier tests the supplied [faces.txt](faces.txt). No output of a floating-point eigensolver is trusted.

Original code is Apache-2.0. Text and certificate data are CC BY 4.0. OpenAI GPT-6 via Codex assisted with research, proof development, implementation, verification and drafting.
