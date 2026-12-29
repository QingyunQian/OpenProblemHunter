# Verification log for the exclusion through 0.15343


Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver


Use one CPU with g++ supporting C++17, signed 128-bit integers, and Python 3 with assertions enabled. The [wrapper](reproduce.sh) builds the [prior comparison](strong.cpp) in a new temporary directory and streams its 424 control rows through a file to [the terminal integration](integrate.py). It checks the [saved output](checked.txt) byte for byte. It does not require network access, a precomputed schedule, an optimizer or third-party libraries.

~~~sh
sh reproduce.sh
~~~

The final certificate used g++ 13.3.0, Python 3.12.3 and integer scales $10^{12}$ and $10^{17}$, on a remote CPU. All endpoints refer to the **total** nonidentity probability. The production run and the sanitizer run visit 2,598,766 boxes in the 424 passing cells. Raising the signed increment by 0.00020 at 2.525 fails the same sufficient test. This negative control checks rejection and is excluded from the box count.

The two terminal lower margins, in units of $10^{-17}$, are 686895695834 and 2132057084732. They exceed the costs of moving $6\cdot 10^{-6}$ plane mass to zero in the syndrome comparison. The test also checks the residual containment bound 0.52379. See [the enclosure argument](certificate.md) and [the dated records](trace/README.md).

The [proof](proof.md) specifies earlier analytical inputs, including the low-region controls and the syndrome inequality. The wrapper certifies the new numerical inequalities, assuming those analytical inputs. It does not determine the transition, certify general Pauli channels, or provide a formal verification of the analytical derivation.
