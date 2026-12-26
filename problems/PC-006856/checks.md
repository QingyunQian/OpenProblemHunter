# Verification notes

* For $n=2$ the four valid head position/direction combinations progress by two turns and two moves. One trip still takes $2n$ steps. An all-$R$ string gets a left head, all-$L$ gets a right head.
* Empty digits must wrap by **refill**, so all tracks are canonical at an overflow even if the initial pattern interleaves zeros and ones.
* The head's reset flag at the left boundary precedes blanking. Sampling at the end of blanking would instead lose all output. The flag plus the first position singles out a single step.
* Every conditioned update has a complete instrument on the data. Rates are independent of acceptance amplitudes. Conditioning on the boundary letters cannot dephase the driven bulk/excited pair.
* A directed cycle in discrete time does not mix. The continuous-time Poisson step distribution gives real decay rate $1-\cos(2\pi/P)$ for its first mode.
* The length overhead is exponential in a polynomial. A BQP-versus-BPP separation alone would not yield a contradiction.
