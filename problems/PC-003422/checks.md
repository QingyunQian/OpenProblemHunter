# Independent checks and limitations

* With one wire and identity readout the statistic is $sY$, whose mean is $p$ even for a deterministic input. A constant Boolean function instead has empty witness and mean one.
* For three-input majority, $(x+y+z-xyz)/2$, the triple character yields $p^3/2$. Adding an ignored fourth coordinate kills the full-set coefficient. The maximal-set witness survives.
* At completely shared input sets the sunflower can have empty petals. Guessing the core is legitimate even when every output depends on it, since the null test only union-bounds over predetermined candidate decoders.
* The attack is averaged only to exhibit a bad fixed pattern of replacement values. Averaging first and discarding the signs could leave uniform output exactly unchanged.
* Equation (2) implies $k\le8a^{-2r}\log((1+2^b)/(1-\epsilon))$. This gives the stated direction of the incidence bound.

Requires terminal deliveries with no feedback and a fixed readout map. It does not settle arbitrary uncharged classical hardware, free fresh ideal coins, general compilers at growing depth or the noiseless classical case.
