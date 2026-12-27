# Independent checks and limitations

Run `python3 verify.py` using the standard library. The remote run returned a first-edge bound of 72652181599571153/343597383680000000 and a last-edge probability of 294/625. The resulting bound on a+b+3ab is 210504468472473727571/214748364800000000000, strictly below one. The program verifies the integral bound, not an implementation of the sampler.

I do not exclude hardness at weaker noise or other depths. The 20 percent value is a sufficient bound. Conditioning on the sampled classical records is part of the sampler.
