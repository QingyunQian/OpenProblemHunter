# Independent checks and limitations

Run `python3 verify.py`. Six exact noncommuting POVM tests check the moments and operator tail comparison. Polynomial complexity and the action of the two-projection measurement are proved separately.

This does not construct the weak PCP from arbitrary QMA. The transformation needs succinct local descriptions. It need not output dense matrices and it may incur polynomial locality from an inverse-polynomial starting gap.
