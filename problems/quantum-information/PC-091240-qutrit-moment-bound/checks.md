# Reproduction record for PC-91240

Also run `python3 -I verify_hessian.py` for the exact Hessian and gradient identities. Both scripts use the standard library.

Program [verify.py](verify.py), single process, exit status 0. This is an expert-reviewed problem with no official checking program.

```text
MUB, upper, max difference 0.6971462316896128 0.6988827869930533 0.0017365553034404413
endpoint positive margin 0 0.13773385982023825
endpoint positive margin 2 0.6509475221197172
necessary U for improvement < 0.03396588710802302
21 rational POVM checks passed
verify_hessian.py
gradient coefficients, sum convention 1.3628419573967423 4.9114741278097735
pivot 0 -3.4319706029860537
pivot 1 -10.29591180895817
pivot 2 -2.570864302113686
pivot 3 -7.712592906341056
pivot 6 -14.90672638762272
pivot 7 -11.18004479071704
pivot 8 -2.988053685229062
pivot 9 -8.964161055687189
pivot 10 -2.214601452628533
pivot 11 -6.643804357885601
negative Hessian dimension 10
```

The remaining gap to the achieved score is less than 0.001737. A distant better code is not excluded. This improves the general analytic bound in the proposal without claiming to outperform all numerical relaxations.
