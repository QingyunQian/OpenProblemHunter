# Reproduction after review · PC-91240

Python 3, standard library, assertions enabled. Run from this directory.

~~~text
$ python3 -B verify.py
MUB, upper, max difference 0.6971462316896128 0.6988827869930533 0.0017365553034404413
endpoint positive margin 0 0.13773385982023825
endpoint positive margin 2 0.6509475221197172
necessary U for improvement < 0.02090208437416801
21 rational POVM checks, corrected barrier and pair cancellation passed
$ python3 -B verify_hessian.py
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
~~~
