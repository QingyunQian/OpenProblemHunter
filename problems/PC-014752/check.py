from math import log,exp
I=log(2)/.8-.5*log(36/30)
assert 0<I<log(300/36)
low=36*(exp(I)-1)+3
high=300*(1-exp(-I))+3
assert low<135<high
for e in [low,high]:
    j=log(1+(e-3)/36) if e==low else -log(1-(e-3)/300)
    R=3*exp(.8*(j+.5*log(36/30)))
    assert abs(R-6)<1e-12
    print("escape, storage, final D/H",e,270-e,R)
