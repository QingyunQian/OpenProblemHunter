if not __debug__:
    raise SystemExit("Enable assertions")
from fractions import Fraction as Q
# Matrix elements for the three Pauli-conjugation tests on |+>.
def expectation(A):return Q(sum(map(sum,A)),2)
def Zconj(A):return [[(-1)**(i+j)*A[i][j]for j in range(2)]for i in range(2)]
I=[[1,0],[0,1]]; X=[[0,1],[1,0]]
def test(A):
    t=expectation(A)/2
    f=t+expectation(Zconj(A))/2
    return t,f,abs(2*t-f)<=abs(f)
assert test(I)==(Q(1,2),1,True)
assert test(X)==(Q(1,2),0,False)
print("Effect test passes. Full binary witness has residual 1.")
