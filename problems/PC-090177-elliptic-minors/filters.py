"""Exact counting bounds for the projected bases of the shifted Pauli operator."""
from math import prod,factorial
from fractions import Fraction as Q
def table(r):
    # Largest possible number of coordinate vectors in an i-flat.
    return [max(j for j in range(17) if 33*max(0,r*j-16*i)**2<=j*(16-j)*r*(16-r))
            for i in range(r)]
def ceiling(q):
    return -(-q.numerator//q.denominator)
def counts(r):
    limits=table(r)
    even=2*ceiling(Q(prod(16-j for j in limits),factorial(r)))
    odd=ceiling(Q(16,r)**r)
    return even,odd
def minimum(r):
    e,o=counts(r)
    return min(e,o)
if __name__=='__main__':
    for r in range(1,17):
        print(r,table(r),*counts(r),minimum(r))
