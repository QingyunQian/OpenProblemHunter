"""Arithmetic independent of the circuit generator."""
def excess(n):
    u=n-1
    assert n>=6
    k=u-1
    charges=0
    while k>3:
        charges+=k//2+2*(k%2)-1
        k=k//2+1
    return 2*(6+3*(u-4)+charges+u%2)+4*(n//2)-4+3*(u%2==0)+u//2

def size(n):
    r=n//2
    return sum((c//2)*(c//2+1) for c in range(2,n-1))+r*(r-1+2*(n%2==1))//2

if __name__=='__main__':
    for n in [6,7,64,128,256,1024,10**4,10**6,10**12]:
        print(n,excess(n),excess(n)/n)
