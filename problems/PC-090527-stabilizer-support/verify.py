from math import comb

def ball(n):
    return 1+3*n+9*comb(n,2)

def even(n,w):
    return ball(n-w)+w*(1+3*(n-w))+5*comb(w,2)

def fourier(n,w):
    return ball(n)-4*(3*n-2)*w+16*comb(w,2)

def bound(n,d,r,targets):
    t=d-5
    m=n-t
    for h in range(1,r+1):
        outside=m-(d-1)*h
        assert outside>0
        if (n,h)==(245,1):
            assert ball(m-3)>2**(r-1)
            assert even(n,4)-3>2**(r-1)
        else:
            assert 4**t*ball(outside)>2**(r-h)
    assert all(2*even(m,w)-ball(m)==fourier(m,w) for w in range(m+1))
    for j,bound in enumerate(targets,1):
        q=2**j-1
        capacity=1 if j==1 else 3*2**(j-2)
        for s in range(bound+1):
            a,b=divmod(capacity*s,q)
            assert a+1<=m and fourier(m,a+1)<=fourier(m,a)
            total=4**t*(ball(m)+(q-b)*fourier(m,a)+b*fourier(m,a+1))
            if s==bound-1:
                gap=total-2**r
            assert (total>2**r)==(s<bound)
        print(n,'rank',j,'support >=',bound,'last exclusion margin',gap)

if __name__=='__main__':
    bound(245,5,19,[6,81,136,172,196,211,221,227])
    bound(252,6,21,[15,88,143,179,202,217,227,233])
