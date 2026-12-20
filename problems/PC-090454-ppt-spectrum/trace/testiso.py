from math import comb,log2
def coeff(n,j):
    a=[3**j]
    for i in range(n):
        v=(3*n-4*j-2*i)*a[i]-(n-i+1)*(a[i-1] if i else 0)
        x,r=divmod(v,3*(i+1));assert not r
        a.append(x)
    return a
if __name__=='__main__':
 for n in (100,200,300,400,500,600,700,800,900,1000,1100):
    k=3*n//100
    a=list(map(abs,coeff(n,n-k)))
    print(n,log2(sum(a))/n-1,1-log2(comb(n,k)*3**k)/(2*n),min((i for i,v in enumerate(a) if v<0),default=None))
    if n<=500:
        f=[0]*(n+1)
        for i,v in enumerate(a):
            for j,w in enumerate(coeff(n,i)):f[j]+=w*v
        print('neg',sum(x<0 for x in f), [j for j in range(n+1) if f[j]<0][:5])
