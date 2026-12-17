"""Exact arithmetic for the six choices of averaging weight. Python 3."""
from fractions import Fraction as F
def need(x):
    if not x:raise ArithmeticError
old=[(271441,177120),(48841,29520),(588747,328000),(53824,27675),(1215245,578592),(207507,91840)]
weights=[2339,2159,2071,2019,1985,1961]
def check(k,integer,verbose=True):
    n=k+2
    H=F(n,k)**2
    a=F(integer,10000)
    h=(1-a)/3
    t=(H-1)/(H-h)
    beta=H*t*(1-t)
    f=h-(1-t)/(k*t)
    g=beta/t**2
    need(0<a<1 and F(1,2)<t<1 and f>0 and g>0)
    need(beta==t*(1-t*h))
    # PSD check in the coordinates sqrt(C),sqrt(ell).
    need(f>a/2 and g>a and (f-a/2)*(g-a)>a*a/2)
    need(2*f*g>a*(g+2*f))
    u=1/beta
    v=F(*old[k-1])
    L=H/(H-1) if H>2 else 4/H
    t0=(H-1)/(H-F(19,60))
    need(v==1/(H*t0*(1-t0)) and L<u<v)
    grid=10**6
    top=-((-u*grid).__floor__())
    need(u<F(top,grid)<v)
    if verbose:print(n,integer,t,u,'<',f'{top//grid}.{top%grid:06d}', 'prior',v,'lower',L,'gap closed >',int((v-u)/(v-L)*100),'%')
def run():
    for k,i in enumerate(weights,1):check(k,i)
    for k,i in enumerate(weights,1):
        try:check(k,i+1,False)
        except ArithmeticError:pass
        else:raise ArithmeticError('expected rejection at the next grid point')
    print('PASS six exact bounds and six rejected larger weights')
if __name__=='__main__':run()
