def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
from itertools import product
def law(count,lifetime,kernel):
    # finite bins, clocks start at the initial cut
    atoms={}
    for b,p in enumerate(lifetime):
        for y,q in enumerate(kernel):
            event=() if b==len(lifetime)-1 else ((b+1+y,y),)
            atoms[event]=atoms.get(event,F())+p*q
    d={():F(1)}
    for _ in range(count):
        new={}
        for a,p in d.items():
            for b,q in atoms.items():
                z=tuple(sorted(a+b))
                new[z]=new.get(z,F())+p*q
        d=new
    return d
life=[F(1,3),F(2,9),F(4,27),F(8,27)]
marks=[F(1,4),F(1,2),F(1,4)]
for n in range(7):
    d=law(n,life,marks)
    check(sum(d.values())==1 and min(d.values())>=0)
    check(d[()]==life[-1]**n)
    for t,j in product(range(3),range(3)):
        mean=sum(p*w.count((t+1+j,j)) for w,p in d.items())
        check(mean==n*life[t]*marks[j])
    print(n,len(d),d[()])
for v in (F(0),F(3,5),F(-12,13)):
    for r in range(-20,21):
        a=1+2*abs(r)
        check(a+v*r>0)
        check(((a+v*r)**2-(r+v*a)**2)/(1-v*v)==a*a-r*r>0)
print("retardation and interval checks passed")


# The same one-body diagonal need not fix higher counts.
for a,b in product([F(i,5) for i in range(6)],repeat=2):
    mixed=(a*a+b*b)/2
    split=a*b
    check(mixed-split==(a-b)**2/2)
for n in range(1,7):
    d=law(n,life,marks)
    # survival here means no emission by the end of the input bins.
    check(sum((n-len(events))*p for events,p in d.items())==n*life[-1])
    if n==1:
        check(all(len(events)<=1 for events in d))
        check(sum(p for events,p in d.items() if events)==1-life[-1])
print("joint diagonal, bin survival and single-particle removal checked")
