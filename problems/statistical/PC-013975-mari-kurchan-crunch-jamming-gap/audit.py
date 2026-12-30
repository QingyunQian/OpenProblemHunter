from math import log,sqrt
for a,b,c in [(3.323,4.031,3.606),(3.2807,4.0845,3.5421)]:
    print('ED,wide,empirical,removed,remaining',a,b,c,(b-c)/(b-a),(c-a)/(b-a))
def f(r):
    h=r-1
    return -log(h/.25)+(h-.25)/.25
for step in (1e-3,1e-4,1e-5):
    tangent=2*(f(sqrt(1.1**2+step**2))-f(1.1))/step**2
    print(step,tangent,-6/1.1)
    assert abs(tangent+6/1.1)<.001
for p in (0,1,2,8):
    for h in (.01,.02,.04,.07):
        a=(.1/h)**(p+1)-1
        b=(.1/.01)**(p+1)-1
        assert 0<=a/b<=(.01/h)**(p+1)
