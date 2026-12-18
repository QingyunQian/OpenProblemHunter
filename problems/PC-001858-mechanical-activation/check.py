from math import exp,log,erfc,sqrt
for f in (lambda e:exp(-e),lambda e:(exp(-e)+exp(-e/3))/2,lambda e:erfc(sqrt(e)),lambda e:1/e):
    s=[log(f(j)/f(j+1)) for j in range(1,5)]
    print([round(x,8) for x in s])
    if (abs(s[0]-1)<1e-10)!=(max(s)-min(s)<1e-10):raise ArithmeticError
