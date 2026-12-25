def check(value):
    if not value: raise ArithmeticError("test failed")

from math import exp,sqrt
for n in (256,4096,16384):
 for a in (0,.01):
  def k(t,p=0,step=1):return sum(exp(-t*((j/n)**(2/3)+a*(j>0))) for j in range(p,n,step))
  for s in [3,12,48,192,768,3072]:
   t=3*s
   D=sqrt(k(2*s)*k(2*t))
   c=k(t+s)/D
   h=(k(t+s,0,2)-k(t+s,1,2))/D
   check(abs(h)<=c+1e-10 and c<=1+1e-10)
   if n==16384 and s==48:check(abs(c-(.619 if a else .801))<.001)
   if s==3072:check(c>.999)
   print(n,a,s,round(c,6),round(h,6))
print("limit",round((3/4)**.75,8))

for c in (.01,.15,.8):
    for f in (0,.1,.5,.9,1):
        b=c*(2*f-1)
        eps=c*.05
        for x in (-eps,eps):
            for y in (-eps,eps):
                check(abs((1+(b+y)/(c+x))/2-f)<=eps/(c-eps)+1.e-14)
print('signed parity fraction stability checked')
