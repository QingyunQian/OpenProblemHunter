cat > improved.py <<'FILE_TJ'
from decimal import Decimal as D, getcontext
getcontext().prec=90
q=D(5).sqrt(); p=(1+q)/2; h=p+p.sqrt(); r=(1+1/(4*p)).sqrt()+1/(2*p.sqrt())
print(p,h,r)
for dec in [8,10]:
  for odd in [0,1]:
    C=(4*p**3 if odd else 4*p/(3-p)).sqrt()
    for n in range(60+odd,151,2):
      k=0; scale=D(1)
      while scale<h*r**n:scale*=p;k+=1
      H=h*r**n/scale/2/((p**3/4 if odd else p*(2+p)/4).sqrt())
      hi=C*scale;lo=hi*(1-D('1.000000001')*D(10)**(-2*dec))
      if hi-lo>20:break
      for b in range(int((lo-H)/q)-1,int((hi+H)/q)+2):
       for a in range(int(lo-b*p)-1,int(hi-b*p)+2):
        if lo<=a+b*p<=hi and abs(a+b*(1-p))<=H:
          print('first survivor',dec,odd,n,k,a,b);break
       else:continue
       break
      else:continue
      break
FILE_TJ
python3 -IS improved.py
