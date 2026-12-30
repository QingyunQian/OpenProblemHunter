from fractions import Fraction as F
rise=F('0.0952')-F('-0.2400')
d=F('0.6067')-F('0.5901')
print('stress change, free energy change, implied strain share',float(rise),float(d),float(1-d/rise))
for dr in ('0.','0.005','0.010','0.020'):
    b=(F('1.298')+F('1.614'))*F(dr)
    print('radius error',dr,'share interval',float(1-(d+b)/rise),float(1-(d-b)/rise))
print('one-sided 95 percent binomial upper limit for zero of eight',1-.05**(1/8))
