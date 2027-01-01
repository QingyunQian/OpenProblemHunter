"""Re-evaluate window limits, false positives, power and the low-exposure bound."""
from math import exp, pi, sqrt
q = 2 * (25/64) * 20 * (0.8e-3)**2
time = (.8/6, .8*sqrt(2.4)/3)
size = 50**2/2 * pi * (100/36000)**2 + 25 * 10 * q
good = 40 * (35900/36000)**2 * (1-90000/10000**2) * .8
mu = 50000 * q
power = 1-exp(-good * (1-(1+mu)*exp(-mu)))
raw = 5*q/200
tv = 1.5 * (40*(1.2*raw)**2*(10**10+90000)+50*10*raw)
print("q, times, size, good, power, TV")
print(q,*time,size,good,power,tv)
if not (.1<=time[0]<time[1]<=.5 and size<.033 and power>.943 and tv<.055):
    raise ValueError("threshold check")
