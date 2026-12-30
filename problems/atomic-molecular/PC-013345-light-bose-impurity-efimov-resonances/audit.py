from pathlib import Path
t=Path('verification_output.txt').read_text()
table=t.split('[3C]')[1].split('[3D]')[0]
for l in table.splitlines():
    u=l.split('|')
    if len(u)<8 or not u[0].strip().startswith(('8.0','12.','20.','40.','80.')):continue
    a,z,b=map(float,[u[0],u[2],u[4]])
    width=2*float(u[6])
    print(a,z,b,width,(b-1)/width,float(u[7]))
    assert abs((b-1)/width-float(u[7]))<.05
for lo,hi in [(.0098,.0257),(.0012,.023)]:print('angle spread',hi/lo)
