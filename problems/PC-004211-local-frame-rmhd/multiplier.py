"""Integer check of fixed-plane force symbols. No PDE integration."""
count = 0
for x in range(-25,26):
    for y in range(-25,26):
        for z in range(-25,26):
            a=x*x+y*y
            t=a+z*z
            if not t: continue
            # squared transverse difference + longitudinal gradient
            # for unit transverse projected tensor component, denominator t^2
            left=a*z**4+z*z*a*a
            assert left==z*z*a*t and left<=z*z*t*t
            assert 4*a*z**4<=z*z*t*t
            # one longitudinal index, numerator of squared symbol = z^2 k_j^2
            for j in (x,y,z):
                assert z*z*j*j<=z*z*t
            count+=1
print(count,"nonzero wave vectors passed")
