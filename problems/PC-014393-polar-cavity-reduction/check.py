from fractions import Fraction as F
# In mass coordinates choose bare frequency squared 1.
def det(x):
    return (3-x)*(2-x)*(5-x)-(5-x)-(2-x)


for a,b in ((0,2),(2,5),(5,8)):
    if det(a)*det(b)>=0:
        raise ArithmeticError
    a,b=F(a),F(b)
    for _ in range(20):
        m=(a+b)/2
        if det(m)*det(a)>0:
            a=m
        else:
            b=m
    print("squared frequency bracket",a,b)
if det(0)!=23 or F(1,2)+F(4,5)+F(1,2)+F(1,5)!=2:
    raise ArithmeticError
print("static screened inverse stiffness",F(10,23))
