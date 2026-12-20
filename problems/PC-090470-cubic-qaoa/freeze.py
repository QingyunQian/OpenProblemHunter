from decimal import Decimal
with open("candidate.txt") as f:
    for s in f:
        k,v=s.split()
        print(k,round(Decimal(v)*10**6))
