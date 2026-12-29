"""Alternative NS run with new viscosity, starting field and step."""
from verify import simulate, analyze
if __name__=="__main__":
    analyze(*simulate(n=32,nu=.05,dt=.008,T=32.,seed=12234))
    print("PASS")
