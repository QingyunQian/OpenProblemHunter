"""Run both theorems with a single grid build, plus the alternative audit."""
from verify import region, root, jets, graph, global_bound
from gap import gap

if __name__ == '__main__':
    region()
    X, mean, H = jets(*root(8))
    cells, E = graph()
    global_bound(cells,E,X,mean,H)
    gap(cells,E)
    import audit_gap
    audit_gap.test()
