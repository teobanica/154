"""Exact checks for the tripartite construction. No external packages."""
from itertools import combinations, product
from collections import Counter
from math import comb

if not __debug__:
    raise RuntimeError("Assertions must be enabled")
# Coordinates 0,1 for A,B, 2..5 for C, 6..8 for D, 9..11 for E.
H = [(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)]
R = [[2-3*(i==j) for j in range(3)] for i in range(3)]
rows = []
for i,h in enumerate(H):
    rows.append([1,1]+[int(i==j) for j in range(4)]+list(h)*2)
for j,s in product(range(3),[1,-1]):
    rows.append([0,0]+[h[j] for h in H]+[
        (eps*s*R[j][l]-int(l==j))//2 for eps in (1,-1) for l in range(3)])
T = [[0]*12 for _ in range(12)]
edges = set()
def edge(a,b):
    assert a!=b
    e=tuple(sorted((a,b)))
    assert e not in edges
    edges.add(e)
for a,b in [(0,1)]+[(1,j) for j in range(2,6)]+[(j,0) for j in range(2,6)]:
    T[a][b]=1
    T[b][a]=-1
    edge(a,b)
def dot(x,y):
    return sum(a*b for a,b in zip(x,y))
for i,x in enumerate(rows):
    assert set(x)<= {-1,0,1}
    assert all(not dot(x,y) for y in T)
    assert all(dot(x,y)==9*(i==j) for j,y in enumerate(rows))
for i,j in product(range(12), repeat=2):
    assert dot(T[i],T[j])+sum(x[i]*x[j] for x in rows)==9*(i==j)
print("Leaf identities: 10 orthogonal nine-term rows, skew complement of rank 2.")
# Merge the minus center for j=0 (row 5) with D_0 (leaf 6).
centers = [12,13,14,15,16,6,17,18,19,20]
for x,b in zip(rows,centers):
    for a,w in enumerate(x):
        if w:
            edge(a,b)
colors = [0,1]+[2]*4+[0]+[1]*5+[3]*9
degree=Counter(v for e in edges for v in e)
assert len(edges)==99 and len(colors)==21
assert all(colors[a]!=colors[b] for a,b in edges)
assert all(degree[v]==9*(1+(v==6)) for v in range(21))
print("Quotient graph: 21 vertices, 99 edges, degree 18 once and 9 twenty times.")
# Each selected mode is a pair consisting of an atom and a nonzero frequency.
def verify(m):
    k=m//3
    assert m>=21 and m==3*k
    cells=set()
    modes=set()
    for x,y in product(range(3),repeat=2):
        linear=[x,y,(x+y)%3,(x-y)%3]
        atom=[linear[z] for z in colors]
        for a,b in edges:
            cells.add((a,b,atom[a],atom[b]))
        for v in range(21):
            for slot in range(1+(v==6)):
                frequency=1+3*slot+(x if colors[v]==1 else y)
                assert 0<frequency<k
                modes.add((v,atom[v],frequency))
    assert len(cells)==99*9 and len(modes)==9*22
    for v in range(m):
        assert m-1-degree[v]==3*(k-1-degree[v]//3)+2>=0
    pairs=comb(m,2)-len(edges)
    assert 9*11+pairs==comb(m,2)
    assert (len(cells)*k*k+pairs*m*m)*2+m**3==m**4
    print("side",m,"order",m*m,"tripartite",9,"bipartite",90+pairs,
          "rank one",m,"cells",m**4)
for m in (21,24,27,30,60):
    verify(m)
