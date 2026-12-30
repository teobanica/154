"""Exact support orbits for the four blocks of four sites.
Python >=3.10, standard library. Run with assertions enabled.
"""
from collections import Counter, deque
from contextlib import redirect_stdout
from io import StringIO
from itertools import combinations

with redirect_stdout(StringIO()):
    from partitions import accepted, blocks, F, edges

assert len(accepted) == 678
assert all(len(z)==6 and sum(edges(e) for e in z)==F for z in accepted)
generators = [((4*b+i,4*b+i+1),) for b in range(4) for i in range(3)]
generators += [tuple((4*b+i,4*b+4+i) for i in range(4)) for b in range(3)]

def move(mask,swaps):
    for i,j in swaps:
        if ((mask>>i)^(mask>>j))&1:
            mask ^= (1<<i)|(1<<j)
    return mask

# Each generator permutes the 16-bit masks by the indicated site permutation.
def tables():
    # Avoid traversing all 2^16 masks. The image is a possible side again.
    from partitions import S
    indexes = set(S)
    for g in generators:
        M = {u:move(u,g) for u in S}
        assert set(M.values())==indexes and all(M[M[u]]==u for u in S)
        yield M

tables = tuple(tables())
def orbit(rep):
    pending=deque([rep])
    found={rep}
    while pending:
        z=pending.popleft()
        for M in tables:
            new=tuple(sorted((M[a],M[b]) if M[a]<M[b] else (M[b],M[a]) for a,b in z))
            if new not in found:
                found.add(new)
                pending.append(new)
    return found

def short(z):
    return sum(min(a.bit_count(), b.bit_count())==2 for a,b in z)
size=24**5
unseen=set(accepted)
reps=[]
while unseen:
    first=min(unseen)
    o=orbit(first)
    assert size%len(o)==0
    rep=min(o)
    r=short(rep)
    assert all(short(p)==r for p in o)
    reps.append((r,rep,len(o),size//len(o),sum(p in o for p in accepted)))
    unseen.difference_update(o)
print("Anchored hits",len(accepted),"distinct anchored partitions",len(set(accepted)))
print("Short pairs, representative, orbit, stabilizer, anchored hits")
for v in sorted(reps):
    print(*v)
print("Short pairs, orbit count, total labeled partitions")
for r in (0,2,4,6):
    sizes=[n for k,_,n,_,_ in reps if k==r]
    print(r,len(sizes),sum(sizes))
print("Total",len(reps),sum(n for k,_,n,_,_ in reps))
# The assignment count for each pair shape must reproduce the independently
# enumerated number of anchored hits after division by the number of anchors.
from partitions import S, parts
def shape(pair):
    return tuple(sorted(tuple(sorted((b&u).bit_count() for b in blocks if b&u)) for u in pair))
inventory=Counter(shape((a,b)) for a,b in combinations(S,2)
                  if a.bit_count()*b.bit_count()==16 and not set(parts(a))&set(parts(b)))
assert len(inventory)==5 and sum(inventory.values())==6990
delivered=Counter()
for r,rep,n,st,hits in reps:
    for a,b in rep:
        if r==0 or min(a.bit_count(),b.bit_count())==2:
            delivered[shape((a,b))]+=n
print("Anchor, size of anchor orbit, hits per anchor")
for pair,hits in zip([(3,4080),(3,13296),(15,240),(15,816),(51,13056)], [310,5,361,1,1]):
    q=inventory[shape(pair)]
    assert delivered[shape(pair)]==q*hits
    print(pair,q,hits)
assert len(reps)==13 and sum(x[2] for x in reps)==12835

# Independent checks of component counts and ranks of all triangle sums.
from fractions import Fraction
def angles(rep):
    groups=list(range(4))
    edgeset={}
    for pos, pair in enumerate(rep):
        for u in pair:
            touched={groups[b] for b in parts(u)}
            groups=[min(touched) if v in touched else v for v in groups]
        a,b=pair
        for i in range(16):
            if a>>i & 1:
                for j in range(16):
                    if b>>j & 1:
                        edgeset[i,j]=(pos,1)
                        edgeset[j,i]=(pos,-1)
    piv={}
    for i,j,k in combinations(range(16),3):
        v=[Fraction(0)]*6
        for e in ((i,j),(j,k),(k,i)):
            if e in edgeset:
                col,c=edgeset[e]
                v[col]+=c
        for col in range(6):
            if v[col]:
                if col in piv:
                    v=[a-v[col]*b for a,b in zip(v,piv[col])]
                else:
                    piv[col]=[a/v[col] for a in v]
                    break
    assert len(piv)==7-len(set(groups))
    return len(piv)
dimensions=[angles(rep) for _,rep,_,_,_ in sorted(reps)]
print("Angle ranks in representative order",dimensions)
print("Angle rank, number of support orbits",sorted(Counter(dimensions).items()))
assert Counter(dimensions)=={3:1,4:4,5:6,6:2}
