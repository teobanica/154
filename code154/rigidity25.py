"""Finite integer and rational checks for the order 25 arguments of Sections 9-10."""
from itertools import combinations_with_replacement
from fractions import Fraction as F
from math import gcd


def rank_one():
    survivors = []
    count = 0
    for sizes in combinations_with_replacement(range(2, 17), 5):
        total = sum(sizes)
        if total > 24:
            continue
        count += 1
        lower = F(1, 2)
        for j, k in enumerate(sizes):
            other = gcd(*(sizes[:j] + sizes[j+1:]))
            lower += F(1 if k == 5 else k, 2*other)
        if lower*total >= 25 and total*lower**2 > 25*(2*lower-1):
            continue
        survivors.append(sizes)
    assert survivors == [(2,2,2,2,2), (2,2,2,2,4)]
    print('five group sizes', count, 'remaining', survivors)
    # Half-integers in the size-2 groups and the inequalities on g.
    for twice, bound in [(1,13),(2,19)]:
        assert bound**2 <= 200*twice < (bound+2)**2
    for total, upper in [(10,F(9,2)),(12,F(15,4))]:
        assert total*upper >= 25 and total*upper**2 > 25*(2*upper-1)
    g = F(7,2)
    assert (1-g/5)**2 < F(2,5)*(F(15,2)-2*g)


def rows():
    increments = [1,2,3,5,7,10,13]
    for m,cost in [(17,7),(21,8),(23,9),(25,10)]:
        def deficit(k):
            return sum(j <= k for j in increments)
        # When testing an obstruction use only previously proved thresholds.
        for n in range(1,m+1):
            weak = min((m-n+1)//2,7)
            for k,extra in [(17,8),(21,9),(23,10)]:
                if k in increments and m-n >= k:
                    weak = max(weak,extra)
            assert 2*(cost-weak)<n
        allowed = [(r,c) for r in range(5,m-2) for c in range(2,min(cost,7)+1)
                   if 2*c<r and c+deficit(m-r)<=cost]
        # For c=2 exclude r>=7 and every full physical row.
        # For 3<=c<=6 use r<=3c+1.
        left = sorted(set(r for r,c in allowed if (c==7 or r<=3*c+1 and (c,r)!=(2,7)) and (m!=25 or c!=2)))
        print('list',m,'possible visible counts with at least 3 omissions',left)
        assert left=={17:[13],21:[],23:[19],25:[9,10,13,16,19,21,22]}[m]
        if m in (17,21,23):
            increments.append(m)


def cuts():
    for m,d in [(17,10),(21,13),(23,14),(25,15)]:
        checked = 0
        for t in range(m,26):
            if t*t < 25*m:
                continue
            for a in range(1,t):
                for b in range(1,t-a+1):
                    checked += 1
                    if m in (23,25) and a*(t-b)>=25*(d//2-2) and b*(t-a)>=25*((d+1)//2-2):
                        if m==25:
                            assert t-b<=17 and t-a<=17
                        elif t==24:
                            assert t-b<=16 and t-a<=16
                        else:
                            assert min(a*(t-b),b*(t-a))>125
                    l,h=d//2-1,(d+1)//2-1
                    if a*(t-b)<25*l or b*(t-a)<25*h:
                        continue
                    size=l+h+(a*(t-a)+24)//25+(b*(t-b)+24)//25
                    if size<=m:
                        assert m==17 and a==b and a*(t-a)==100 and t==25
                        # Extremal trace with only 8 labels on one side would need
                        # every neighbour of every minimum row to have maximal degree.
                        assert a==5 and a*20==100
        print('opposite cuts',m,'tested',checked)


def squares():
    def B(k):
        return sum(j<=k for j in (1,2,3,5,7,10,13,17,21,23))
    keep=[]
    for m in range(17,23):
        for a,b,c in combinations_with_replacement(range(5,7),3):
            if a+b+c<=m and 2+B(m-a)<=8 and 4+B(m-a-b)<=8 and 6+B(m-a-b-c)<=8:
                keep.append((m,a,b,c))
    print('rank 3',keep)
    assert keep==[(17,5,6,6),(18,6,6,6)]


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable Python assertions.')
    rank_one()
    rows()
    cuts()
    squares()
