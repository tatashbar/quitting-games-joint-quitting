#!/usr/bin/env python3
"""Rational checks of the two payoff-target examples and their certificates.

Run: python3 check_payoff_examples.py [output-tables.json]
If a path is given, the three example tables are written to it (the file equals
payoff_example_tables.json)."""
from fractions import Fraction as F
import itertools
import json
import sys


def matmul(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def matvec(a, v):
    return tuple(sum(x*y for x, y in zip(row, v)) for row in a)


def table(m, joint_mask, target):
    n = len(m)
    r = [tuple(-1 for _ in range(n)) for k in range(2**n)]
    for j, col in enumerate(zip(*m)):
        r[1 << j] = col
    r[joint_mask] = target
    return r


def verify_exact_first_row(r, joint_mask):
    """Outcomes are certain at date 1, even following any unilateral move."""
    n = len(r[0])
    assert joint_mask.bit_count() == 2
    truth = r[joint_mask]
    for i in range(n):
        changed = joint_mask ^ (1 << i)
        assert changed != 0 and truth[i] > r[changed][i]


# One physical singleton atom can support a negative honest payoff.
r2=[(-1,-1),(0,-1),(1,0),(0,-2)]
v2=r2[1]
assert v2[0]>r2[0][0] and v2[1]>r2[3][1] and v2[1]<0
print("Physical singleton test: J=0, target", v2)

m3 = [[0, F(1,10), 1], [F(1,10), 0, 1], [F(1,2), -1, 0]]
b3 = ((-20,20,-2), (-10,10,-2), (2,-1,F(1,5)))
assert matmul(b3, m3) == [[int(i==j) for j in range(3)] for i in range(3)]
a3 = (F(2,5),F(1,5),F(2,5))
v3 = matvec(m3,a3)
assert v3 == (F(21,50),F(11,25),0) and sum(a3)==1 and min(a3)>0
r3 = table(m3,3,v3)
verify_exact_first_row(r3,3)
B3=nu3=1
eps3,J3 = F(1,10000),F(1,1000)
q3=eps3/nu3
res3=B3*(J3+q3)
min_a1=a3[0]-42*res3
min_a2=a3[1]-22*res3
floor3=F(1,10)*min_a1*min_a2
ceiling3=2*eps3+2*B3*q3+5*B3*J3
assert min_a1==F(3538,10000) and min_a2==F(1758,10000)
assert floor3==F(6219804,10**9) and ceiling3==F(54,10000)
assert floor3>ceiling3
print("Three-player order certificate:",floor3,">",ceiling3,"so J > 1/1000")


m4=[[0 if i==j else 3 if i//2==j//2 else -1 for j in range(4)] for i in range(4)]
a4=tuple(F(x,7) for x in (2,2,3,0))
v4=matvec(m4,a4)
assert v4==tuple(F(x,7) for x in (3,3,-4,5))
r4=table(m4,5,v4)
verify_exact_first_row(r4,5)
orders=((0,1,2,3),(1,0,2,3))
moment=[]
for j in range(4):
    z=sum(F(1,2)*m4[j][k]*a4[j]*a4[k]
          for p in orders for k in range(4) if p.index(j)<p.index(k))
    moment.append(z)
assert moment == [0]*4
print("Four-player order relaxation passes:",moment)
h4,radius4,tau4=F(1,10),F(1,10**8),F(1,10**4)
assert tau4*tau4==radius4
B4,n4=3,4
m=1//h4
unmasked_mass=(2*m+1)*n4*tau4
assert unmasked_mass==F(84,10000) and unmasked_mass<1-2*radius4
lower=min(map(abs,v4))-2*B4*radius4-B4*unmasked_mass
L=n4*(n4-1)*radius4/h4
filler=B4*h4+(2+5*B4)*radius4/tau4
atom=B4*L+n4*radius4/h4+2*B4*radius4
assert lower>F(2,5)>max(filler,atom)
assert filler==F(3017,10000) and atom<F(1,1000)
print("Four-player hierarchy:", lower, ">", max(filler, atom), "so J > 1/100000000")

if len(sys.argv)>1:
    with open(sys.argv[1],"w",encoding="utf-8",newline="\n") as f:
        tables={"mask_encoding":"bit i is player i+1 quitting; mask 0 is Never",
                "games":[{"payoffs_by_mask":[[str(x) for x in row] for row in R],
                          "target":[str(x) for x in v]}
                         for R,v in ((r2,v2),(r3,v3),(r4,v4))]}
        json.dump(tables,f,indent=2)
        f.write("\n")
print("All exact ordering and payoff certificate checks passed.")
