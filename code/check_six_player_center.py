#!/usr/bin/env python3
"""Exact finite checks for the six-player reference cycle and the final payoff table.

Run: python3 check_six_player_center.py [output-table.json]
If a path is given, the program writes all 384 entries of the final payoff table
as exact fractions (the file equals six_player_payoffs.json).
It checks the rational atom and interval endpoints, the Jacobian and the arithmetic
bounds. The extension to the whole payoff ball and the exact nonexistence rest on
the written proofs in the paper.
"""
from fractions import Fraction as F
import itertools
import json
import sys

PLAYER_NAMES=("0","1","2","g","h","z")
kappa=F(1,10**9)
d_final=F(1,10**75)
radius=F(1,10**80)
s=F(16,39)+F(1,10000)
r=F(1,4)
u=(26*s-3)/(12+13*s)
q1=1/(1+u); w1=3*(1-q1)
q2=1/(1+w1); w2=3*(1-q2)
qa=1/(1-r+r*s+r*s*w2)
assert qa==1/(1+F(3,40000))
assert r*s*q1*q2*qa==F(1,27)

# Auxiliary singleton rewards from primaries. This construction is done at
# the signed center with d=0; do not recompute them at the final d>0 center.
A={}
for i,desired in ((3,F(-299,100)),(4,F(101,100))):
    A[i,0]=(desired-s)/(1-s)
    v=qa/200+(1-qa)*A[i,0]
    A[i,1]=A[i,2]=(1-q1*q2*v)/(1-q1*q2)

def cyclic_solo(i,j,offset):
    d=(i-j)%3
    return (0,-1,3)[d]

def make_table(d):
    R=[]
    for mask in range(64):
        P=[j for j in range(3) if mask>>j&1]
        U=[j for j in range(3,6) if mask>>j&1]
        pay=[None]*6
        if mask==0:
            pay=[-1]*6
        elif P:
            for i in range(3):
                if len(P)==1:
                    j=P[0]
                    if i!=j:
                        pay[i]=cyclic_solo(i,j,0)
                    elif i==0:
                        pay[i]=-kappa if U and 5 not in U else 0
                    else:
                        pay[i]=d/4 if U else 0
                elif len(P)==2:
                    pay[i]=F(1,10000) if i in P else F(1,10)
                else:
                    pay[i]=F(1,1000)
            for i in (3,4):
                pay[i]=-10 if i in U else A[i,P[0]] if len(P)==1 else 0
            pay[5]=-10 if 5 in U else 1
        else:
            pay[0]=1 if 5 in U else kappa if len(U)==1 else -2*kappa
            for i in (1,2):
                pay[i]=1 if 5 in U else d
            for i in (3,4,5):
                if len(U)==1:
                    pay[i]=cyclic_solo(i,U[0],3)
                elif len(U)==2:
                    pay[i]=F(1,100) if i in U else 100 if i==5 else F(1,10)
                else:
                    pay[i]=F(1,1000)
        assert all(v is not None for v in pay)
        R.append(tuple(map(F,pay)))
    return R

R0=make_table(F(0))
Rd=make_table(d_final)
deltas=[(m,i,Rd[m][i]-R0[m][i]) for m in range(64) for i in range(6) if Rd[m][i]!=R0[m][i]]
assert len(deltas)==20
assert sum(v==d_final for _,_,v in deltas)==6
assert sum(v==d_final/4 for _,_,v in deltas)==14
assert all(Rd[1<<i][i]==0 for i in range(6))
assert tuple(Rd[0])==(-1,)*6
assert d_final+radius < 2*d_final and 2*radius<d_final/4


# Raw entry assertions in the final normalized tube (perturbation ≤2*radius
# per normalized payoff; use ≤4*radius for a difference conservatively).
nr=2*radius
for m in range(1,64):
    P=[j for j in range(3) if m>>j&1]
    U=[j for j in range(3,6) if m>>j&1]
    if not P:
        assert Rd[m][0]-nr>-3*kappa
        if 5 in U: assert Rd[m][0]-nr>F(99,100)
        for i in (1,2):
            qo=Rd[m|1<<i][i]
            assert qo-nr>0 and qo+2*nr<Rd[m][i]
            if 5 in U:
                assert F(99,100)<Rd[m][i]-nr<Rd[m][i]+nr<F(101,100)
            else:
                assert 0<Rd[m][i]-nr<Rd[m][i]+nr<2*kappa
        dd=Rd[m|1][0]-Rd[m][0]
        if 5 in U: assert dd+2*nr<-F(99,100)
        else: assert dd+2*nr<2*kappa
    if len(P)==1 and 1 in P: assert Rd[m][1]+nr<2*kappa
    if len(P)==1 and 0 in P: assert -2*kappa<Rd[m][0]-nr<Rd[m][0]+nr<kappa/10
    if len(P)>=2:
        assert Rd[m][0]-nr>0 and Rd[m][1]+nr<F(11,100)
        for i in P:
            assert Rd[m][i]-nr>0 and Rd[m][i]+nr<F(2,1000)
    for i in range(3):
        if P and i not in P:
            dd=Rd[m|1<<i][i]-Rd[m][i]
            if len(P)==2: assert dd+2*nr<0
            elif Rd[m][i]>0: assert -F(301,100)<dd-2*nr<dd+2*nr<-F(299,100)
            else: assert F(99,100)<dd-2*nr<dd+2*nr<F(101,100)
    for i in (3,4): assert -11<Rd[m][i]-nr<Rd[m][i]+nr<4
    if P: assert -11<Rd[m][5]-nr<Rd[m][5]+nr<2
    else: assert Rd[m][5]+nr<F(10001,100)
assert all(v+nr<0 for v in Rd[0])

if len(sys.argv)>1:
    with open(sys.argv[1],"w",encoding="utf-8",newline="\n") as out:
        json.dump({"players": PLAYER_NAMES, "mask_encoding": "bit i = player i quits; mask 0 = Never",
                   "raw_radius": str(radius), "d": str(d_final), "kappa": str(kappa),
                   "payoffs_by_mask": [[str(v) for v in row] for row in Rd]},out,indent=2)
        out.write("\n")

def subset_law(ps):
    for bits in itertools.product((0,1), repeat=len(ps)):
        m=0; p=F(1)
        for (i,a),b in zip(ps,bits):
            if b:
                p*=a
                m|=1<<i
            else:
                p*=1-a
        yield m,p

phases=[("gate",[(3,F(1,2)),(4,F(1,2))]),("0-atom",[(0,1-s)]),
        ("2-diffuse",[(2,1-q2)]),("1-diffuse",[(1,1-q1)]),("0-diffuse",[(0,1-qa)])]
laws=[dict(subset_law(ps)) for _,ps in phases]
survivals=[law[0] for law in laws]
def stage(law,X,R=R0):
    return tuple(law[0]*X[i]+sum(p*R[m][i] for m,p in law.items() if m)
                 for i in range(6))
Y=(F(0),)*6
for law in reversed(laws):
    Y=stage(law,Y)
Z=tuple(v/(1-F(1,27)) for v in Y)
values=[None]*len(laws)
X=Z
for j in reversed(range(len(laws))):
    values[j]=X=stage(laws[j],X)
assert values[0]==Z
joint=sum(v for m,v in laws[0].items() if m.bit_count()>=2)/(1-F(1,27))
assert joint==F(27,104)
assert Z[5]==F(2777,104)>26
assert values[1][3]==-F(299,100) and values[1][4]==F(101,100)

atom_margins=[]; diffuse_positive=[]
for j,(name,ps) in enumerate(phases):
    V=values[j]
    nextV=values[(j+1)%len(values)]
    if "diffuse" in name:
        (actor,_),=ps
        assert V[actor]==nextV[actor]==0
        for i in range(6):
            if i!=actor:
                assert V[i]>=0 and nextV[i]>=0
                diffuse_positive.extend(v for v in [V[i],nextV[i]] if v>0)
        continue
    for i in range(6):
        others=[(a,b) for a,b in ps if a!=i]
        q=sum(w*R0[m|(1<<i)][i] for m,w in subset_law(others))
        c=sum(w*(R0[m][i] if m else nextV[i]) for m,w in subset_law(others))
        assert V[i]==c
        if i in dict(ps):
            assert q==c
        else:
            assert c>q
            atom_margins.append((name,PLAYER_NAMES[i],c-q))
assert min(m for _,_,m in atom_margins)==3*kappa/4
assert all(m>F(1,10**6) for f,i,m in atom_margins if (f,i)!=("gate","0"))
assert min(diffuse_positive)> F(1,10**6)
max_zsolo=max(Rd[m][5] for m in [0]+[1<<j for j in range(6)])
max_zjoint=max(Rd[m][5] for m in range(1,64) if m.bit_count()>1)
assert max_zsolo==3 and max_zjoint==100
assert (Z[5]-F(1,10**25)-F(1,10)-max_zsolo-radius)/(max_zjoint-max_zsolo+2*radius)>F(23,100)
print("Signed-center phase values:")
for (name,_),V in zip(phases,values):
    print(name,*(str(v) for v in V))
print("Atom strict margins:")
for name,i,m in atom_margins:
    print(name,i,str(m))
print("Joint mass",joint,"z target",Z[5],"min other positive diffuse endpoint",min(diffuse_positive))

class D:
    """Four-component exact forward directional derivatives over rationals."""
    def __init__(self,v,g=None):
        if isinstance(v,D):
            self.v,self.g=v.v,v.g
        else:
            self.v=F(v); self.g=(F(0),)*4 if g is None else tuple(map(F,g))
    def __add__(self,o):
        o=D(o);return D(self.v+o.v,(a+b for a,b in zip(self.g,o.g)))
    __radd__=__add__
    def __neg__(self):
        return D(-self.v,(-a for a in self.g))
    def __sub__(self,o):return self+-D(o)
    def __rsub__(self,o):return D(o)+-self
    def __mul__(self,o):
        o=D(o);return D(self.v*o.v,(a*o.v+self.v*b for a,b in zip(self.g,o.g)))
    __rmul__=__mul__
    def __truediv__(self,o):
        o=D(o);return D(self.v/o.v,((a*o.v-self.v*b)/(o.v**2) for a,b in zip(self.g,o.g)))
    def __rtruediv__(self,o):return D(o)/self

def residual(o,R):
    w0,x,y,s=o
    a=[-R[1<<j][(j+1)%3] for j in range(3)]
    b=[R[1<<j][(j-1)%3] for j in range(3)]
    r=1/((1+x)*(1+y))
    q1=a[1]/(a[1]+w0)
    w1=b[1]*(1-q1)
    q2=a[2]/(a[2]+w1)
    w2=b[2]*(1-q2)
    Graw=[R[8][j]*x+R[16][j]*y+R[24][j]*x*y for j in range(3)]
    qa=a[0]/(a[0]*(1-r+r*s)+r*s*w2+r*Graw[1])
    out=[w0-b[0]*(1-qa*(1-r+r*s))-qa*r*Graw[2]]
    for i,other,zodds in ((3,4,y),(4,3,x)):
        Q=R[24][i]*zodds/(1+zodds)
        Ai=[R[1<<j][i] for j in range(3)]
        X=(1-s)*Ai[0]+s*((1-q2)*Ai[2]+q2*(1-q1)*Ai[1]+q2*q1*((1-qa)*Ai[0]+qa*Q))
        out.append((R[24][i]-R[1<<other][i])*zodds-X)
    out.append(Graw[0]/kappa)
    return out

center=(u,F(1),F(1),s)
jets=[D(v,(i==j for j in range(4))) for i,v in enumerate(center)]
R=residual(jets,R0)
assert all(g.v==0 for g in R)
J=[list(g.g) for g in R]

def det(A):
    if not A:return F(1)
    return sum((-1)**j*a*det([row[:j]+row[j+1:] for row in A[1:]]) for j,a in enumerate(A[0]))
dj=det(J)
assert J[0][0]>F(69,100)
assert J[3]==[0,-1,-1,0]
assert abs(dj)>3
assert abs(dj/J[0][0])>5
Cof=[[(-1)**(i+j)*det([row[:j]+row[j+1:] for k,row in enumerate(J) if k!=i]) for j in range(4)] for i in range(4)]
inverse_inf=max(sum(abs(Cof[j][i]/dj) for j in range(4)) for i in range(4))
assert inverse_inf<10**18
print("center determinant",dj,"Schur determinant",dj/J[0][0],"inverse infinity norm",inverse_inf)

# Finite arithmetic used in complex-analytic bootstrapping estimates.
P=F(1,100); theta=F(1,10**13); normerr=2*theta
rmax=1/(2-P)**2
rdiff=(4*P+P**2)/(4*(2-P)**2)
minA=1+u-P-normerr
def frac_pert(base_x, dx, denom_min):
    return normerr*(base_x+dx)/denom_min+3*(dx+normerr*base_x)/(denom_min*(1+base_x))
dw1=frac_pert(u,P,minA)
minB=1+w1-dw1-normerr
dw2=frac_pert(w1,dw1,minB)
assert minA>F(143,100) and minB>F(190,100)
assert rmax<F(253,1000) and rdiff<F(26,10000)
assert dw1<F(151,10000) and dw2<F(13,1000)
assert s+P<F(421,1000) and w2+dw2<F(146,100)
dD1=rmax*normerr*(2*(1+P)+(1+P)**2)
df=rdiff*(1-s)+rmax*P
dag=normerr*(1-r+r*s+df)+df+rdiff*s*w2+rmax*P*w2+rmax*(s+P)*dw2+dD1
assert dD1<F(1,10**12) and dag<F(15,1000)
assert 1/qa-dag>F(98,100) and 1/(1/qa-dag)<F(103,100)
assert (1+normerr)/minA<F(71,100) and (1+normerr)/minB<F(54,100)
assert max(abs(v)+normerr for v in A.values())<6
assert F(1,100)+normerr<F(12,1000)
assert 2+normerr/kappa<F(2001,1000)
assert rmax*(s+P)*F(103,100)*F(71,100)*F(54,100)<F(5,100)

# A uniform 1000 modulus bound for all phase-value and guard functions:
# one prefix multiplier may exceed one (qa), by at most 1.03.
b_gate=rmax*(2*(1+P)+(1+P)**2)*101
b_ret=[(1+a)*6 for a in [s+P,F(54,100),F(71,100),F(103,100)]]
value_modulus=F(103,100)*(b_gate+sum(b_ret))/F(95,100)
gate_quit_modulus=101*max(rmax*(2+P)**2,(2+P)/(2-P))
singleton_quit_modulus=101*(1+2*(s+P))
assert max(gate_quit_modulus,singleton_quit_modulus)+value_modulus<1000
assert (u+P)+4*(1+F(103,100)*(1+rmax+rmax*(s+P)))+F(103,100)*dD1<1000
assert 4*(1+P)+F(103,100)*(sum(b_ret)+F(12,1000))<1000
assert F(2001,1000)*(2*(1+P)+(1+P)**2)<1000

theta_gap=2*d_final
inverse_bound=10**18
xrad=F(1,10**32)
assert inverse_bound*384*(2*10**16)*theta_gap<F(16,10**39)
lip=inverse_bound*4*(4*(8*10**7)*xrad+384*(4*10**18)*theta_gap)
assert lip<F(13,10**6)
assert inverse_bound*384*(2*10**16)*theta_gap+lip*xrad<xrad
guarddiff=4*(2*10**5)*xrad+384*(2*10**16)*theta_gap
assert guarddiff<F(1,10**25)
print("Holomorphic bounds arithmetic: |w1 drift|",float(dw1),"|w2 drift|",float(dw2),
      "|qa denominator drift|",float(dag),"contraction slope upper",float(lip))
print("All exact finite checks passed.")

