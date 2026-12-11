"""Exact Fraction checks for the four-player box; the infinite-horizon conclusions are proved in the paper."""
from fractions import Fraction as F
from itertools import permutations
from math import prod
from pathlib import Path
import json

def c(x): return F(str(x))
N=4
team=(1,0,3,2)
eager=(2,3,1,0)
M=[[0,3,-1,-1],[3,0,-1,-1],[-1,-1,0,3],[-1,-1,3,0]]

def subset(m):
    return [i for i in range(N) if m>>i&1]

def det(A):
    n=len(A)
    return sum((-1)**sum(t[i]>t[j] for i in range(n) for j in range(i+1,n))
               * prod(A[i][t[i]] for i in range(n))
               for t in permutations(range(n)))

def classification():
    census=[(0,1)]
    for mask in range(1,16):
        S=subset(mask)
        A=[[M[i][j] for j in S] for i in S]
        d=det(A)
        if len(S)==1:
            assert d==0
            continue
        k=len(S)
        assert abs(d)>{2:1,3:2,4:9}[k]*k*c(3.01)**(k-1)*c(.01)
        z=[F(det([[A[i][j] if j!=h else -1 for j in range(k)] for i in range(k)]),d)
           for h in range(k)]
        if min(z)<=0: continue
        slack=[1+sum(M[i][j]*v for j,v in zip(S,z)) for i in range(4) if i not in S]
        if min(slack,default=1)<0: continue
        assert min(slack,default=1)>0
        census.append((mask,1 if d>0 else -1))
    assert len(census)==9 and sum(d for _,d in census)==1
    print("degree census:",census)

def box_bounds():
    a,b=c(.8),c(1.3)
    low=(2*c(.99)*a+c(9.8)*a*a-c(.01))/(c(3.009)*(1+a)**2)
    high=(2*c(1.01)*b+c(10.2)*b*b)/(c(2.98)*(1+b)**2)
    jac=c(9.33)/(c(2.98)*(1+a)**2)
    assert a<c(.8047)<low<high<c(1.2601)<b
    assert jac<c(.96632)
    def g(t):return (c(1.02)+c(9.21)*t)/(1+t)
    assert c(8.19)*(1+b)<2*g(a)*(1+a)**2
    assert c(1.02)<(1990-c(10.2))/F(5,2)
    t=c(1.01)/(99-c(1.01))
    x=c(1.02)*t/c(2.98)
    margin=c(2.98)-2*(c(1.02)+F(11,99))
    assert x<c(.00353) and 101*x+2010*x*x<c(.382)
    assert margin>c(.717)
    print("port odds bounds:",low,high,"Jacobian row-sum bound:",jac)
    print("stationarity: full margin",margin,"triple odds bound",x)

def payoff_table():
    t={}
    u=F(1,200)
    for mask in range(16):
        S=subset(mask)
        out=[]
        for i in range(N):
            n=len(S)
            if not n: v=F(-1)
            elif n==1: v=F(M[i][S[0]])
            elif n==2 and team[S[0]]==S[1]: v=u if i in S else -F(3993,400)
            elif n==2:
                if i not in S: v=F(1,2)
                else: v=u if any(j!=i and eager[j]==i for j in S) else F(-100)
            else: v=F(-2000) if i in S else F(1,2)
            out.append(v)
        t[mask]=tuple(out)
    return t

def row(t,p,X):
    honest=tuple(sum(prod(p[j] if mask>>j&1 else (1-p[j]) for j in range(N))
                     *(t[mask][i] if mask else X[i]) for mask in t)
                 for i in range(N))
    gain=[]
    for i in range(N):
        q=w=F(0)
        for m in t:
            if m>>i&1: continue
            prob=prod(p[j] if m>>j&1 else (1-p[j]) for j in range(N) if j!=i)
            q+=prob*t[m|1<<i][i]
            w+=prob*(t[m][i] if m else X[i])
        assert honest[i]==p[i]*q+(1-p[i])*w
        gain.append(max(q,w)-honest[i])
    return honest,tuple(gain)

def pair_center(t):
    u,v=F(1,400),-F(599,200)
    A,B=(F(1,2),F(1,2),F(0),F(0)),(F(0),F(0),F(1,2),F(1,2))
    assert row(t,A,(v,v,u,u))==((u,u,v,v),(0,0,0,0))
    assert row(t,B,(u,u,v,v))==((v,v,u,u),(0,0,0,0))
    for i in range(4):
        for p in (A,B):
            assert prod(1-p[j] for j in range(4) if j!=i)<=F(1,2)
    print("rational interior witness: alternating hazards 1/2, exact one-shot gains zero")

def premium_proof():
    tau=F(1,10**12); eta=1000*tau; L=250000; d=c(.000251)
    E=J=F(1,10**25)
    projection=c(6.02)*(4*J/tau+2*tau)+2014*J
    bad=4*J/tau+J+tau+4*E/(650*tau)
    assert projection<15*tau and bad<2*tau
    assert 304*tau+4*E/tau+projection<eta
    assert 202*tau+2010*tau*tau+8044*J+303*tau+15*tau+E<eta
    assert eta-4*tau-15*tau-304*tau>650*tau
    assert c(.01)*c(5e-9)>2*tau
    assert (2*eta+8*tau)/c(.001)<c(2.01e-6)<c(2.47e-6)<(L*eta-eta-8*tau)/101
    assert -c(.99)*(c(.9)-4*tau)+c(3.01)*(c(.1)+4*tau)<-F(1,2)
    assert c(.2425)-4/F(25)>c(.08)
    assert -d+c(.99)*(2*d)-8*tau>eta+8*tau
    assert -d+c(.99)*(c(.004)-2*d-2*tau)-c(3.01)*(2*d)-8*tau>eta+8*tau
    assert (c(1.98)*c(.096)-2*d)/c(4.99)>c(.037)>c(.01)+2*tau
    print("projection/trapping arithmetic: epsilon,J<=1e-25, exact constants PASS")

def payoff_bounds(mask,i):
    S=subset(mask)
    if len(S)==0: return c(-1.01),c(-.99)
    if len(S)==1:
        if i in S: return F(0),F(0)
        return (c(2.99),c(3.01)) if team[i]==S[0] else (c(-1.01),c(-.99))
    if len(S)==2:
        j,k=S; same=team[j]==k
        if i not in S:
            return (c(-10.2),c(-9.8)) if same else (F(0),F(1))
        return (c(.001),c(.01)) if same or any(j!=i and eager[j]==i for j in S) else (F(-101),F(-99))
    return (F(-2010),F(-1990)) if i in S else (F(0),F(1))

def boundary_table():
    r={}
    for m in range(16):
        v=[]
        for i in range(4):
            a,b=payoff_bounds(m,i)
            if not m: v.append(F(-1)); continue
            use_hi=bool(m>>i&1)!=(i==2)
            v.append(b if use_hi else a)
        r[m]=tuple(v)
    return r

def stationary_payoffs(t,p):
    prob=lambda S:prod(p[j] if S>>j&1 else 1-p[j] for j in range(N))
    h=1-prob(0)
    actual=tuple(sum(prob(S)*t[S][i] for S in range(1,16))/h for i in range(N)) if h else t[0]
    deviations=[]
    for i in range(N):
        pr=lambda S:prod(p[j] if S>>j&1 else 1-p[j] for j in range(N) if j!=i)
        r=[S for S in range(16) if not S>>i&1]
        quit=sum(pr(S)*t[S|1<<i][i] for S in r)
        oi=1-pr(0)
        never=sum(pr(S)*t[S][i] for S in r if S)/oi if oi else t[0][i]
        deviations.append(max(quit,never)-actual[i])
    return tuple(deviations)

if __name__=="__main__":
    t=payoff_table()
    saved=json.loads(Path(__file__).with_name("four_player_box_center_payoffs.json").read_text())
    assert {int(k):tuple(map(F,v)) for k,v in saved.items()}==t
    classification()
    box_bounds()
    pair_center(t)
    premium_proof()
    p=tuple(map(F,("1",".000472655878",".00179496212",".0000303849053")))
    regret=max(stationary_payoffs(t,p))
    assert regret<c(.003139)
    print("stationary center upper bound: exact regret",regret,"< .003139")
    p=tuple(map(F,("1",".000464304364",".00170917920",".0000292610282")))
    low_table=boundary_table()
    saved_boundary=json.loads(Path(__file__).with_name("four_player_box_stationary_witness_payoffs.json").read_text())
    assert {int(k):tuple(map(F,v)) for k,v in saved_boundary.items()}==low_table
    for mask in range(16):
        for i in range(4):
            lo,hi=payoff_bounds(mask,i)
            assert lo<=low_table[mask][i]<=hi
            assert lo<=t[mask][i]<=hi
    floor_upper=max(stationary_payoffs(low_table,p))
    assert c(.00298)<floor_upper<c(.002987435)
    assert (floor_upper-c(.00298))/floor_upper < F(1,400)
    assert (c(.003)/(1-c(.0001))+c(.1211))<c(.125)
    assert c(.075)*c(.1289)==c(.0096675)>c(.003)
    print("whole-box stationary upper witness:",floor_upper,"< .002987435")
    print("PASS")
