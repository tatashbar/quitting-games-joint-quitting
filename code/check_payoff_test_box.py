"""Exact checks for the payoff test, the four-player box and the n-player family; Python standard library."""
from fractions import Fraction as F
from itertools import product
from math import prod
import json
from pathlib import Path


def four_table():
    bad = (2, 3, 1, 0)
    team = (1, 0, 3, 2)
    table = {}
    for mask in range(16):
        S = [j for j in range(4) if mask >> j & 1]
        vec = []
        for i in range(4):
            if not S:
                v = F(-1)
            elif len(S) == 1:
                v = F(0 if i in S else (-3 if bad[S[0]] == i else 1))
            elif len(S) == 2:
                j, k = S
                same = team[j] == k
                if i in S:
                    other = k if i == j else j
                    v = F(0) if same else (F(".01") if bad[other] == i else F("-.05"))
                else:
                    v = F("-3.5") if same else F(".1")
            else:
                v = F(-12) if i in S else F(".1")
            vec.append(v)
        table[mask] = tuple(vec)
    return table


def all_n_table(n):
    t, B = F(1, 2**(n-1)), F(".01")
    A = 1/t-2+B*(1/t-4+3*t)
    table = {}
    for mask in range(1 << n):
        S = [j for j in range(n) if mask >> j & 1]
        if not S:
            table[mask] = (F(-1),)*n
        elif len(S) == 1:
            j = S[0]
            table[mask] = tuple(F(0) if i == j else -A if i == (j+1)%n else F(1)
                                for i in range(n))
        else:
            table[mask] = tuple(F(1) if i not in S else
                                B if len(S) == 2 and (i-1)%n in S else -B
                                for i in range(n))
    return table, A, B, t


def row(table, p, X):
    n = len(p)
    prob = lambda S: prod(p[j] if S >> j & 1 else (1-p[j]) for j in range(n))
    Y = tuple(sum(prob(S)*(X[i] if not S else table[S][i]) for S in table)
              for i in range(n))
    gaps = []
    for i in range(n):
        opp = [S for S in table if not S >> i & 1]
        weight = lambda S: prod(p[j] if S >> j & 1 else 1-p[j]
                                for j in range(n) if j != i)
        quit_now = sum(weight(S)*table[S | (1 << i)][i] for S in opp)
        wait = sum(weight(S)*(X[i] if not S else table[S][i]) for S in opp)
        assert Y[i] == p[i]*quit_now+(1-p[i])*wait
        gaps.append(max(quit_now, wait)-Y[i])
    return Y, tuple(gaps)


def bound_checks(table):
    rho = F(".001")
    sums = {m: sum(row_) for m, row_ in table.items()}
    assert max(sums[m]+3*rho for m in (1,2,4,8)) == F("-.997")
    assert sums[0]+4*rho == F("-3.996")
    assert max(v+4*rho for m,v in sums.items() if m.bit_count()>=2) == F(".164")
    bs = min(table[m][i]-rho for m in table if m.bit_count() == 2
             for i in range(4) if m >> i & 1)
    js = min(table[m][i]-rho for m in table if m.bit_count()>=3
             for i in range(4) if m >> i & 1)
    assert (bs,js) == (F("-.051"),F("-12.001"))
    c = F(".997")/4+bs-F(".01")
    k = F("1.161")/4+bs-js
    assert c/k > F(".015")
    assert F(".19825")-F("12.24025")*F(".015") == F(".01464625")

    W = F("13.002")
    fav = F(".99")*F(".998")-F(".01")*W
    victim = F(".99")*F(79,80)**2*(F("3.008")+W)-W
    reverse = F(".98")*F(79,80)**2*(F(".998")+W)-W
    assert fav == F(".858") and F(".01")/fav < F(1,80)
    assert victim > F(".5") and reverse > F(".3")
    assert F(".99")*reverse > F(".01")
    a, gamma, xi = F(".003"), F(".01"), F(".01")
    q, theta = a*xi**4, a*gamma
    assert 4*a<F(".015") and q==F("3e-11") and theta==F("3e-5")
    assert a/theta==100

    d0,d1=F(".998"),F("1.002")
    x0,x1=F("1.95"),F("2.05")
    plo,phi=x0/(x0+d1),x1/(x1+d0)
    assert F(".66") < plo <= phi < F(".673")
    assert d1/(x0+d0)**2 < F(".116")
    pdelta=max(abs(F(2,3)-2/(2+d)) for d in (d0,d1))
    assert pdelta < F(".000445")
    # Enumerate corner extrema of the affine outsider partials. The two
    # hazards range over the conservative [0.66,0.673] interval.
    extrema=[]
    for idx in range(2):
        vals=[]
        for A,B,C,V,z in product((F("-3.001"),F("-2.999")),
                                  (F(".999"),F("1.001")),
                                  (F("-3.501"),F("-3.499")),
                                  (F("-.05"),F(".05")),
                                  (F(".66"),F(".673"))):
            vals.append(abs((A if idx==0 else B)+(C-A-B)*z-(1-z)*V))
        extrema.append(max(vals))
    assert extrema[0] < F("4.031") and extrema[1] < F(".031")
    contraction = F(".34")**2+F(".116")*F("4.062")
    drift=F(".001")+F(".000445")*F("4.062")
    assert contraction < F(".83") and drift < F(".0039")
    assert F(".83")*F(".05")+F(".0039") < F(".05")
    assert F(".011")-F("11.999")*F(".66")**2 < F("-5.2")
    print(f"four-player bounds: J >= {c/k} > 3/200; q = {q}; theta = {theta}")
    print(f"exact one-shot gap bounds: {fav}, {victim}, {reverse}")
    print(f"port bounds: hazard [{plo}, {phi}], Lipschitz <= {contraction}, drift <= {drift}")


def exact_four_center(table):
    z=F(0); v=F(-2); p=F(2,3)
    A=(p,p,z,z); B=(z,z,p,p)
    X=(v,v,z,z); Y=(z,z,v,v)
    assert row(table,A,X)==(Y,(0,0,0,0))
    assert row(table,B,Y)==(X,(0,0,0,0))
    # Honest survival; deviator cannot avoid the other active actor.
    for P in (A,B):
        assert prod(1-x for x in P)==F(1,9)
        for i in range(4):
            assert prod(1-P[j] for j in range(4) if j!=i)<=F(1,3)
    print("four-player center: two exact stages; opponent-only survival <= 1/3")


def det(A):
    A=[list(row) for row in A]
    ans=F(1)
    for c in range(len(A)):
        choose=next((r for r in range(c,len(A)) if A[r][c]),None)
        if choose is None:
            return F(0)
        if choose!=c:
            A[c],A[choose]=A[choose],A[c]; ans=-ans
        k=A[c][c]; ans*=k
        for r in range(c+1,len(A)):
            s=A[r][c]/k
            A[r]=[x-s*y for x,y in zip(A[r],A[c])]
    return ans


def exact_n_centers():
    for n in range(3,9):
        table,A,B,t=all_n_table(n)
        p=(F(1,2),)*n
        v=B*(3*t-1)
        assert row(table,p,(v,)*n)==((v,)*n,(0,)*n)
        assert max(sum(table[1 << j]) for j in range(n))<=-F(n,3)
        X=1+2*B*(1-2*t); Y=A+1+2*B*(1-t)
        assert Y>X>0
        jac=[[F(0) if i==j else 2*t*(X-Y if j == (i-1)%n else X+Y)
              for j in range(n)] for i in range(n)]
        # A second, direct derivative obtains F_i by summing all opponent
        # coalitions. F is at most quadratic in each individual hazard.
        for i in range(n):
            assert all(jac[i][j] != 0 for j in range(n) if j != i)
            for j in range(n):
                def objective(x):
                    pp=list(p); pp[j]=x
                    L=1-prod(1-pp[k] for k in range(n) if k != i)
                    base=F(0); quit_now=F(0)
                    for S in table:
                        if S >> i & 1: continue
                        weight=prod(pp[k] if S >> k & 1 else 1-pp[k] for k in range(n) if k != i)
                        if S:
                            base+=weight*table[S][i]
                        quit_now+=weight*table[S | (1 << i)][i]
                    return base-L*quit_now
                assert objective(F(1))-objective(F(0)) == jac[i][j]
        assert det(jac)
        print(f"directed center n={n}: exact equilibrium {v}; Jacobian nonsingular")


def grid_control(D):
    N=D*D
    dp=[[set() for _ in range(D+1)] for _ in range(D+1)]
    dp[0][0].add((0,0))
    best,nodes=N,0
    for x in range(D+1):
        for y in range(D+1):
            residual=(D-x)*(D-y)
            for m,u1 in dp[x][y]:
                nodes+=1
                u2=N-residual-m-u1
                best=min(best,max(m,N-m-u1,N-m-u2))
                for a in range(D-x+1):
                    for b in range(D-y+1):
                        if a or b:
                            dp[x+a][y+b].add((m+a*b,u1+a*(D-y-b)))
    return nodes,F(best,N),F(best-3*D,N)


def after_last_control():
    # Opponent chooses 1 with probability 1/2 and Never with probability 1/2.
    # Deviator payoffs: own solo 2; opponent solo 0; pair -4; Never -1.
    table=(F(-1),F(2),F(0),F(-4))
    never=float("inf")
    def fixed(d):
        z=F(0)
        for q in (1,never):
            if d==q==never:
                m=0
            else:
                m=int(d<=q)+2*int(q<=d)
            z+=F(1,2)*table[m]
        return z
    assert (fixed(1),fixed(2),fixed(never)) == (-1,1,F(-1,2))
    print("empty-date control: Quit at 1 = -1, after last = 1, Never = -1/2")


if __name__=="__main__":
    t4=four_table()
    saved=json.loads(Path(__file__).with_name("payoff_test_box_center_payoffs.json").read_text())
    assert {int(k):tuple(map(F,v)) for k,v in saved.items()}==t4
    bound_checks(t4)
    exact_four_center(t4)
    exact_n_centers()
    for D,known in ((10,(62281,F(17,50),F(1,25))),
                    (12,(176625,F(1,3),F(1,12)))):
        got=grid_control(D)
        assert got==known
        print(f"grid D={D}: {got[0]} states, finite min {got[1]}, lower certificate {got[2]}")
    after_last_control()
    print("PASS")
