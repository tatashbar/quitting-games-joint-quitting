"""Exact Fraction checks for the rotating-pair family, n = 4,...,11 players: endpoint
inequalities of the value rectangles and, for each n, a rational table and rational odds
whose rotating-pair calendar satisfies every one-shot comparison exactly."""
from fractions import Fraction as F
from itertools import combinations,product
def f(x):return F(str(x))
u=f(-.0055);alpha=3-u
odd_ints={4:(2838333,2838333),5:(2736598,2582622),
          6:(2814541,2775332),7:(2819493,2788274),
          8:(2819831,2789162),9:(2819855,2789223),
          10:(2819856,2789227),11:(2819856,2789228)}
lo=(f(15.59)*4-f(4.04)-f(3.01))/(f(3.02)*9)
hi=(f(15.61)*9+f(.06)+f(.01))/(f(2.991)*16)
assert 2<f(2.034)<lo and hi<f(2.938)<3
assert f(.99)+(f(15.59)+f(.99))*2-f(.01)>0
assert -f(3.01)+(f(15.59)-f(1.01))*2-f(.01)>0
normal_min=f(.99)*F(8,9)-f(.01)/9
assert normal_min>f(.5)
assert (f(.03)-1990*4)/16<-497<-3*f(3.02)
assert F(3,592)<f(.0052)
assert f(15.61)*f(.0052)==f(.081172)
positive=(f(15.61)-f(.99)+f(3.01)+f(.01))*4
assert positive<2*(f(.99)+(f(15.59)+f(.99))*2-f(.01))*3
assert positive<2*(-f(3.01)+(f(15.59)-f(1.01))*2-f(.01))*3
assert (4*f(15.61)+f(3.01)-f(.99)+2*f(3.01)+3)/(27*f(2.991))<f(.91)
assert 2*(f(3.02)+f(2.02)*3)/27+F(1,9)<f(.79)
assert f(.01)/9<f(.91)
assert F(9,16)/f(2.991)<f(.19)
assert f(.19)*f(.000003)/(1-f(.91))<f(.00000634)
for n,(a,b) in odd_ints.items():
 S=set(range(n))
 def s(i):return (i+1)%n
 def m(i,j):return 3 if (j-i)%n in (2,n-2) else 1
 z0,z2=F(a,10**6),F(b,10**6)
 p0,p2=z0/(1+z0),z2/(1+z2)
 H=(1+z0)*(1+z2)
 V=[None]*n
 V[0],V[2]=u*p2,u*p0
 for k in range(3,n-1):V[k]=(m(k,0)*z0+m(k,2)*z2+z0*z2+V[k-1])/H
 d1=(alpha*z0*H-z2+m(1,0)*z0+V[0])/(z0*z2)
 d2=(alpha*z2*H-z0+m(n-1,2)*z2+V[n-2])/(z0*z2)
 assert all(abs(dd-f(15.60))<f(.000003) and f(15.59)<dd<f(15.61) for dd in [d1,d2])
 V[1],V[n-1]=-alpha*z0,-alpha*z2
 pair_to_t={frozenset({t,(t+2)%n}):t for t in range(n)}
 assert len(pair_to_t)==(2 if n==4 else n)
 if n==4:assert z0==z2 and d1==d2
 def R(i,U):
  U=frozenset(U)
  if not U:return -1  # Never
  if i not in U:
   if s(i) not in U:return m(i,next(iter(U))) if len(U)==1 else 1
   if len(U)==1:return -1
   if U not in pair_to_t:return -f(15.60)
   k=(i-pair_to_t[U])%n
   assert k in [1,n-1]
   return -d1 if k==1 else -d2
  if len(U)==1:return 0
  if len(U)==2:return -u if s(i) in U else u
  return -2000
 def terms(i,W,p):
  T=sorted(set(W)-{i})
  for B in product((0,1),repeat=len(T)):
   prob=F(1);U=set()
   for j,bit in zip(T,B):
    prob*=p[j] if bit else (1-p[j])
    if bit:U.add(j)
   yield prob,U
 guards=[]
 for t in range(n):
  W={t,(t+2)%n};L={(t-1)%n,(t+1)%n}
  Wnext={(t+1)%n,(t+3)%n};Lnext={((t+1)-1)%n,((t+1)+1)%n}
  assert not W&L and not Wnext&Lnext and Lnext==W
  p={j:F(0) for j in S}
  p[t]=p0;p[(t+2)%n]=p2
  for i in sorted(S):
   k=(i-t)%n
   now=V[k];nxt=V[(k-1)%n]
   if i in W:assert f(-.01)<=now<=0
   elif i in L:assert 2<=-now/alpha<=3 and s(i) in W
   else:assert f(.5)<=now<=f(3.01) and s(i) not in W
   q=sum(w*R(i,U|{i}) for w,U in terms(i,W,p))
   c=sum(w*(R(i,U) if U else nxt) for w,U in terms(i,W,p))
   assert now==p[i]*q+(1-p[i])*c
   if i in W:assert q==c==now and p[i]>=F(2,3)
   else:
    assert c==now>q
    guards.append(now-q)
 for k in range(1,n):
  for sup in combinations(S,k):
   X=set(sup)
   assert any(s(i) not in X for i in X) # active row with all positive offdiagonals
   assert any((i-1)%n not in X for i in X) # nonnegative column for simplex convention
 adj=F(-1),F(1)
 assert adj[0]<0 and adj[1]>0
 assert f(.99)*(n-2)-f(1.01)>0
 drift=(n-2)*(f(.98)-f(.081172))-(f(1.02)+f(.081172))
 assert drift>f(.69)
 print(n,odd_ints[n],float(d1),float(d2),float(min(guards)),float(drift))
print('uniform rectangle endpoints',float(lo),float(hi))
