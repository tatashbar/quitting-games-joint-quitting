"""Rational inequalities for the all-player and pair-necessity extension."""
from fractions import Fraction as F
from check_four_player_box import payoff_bounds
q=lambda x:F(str(x))
# Triple A,B,C excludes D, with A reluctant against C and C eager to A.
restricted=[m for m in range(16) if not m & 8]
weighted={m:q(.2)*payoff_bounds(m,0)[1]+q(.8)*payoff_bounds(m,2)[1] for m in restricted}
assert max(weighted.values())==q(-.19)
assert min(q(.11)/101,q(1.12)/2010)*q(1.12)>q(.0006)
assert q(1.12)/q(97.99)<q(.01143) and q(.01)/q(.991)<q(.01143)
T=q(.01143)
assert q(2.98)*q(.10)/(2010*T)-q(1.02)*T>0
assert (q(.10)+q(1.02)*T)/q(2.98)<q(.038)
assert q(.99)/(101+2010*q(.038))>q(.0055)
assert q(2.98)*q(.0055)-q(1.01)*T>q(.0048)
assert 1+q(.99)/q(.01)==100
# Verify eager orientation maps the designated pairs together under rotation
# and every singleton from one group has one eager recipient in the other.
E=[2,3,1,0]; mate=[1,0,3,2]
for j in range(4):
    assert mate[E[j]]==E[mate[j]]
    assert E[j] not in {j,mate[j]}
    assert E[E[j]]==mate[j]
    assert {E[j],E[mate[j]]}==set(range(4))-{j,mate[j]}
print('all-player extension: weights, signs, values, and pair exit margins PASS')
