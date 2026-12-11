#!/usr/bin/env python3
"""A second, independent computation of the central finite claims, in exact arithmetic.

The payoff tables are rebuilt from their definitions in the paper and compared with the
JSON files of this folder. Equilibria are checked by a method different from the other
programs: for every player and every starting date of a periodic calendar the program
computes the best value against the others over ALL deterministic stopping dates and
Never (a periodic stopping problem solved in closed form), and the regret is that best
value minus the honest value. Mixed deviations are averages of these, so zero regret
here is exact equilibrium, and the numbers printed are exact regrets.

Parts:
  1. four-player box of the joint-play results: box, centre table, period-two equilibrium,
     stationary witness, singleton minors and complementarity census, the zero-eager-join
     cycle (exact in Q(sqrt 5)), rotating pairs for n = 4..11, arithmetic of the proofs;
  2. four-player payoff-test box: centre table, period-two equilibrium, the bound J > 0.015,
     the n-player stationary family for n = 3..8;
  3. payoff examples: the two-, three- and four-player examples and their bounds;
  4. six-player table: the table, the reference cycle (values, joint mass, z payoff), the
     regret of finite subdivisions of the cycle (each interval cut into m dates of equal
     unconditional mass, which keeps the honest payoff), the zero-joint auxiliary cycle,
     the separator, the Jacobian, the table bounds and the arithmetic of the proofs.

Run: python3 check_independently.py      (a few seconds; last line PASS)
Standard library only; all arithmetic is exact (Fraction, or a + b sqrt 5 with rational a, b).
"""
import json
import sys
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path

HERE = Path(__file__).resolve().parent
FAILURES = []


def check(cond, label):
    if not cond:
        FAILURES.append(label)
        print("FAIL:", label)
    return cond


def dec(x, digits=15):
    """Exact decimal expansion of a rational, truncated to `digits` places."""
    x = F(x)
    sign = "-" if x < 0 else ""
    x = abs(x)
    whole = x.numerator // x.denominator
    frac = x - whole
    out = []
    for _ in range(digits):
        frac *= 10
        d = frac.numerator // frac.denominator
        out.append(str(d))
        frac -= d
    return sign + str(whole) + "." + "".join(out)


# ---------------------------------------------------------------- numbers a + b*sqrt(5)
class Q5:
    __slots__ = ("a", "b")

    def __init__(self, a, b=0):
        self.a, self.b = F(a), F(b)

    @staticmethod
    def lift(x):
        return x if isinstance(x, Q5) else Q5(x)

    def __add__(self, o):
        o = Q5.lift(o)
        return Q5(self.a + o.a, self.b + o.b)

    __radd__ = __add__

    def __neg__(self):
        return Q5(-self.a, -self.b)

    def __sub__(self, o):
        return self + (-Q5.lift(o))

    def __rsub__(self, o):
        return Q5.lift(o) - self

    def __mul__(self, o):
        o = Q5.lift(o)
        return Q5(self.a * o.a + 5 * self.b * o.b, self.a * o.b + self.b * o.a)

    __rmul__ = __mul__

    def __truediv__(self, o):
        o = Q5.lift(o)
        nrm = o.a * o.a - 5 * o.b * o.b
        return self * Q5(o.a / nrm, -o.b / nrm)

    def __rtruediv__(self, o):
        return Q5.lift(o) / self

    def sign(self):
        a, b = self.a, self.b
        sa, sb = (a > 0) - (a < 0), (b > 0) - (b < 0)
        if sb == 0 or sa == sb:
            return sa if sa else sb
        if sa == 0:
            return sb
        return sa if a * a > 5 * b * b else sb   # never equal: sqrt 5 is irrational

    def __eq__(self, o):
        return (self - o).sign() == 0

    def __lt__(self, o):
        return (self - o).sign() < 0

    def __gt__(self, o):
        return (self - o).sign() > 0

    def __le__(self, o):
        return (self - o).sign() <= 0

    def __ge__(self, o):
        return (self - o).sign() >= 0

    __hash__ = None

    def __repr__(self):
        return "(%s + %s*sqrt5)" % (self.a, self.b)


# ------------------------------------------------- forward derivatives with k directions
class Dual:
    def __init__(self, v, g):
        self.v, self.g = v, tuple(g)

    @staticmethod
    def lift(x, k):
        return x if isinstance(x, Dual) else Dual(F(x), (F(0),) * k)

    def __add__(self, o):
        o = Dual.lift(o, len(self.g))
        return Dual(self.v + o.v, [a + b for a, b in zip(self.g, o.g)])

    __radd__ = __add__

    def __neg__(self):
        return Dual(-self.v, [-a for a in self.g])

    def __sub__(self, o):
        return self + (-Dual.lift(o, len(self.g)))

    def __rsub__(self, o):
        return Dual.lift(o, len(self.g)) - self

    def __mul__(self, o):
        o = Dual.lift(o, len(self.g))
        return Dual(self.v * o.v, [a * o.v + self.v * b for a, b in zip(self.g, o.g)])

    __rmul__ = __mul__

    def __truediv__(self, o):
        o = Dual.lift(o, len(self.g))
        return Dual(self.v / o.v, [(a * o.v - self.v * b) / (o.v * o.v) for a, b in zip(self.g, o.g)])

    def __rtruediv__(self, o):
        return Dual.lift(o, len(self.g)) / self


def det(A):
    """Determinant by exact Gaussian elimination."""
    A = [[F(x) for x in r] for r in A]
    n, sgn, out = len(A), 1, F(1)
    for c in range(n):
        piv = next((r for r in range(c, n) if A[r][c] != 0), None)
        if piv is None:
            return F(0)
        if piv != c:
            A[c], A[piv] = A[piv], A[c]
            sgn = -sgn
        out *= A[c][c]
        for r in range(c + 1, n):
            f = A[r][c] / A[c][c]
            A[r] = [x - f * y for x, y in zip(A[r], A[c])]
    return sgn * out


def inverse(A):
    n = len(A)
    M = [list(map(F, r)) + [F(int(i == j)) for j in range(n)] for i, r in enumerate(A)]
    for c in range(n):
        piv = next(r for r in range(c, n) if M[r][c] != 0)
        M[c], M[piv] = M[piv], M[c]
        pv = M[c][c]
        M[c] = [x / pv for x in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    return [r[n:] for r in M]


# ------------------------------------------------------ periodic calendars, exact regret
def coalition_law(row, players):
    """Law of the set of quitters among `players`; row maps player -> hazard."""
    law = {frozenset(): F(1)}
    for j in players:
        p = row.get(j, 0)
        if p == 0:
            continue
        new = {}
        for S, w in law.items():
            if not p == 1:
                new[S] = new.get(S, 0) + w * (1 - p)
            T = S | {j}
            new[T] = new.get(T, 0) + w * p
        law = new
    return law


def analyse(pay, n, rows):
    """Honest values, exact regrets and joint mass of a periodic calendar `rows`.

    pay(S, i): payoff to player i when the set S quits first (S empty: Never).
    Returns V[t][i], regret[t][i], J[t] (probability that the terminal coalition has at
    least two members) and terminal[t] (law of the terminal coalition), from each phase t.
    """
    P = len(rows)
    full = [coalition_law(r, range(n)) for r in rows]
    surv = [law.get(frozenset(), 0) for law in full]
    V, J, terminal = [], [], []
    for t0 in range(P):
        acc, jacc, reach = [0] * n, 0, F(1)
        term = {}
        for k in range(P):
            law = full[(t0 + k) % P]
            for S, w in law.items():
                if S:
                    for i in range(n):
                        acc[i] = acc[i] + reach * w * pay(S, i)
                    term[S] = term.get(S, 0) + reach * w
                    if len(S) >= 2:
                        jacc = jacc + reach * w
            reach = reach * surv[(t0 + k) % P]
        if reach == 1:
            V.append([pay(frozenset(), i) for i in range(n)])
            J.append(F(0))
            terminal.append({})
        else:
            V.append([a / (1 - reach) for a in acc])
            J.append(jacc / (1 - reach))
            terminal.append({S: w / (1 - reach) for S, w in term.items()})
    regret = [[None] * n for _ in range(P)]
    for i in range(n):
        others = [j for j in range(n) if j != i]
        c, sig, Q = [], [], []
        for r in rows:
            law = coalition_law(r, others)
            c.append(sum((w * pay(S, i) for S, w in law.items() if S), 0))
            sig.append(law.get(frozenset(), 0))
            Q.append(sum((w * pay(S | {i}, i) for S, w in law.items()), 0))
        for t0 in range(P):
            Ck, Pk, best = 0, F(1), None
            for k in range(P):
                t = (t0 + k) % P
                val = Ck + Pk * Q[t]          # quit at this date of the first period
                best = val if best is None or val > best else best
                Ck = Ck + Pk * c[t]
                Pk = Pk * sig[t]
            # quitting m periods later: C(1-rho^m)/(1-rho) + rho^m * val, monotone in m,
            # so its supremum is val (m = 0) or the limit C/(1-rho), which is also Never.
            never = pay(frozenset(), i) if Pk == 1 else Ck / (1 - Pk)
            best = never if never > best else best
            regret[t0][i] = best - V[t0][i]
    return V, regret, J, terminal


def max_regret(reg):
    return max(max(r) for r in reg)


def table_from_json(rows):
    tab = {m: tuple(F(x) for x in row) for m, row in rows}
    return lambda S, i: tab[sum(1 << j for j in S)][i]


def mask_set(m, n):
    return frozenset(j for j in range(n) if m >> j & 1)


# =========================================================== 1. four-player box (joint play)
print("== Four-player box of the joint-play results (players A,B,C,D = 0,1,2,3)")
TEAM = {0: 1, 1: 0, 2: 3, 3: 2}
EAGER = {0: 2, 2: 1, 1: 3, 3: 0}      # A->C->B->D->A: EAGER[i] eagerly joins the singleton of i


def box7(S, i):
    S = frozenset(S)
    if not S:
        return F(-101, 100), F(-99, 100)
    if len(S) == 1:
        (j,) = S
        if i == j:
            return F(0), F(0)
        return (F(299, 100), F(301, 100)) if TEAM[j] == i else (F(-101, 100), F(-99, 100))
    if len(S) == 2:
        j, k = sorted(S)
        if TEAM[j] == k:
            return (F(1, 1000), F(1, 100)) if i in S else (F(-102, 10), F(-98, 10))
        if i not in S:
            return F(0), F(1)
        other = k if i == j else j
        return (F(1, 1000), F(1, 100)) if EAGER[other] == i else (F(-101), F(-99))
    return (F(-2010), F(-1990)) if i in S else (F(0), F(1))


def centre7_text(S, i):
    """All-midpoint variant of the centre: within 3, cross -1, own designated join 1/200,
    outsiders of a designated pair -3993/400, all other entries (eager cross joins included)
    at midpoints."""
    S = frozenset(S)
    if len(S) == 2 and TEAM[min(S)] == max(S):
        return F(1, 200) if i in S else F(-3993, 400)
    lo, hi = box7(S, i)
    return (lo + hi) / 2


def witness7_text(S, i):
    """Appendix rule: A,B,D outsiders at lower end and own quits at upper end; C reversed;
    own singleton 0; Never -1."""
    S = frozenset(S)
    if not S:
        return F(-1)
    lo, hi = box7(S, i)
    use_hi = (i in S) != (i == 2)
    return hi if use_hi else lo


masks4 = [mask_set(m, 4) for m in range(16)]
c7 = json.loads((HERE / "four_player_box_center_payoffs.json").read_text())
w7 = json.loads((HERE / "four_player_box_stationary_witness_payoffs.json").read_text())
c7 = {int(k): tuple(map(F, v)) for k, v in c7.items()}
w7 = {int(k): tuple(map(F, v)) for k, v in w7.items()}
pay_c7 = lambda S, i: c7[sum(1 << j for j in S)][i]
pay_w7 = lambda S, i: w7[sum(1 << j for j in S)][i]

inside = all(box7(S, i)[0] <= c7[m][i] <= box7(S, i)[1] for m, S in enumerate(masks4) for i in range(4) if S)
check(inside and all(c7[0][i] == -1 for i in range(4)), "centre table in the box")
inside = all(box7(S, i)[0] <= w7[m][i] <= box7(S, i)[1] for m, S in enumerate(masks4) for i in range(4) if S)
check(inside and all(w7[0][i] == -1 for i in range(4)), "witness table in the box")
print("centre table and witness table lie in the box: yes (Never -1 lies in [-1.01,-0.99])")
diff_c = [(m, i, c7[m][i], centre7_text(S, i)) for m, S in enumerate(masks4) for i in range(4)
          if c7[m][i] != centre7_text(S, i)]
print("stored centre table (eager cross joins 1/200, as in the paper) vs the all-midpoint variant:",
      len(diff_c), "entries differ:",
      sorted(set((str(a), str(b)) for _, _, a, b in diff_c)), "at (mask, player)",
      [(m, i) for m, i, _, _ in diff_c])
diff_w = [(m, i) for m, S in enumerate(masks4) for i in range(4) if w7[m][i] != witness7_text(S, i)]
check(not diff_w, "witness table equals the appendix rule")
print("witness table equals the appendix rule (outsiders low, own quits high, C reversed):", not diff_w)
sigma = EAGER
inv = all(box7(frozenset(sigma[j] for j in S), sigma[i]) == box7(S, i) for S in masks4 for i in range(4))
check(inv, "box invariant under the eager relabeling")
print("box invariant under the cyclic relabeling A->C->B->D->A:", inv)

rows2 = [{0: F(1, 2), 1: F(1, 2)}, {2: F(1, 2), 3: F(1, 2)}]
for name, pay in (("stored centre table", pay_c7), ("all-midpoint variant", centre7_text)):
    V, reg, Jt, term = analyse(pay, 4, rows2)
    check(max_regret(reg) == 0, "period-two equilibrium " + name)
    print("period-two calendar (A,B mix 1/2, then C,D mix 1/2) on the %s: max regret over all"
          " dates and Never = %s; values at the A,B date %s; J = %s"
          % (name, max_regret(reg), [str(v) for v in V[0]], Jt[0]))
V, reg, Jt, term = analyse(pay_c7, 4, rows2)
check(V[0] == [F(1, 400), F(1, 400), F(-599, 200), F(-599, 200)], "values 1/400 and -599/200")

p_w = {0: F(1), 1: F("0.000464304364"), 2: F("0.00170917920"), 3: F("0.0000292610282")}
V, reg, Jt, term = analyse(pay_w7, 4, [p_w])
rw = max(reg[0])
check(F("0.00298") < rw < F("0.002987435"), "stationary witness regret in (0.00298, 0.002987435)")
print("stationary witness: max regret =", rw, "=", dec(rw, 22), "(per player:",
      [dec(r, 12) for r in reg[0]], ")")
p_c = {0: F(1), 1: F(".000472655878"), 2: F(".00179496212"), 3: F(".0000303849053")}
V, reg, Jt, term = analyse(pay_c7, 4, [p_c])
print("stationary profile at the centre table used by check_four_player_box.py: max regret =",
      max(reg[0]), "=", dec(max(reg[0]), 12))

# singleton matrix of the centre, minors and complementarity census
M0 = [[0 if i == j else (3 if TEAM[j] == i else -1) for j in range(4)] for i in range(4)]
minors = {}
for k in range(2, 5):
    for Sx in combinations(range(4), k):
        kind = ("within" if k == 2 and TEAM[Sx[0]] == Sx[1] else "cross" if k == 2 else
                "triple" if k == 3 else "full")
        minors.setdefault(kind, set()).add(det([[M0[i][j] for j in Sx] for i in Sx]))
print("principal minors of the centre singleton matrix:", {k: [str(x) for x in sorted(v)] for k, v in minors.items()})
check(minors == {"within": {-9}, "cross": {-1}, "triple": {6}, "full": {45}}, "minors -9,-1,6,45")
census = []
for k in range(0, 5):
    for Sx in combinations(range(4), k):
        if k == 0:
            z = {}
        else:
            A = [[M0[i][j] for j in Sx] for i in Sx]
            if det(A) == 0:
                continue
            Ai = inverse(A)
            zz = [sum(-Ai[r][c] for c in range(k)) for r in range(k)]   # A z = -1
            if min(zz) <= 0:
                continue
            z = dict(zip(Sx, zz))
        w = [1 + sum(M0[i][j] * z.get(j, 0) for j in range(4)) for i in range(4)]
        if all(w[i] == 0 for i in Sx) and all(w[i] > 0 for i in range(4) if i not in Sx):
            sgn = 1 if k == 0 else (1 if det([[M0[i][j] for j in Sx] for i in Sx]) > 0 else -1)
            census.append((Sx, sgn))
print("complementarity solutions for offset (1,1,1,1):", census, "index sum", sum(s for _, s in census))
check(len(census) == 9 and sum(s for _, s in census) == 1, "degree one, nine solutions")

# zero-eager-join four-cycle, exact in Q(sqrt 5)
s5 = (3 - Q5(0, 1)) / 2
p5 = 1 - s5
check(-1 + 3 * s5 - s5 * s5 == 0, "-1+3s-s^2=0")


def pay_cycle(lam):
    def pay(S, i):
        S = frozenset(S)
        if not S:
            return F(-1)
        if len(S) == 1:
            (j,) = S
            return F(0) if i == j else (F(3) if TEAM[j] == i else F(-1))
        if len(S) == 2 and i in S:
            (j,) = S - {i}
            if TEAM[j] == i:
                return F(1, 100) if lam == 0 else F(5, 1000)
            return lam if EAGER[j] == i else F(-1)
        raise ValueError("outcome not reachable by a unilateral deviation")
    return pay


rows_c = [{0: p5}, {3: p5}, {1: p5}, {2: p5}]     # reverse of the eager cycle 0->2->1->3->0
V, reg, Jt, term = analyse(pay_cycle(F(0)), 4, rows_c)
vals0 = [V[t][0] for t in range(4)]
target = [Q5(0), Q5(0), p5 * (3 - s5 - s5 * s5 * s5) / (1 - s5 * s5 * s5 * s5), -p5]
check(max_regret(reg) == 0 and vals0 == target and Jt[0] == 0, "zero-eager-join cycle exact")
print("zero-eager-join cycle (reverse eager order, survival (3-sqrt5)/2): exact equilibrium:",
      max_regret(reg) == 0, "; player A values in its four roles = 0, 0, p(3-s-s^3)/(1-s^4), -p:",
      vals0 == target, "; J =", Jt[0])
lam = F(1, 1000)
V, reg, Jt, term = analyse(pay_cycle(lam), 4, rows_c)
mr = max_regret(reg)
check(mr <= lam, "eager joins raised to lambda: regret <= lambda")
mr = Q5.lift(mr)
print("same calendar with eager joins 1/1000 and own designated joins 0.005: max regret = %s"
      " (about %.6g) <= 1/1000: %s" % (mr, float(mr.a) + float(mr.b) * 5 ** 0.5, mr <= lam))

# rotating pairs, n = 4..11 (odds as stored in check_rotating_pairs.py)
ODDS = {4: (2838333, 2838333), 5: (2736598, 2582622), 6: (2814541, 2775332), 7: (2819493, 2788274),
        8: (2819831, 2789162), 9: (2819855, 2789223), 10: (2819856, 2789227), 11: (2819856, 2789228)}


def rot_pay(n, d_second, d_first):
    """Box of the rotating-pair family at fixed values; at the active pair {t, t+2} the
    predecessor of t+2 receives -d_second and the predecessor of t receives -d_first."""
    def pay(S, i):
        S = frozenset(S)
        if not S:
            return F(-1)
        succ = (i + 1) % n
        if i not in S:
            if succ not in S:
                if len(S) == 1:
                    (j,) = S
                    return F(3) if (j - i) % n in (2, n - 2) else F(1)
                return F(1)
            if len(S) == 1:
                return F(-1)
            if len(S) == 2:
                a, b = sorted(S)
                for t in range(n):
                    if {t, (t + 2) % n} == set(S):
                        if n == 4:
                            return -d_second
                        return -d_second if succ == (t + 2) % n else -d_first
            return F(-156, 10)
        if len(S) == 1:
            return F(0)
        if len(S) == 2:
            return F(55, 10000) if succ in S else F(-55, 10000)
        return F(-2000)
    return pay


for n in range(4, 12):
    z0, z2 = F(ODDS[n][0], 10 ** 6), F(ODDS[n][1], 10 ** 6)
    rows_r = [{t: z0 / (1 + z0), (t + 2) % n: z2 / (1 + z2)} for t in range(n)]

    def gap(d2nd, d1st):
        pay = rot_pay(n, d2nd, d1st)
        V, _, _, _ = analyse_values(pay, n, rows_r)
        out = []
        for i in (0, 2):
            others = [j for j in range(n) if j != i]
            law = coalition_law(rows_r[0], others)
            Qi = sum(w * pay(S | {i}, i) for S, w in law.items())
            out.append(V[0][i] - Qi)
        return out

    def analyse_values(pay, n_, rows):
        P = len(rows)
        full = [coalition_law(r, range(n_)) for r in rows]
        surv = [law.get(frozenset(), 0) for law in full]
        acc, reach = [0] * n_, F(1)
        for k in range(P):
            for S, w in full[k].items():
                if S:
                    for i in range(n_):
                        acc[i] += reach * w * pay(S, i)
            reach *= surv[k]
        return [[a / (1 - reach) for a in acc]], None, None, None

    g0, g1, g2 = gap(F(0), F(0)), gap(F(1), F(0)), gap(F(0), F(1))
    if n == 4:
        a = [g1[0] - g0[0], g1[1] - g0[1]]
        d = -g0[0] / a[0]
        check(g0[1] + a[1] * d == 0, "n=4 both indifferences agree")
        d2nd = d1st = d
    else:
        A = [[g1[0] - g0[0], g2[0] - g0[0]], [g1[1] - g0[1], g2[1] - g0[1]]]
        Ai = inverse(A)
        d2nd = -(Ai[0][0] * g0[0] + Ai[0][1] * g0[1])
        d1st = -(Ai[1][0] * g0[0] + Ai[1][1] * g0[1])
    ok_d = all(F(1559, 100) < d < F(1561, 100) and abs(d - F(156, 10)) < F(3, 10 ** 6) for d in (d2nd, d1st))
    V, reg, Jt, term = analyse(rot_pay(n, d2nd, d1st), n, rows_r)
    mr = max_regret(reg)
    check(ok_d and mr == 0 and min(z0, z2) >= 2, "rotating pairs n=%d exact" % n)
    print("rotating pairs n=%2d: solved pair payoffs %.15f %.15f in [15.59,15.61]: %s;"
          " max regret over all players, dates and Never = %s; J = %s"
          % (n, float(d2nd), float(d1st), ok_d, mr, dec(Jt[0], 6)))

# arithmetic of the proofs not covered by the other programs
c = lambda x: F(str(x))
ineq7 = [
    ("local cap: teammate advantage", c(.9999) * c(2.98) - c(.0001) * 4020 > c(2.5)),
    ("local cap: teammate hazard <= 4e-5", c(.0001) / c(2.5) <= c(.00004)),
    ("local cap: reluctant net advantage > 97", c(97.99) - c(.00014) * 4020 > 97),
    ("local cap: reluctant hazard < 1.04e-6", c(.0001) / 97 < c(.00000104)),
    ("local cap: complement 0.00014104", c(.0001) + c(.00004) + c(.00000104) == c(.00014104)),
    ("local cap: eager advantage > 0.42", c(.991) * (1 - c(.00014104)) - 4020 * c(.00014104) > c(.42)),
    ("local cap: complement for j < 0.00028",
     c(.0001) / c(.42) + c(.00004) + c(.00000104) < c(.00028)),
    ("local cap: j advantage contradicts the bound",
     c(97.99) * (1 - c(.00028)) - 4020 * c(.00028) > c(.0001) / c(.9999)),
    ("kappa0 = 5e-9 conservative", (1 - c(.9999)) * (1 - F(1, 10 ** 12)) ** 3 > c(5e-9)),
    ("varying eager margin: 2.168e-6", (2 * 1000 + 168) * F(1, 10 ** 9) == c(.000002168)),
    ("varying eager margin: > 2.47e-6 for lambda <= .001",
     (F(25, 100000) - (1000 + 168) * F(1, 10 ** 9) * c(.001)) / 101 > c(.00000247)),
    ("small region: error 1111T at T=1e-4",
     c(3.01) + 1005 + 101 + 1005 * c(.0001) <= 1111),
    ("small region: (M0 z)_i >= -0.125", -c(.003) / (1 - c(.0001)) - 1111 * c(.0001) - c(.01) >= -c(.125)),
    ("small region: group totals >= .35", F(175, 100) / 5 == c(.35)),
    ("small region: z_i >= .075", (c(.35) - c(.125)) / 3 == c(.075)),
    ("small region: D_i/T >= .1289", c(.25) - c(.01) - 1111 * c(.0001) >= c(.1289)),
    ("small region: Never gain .0096675 > .003", c(.075) * c(.1289) == c(.0096675) > c(.003)),
    ("rotating: exp bound 3/592 for e^U-1-U <= .0052 U at U = 1/99",
     F(1, 198) / (1 - F(1, 297)) == F(3, 592) < c(.0052)),
]
for label, ok in ineq7:
    check(ok, label)
print("arithmetic of the proofs (local cap, eager-margin variant, small-hazard region, rotating"
      " drift): %d inequalities, all hold: %s" % (len(ineq7), all(ok for _, ok in ineq7)))

# ============================================================= 2. payoff-test box
print()
print("== Four-player payoff-test box")
ADV = {0: 2, 2: 1, 1: 3, 3: 0}      # adverse effects A->C->B->D->A


def centre4_text(S, i):
    S = frozenset(S)
    if not S:
        return F(-1)
    if len(S) == 1:
        (j,) = S
        return F(0) if i == j else (F(-3) if ADV[j] == i else F(1))
    if len(S) == 2:
        j, k = sorted(S)
        if TEAM[j] == k:
            return F(0) if i in S else F(-7, 2)
        if i not in S:
            return F(1, 10)
        other = k if i == j else j
        return F(1, 100) if ADV[other] == i else F(-5, 100)
    return F(-12) if i in S else F(1, 10)


c4 = json.loads((HERE / "payoff_test_box_center_payoffs.json").read_text())
c4 = {int(k): tuple(map(F, v)) for k, v in c4.items()}
d4 = [(m, i) for m, S in enumerate(masks4) for i in range(4) if c4[m][i] != centre4_text(S, i)]
check(not d4, "payoff-test centre equals the text's table")
print("stored centre table equals the table in the text:", not d4)
same = sum(c4[m][i] == c7[m][i] for m in range(16) for i in range(4))
print("same table as the joint-play centre? no:", 64 - same, "of 64 entries differ")
check(same < 64, "the two four-player centre tables differ")
rows4 = [{0: F(2, 3), 1: F(2, 3)}, {2: F(2, 3), 3: F(2, 3)}]
V, reg, Jt, term = analyse(centre4_text, 4, rows4)
check(max_regret(reg) == 0 and V[0] == [0, 0, -2, -2] and V[1] == [-2, -2, 0, 0], "payoff-test period two")
print("period-two calendar (pairs mix 2/3): max regret over all dates and Never =", max_regret(reg),
      "; values", [str(v) for v in V[0]], [str(v) for v in V[1]], "; J =", Jt[0])
rho = F(1, 1000)
free = [(S, i) for S in masks4 for i in range(4) if not (len(S) == 1 and i in S)]
check(len(free) == 60, "sixty free coordinates")
up = lambda S, i: centre4_text(S, i) + (rho if (S, i) in free else 0)
lo = lambda S, i: centre4_text(S, i) - (rho if (S, i) in free else 0)
A_ = -max(sum(up(S, i) for i in range(4)) / 4 for S in masks4 if len(S) <= 1)
C_ = max(sum(up(S, i) for i in range(4)) / 4 for S in masks4 if len(S) >= 2)
b_ = [min(lo(S, i) for S in masks4 if i in S and len(S) <= 2) for i in range(4)]
bd = [min(lo(S, i) for S in masks4 if i in S and len(S) >= 3) for i in range(4)]
dd = [b_[i] - bd[i] for i in range(4)]
num = A_ + sum(b_) / 4
den = A_ + C_ + sum(dd) / 4
Jlow = (num - F(1, 100)) / den
check(Jlow > F(15, 1000) and num == c(.19825) and den == c(12.24025), "J > 0.015")
print("payoff test over the whole box: eps >= %s - %s J; at regret 0.01, J >= %s = %s > 0.015"
      % (num, den, Jlow, dec(Jlow, 6)))
for n in range(3, 9):
    t, B = F(1, 2 ** (n - 1)), F(1, 100)
    alpha = 1 / t - 2 + B * (1 / t - 4 + 3 * t)

    def payn(S, i, n=n, alpha=alpha, B=B):
        S = frozenset(S)
        if not S:
            return F(-1)
        if len(S) == 1:
            (j,) = S
            return F(0) if i == j else (-alpha if i == (j + 1) % n else F(1))
        if i not in S:
            return F(1)
        return B if (len(S) == 2 and (i - 1) % n in S) else -B

    V, reg, Jt, term = analyse(payn, n, [{j: F(1, 2) for j in range(n)}])
    # Jacobian of F_i = (Continue numerator) - L * Quit, by forward derivatives
    Jac = []
    for i in range(n):
        hz = {j: Dual(F(1, 2), [F(int(k == j)) for k in range(n)]) for j in range(n)}
        others = [j for j in range(n) if j != i]
        law = coalition_law(hz, others)
        base = sum((w * payn(S, i) for S, w in law.items() if S), 0)
        quit = sum((w * payn(S | {i}, i) for S, w in law.items()), 0)
        L = 1 - law[frozenset()]
        Fi = base - L * quit
        Jac.append(list(Fi.g))
    X = 1 + 2 * B * (1 - 2 * t)
    Y = alpha + 1 + 2 * B * (1 - t)
    disp = [[0 if i == j else 2 * t * (X - Y if j == (i - 1) % n else X + Y) for j in range(n)] for i in range(n)]
    ok = max_regret(reg) == 0 and V[0][0] == B * (3 * t - 1) and Jac == disp and det(Jac) != 0
    check(ok, "n-player stationary family n=%d" % n)
    print("n=%d stationary hazards 1/2: max regret %s, value %s, J %s; Jacobian equals the displayed"
          " formula and is nonsingular: %s" % (n, max_regret(reg), V[0][0], dec(Jt[0], 4),
                                               Jac == disp and det(Jac) != 0))
ok = (F(1, 3) - F(12, 1000) - F(1, 100)) / F(4, 3) > F(23, 100)
check(ok, "n-player J > 0.23")
print("n-player family: (1/3 - 0.012 - 0.01)/(4/3) > 0.23:", ok)

# ============================================================= 3. payoff examples
print()
print("== Payoff examples")
ex = json.loads((HERE / "payoff_example_tables.json").read_text())["games"]


def pay_list(rows):
    return lambda S, i: F(rows[sum(1 << j for j in S)][i])


g2 = {frozenset(): (-1, -1), frozenset({0}): (0, -1), frozenset({1}): (1, 0), frozenset({0, 1}): (0, -2)}
pay2 = lambda S, i: F(g2[frozenset(S)][i])
same2 = all(pay2(mask_set(m, 2), i) == F(ex[0]["payoffs_by_mask"][m][i]) for m in range(4) for i in range(2))
V, reg, Jt, term = analyse(pay2, 2, [{0: F(1)}])
check(same2 and max_regret(reg) == 0 and V[0] == [0, -1] and Jt[0] == 0, "two-player example")
print("two players (player 1 quits at once, player 2 never): table as in the text:", same2,
      "; max regret", max_regret(reg), "; target", [str(v) for v in V[0]], "; J =", Jt[0])

M3 = [[F(0), F(1, 10), F(1)], [F(1, 10), F(0), F(1)], [F(1, 2), F(-1), F(0)]]
a3 = [F(2, 5), F(1, 5), F(2, 5)]
v3 = [sum(M3[i][j] * a3[j] for j in range(3)) for i in range(3)]


def pay3(S, i):
    S = frozenset(S)
    if len(S) == 1:
        (j,) = S
        return M3[i][j]
    if S == frozenset({0, 1}):
        return v3[i]
    return F(-1)


same3 = all(pay3(mask_set(m, 3), i) == F(ex[1]["payoffs_by_mask"][m][i]) for m in range(8) for i in range(3))
V, reg, Jt, term = analyse(pay3, 3, [{0: F(1), 1: F(1)}])
Minv = inverse(M3)
rows_abs = [sum(abs(x) for x in r) for r in Minv]
eps, Jb, B, nu = F(1, 10 ** 4), F(1, 10 ** 3), 1, 1
q = eps / nu
res = B * (Jb + q)
a1, a2 = a3[0] - rows_abs[0] * res, a3[1] - rows_abs[1] * res
floor3, ceil3 = F(1, 10) * a1 * a2, 2 * eps + 2 * B * q + 5 * B * Jb
ok = (same3 and v3 == [F(21, 50), F(11, 25), 0] and max_regret(reg) == 0 and rows_abs[:2] == [42, 22]
      and floor3 > F(62, 10000) > F(54, 10000) == ceil3)
check(ok, "three-player example")
print("three players: v = Ma =", [str(x) for x in v3], "; table as in the text:", same3,
      "; joint quit of 1,2 at date 1 has max regret", max_regret(reg),
      "; |M^-1| row sums", [str(x) for x in rows_abs], "; floor 0.1 a1 a2 =", floor3, ">", ceil3)

M4 = [[0 if i == j else (3 if i // 2 == j // 2 else -1) for j in range(4)] for i in range(4)]
a4 = [F(2, 7), F(2, 7), F(3, 7), F(0)]
v4 = [sum(M4[i][j] * a4[j] for j in range(4)) for i in range(4)]


def pay4(S, i):
    S = frozenset(S)
    if len(S) == 1:
        (j,) = S
        return F(M4[i][j])
    if S == frozenset({0, 2}):
        return v4[i]
    return F(-1)


same4 = all(pay4(mask_set(m, 4), i) == F(ex[2]["payoffs_by_mask"][m][i]) for m in range(16) for i in range(4))
V, reg, Jt, term = analyse(pay4, 4, [{0: F(1), 2: F(1)}])
# order moments from a calendar of singleton masses: actors 1,2 on date 1, actor 3 on date 2
cal = {0: {1: a4[0]}, 1: {1: a4[1]}, 2: {2: a4[2]}, 3: {}}
Ajk = [[sum((m_t * (sum((m_s for s_, m_s in cal[k].items() if s_ >= t_), F(0)) - cal[k].get(t_, F(0)) / 2)
             for t_, m_t in cal[j].items()), F(0)) for k in range(4)] for j in range(4)]
moments = [sum(M4[j][k] * Ajk[j][k] for k in range(4)) for j in range(4)]
ident = all(Ajk[j][j] == a4[j] ** 2 / 2 and Ajk[j][k] + Ajk[k][j] == a4[j] * a4[k]
            for j in range(4) for k in range(4))
h, r, tau, B, n_ = F(1, 10), F(1, 10 ** 8), F(1, 10 ** 4), 3, 4
lower = min(abs(x) for x in v4) - 2 * B * r - B * (21 * n_ * tau)
Lh = n_ * (n_ - 1) * r / h
filler = B * h + (2 + 5 * B) * r / tau
atom = B * Lh + 4 * r / h + 2 * B * r
ok = (same4 and v4 == [F(3, 7), F(3, 7), F(-4, 7), F(5, 7)] and max_regret(reg) == 0
      and moments == [0, 0, 0, 0] and ident and min(abs(x) for x in v4) > B * h
      and lower > F(4, 10) and filler == c(.3017) and atom < c(.001) and 21 * n_ * tau == c(.0084))
check(ok, "four-player example")
print("four players: v =", [str(x) for x in v4], "; table as in the text:", same4,
      "; joint quit of 1,3 has max regret", max_regret(reg), "; order moments", [str(x) for x in moments],
      "; |v_j| > Bh:", min(abs(x) for x in v4) > B * h, "; bounds", dec(lower, 6), "> .4 >", filler,
      "and", dec(atom, 9))

# ============================================================= 4. six-player table
print()
print("== Six-player table (players 0,1,2,g,h,z = 0..5)")
KAPPA, DFIN = F(1, 10 ** 9), F(1, 10 ** 75)
s_ = F(16, 39) + F(1, 10000)
u_ = (26 * s_ - 3) / (12 + 13 * s_)
w1_ = 3 * u_ / (1 + u_)
w2_ = 3 * w1_ / (1 + w1_)
q1_ = 1 / (1 + u_)
q2_ = 1 / (1 + w1_)
qa_ = 1 / (F(3, 4) + s_ * (1 + w2_) / 4)
Aconst = {}
for i, Xi in ((3, F(-299, 100)), (4, F(101, 100))):
    Aconst[i, 0] = (Xi - s_) / (1 - s_)
    b_i = (1 - qa_) * Aconst[i, 0] + qa_ / 200
    Aconst[i, 1] = Aconst[i, 2] = (1 - q1_ * q2_ * b_i) / (1 - q1_ * q2_)


def six_pay(d):
    def solo(i, j, cyc):            # cyc = (a, b, c) a directed 3-cycle a->b->c->a
        if i == j:
            return F(0)
        k = (cyc.index(i) - cyc.index(j)) % 3
        return F(-1) if k == 1 else F(3)

    def pay(S, i):
        S = frozenset(S)
        if not S:
            return F(-1)
        I = S & {0, 1, 2}
        Ax = S & {3, 4, 5}
        if i in (0, 1, 2):
            if len(I) >= 2:
                if i in I:
                    return F(1, 10000) if len(I) == 2 else F(1, 1000)
                return F(1, 10)
            if len(I) == 1:
                (j,) = I
                if i != j:
                    return solo(i, j, (0, 1, 2))
                if not Ax:
                    return F(0)
                if j in (1, 2):
                    return d / 4
                return F(0) if 5 in Ax else -KAPPA
            # I empty, Ax nonempty
            if 5 in Ax:
                return F(1)
            if i in (1, 2):
                return d
            return {frozenset({3}): KAPPA, frozenset({4}): KAPPA, frozenset({3, 4}): -2 * KAPPA}[Ax]
        if I:
            if i in Ax:
                return F(-10)
            if i == 5:
                return F(1)
            if len(I) == 1:
                (j,) = I
                return Aconst[i, j]
            return F(0)
        if len(Ax) == 1:
            (j,) = Ax
            return solo(i, j, (3, 4, 5))
        if i in Ax:
            return F(1, 100) if len(Ax) == 2 else F(1, 1000)
        return F(100) if (i == 5 and Ax == frozenset({3, 4})) else F(1, 10)
    return pay


Rd, R0 = six_pay(DFIN), six_pay(F(0))
T6 = json.loads((HERE / "six_player_payoffs.json").read_text())
diff6 = [(m, i) for m in range(64) for i in range(6)
         if F(T6["payoffs_by_mask"][m][i]) != Rd(mask_set(m, 6), i)]
check(not diff6, "six-player table equals the text's definition")
print("stored table (384 entries) equals the table defined in the text at d = 1e-75:", not diff6)
check(qa_ == 1 / (1 + F(3, 40000)) and F(1, 4) * s_ * q1_ * q2_ * qa_ == F(1, 27), "qa and cycle survival")


def compile_interval(actor, qsurv, m):
    """m singleton rows of equal unconditional mass with total survival qsurv."""
    out, rem = [], F(1)
    step = (1 - qsurv) / m
    for _ in range(m):
        out.append({actor: step / rem})
        rem -= step
    return out


def high_cycle(m):
    rows = [{3: F(1, 2), 4: F(1, 2)}, {0: 1 - s_}]
    starts = [0, 1]
    for actor, qs in ((2, q2_), (1, q1_), (0, qa_)):
        starts.append(len(rows))
        rows += compile_interval(actor, qs, m)
    return rows, starts


rows6, starts = high_cycle(1)
V, reg, Jt, term = analyse(R0, 6, rows6)
names = ["gate", "0-atom", "2-interval", "1-interval", "0-interval"]
for nm, st in zip(names, starts):
    print("  value at the start of", nm, ":", " ".join(str(v) for v in V[st]))
gh = term[0].get(frozenset({3, 4}), 0)
ok = (V[0][5] == F(2777, 104) and Jt[0] == F(27, 104) == gh and V[0][3] == V[0][4] == F(1, 200)
      and V[1][3] == F(-299, 100) and V[1][4] == F(101, 100) and V[1][1] == F(3, 10000)
      and V[1][2] == 3 * (1 - s_) and V[2][3] == V[2][4] == 1)
check(ok, "reference cycle values")
# player 0's Quit at the gate and strict guards at the two discrete dates
law_g = coalition_law(rows6[0], [1, 2, 3, 4, 5])
Q0gate = sum(w * R0(S | {0}, 0) for S, w in law_g.items())
check(Q0gate == -3 * KAPPA / 4, "player 0 quit at gate -3kappa/4")
print("reference cycle at d = 0: z value", V[0][5], "> 26; probability of terminal coalition exactly"
      " {g,h} =", gh, "> 1/4; all joint mass J =", Jt[0], "; player 0's Quit at the gate =", Q0gate)
for m in (1, 2, 4, 8, 16):
    rows6, starts = high_cycle(m)
    V, reg, Jt, term = analyse(R0, 6, rows6)
    mr = max_regret(reg)
    init = max(reg[0])
    check(V[0][5] == F(2777, 104) and Jt[0] == F(27, 104), "subdivided cycle keeps payoff, m=%d" % m)
    print("  intervals cut into m=%2d dates (period %3d): honest payoff unchanged; max regret over all"
          " players, starting dates, stop dates and Never = %s; initial = %s"
          % (m, len(rows6), dec(mr, 9), dec(init, 9)))
    if m == 1:
        prev = mr
    else:
        check(mr < prev, "regret decreases with m")
        prev = mr
# zero-joint auxiliary cycle: g, z, h intervals of survival 1/3, primaries continue
for m in (1, 2, 4, 8, 16):
    rows_a = compile_interval(3, F(1, 3), m) + compile_interval(5, F(1, 3), m) + compile_interval(4, F(1, 3), m)
    V, reg, Jt, term = analyse(Rd, 6, rows_a)
    mr = max_regret(reg)
    check(Jt[0] == 0, "auxiliary cycle J = 0")
    print("  auxiliary singleton cycle g, z, h at d = 1e-75, m=%2d: J = %s, max regret = %s, aux values %s"
          % (m, Jt[0], dec(mr, 9), [str(v) for v in V[0][3:]]))
# separator and the simple halfspace bound
Lf = lambda vec: vec[5] + F(3, 4) * vec[4]
Lvals = {m: Lf([Rd(mask_set(m, 6), i) for i in range(6)]) for m in range(64)}
mx = max(v for m, v in Lvals.items() if m != 24)
arg = [m for m, v in Lvals.items() if v == mx]
rows6, starts = high_cycle(1)
V, reg, Jt, term = analyse(R0, 6, rows6)
Lv = Lf(V[0])
margin = Lv - (Lvals[24] + 3 * mx) / 4
ok = mx == F(9, 4) and arg == [8, 32] and Lvals[24] == F(40003, 400) and Lv == F(277739, 10400) \
    and margin == F(339, 20800) and margin > F(7, 4) * (2 * F(1, 10 ** 25) + F(1, 10 ** 80))
check(ok, "separator")
h1 = max(Rd(mask_set(m, 6), 5) for m in range(64) if len(mask_set(m, 6)) <= 1)
h2 = max(Rd(mask_set(m, 6), 5) for m in range(64) if len(mask_set(m, 6)) >= 2)
ok2 = h1 + F(1, 10 ** 80) < c(3.01) and h2 + F(1, 10 ** 80) < c(100.01) and (26 - c(3.01)) / (c(100.01) - c(3.01)) > c(.237)
check(ok2, "halfspace bound")
print("separator L = v_z + 3 v_h/4: max outside {g,h} =", mx, "at masks", arg, "; L({g,h}) =", Lvals[24],
      "; L(target) =", Lv, "; margin", margin, "; h1(e_z) =", h1, ", h2(e_z) =", h2,
      "; (26-3.01)/97 > .237:", ok2)

# Jacobian of the four residuals in (u, x, y, s) at the reference table


def residual(o, R):
    u, x, y, s = o
    a = [-R({j}, (j + 1) % 3) for j in range(3)]
    b = [R({j}, (j - 1) % 3) for j in range(3)]
    r = 1 / ((1 + x) * (1 + y))
    D = [r * (R({3}, j) * x + R({4}, j) * y + R({3, 4}, j) * x * y) for j in range(3)]
    q1 = a[1] / (a[1] + u)
    w1 = b[1] * (1 - q1)
    q2 = a[2] / (a[2] + w1)
    w2 = b[2] * (1 - q2)
    qa = a[0] / (a[0] * (1 - r + r * s) + r * s * w2 + D[1])
    F0 = u - b[0] * (1 - qa * (1 - r + r * s)) - qa * D[2]
    Qg = R({3, 4}, 3) * y / (1 + y)
    Qh = R({3, 4}, 4) * x / (1 + x)
    X = {}
    for i, Qi in ((3, Qg), (4, Qh)):
        Ai = [R({j}, i) for j in range(3)]
        X[i] = (1 - s) * Ai[0] + s * ((1 - q2) * Ai[2] + q2 * (1 - q1) * Ai[1]
                                      + q2 * q1 * ((1 - qa) * Ai[0] + qa * Qi))
    Fg = (R({3, 4}, 3) - R({4}, 3)) * y - X[3]
    Fh = (R({3, 4}, 4) - R({3}, 4)) * x - X[4]
    G = D[0] / (KAPPA * r)
    return [F0, Fg, Fh, G]


o = [u_, F(1), F(1), s_]
jets = [Dual(v, [F(int(i == j)) for j in range(4)]) for i, v in enumerate(o)]
res = residual(jets, R0)
JJ = [list(e.g) for e in res]
dJ = det(JJ)
Kg, Ag = Aconst[3, 1], Aconst[3, 0]
Kh, Ah = Aconst[4, 1], Aconst[4, 0]
two = det([[c(2.99) + c(.01) / 27, -F(8, 9) * (Kg - Ag)], [c(1.01) - c(.01) / 27, -F(8, 9) * (Kh - Ah)]])
rr = F(1, 4)
ok = (all(e.v == 0 for e in res) and abs(dJ) > 3 and c(7.32) < Kg - Ag < c(7.34) and c(.54) < Kh - Ah < c(.55)
      and abs(two) > 5 and (1 - rr + rr * s_) / (27 * rr * s_) < c(.31) and JJ[3] == [0, -1, -1, 0])
check(ok, "Jacobian")
print("residuals vanish at the reference root:", all(e.v == 0 for e in res), "; determinant", dJ,
      "=", dec(dJ, 9), "; Kg-Ag =", dec(Kg - Ag, 5), ", Kh-Ah =", dec(Kh - Ah, 5),
      "; reduced 2x2 determinant", dec(two, 6), "; fixed-point slope", dec((1 - rr + rr * s_) / (27 * rr * s_), 5))

# table bounds stated at the start of the nonexistence proof, with normalized perturbation 2e-80
nr = 2 * F(1, 10 ** 80)
P_, X_ = {0, 1, 2}, {3, 4, 5}
bounds_ok = []
for m in range(64):
    S = mask_set(m, 6)
    I, Ax = S & P_, S & X_
    pay = lambda i, S=S: Rd(S, i)
    if not S:
        bounds_ok.append(all(pay(i) + nr < 0 for i in range(6)))
        continue
    for i in (1, 2):
        if i in S and len(I) >= 2:
            bounds_ok.append(pay(i) - nr > 0)
        if i in S and I == {i}:
            bounds_ok.append(pay(i) + nr <= 2 * KAPPA and pay(i) - nr >= -nr)
        if not I and Ax:
            joined = Rd(S | {i}, i)
            bounds_ok.append(joined + nr < pay(i) - nr)
            bounds_ok.append(pay(i) - nr > 0 and pay(i) + nr <= (c(1.01) if 5 in Ax else 2 * KAPPA))
    for i in P_:
        if i not in S and len(I) == 1:
            (j,) = I
            gain = Rd(S | {i}, i) - pay(i)
            fav = (j - i) % 3 == 1       # j's solo favours its predecessor i
            if fav:
                bounds_ok.append(-c(3.01) < gain - 2 * nr and gain + 2 * nr < -c(2.99))
                bounds_ok.append(c(2.99) < pay(i) - nr and pay(i) + nr < c(3.01))
            else:
                bounds_ok.append(c(.99) < gain - 2 * nr and gain + 2 * nr < c(1.01))
                bounds_ok.append(-c(1.01) < pay(i) - nr and pay(i) + nr < -c(.99))
        if i not in S and len(I) == 2:
            bounds_ok.append(Rd(S | {i}, i) - pay(i) + 2 * nr < 0)
    if len(I) >= 2:
        bounds_ok.append(pay(0) - nr >= 0 and (0 not in I or pay(0) + nr <= c(.002)) and pay(1) + nr <= c(.11))
    if I == {0}:
        bounds_ok.append(-2 * KAPPA <= pay(0) - nr and pay(0) + nr <= KAPPA / 10)
    if not I and Ax:
        bounds_ok.append(pay(0) - nr >= (c(.99) if 5 in Ax else -3 * KAPPA))
        g0 = Rd(S | {0}, 0) - pay(0)
        bounds_ok.append(g0 + 2 * nr <= (-c(.99) if 5 in Ax else 2 * KAPPA))
        for i in Ax:
            if len(Ax) == 2:
                bounds_ok.append(c(.009) <= pay(i) - nr and pay(i) + nr <= c(.011))
            if len(Ax) == 3:
                bounds_ok.append(c(.0005) <= pay(i) - nr and pay(i) + nr <= c(.002))
        if len(Ax) == 2:
            for i in X_ - Ax:
                bounds_ok.append(pay(i) - nr > c(.09))
        if len(Ax) == 1:
            (j,) = Ax
            for i in X_ - Ax:
                v = pay(i)
                bounds_ok.append((c(2.99) < v - nr and v + nr < c(3.01)) or (-c(1.01) < v - nr and v + nr < -c(.99)))
    for i in (3, 4):
        bounds_ok.append(-11 <= pay(i) - nr and pay(i) + nr <= 4)
    bounds_ok.append(pay(5) + nr <= c(100.01))
    if I or 5 in S:
        bounds_ok.append(pay(5) + nr <= 2)
check(all(bounds_ok), "table bounds of the nonexistence proof")
print("payoff bounds listed at the start of the nonexistence proof hold on the whole ball (%d checks): %s"
      % (len(bounds_ok), all(bounds_ok)))
ineq6 = [
    ("t2 <= .115 t1", (c(1.01) / c(2.99)) ** 2 <= c(.115)),
    ("p1 + p2 < 1.561 kappa", (1 + c(.115)) * 4 / (c(2.99) - c(1.01) * c(.115)) < c(1.561)),
    ("p0 < 11 kappa", (4 * c(1.561) + c(1.01) * 2 / c(.99) + 2) / (c(.99) * (1 - c(1.561) * KAPPA)) < 11),
    ("any primary quit < 13 kappa", 11 + c(1.561) < 13),
    ("2.99 - 1.01*.115 >= 2.8", c(2.99) - c(1.01) * c(.115) >= c(2.8)),
    ("N1 < 1.43 kappa", F(4) / c(2.8) < c(1.43)),
    ("Z < 4.05 kappa", F(4) / c(.99) < c(4.05)),
    ("N2 < .18 kappa", c(.115) * c(1.43) < c(.18)),
    ("N0 < 7 kappa", (2 + c(3.01) * c(.18) + c(.11) * c(1.561) + c(1.01) * c(4.05)) / c(.99) < 7),
    ("E < 15 kappa", 7 + c(1.43) + c(.18) + c(1.561) + c(4.05) < 15),
    ("Jgh <= 2000 E", 1000 + 8 + 8 / c(.0099) < 2000),
    ("Lg <= 16E + .012 Jgh", F(15) / c(.99) <= 16 and c(.011) / c(.99) <= c(.012)),
    ("Lh <= 3.05 Lg + 102 Jgh + 14E", c(3.01) / c(.99) <= c(3.05) and c(100.01) / c(.99) <= 102
     and 13 / c(.99) <= 14),
    ("1 <= 80E + 104 Jgh", 1 + 14 + (1 + c(3.05)) * 16 <= 80 and 1 + 102 + (1 + c(3.05)) * c(.012) <= 104),
    ("80 + 104*2000 = 208080 and 208080 * 15 kappa < 1", 80 + 104 * 2000 == 208080 and 208080 * 15 * KAPPA < 1),
    ("gate transfer to z < 28", c(.253) * (2 * c(3.01) * c(1.01) + c(100.01) * c(1.01) ** 2) < 28),
    ("value bound < 105", c(1.03) ** 4 * 45 + 4 * c(2.03) * 6 * c(1.03) ** 3 < 105),
    ("Cauchy entries 2e5", F(1000) / c(.005) == 2 * 10 ** 5),
    ("inverse norm < 1e18", 4 * 6 * (2 * 10 ** 5) ** 3 / 3 < 10 ** 18),
    ("derivative bounds 2e16, 8e7, 4e18", F(1000) / F(5, 10 ** 14) == 2 * 10 ** 16
     and 2 * F(1000) / c(.005) ** 2 == 8 * 10 ** 7 and F(1000) / (c(.005) * F(5, 10 ** 14)) == 4 * 10 ** 18),
    ("ball radius: 1e-80 from Rd is within 2e-75 of R0", DFIN + F(1, 10 ** 80) <= 2 * DFIN),
]
for label, ok in ineq6:
    check(ok, label)
print("arithmetic of the nonexistence proof and of the radius appendix: %d inequalities, all hold: %s"
      % (len(ineq6), all(ok for _, ok in ineq6)))

print()
if FAILURES:
    print("FAILED:", FAILURES)
    sys.exit(1)
print("PASS")
