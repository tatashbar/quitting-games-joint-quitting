"""Exact check of the linear separator for the {g,h} target (standard library only)."""
from fractions import Fraction as F
import json
from pathlib import Path

T = json.loads(Path(__file__).with_name("six_player_payoffs.json").read_text())
assert T["players"] == ["0", "1", "2", "g", "h", "z"]
R = [list(map(F, row)) for row in T["payoffs_by_mask"]]
assert len(R) == 64 and all(len(row) == 6 for row in R)
for i in range(3):
    assert R[1 << i][4] < F(5, 3)
W = [row[5] + F(3, 4) * row[4] for row in R]
assert max(w for i, w in enumerate(W) if i != 24) == F(9, 4)
assert [i for i, w in enumerate(W) if w == F(9, 4)] == [8, 32]
assert W[24] == F(40003, 400)
target = F(2777, 104) + F(3, 4) * F(1, 200)
assert target == F(277739, 10400)
margin = target - (W[24] + 3 * F(9, 4))/4
assert margin == F(339, 20800)
assert margin > F(7, 4) * (F(2, 10**25) + F(1, 10**80))
print("Exact {g,h} separator:", "center margin =", margin)
