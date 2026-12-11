# Programs for the paper on joint quitting in quitting games

This folder contains the programs for the finite computations stated in the paper: the four-player box in
which low regret needs joint play, the rotating-pair family, the payoff test with its four-player box and
n-player family, the payoff examples, and the six-player table. The theorems rest on the written proofs. The
programs check the stated tables, the exact equilibria at single rational tables, the stored rational data and
the numerical inequalities used in the proofs. One program, `check_stationary_floor.js`, is a computer proof
of a numerical bound over a whole payoff box (the stationary regret floor 0.00298). The output of each program,
as printed by the command given below, is in the subfolder `outputs`, in the file `outputs/<name>.txt` (for
the JavaScript program `outputs/check_stationary_floor_js.txt`); the first line of each output file is the
command.

## Programs and statements of the paper

The numbers below are those of the paper (version v1.0). Section 12 of the paper describes the programs.

| Program | Statements of the paper |
|---|---|
| `check_four_player_box.py` | Theorem 5(1) at the centre table (Section 9.2), Remark 9.2, the constants of Section 9.3 and of Appendix A, the small-hazard paragraph and the upper end 0.002987435 of Theorem 5(2) (Appendix B) |
| `check_participation.py` | constants of Lemma 10.1 and Propositions 10.3 and 10.4 |
| `check_rotating_pairs.py` | Theorem 6(1) at one table for each n = 4, ..., 11, and the bounds of the proof of Theorem 6(1) and (2) |
| `check_stationary_floor.js` | the lower end 0.00298 of Theorem 5(2) (Appendix B), with the written small-hazard argument |
| `check_payoff_test_box.py` | constants of Theorem 4(1) and (2), Theorem 4(3) at the centre table, Proposition 8.2(d) at the centre for n = 3, ..., 8 |
| `check_payoff_examples.py` | Remark 4.5 and Propositions 5.6 and 5.7 |
| `check_six_player_center.py` | the reference cycle of Theorem 3 (Section 6), the bounds of Section 6.5 and the arithmetic of Appendix C |
| `check_six_player_separator.py` | the values of the function used for Theorem 3(3) |
| `check_independently.py` | a second computation of the finite claims above, including the calendar with eager joins 0 after Proposition 9.1 |

No program supports Theorems 1 and 2, Proposition 5.5 in general, the nonexistence in Theorem 3(1), the
continuation of the six-player cycle to the whole ball, Proposition 7.1, Theorems 7.2 and 7.4, Proposition 7.5,
the period-two equilibria on the whole boxes, Proposition 9.3, the logic of Appendix A, Propositions 10.2 to
10.5, or Theorem 6 beyond one table for each n up to 11; these are proved in the paper.

## Requirements and how to run

- Python 3.11.0 was used for the saved outputs; Python 3.10 or later is needed (`int.bit_count`). All Python
  programs use only the standard library (`fractions`, `itertools`, `math`, `json`, `pathlib`, `sys`). Run
  every command from this folder: `check_participation.py` imports `check_four_player_box.py`, and several
  programs read the JSON files next to them.
- The arithmetic of the Python programs is exact: payoffs, probabilities, values and regrets are Python
  `Fraction`s and every test is an exact comparison. Decimal numbers in the outputs are printed conversions of
  exact values.
- `check_stationary_floor.js` needs Node.js and no further modules: `node check_stationary_floor.js`. Node.js
  v26.15.0 was used for the saved output. It computes with integers (BigInt) only; see its section.
- Players are numbered from 0. A coalition is indexed by s = sum of 2^i over its quitting players i; index 0
  is Never. In the four-player tables players 0, 1, 2, 3 are A, B, C, D (pairs AB and CD); in the six-player
  table they are 0, 1, 2, g, h, z.
- Times are those of one core of a personal computer. No program prints its run time.

## Data files

- `four_player_box_center_payoffs.json`: the rational centre table of the four-player box of the joint-play
  results (within-pair singleton 3, cross singleton -1, own designated-pair join 1/200, outsiders of a
  designated pair -3993/400). Its four eager cross-pair joins are 1/200; the other entries are midpoints of
  the box intervals.
- `four_player_box_stationary_witness_payoffs.json`: the boundary table of the same box used for the upper
  bound 0.002987435 on the stationary regret floor (outsider payoffs at the lower end and own quit payoffs at
  the upper end of their intervals, reversed for player C; own singletons 0, Never -1).
- `payoff_test_box_center_payoffs.json`: the centre table of the four-player box of the payoff test (singleton
  -3 to the adverse recipient and 1 to the other outsiders, teammate join 0, outsiders of a teammate pair -3.5,
  cross joins 0.01 or -0.05, triple quitters -12). It is a different table from the first one: 56 of its 64
  entries differ.
- `payoff_example_tables.json`: the two-, three- and four-player example tables of the payoff examples, with
  their targets.
- `six_player_payoffs.json`: the six-player table at d = 10^-75 (all 384 entries as exact fractions).

## check_four_player_box.py

Builds the centre table and asserts that it equals `four_player_box_center_payoffs.json`; checks the
complementarity census of the singleton matrix at offset (1,1,1,1) (nine solutions, degrees summing to one)
and the determinant perturbation bound; the port inequalities of the period-two construction (odds
rectangle [0.8047, 1.2601], row-sum bound 0.96632, outsider Quit sign, the triple and full-support bounds of
the stationary argument); the exact period-two calendar at the centre (hazards 1/2, values 1/400 and -599/200,
one-shot gains exactly zero, opponent survival at most 1/2); every rational inequality of the explicit
joint-mass bound J > 10^-25 (projection error, bad width, guards, recovery and window steps); the small-hazard
arithmetic of the stationary appendix; and the upper witness: it rebuilds the boundary table, asserts it equals
`four_player_box_stationary_witness_payoffs.json` and lies in the box, and computes the exact stationary regret
of the stated hazard vector, 0.0029874346265..., strictly between 0.00298 and 0.002987435. It also prints the
exact stationary regret (0.0031389...) of another hazard vector at the centre table; that number is not used
in the paper.
It supports, at these tables: the exact period-two equilibrium at the centre, the singleton classification
(minors, degree one), the numerical constants of the stationary and joint-mass arguments, and the upper end
0.002987435 of the bracket for the stationary regret floor. It does not show the existence of the period-two
equilibrium on the whole box (Brouwer argument), the structural stationary gap, the joint-mass and window
theorems, or the lower end 0.00298 (see `check_stationary_floor.js`).
Command: `python3 check_four_player_box.py`. Last line of the output: `PASS`. Run time: under 1 s.

## check_participation.py

Rational inequalities of the participation results on the four-player box: the weighted payoff
0.2 r_A + 0.8 r_C is at most -0.19 on outcomes without D, the bounds t < 0.01143, x < 0.038, y > 0.0055 and the
positive drifts used to exclude an exact profile on three players, the factor 100 of the cross-pair argument,
and the eager-orientation identities used for cyclic symmetry. It supports these steps of the proofs that
every player is needed; the arguments themselves are not computations. Command:
`python3 check_participation.py` (it imports `check_four_player_box.py`). Output: one line ending `PASS`. Run
time: under 1 s.

## check_rotating_pairs.py

For n = 4, ..., 11 players: the endpoint inequalities of the value rectangles of the rotating-pair
construction (2.034 and 2.938), the bounds on ordinary and predecessor outsiders, the drift sum
(n-2)(0.98-0.081172)-(1.02+0.081172) > 0.69, and, for each n, a rational table and rational odds (both
listed in the program) whose rotating-pair calendar satisfies every one-shot comparison exactly: active
players indifferent with hazard at least 2/3, inactive players strictly prefer to continue, all values in
their rectangles. It also checks that every proper subset of players has a member whose successor and one
whose predecessor lie outside it. It supports the existence of exact rotating-pair equilibria at one table for
each n from 4 to 11, and the numerical bounds of the construction. It does not cover n > 11 or the whole box,
and it does not show the uniform participation floor. Seven inequalities of the program (the quantity
`positive` and the constants 0.91, 0.79, 0.19, 0.00000634) are not used in the paper. Command:
`python3 check_rotating_pairs.py`. Output: one line per n and a last line `uniform rectangle endpoints ...`.
Run time: under 1 s.

## check_stationary_floor.js

A computer proof that on the whole four-player box every stationary profile has regret above 0.00298, except
for profiles of total hazard at most 10^-4, which the paper treats by hand. Arithmetic: integers only
(BigInt); the endpoints of the subboxes are multiples of 2^-36, payoff intervals are read exactly from
three-decimal strings, and every product and interpolation is rounded outward (down for lower ends, up for
upper ends), so each computed interval contains the true range of the quantity over the subbox and over all
tables in the box. No floating-point number enters a decision. The program bisects the hazard cube [0,1]^4
along its longest side; a subbox is closed when another player's hazard exceeds A's (the box is invariant
under the cyclic relabeling A -> C -> B -> D -> A), when its total hazard is at most 10^-4, or when for some
player the lower
bound of the Never gain p D/(h H) or of the immediate Quit gain (1-p)(-D)/H exceeds 0.00298. It ends with
2,302,737 nodes, depth 82, 24 small-hazard leaves and 1,151,345 closed leaves, and stops with an error if
these counts differ or a box cannot be split. It supports the lower end 0.00298 of the stationary regret
floor, for all tables in the box, given the hand argument for the small-hazard region. Command:
`node check_stationary_floor.js`. Output: three progress lines, the last
`{ nodes: 2302737, depth: 82, small: 24, reject: 1151345 }`. Run time: about 2 minutes.

## check_payoff_test_box.py

Builds the centre table of the payoff-test box and asserts that it equals
`payoff_test_box_center_payoffs.json`; checks the inequality of the payoff test at the box (weighted totals,
eps >= 0.19825 - 12.24025 J, hence J >= 753/48961 > 0.015 at regret 0.01), the local cap (0.858, the adverse
and reverse margins, a = 0.003, q = 3 x 10^-11, theta = 3 x 10^-5), the port bounds of the period-two
construction (hazards in [0.66, 0.673], Lipschitz bound below 0.83, drift below 0.0039), the exact period-two
equilibrium at the centre (hazards 2/3, values (0,0,-2,-2) and (-2,-2,0,0)), the n-player stationary family
for n = 3, ..., 8 (exact equilibrium at hazards 1/2, value B(3t-1), Jacobian entries and nonsingular
Jacobian), a two-player finite-grid control (D = 10 and 12) and a control showing that quitting after the last
date differs from Never. It supports the numerical part of the theorem on the four-player box (J > 0.015 at
regret 0.01, the count constants), the period-two equilibrium at the centre, and the n-player family at
n = 3, ..., 8. It does not show the general payoff test, the counting theorem, the equilibrium on the whole
box, the n-player family for n > 8 or on an open set, the stationary existence result, or the finite-calendar
reduction; the grid control is an example, not a computation on the four-player box. Command:
`python3 check_payoff_test_box.py`. Last line of the output: `PASS`. Run time: 4 s.

## check_payoff_examples.py

Checks the two-player example with a single certain quitter (target (0,-1), no joint quitting), the
three-player example (M times (2/5,1/5,2/5) equals (21/50, 11/25, 0); the stored inverse of M; the joint quit
of players 1 and 2 is exact; the order bound 0.1 a1 a2 = 0.00621... > 0.0054, so J > 10^-3 at regret 10^-4)
and the four-player example (target (3,3,-4,5)/7, order moments zero, joint quit of players 1 and 3 exact, and
the arithmetic of the relaxed hierarchy at h = 0.1, r = 10^-8, tau = 10^-4, so J > 10^-8 at regret 10^-8). With
a file name as argument it writes the three tables, which equal `payoff_example_tables.json` byte for byte. It
supports the numbers of the two examples. It does not show the path criterion, the construction of
singleton-only profiles, or the completeness of the certificate search. Command:
`python3 check_payoff_examples.py`. Last line of the output: `All exact ordering and payoff certificate checks
passed.` Run time: under 1 s.

## check_six_player_center.py and check_six_player_separator.py

`check_six_player_center.py` builds the six-player table at d = 0 and at d = 10^-75 (with a file name as
argument it writes the latter, which equals `six_player_payoffs.json` byte for byte), checks the payoff
bounds of the final table with normalized perturbation 2 x 10^-80, computes the reference cycle at d = 0 (a
date where g and h mix, a date where 0 quits with probability 1 - s*, and three intervals of single quitters,
each as one row), its values at the start of each phase, the joint mass 27/104 and the value 2777/104 > 26 of
z, the strict margins at the two mixed dates (smallest 3 kappa/4 for player 0 at the g, h date), the Jacobian of
the four residuals (determinant 3.5498...), and the arithmetic of the radius appendix (polydisk bounds,
inverse bound 10^18, contraction slope below 1.3 x 10^-5, change of guards below 10^-25).
`check_six_player_separator.py` reads `six_player_payoffs.json` and checks that L = v_z + (3/4) v_h is at most
9/4 outside {g,h}, equals 40003/400 at {g,h}, and that the target exceeds the average with margin 339/20800,
robust to the stated perturbations; hence the probability of the terminal coalition exactly {g,h} exceeds 1/4
for any profile delivering the target. They support the reference cycle, the value of z, the separator and
the arithmetic of the radius appendix. They do not show the continuation of the cycle to the whole ball (the
analytic radius argument), the subdivision into ordinary dates, the second approximation with no joint
quitting, or the nonexistence of exact equilibrium. Commands: `python3 check_six_player_center.py` and
`python3 check_six_player_separator.py`. Last lines of the output: `All exact finite checks passed.` and
`Exact {g,h} separator: center margin = 339/20800`. Run time: about 1 s each.

## check_independently.py

A second computation, by a different method and from the definitions in the paper, of the central finite
claims. It rebuilds each table from its description in the paper and compares it with the JSON file. For
every periodic calendar it computes, for every player and starting date, the best value against the others
over all deterministic stopping dates and Never (a periodic stopping problem in closed form: quitting one
period later is an affine function of the opponents' survival over a period, so the supremum is reached at the
first period or in the limit, which is Never), and reports the exact regret. It checks:
- four-player box of the joint-play results: both stored tables lie in the box, the witness table follows the
  stated rule, the box is invariant under the cyclic relabeling, the period-two calendar has regret exactly 0
  (stored centre and the all-midpoint variant), the stationary witness regret
  116696665099753814938429378489603/39062500000000000000000000000000000 = 0.00298743462655369766...,
  the principal minors -9, -1, 6, 45 and the complementarity census, the cycle with zero eager joins (exact in
  Q(sqrt 5): values 0, 0, p(3-s-s^3)/(1-s^4), -p, regret 0, and regret at most 1/1000 when the eager joins are
  raised to 1/1000), the rotating pairs for n = 4, ..., 11 (the two pair payoffs solved from the
  indifference conditions, then regret exactly 0 for all players and dates), and arithmetic of the proofs not
  checked elsewhere (local cap, the eager-margin variant, the small-hazard region);
- payoff-test box: the stored centre equals the table in the paper and differs from the joint-play centre,
  the period-two calendar has regret 0, the payoff-test bound J >= 753/48961 at regret 0.01 recomputed over the
  whole box, the n-player family at hazards 1/2 for n = 3, ..., 8 (regret 0, Jacobian equal to the displayed
  formula and nonsingular), and (1/3 - 0.012 - 0.01)/(4/3) > 0.23;
- payoff examples: the three tables, exactness of the three equilibria, the inverse row sums 42 and 22 and the
  order bound, the order moments of the four-player example computed from a calendar of singleton masses, and
  the hierarchy bounds;
- six-player table: the table defined in the paper equals `six_player_payoffs.json` in all 384 entries; the
  reference cycle at d = 0 (phase values equal to those of `check_six_player_center.py`, z value 2777/104,
  probability 27/104 of the terminal coalition {g,h}); the exact regret of the cycle when each interval is cut
  into m dates of equal unconditional mass (the honest payoff is unchanged; the largest regret over all
  players, starting dates, stop dates and Never is 4.79 x 10^-5 / m for m = 1, 2, 4, 8, 16); the cycle of
  auxiliary singletons with no joint quitting (J = 0, regret 0.00667 / m); the separator; the residuals and
  their Jacobian (determinant 857149543273400/241462701550719, with forward derivatives of the formulas in the
  paper); the table bounds listed at the start of the nonexistence proof (534 checks on the ball); and the
  arithmetic of the nonexistence proof and of the radius appendix.
It confirms the values of the other programs where they overlap. It does not replace the proofs: it checks
single tables (for the six-player table the reference table at d = 0, not the whole ball), finite calendars
and stated inequalities. Command: `python3 check_independently.py`. Last line of the output: `PASS`. Run time: 4 s.

## What the programs do not show

- The existence of the period-two equilibria on the whole four-player boxes, the structural part of the
  stationary gap, the joint-mass and window theorems, the participation theorems and the rotating-pair theorem
  for all n rest on the written proofs. The programs check single rational tables (one for each n from 4 to 11
  in the rotating family) and the inequalities used in the proofs.
- The stationary regret floor 0.00298 is proved by `check_stationary_floor.js` for all tables in the box,
  together with the written argument for total hazard at most 10^-4; no program estimates the regret floor of
  unrestricted profiles.
- The path criterion and the certificate search of the payoff examples, the continuation of the six-player
  cycle to the whole ball, and the nonexistence of exact equilibrium in the six-player games are analytic
  results; the programs check the numbers they use.
