# Joint Quitting in Approximate Equilibria of Quitting Games

Tohid Atashbar. Version v1.0, 11 December 2026. Not yet peer reviewed.

Archived on Zenodo: https://doi.org/10.5281/zenodo.25080673 (all versions). Version 1.0: https://doi.org/10.5281/zenodo.25080674 .

Series. This paper is Part 9 of a series on undiscounted quitting games. Part 1:
[A Finite Certificate for Exact-Equilibrium Nonexistence in Cyclic Quitting Games](https://github.com/tatashbar/quitting-games-nonexistence-certificate),
doi:10.5281/zenodo.25037246. Part 2:
[Logarithmic-Period Approximation in Tournament Quitting Games](https://github.com/tatashbar/tournament-quitting-games-logarithmic-period),
doi:10.5281/zenodo.25039623. Part 3:
[Game 201/2: Exact Nonexistence and the Unattained Zero-Regret Infimum](https://github.com/tatashbar/quitting-game-201-2-exact-nonexistence),
doi:10.5281/zenodo.25059070. Part 4:
[Robust Nonattainment of Nash Equilibrium in a Four-Player Quitting Game](https://github.com/tatashbar/quitting-game-robust-nonattainment),
doi:10.5281/zenodo.25067942. Part 5:
[Exact Nonexistence and Logarithmic Periods in Forked Quitting Games](https://github.com/tatashbar/quitting-games-forked-nonexistence),
doi:10.5281/zenodo.25072200. Part 6:
[Public-State Complexity of Targeted Equilibria in Quitting Games](https://github.com/tatashbar/quitting-games-public-state-complexity),
doi:10.5281/zenodo.25077892. Part 7:
[Private Memory Tradeoffs in Quitting Games](https://github.com/tatashbar/quitting-games-private-memory),
doi:10.5281/zenodo.25078036. Part 8:
[The Rank Boundary for Periodic Equilibrium in Quitting Games](https://github.com/tatashbar/quitting-games-rank-boundary),
doi:10.5281/zenodo.25080276. Part 10:
[Exact Equilibrium and Infinite Clocks in Three-Player Quitting Games](https://github.com/tatashbar/quitting-games-infinite-clocks),
doi:10.5281/zenodo.25102385. Part 11:
[The Cost of Restricting Who Can Quit Together](https://github.com/tatashbar/quitting-games-restricted-supports),
doi:10.5281/zenodo.25181579. Further parts are in preparation. Each part can be read on its own. The current list
of parts, with a link to the repository of each (paper, programs and saved outputs), is at
https://github.com/tatashbar/tatashbar/blob/main/REPOSITORIES.md (section Quitting games).


## What this is

A paper (`paper/joint.pdf`, with its LaTeX source `paper/joint.tex`) and the programs that check its finite
examples, its exact equilibria at single rational tables and the numerical inequalities used in its proofs,
with their saved outputs.

- `paper/`: the paper and its source.
- `code/`: the programs (Python, and one JavaScript file that was run with Node.js), five data files, and
  `README.md`, which describes every program and the statements that it supports.
- `code/outputs/`: the saved output of each program, in the file `<name of the program>.txt` (for the
  JavaScript program `check_stationary_floor_js.txt`).

## Summary

In an undiscounted quitting game the play ends at the first date at which some player quits. The paper asks
when approximate Nash equilibria in independent strategies, measured by initial regret, need two or more
players to quit at the same date. Part I is about payoffs, Part II about games in which small regret itself
forces joint quitting. The paper proves six theorems.

1. Signed singleton paths (Theorem 1). If perpetual continuation pays no player more than quitting alone and
   some player strictly less, the limit payoffs of profiles whose regret and joint-quitting probability both
   tend to zero are exactly the payoffs of signed singleton paths: sequentially perfect absorption paths of
   Ashkenazi-Golan, Krasikov, Rainer and Solan (2024) whose jumps involve one player. Each such payoff has a
   zero coordinate and is attained exactly, without joint quitting, by profiles whose regret at every reached
   date is arbitrarily small.
2. Certificates (Theorem 2). For rational data, a payoff that is not such a limit has a finite certificate of
   rational Farkas vectors; a search over finer and finer certificates finds one whenever a closed polytope of
   payoffs contains no path payoff. Two examples bound the joint-quitting probability from below at stated
   targets.
3. A six-player family (Theorem 3). For every table within 10^-80 of an explicit table: no exact equilibrium;
   approximate equilibria without joint quitting; and approximate equilibria with a payoff that every profile
   attains only with probability above 1/4 that the same two players quit together.
4. A first box (Theorem 4). On a box of four-player tables, regret at most 0.01 forces joint-quitting
   probability above 0.015, and regret epsilon forces of order log(1/epsilon) reached dates with two
   hazards of at least 0.003; but exact equilibria of period two and stationary exact equilibria exist.
5. A second box (Theorem 5). On a second box: an exact equilibrium of period two; every stationary profile has
   regret above 0.00298 (computer-assisted lower end) and one has regret 0.0029874...; regret at most 10^-25
   forces joint-quitting probability above 10^-25; profiles of regret epsilon contain of order log(1/epsilon)
   reached windows that begin with two quit probabilities above a fixed threshold and contain a change of
   strategy. Every player must take part, and must take part in joint quitting (Propositions 10.2 to 10.5).
6. Rotating pairs (Theorem 6). For every n at least 4, a family of n-player tables with exact equilibria of
   period n, no exact stationary equilibrium, forced participation of every player, and singleton calendars
   with no joint quitting and regret tending to zero.

## What is not claimed

- All results concern initial Nash regret against unilateral deviations, with independent randomization; no
  correlation and no public signals. The counts concern calendar dates and bound neither periods nor gaps.
- Theorem 1 says nothing about whether the set of limit payoffs without joint quitting is nonempty. The
  search of Theorem 2 has no bound on its running time and has not been run beyond the arithmetic of one
  example.
- In Theorem 3 the radius 10^-80 is sufficient, not optimal; the nonexistence of exact equilibrium is proved
  in the text only.
- On the first box joint quitting is forced, but exact equilibria exist, also stationary ones. The count of
  Theorem 4 gives two dates only for epsilon at most 9 x 10^-16.
- On the second box the proved threshold for forced joint quitting is 10^-25, while a singleton calendar has
  regret below 6.2 x 10^-4; nothing is known in between. The window count applies only for epsilon below
  exp(-9 x 10^28) and gives two windows only for epsilon below exp(-10^29). The constants of the
  participation results and of Theorem 6 come from compactness and are not computed. The stationary floor
  0.00298 rests on an interval computation over the whole box.
- Theorem 6 is checked by a program at one table for each n from 4 to 11 only; its constants depend on n.
- The results have not yet been peer reviewed.

## Relation to earlier work

The paper builds on the work of Solan and Vieille (2001, 2003) and on the absorption paths of
Ashkenazi-Golan, Krasikov, Rainer and Solan (2024, 2026); signed singleton paths are their sequentially
0-perfect absorption paths whose jumps involve one player. Several tools come from earlier parts of the
series and are credited where they are used: the comparison at reached dates (Parts 1 and 5), the exclusion
of nearly certain quitters (Part 5), the logarithmic counts (Parts 2 and 5), the absorption limit (Part 3),
and the target payoffs with vanishing joint quitting under a public signal (Part 6), of which Theorem 1 is
the analogue without public signals. The compression of a profile to a finite horizon of Part 7 applies to
the tradeoff between regret and joint quitting but is not used. The stationary existence result used on the
first box is that of Fink (1964).

Earlier public notes in the repository elazarg/UniformEquilibrium of E. Gershuni (August to November 2026)
are close to several results: on four-player families with a simultaneous first exit bounded below and
logarithmically many joint dates per period, on compulsory first-exit coalitions, on simultaneous activity in
exact equilibria, on finite tests for solo equilibria, on four-player singleton paths, on a six-player table
with one pair mass, on regret floors of stationary profiles for other tables, and Lean files on
the Solan-Vieille boundary. Their files and commits are listed in the paper. The proofs of these notes were
not verified here. What this paper adds is the characterization of the payoffs without joint quitting for
every number of players, the certificates, the six-player family on an explicit ball, and the two boxes and
the rotating family with explicit constants where stated.

## How to run

The Python programs need Python 3.10 or later and use only the standard library; the JavaScript program needs
Node.js and no further modules. `code/README.md` gives the command of each program, the statement of the paper
that it supports and the last line that it prints. Run every command from the folder `code/`:

- `python3 check_four_player_box.py` and `python3 check_participation.py`: the second box (Theorem 5,
  Appendices A and B) and the participation constants (Section 10).
- `node check_stationary_floor.js`: the lower end 0.00298 of Theorem 5(2) (about 2 minutes).
- `python3 check_rotating_pairs.py`: Theorem 6 at one table for each n from 4 to 11.
- `python3 check_payoff_test_box.py`: Theorem 4 and Proposition 8.2.
- `python3 check_payoff_examples.py`: the examples of Section 5.
- `python3 check_six_player_center.py` and `python3 check_six_player_separator.py`: Theorem 3 at the
  reference table and the arithmetic of Appendix C.
- `python3 check_independently.py`: a second computation of the finite claims.

All arithmetic of the Python programs is exact (Python fractions), and the JavaScript program uses integers
only. The saved outputs are in `code/outputs/`.

## How to build the paper

Run `pdflatex joint.tex` three times in `paper/`. The reference list is written out in the source, so no
bibliography program is needed.

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of two AI systems, Claude Fable 5.2
(Anthropic) and Astra 6.2 (OpenAI), inside his own AI modeling tool, Economic Modeling Studio ("The Studio"),
https://github.com/tatashbar/Economic-Modeling-Studio, under the author's direction and step-by-step guidance;
see the section of that name in the paper. The author has read the statements of the results and followed the overall structure of the proofs, but has not checked every argument line by line. The line-by-line verification was delegated to separate AI-assisted checks of the arguments, with corrections where needed. The author is responsible for the content and for any errors.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its Executive
Board, or IMF management.

## Licence

Paper, saved outputs and text: CC BY 4.0. Programs: MIT License. See `LICENSE`.

## How to cite

Atashbar, T. (2026). *Joint Quitting in Approximate Equilibria of Quitting Games.* Version 1.0, 11 December 2026. https://doi.org/10.5281/zenodo.25080673 (all versions); https://github.com/tatashbar/quitting-games-joint-quitting.

> This repository is part of the **experiments** I run in [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio) using different AI models. I choose each problem, propose an approach, and guide the work step by step. I follow the main reasoning and decide whether to accept it, reject it, or suggest an alternative. I generally review the text and code at a high level, looking more closely when needed. So if you ask me about a specific detail later, I'll probably need to revisit it to refresh my memory. Any errors are mine. The results have not yet been peer reviewed.
