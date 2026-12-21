# The Cost of Restricting Who Can Quit Together

Certified Regret Bounds in Independent Quitting Games

Tohid Atashbar. Version v1.0, 14 December 2026. Not yet peer reviewed.

Archived on Zenodo: https://doi.org/10.5281/zenodo.25181579 (all versions). Version 1.0: https://doi.org/10.5281/zenodo.25181580 .

## What this is

A paper (`paper/restrict.pdf`, with its LaTeX source `paper/restrict.tex`), a reference
implementation of its approximation scheme, and the programs that check the steps of the scheme on
examples and the tables, exact equilibria and numbers stated in the paper, with their saved outputs.

- `paper/`: the paper and its source.
- `code/`: eight Python programs, a data file and `README.md`, which describes every program.
- `code/outputs/`: the saved output of each program.

## Summary

In an undiscounted quitting game each player chooses at every date whether to quit, and the game
ends at the first date at which somebody quits, with payoffs that depend on the set of players who
quit at that date. The paper asks how much incentive is lost when the prescribed profile may let
only certain groups of players quit with positive probability at the same date, while deviations
stay unrestricted. The measure is the infimum R_F of initial Nash regret over independent profiles
whose quitting supports lie in a downward-closed family F.

1. For each fixed number n of players there is an algorithm that, given a rational payoff table, a
   family F and a rational error a in (0, 1], returns rationals L <= R_F <= U with U - L < a and an
   allowed calendar of finitely many dates followed by perpetual waiting whose exact regret is U.
   The running time is polynomial in 1/a and in the bit length of the table for fixed n; the dynamic
   program makes at most of order a^-(5n+1) transitions, up to factors depending on n and powers of
   log(n/a), each of cost polynomial in 1/a and in the bit length. The key step compresses every
   profile through the square roots of the survival probabilities of all players and of each
   player's opponents. A positive restricted infimum therefore has a finite certificate; for the
   unrestricted infimum, finite certificates by a search over a finite family of profiles whose size
   is exponential in 1/a are in public notes of E. Gershuni.
2. For every n >= 3 there is an n-player game with an exact stationary equilibrium in which every
   independent profile has regret at least (1 - (2^n - 1) P_I)/n in the units of the table, where
   P_I is the probability that all n players quit together. Forbidding only the grand coalition
   therefore costs regret at least 1/n, and for three players 1/3 is the exact value. The least
   grand-quit probability among exact equilibria is 1/(2^n - 1), which attains the bound of a public
   note of E. Gershuni on what security inequalities alone can force in tables with antisymmetric
   rows; for n >= 4 weighted tables raise it to lambda^n/((1 + lambda)^n - 1), arbitrarily close to
   one, and exclude exact equilibria with a sure quitter at a date of positive reach.
3. Two further four-player examples: an open set of games with two exact equilibria of period two
   whose terminal coalitions differ (pairs in one, triples in the other) and no stationary
   approximate equilibrium; and a sign chamber of games in which, when perpetual continuation is
   costly for some player, small regret forces a positive probability that two players quit
   together, also for nonstationary profiles.

What is not claimed:

- The results concern initial Nash regret against unilateral deviations, with independent private
  randomization; correlation devices and public signals are not considered.
- The scheme is for a fixed number of players; its degree grows with n, and its constants make it
  impractical: the reference implementation completes only controls in which only the empty mask is
  allowed. The result is a statement about computability.
- The scheme approximates an infimum to a given additive error. It does not decide whether an
  infimum equals zero, and it does not establish the existence of approximate equilibria. Existence
  results for every finite quitting game were announced on 12 December 2026 by E. Gershuni
  (repository elazarg/UniformEquilibrium) and by Y. O. Schiffner (doi:10.5281/zenodo.25130585); they
  were not verified here, and nothing in the paper depends on them.
- The grand-coalition results concern the constructed tables. For n >= 4 the bound 1/n is not
  claimed to be the value of R_F; in normalized units the weighted bound tends to zero as lambda
  grows.
- Several constants (the stationary regret floor of the period-two example, the constants of the
  sign chamber) are obtained by compactness and are not computed.
- Several ingredients come from earlier work, credited in the paper: profile compression in Part 7,
  Section 8, and the square-root survival inequality in the paper on finite stopping calendars
  (doi:10.5281/zenodo.25106403); forced joint quitting by payoff accounting in Part 9; the
  four-player example of Solan and Vieille (2001, 2003); absorption paths of Ashkenazi-Golan,
  Krasikov, Rainer and Solan; and public notes of E. Gershuni (repository
  elazarg/UniformEquilibrium, August to November 2026) on quantile-clock compression (which also
  keeps allowed supports) and computable bounds for the unrestricted regret infimum, on the bound
  1/(2^n - 1) for tables with antisymmetric rows, on restricted quitting supports for four players
  and on compulsory grand exits, whose proofs were not verified here.
- The results have not yet been peer reviewed.

## How to run

The programs need Python 3.10 or later and use only the standard library. `code/README.md` gives the
command of each program, the statement of the paper that it supports and the last line that it
prints. Run every command from the folder `code/`:

- `python3 regret_scheme.py example_game.json --tolerance 1` runs the scheme on a small control
  (about 5 s; tolerances 1/2 and 1/4 take about 9 s and 21 s).
- `python3 check_algorithm.py` checks the backward evaluation and the dynamic program on small
  examples (2 to 4 minutes).
- `python3 check_compression.py` tests the compression lemma and the rounding rule on examples
  (about 10 s).
- `python3 check_scheme_sizes.py` computes the sizes of the scheme quoted in the paper (under 1 s).
- `python3 check_grand_coalition.py` checks the grand-coalition tables and their stationary
  equilibria (about 2 s).
- `python3 check_periodic_calendars.py` checks the rational numbers of the period-two example (about
  1 s).
- `python3 check_periodic_regret.py` computes the exact regret of the periodic calendars of the
  paper (about 2 s).
- `python3 check_independently.py` checks the main finite claims a second time by different methods
  (about 1 minute).

All decisions are exact comparisons of rational numbers (Python fractions and integers). The saved
outputs are in `code/outputs/`.

To build the paper, run `pdflatex restrict.tex` three times in `paper/`. The reference list is
written out in the source, so no bibliography program is needed.

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of two AI systems, Claude
Fable 5.2 (Anthropic) and Astra 6.2 (OpenAI), inside his own AI modeling tool, Economic Modeling
Studio ("The Studio"), https://github.com/tatashbar/Economic-Modeling-Studio, under the author's
direction and step-by-step guidance; see the section of that name in the paper. The author has read
the statements of the results and followed the overall structure of the proofs, but has not checked
every argument line by line. The line-by-line verification was delegated to separate AI-assisted
checks of the arguments, with corrections where needed. The author is responsible for the content
and for any errors.

The views expressed are those of the author and do not necessarily represent the views of the IMF,
its Executive Board, or IMF management.

## Series

This paper is Part 11 of a series on undiscounted quitting games. Part 1:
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
doi:10.5281/zenodo.25080276. Part 9:
[Joint Quitting in Approximate Equilibria of Quitting Games](https://github.com/tatashbar/quitting-games-joint-quitting),
doi:10.5281/zenodo.25080673. Part 10:
[Exact Equilibrium and Infinite Clocks in Three-Player Quitting Games](https://github.com/tatashbar/quitting-games-infinite-clocks),
doi:10.5281/zenodo.25102385. Further parts are in preparation. Each part can be read on its own. The
current list of parts, with a link to the repository of each (paper, programs and saved outputs), is
at https://github.com/tatashbar/tatashbar/blob/main/REPOSITORIES.md (section Quitting games).

## Licence

Paper, saved outputs and text: CC BY 4.0. Programs: MIT License. See `LICENSE`.

## How to cite

Atashbar, T. (2026). *The Cost of Restricting Who Can Quit Together. Certified Regret Bounds in Independent Quitting Games.* Version 1.0, 14 December 2026. https://doi.org/10.5281/zenodo.25181579 (all versions); https://github.com/tatashbar/quitting-games-restricted-supports.

> This repository is part of the **experiments** I run in [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio) using different AI models. I choose each problem, propose an approach, and guide the work step by step. I follow the main reasoning and decide whether to accept it, reject it, or suggest an alternative. I generally review the text and code at a high level, looking more closely when needed. So if you ask me about a specific detail later, I'll probably need to revisit it to refresh my memory. Any errors are mine. The results have not yet been peer reviewed.
