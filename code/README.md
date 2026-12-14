# Programs for the paper on restricting who can quit together

This folder contains the reference implementation of the approximation scheme of the paper and the programs
for the finite computations used in the proofs. The theorems rest on the written proofs. The scheme program
computes certified intervals in exact arithmetic, but with the constants of the paper it can run to the end
only on very small controls (see below). The other programs check stated identities, exact equilibria at
single rational tables, rational brackets, and small exhaustive controls. The output of each program, as
printed by the command given below, is in the subfolder `outputs`, in the file `outputs/<name>.txt`.

## Programs

| Program | What it concerns |
|---|---|
| `regret_scheme.py` | the additive approximation scheme (backward evaluation of a calendar, rate alphabet, rounded dynamic program, certified interval and witness calendar) |
| `check_algorithm.py` | the backward evaluation against enumeration of quit dates, a compression control, and the dynamic program against exhaustive search on a small lattice |
| `check_compression.py` | the compression lemma as written, on examples; the backward map; the rounding rule of the rates |
| `check_scheme_sizes.py` | the sizes of the scheme (dates, alphabet, mesh, transitions) and the growth of the running time |
| `check_grand_coalition.py` | the payoff tables of the grand-coalition section: identities, the three-player equilibrium, the weighted tables for n = 4, 5, 6 and the exact regret of their stationary products |
| `check_periodic_calendars.py` | the four-player game with two period-two equilibria: principal systems and rational brackets |
| `check_periodic_regret.py` | the exact regret of periodic calendars: the three-player singleton calendars and the two period-two equilibria |
| `check_independently.py` | a second computation, by different methods, of the regret of the returned calendars and of lower bounds |

## Requirements and how to run

- Python 3.11.0 was used for the saved outputs; Python 3.10 or later is needed. All programs use only the
  standard library (`fractions`, `itertools`, `math`, `json`, `pathlib`, `argparse`, `random`). Run every
  command from this folder: the check programs import `regret_scheme.py`, and two programs read
  `example_game.json`.
- The arithmetic is exact: payoffs, probabilities, values and regrets are Python `Fraction`s and every test is
  an exact comparison. Decimal numbers in the outputs are printed conversions of exact values.
- Players are numbered from 0. A coalition is indexed by the mask s = sum of 2^i over its quitting players i;
  mask 0 is Never (no one ever quits).
- Run times are those of one core of a personal computer. No program prints its run time.

## Data file

`example_game.json`: a two-player table (Never (0,0); player 0 alone (1/2,-1/2); player 1 alone (-1/2,3/4);
both (1,1)) with the family of allowed prescribed supports `[0]`, that is, only the empty mask: every allowed
profile is perpetual Wait, and the restricted infimum of regret is exactly 3/4.

## regret_scheme.py

Implements the scheme of the approximation theorem for whole-calendar support restrictions. It reads a game
(all masks including Never, rational payoffs; the optional list `allowed` must be nonempty and downward closed),
subtracts the Never payoffs and divides by a common scale so that payoffs lie in [-1,1], sets the constants of
the paper (theta = a/1024, the number K of dates, mu, zeta, mesh h), builds the rate alphabet
0, 1, (1-mu)^j down to zeta, and runs the rounded dynamic program on the tuple (honest values, best-reply
values) with the backward map of the paper and the base (0, max(0, own singleton payoff)). It returns
L = max(0, r - a/2), where r is the least regret of a stored centre, and U = the exact regret of the stored
witness calendar followed by perpetual Wait, evaluated in exact arithmetic; it asserts 0 <= L <= U and U - L < a.
The value U is the exact regret of an actual allowed profile. The lower bound L is valid only by the theorem of
the paper (compression, rate rounding and value rounding); the program does not check it.
By default it stops after 100,000 transitions (`--budget 0` removes the cap); it then prints nothing on standard
output, writes the line `Budget exhausted building layers; no lower certificate.` to standard error and exits
with status 2, so no interval is reported. With `allowed` set to `[0, 1]` in a copy of `example_game.json`, at
tolerance 1, this happened after about 9 minutes.
With the constants of the paper the alphabet has 4236 rates and the calendar has 15372 dates already at
tolerance 1 for two players, so for any family with a nonempty mask the program exceeds the default cap; only
the control in `example_game.json` (only the empty mask allowed) runs to the end.
Commands and outputs (the printed list `center_counts` has one entry per layer):
- `python3 regret_scheme.py example_game.json --tolerance 1`: interval [1/4, 3/4], empty calendar then Wait.
  Run time: about 5 s.
- `python3 regret_scheme.py example_game.json --tolerance 1/2`: [1/2, 3/4]. Run time: about 9 s.
- `python3 regret_scheme.py example_game.json --tolerance 1/4`: [5/8, 3/4]. Run time: about 21 s.
The exact value 3/4 lies in each interval.

## check_algorithm.py

Three parts, with a fixed random seed.
1. For n = 1, ..., 4 players, 35 random tables each (payoffs in {-1, -4/5, ..., 1}, Never 0) and random
   calendars of five dates (rates in {0, 1/4, 1/2, 3/4}): the backward evaluation of `regret_scheme.py` equals,
   exactly, a direct enumeration of the honest terminal law and of every deterministic first quit date of
   every player, including the first date after the calendar and Never.
2. A compression control: random calendars of 12 dates with small rates are compressed by pairs of dates into
   single-player dates with the same survival of each player, and the program asserts payoff changes at most
   72 theta and law changes at most 32 theta with theta = 1/32. Since payoffs lie in [-1,1], these bounds
   (9/4 and 1) hold for every calendar; this part checks only that the compressed dates have one active
   player each. The largest actual changes in these tests are 0.0082 (payoffs) and 0.00026 (law). The
   control is not the compression of the paper (it has no greedy chunks and no retained dates).
3. A two-player table, rates {0, 1, 1/2}, four layers, mesh 1/128, families {0,1,2} and all masks: the value
   of the dynamic program is within 2(K+1)h of the least exact regret over all calendars of at most four
   dates from the same products, the returned calendar has that regret within the same margin, and its
   products are allowed.
It supports the backward evaluation used by the scheme and the rounding of the dynamic program on a small
lattice. It does not check the compression lemma, the rate rounding, the constants of the theorem, the
lower bound L, or any statement about infinite or nonperiodic profiles.
Command: `python3 check_algorithm.py`. Output: two lines beginning `PASS`. Run time: 2 to 4 minutes.

## check_compression.py

Three parts, with a fixed random seed, in exact arithmetic (square roots, used only to choose the chunks, are
60-digit decimals).
1. On 180 random calendars (n = 2, 3) the forward evaluation, the enumeration of planned quit dates and the
   backward map of the paper agree exactly.
2. The compression of the lemma, as written in the paper (kept dates of large increment, greedy chunks of the
   square-root survival ledger over the n+1 sets, one single-player date per player and chunk with the same
   survival), on 72 calendars with n = 2, 3 and theta = 1/16, 1/32, 1/64, including calendars with one possible
   quitter per date, a sure quit inside the calendar and tables that reward quitting together. All bounds of
   the lemma hold (law 32 theta, honest payoffs 64 theta, best replies 72 theta); the largest ratios to theta
   are 0.2155, 0.2513 and 0.3168.
3. (a) On 20,000 rates with mu = 1/10 and zeta = 1/1000, rounding each positive rate down to the alphabet obeys
   |p - p^| <= mu p + 3 zeta every time, while rounding up violates it 653 times. (b) On 80 calendars, rounding
   down moves all values by at most 2(n mu + 3nK zeta); the largest ratio is 0.355.
It supports the compression lemma, the backward map and the rounding rule on these examples. It does not
prove the lemma, and it does not use the constants of the theorem.
Command: `python3 check_compression.py`. Last line of the output: `PASS`. Run time: about 10 s.

## check_scheme_sizes.py

For n = 1, ..., 4 and a = 1, 1/2, 1/10, 1/100: the number K of dates, the size of the rate alphabet, 1/h, the
number of grid points per coordinate and log10 of the transition bound of the dynamic program, with the
constants of the paper. For n = 2, a = 1 it checks the alphabet size 4236 with exact integer powers. It prints
the slope of log10(transitions) in log10(1/a) between a = 1/1000 and a = 1/10000, which is close to 5n+1.
It supports the sizes quoted in the paper. The running time bound itself is proved in the paper.
Command: `python3 check_scheme_sizes.py`. Last line of the output: `PASS`. Run time: under 1 s.

## check_grand_coalition.py

For the three-player table (lambda = 1): the edge identities (own quit = minus the wait payoff), the centred
totals (-1 on proper coalitions, 6 on the grand coalition), the security hazard lambda/(1+lambda), the exact
zero wait and quit scores at the probabilities (4/5, 4/5, 8/37), the grand-quit share 1/7 among absorbing
outcomes, the log-odds Jacobian (determinant -256/29), and the mixed product (1, 2/3, 2/9) with one sure
player. For the weighted tables with n = 4, 5, 6 and lambda = 1/3, 1, 2, 40: the recursion and closed form of
x_k, the choice of zeta (zeta below Gamma/(8 times the stated amplitude)), the sign conditions on c_k and the
decrease of b_k/x_k, all identities of the table and of the odds rescaling at two test points, a rational
bracket of the root of the polynomial sum_k C(m,k) c_k r^k, the identity that makes the grand-quit share
equal to lambda^n/((1+lambda)^n-1) at the root (polynomial remainder), and alpha > 9/10 at n = 4, lambda = 40.
For every weighted table it then takes a rational approximation of the root (200 steps of bisection), forms the
stationary product with the actual quit probabilities (A odds lambda r, B odds lambda U/(U+V)), and evaluates
in exact arithmetic its regret (the best deviation is quitting now or never quitting), the wait and quit scores
and the grand-quit probability. It asserts regret, scores and the distance of the grand-quit probability from
the sharp fraction below 10^-30, and prints the quit probabilities: for n = 4, lambda = 1 the A players quit
with probability 1 - 9.8 10^-5, so the product lies very close to the face on which they quit for sure.
It supports the tables, the stated algebraic identities and the equilibrium property of the stationary
products up to the accuracy of the approximate root. It does not check the lower bound on regret against all
profiles, the absence of a sure-quitter equilibrium for n >= 4, the persistence under perturbations, the
rigidity statement, or n > 6.
Command: `python3 check_grand_coalition.py` (option `--max-n`, default 6). Last line of the output:
`All exact grand-coalition checks passed.` Run time: about 2 s.

## check_periodic_calendars.py

For the four-player matrix of the periodic appendix: the full system (determinant 3196, solution
(179, 259, 124, 31)/188); the principal systems with positive solutions are exactly supports {1,2} and
{1,2,3} and both fail row 4; the boundary point (453/625, 1, 276/625, 533/3125) with F_2 = 3196/3125; the
rational endpoint tests of the disjoint-pair strip and the derivative bounds stated there; and the brackets
c in [8/100, 9/100] of the overlapping-triple equation, with the zero Wait cash of players 1 and 2 and the
parked values. It supports these numbers. It does not compute the two equilibria themselves, their regret, the
monotonicity arguments, the stationary regret floor, the persistence on an open set, or the degree argument.
Command: `python3 check_periodic_calendars.py`. Output: one line beginning `PASS`. Run time: about 1 s.

## check_periodic_regret.py

Exact regret of periodic calendars, from every phase (the best deviation within a period is quitting at one of
its dates or waiting forever, in closed form).
- A. The three-player table of the grand-coalition section with the grand coalition forbidden: the singleton
  calendars of period three used for the exact value 1/3, for e = 10^-1, ..., 10^-7. The regret is above 1/3
  and the excess is about 5.83 e for small e.
- B. The four-player matrix of the periodic appendix: both calendars of period two at rational approximations
  of their rates (disjoint pairs: regret 3.84 10^-32 from either phase, with the values of the inactive players;
  overlapping triples: regret 1.10 10^-36, with positive probability of the triples {1,2,3} and {1,2,4}).
It supports the stated regrets of these calendars. It does not prove that the regret tends to 1/3 or that the
period-two equilibria exist; these are proved in the paper.
Command: `python3 check_periodic_regret.py`. Last line of the output: `PASS`. Run time: about 2 s.

## check_independently.py

A second computation by different methods. Calendars followed by perpetual Wait are evaluated forward (honest
law date by date; for each player every deterministic quit date and Never against the opponents' survival);
stationary products in closed form (the best deviation is quitting now or Never); lower bounds by payoff
accounting: each best reply is at least a security level, the honest law lives on the outcomes the family
allows, and the best such bound is computed exactly as a finite minimax.
- `example_game.json`: the returned calendar (empty, then Wait) has regret exactly 3/4, the restricted infimum
  is 3/4, and the scheme's interval at tolerance 1 contains it. For the same table with the singleton family
  the lower bound is 5/9; the dynamic program of `regret_scheme.py` on small lattices returns calendars of
  exact regret 3/4 and 2599/4096 (above 5/9); with all masks it returns joint quitting at date 0, regret 0.
- the three-player grand-coalition table, rebuilt from the text (C = 9/2): totals, the security identity,
  the stationary product (4/5, 4/5, 8/37) with regret 0 and grand-quit probability 1/7, the lower bound 1/3
  for every family without the grand coalition (equal to the bound 1/n of the paper), the inequality of the
  grand-coalition theorem on 300 random calendars, and calendars of the dynamic program (restricted: exact
  regret 5/8).
- the weighted tables for n = 4, lambda = 1 and 40, rebuilt from the text: the stationary product at a
  rational approximation of the root (width 2^-200) has regret below 10^-68 and grand-quit probability equal
  to lambda^n/((1+lambda)^n-1) up to 10^-40.
It does not replace the proofs: the lower bounds are for the stated tables only, and the n = 4 equilibrium
is checked at an approximation of an algebraic root, not exactly.
Command: `python3 check_independently.py`. Last line of the output: `PASS`. Run time: about 1 minute.

## What the programs do not show

- The compression lemma, the truncation lemma, the rate rounding and the error budget of the approximation
  theorem are proved in the paper; `check_compression.py` tests the compression and the rounding rule on
  examples only, and the lower end L printed by the scheme rests on the proofs.
- The polynomial running time is a statement of the paper; the program with the constants of the paper is
  practical only for trivial controls.
- The lower bound of the grand-coalition theorem against all independent profiles, the absence of sure-quitter
  equilibria, the persistence and rigidity statements, the periodic equilibria on an open set and the
  material-coactivity theorem are analytic results; the programs check the numbers they use at single tables.
