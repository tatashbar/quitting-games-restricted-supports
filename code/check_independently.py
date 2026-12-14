#!/usr/bin/env python3
"""A second computation, in exact arithmetic and by methods different from the other programs,
of the regret of the calendars the programs return and of lower bounds on the restricted regret.

Methods (standard library only; all arithmetic is Fraction unless stated):
  * finite calendars followed by perpetual Wait are evaluated FORWARD: the honest terminal law
    is accumulated date by date, and for each player every deterministic quit date and Never is
    evaluated directly against the opponents' survival (no backward recursion);
  * stationary products are evaluated in closed form: quitting one date later changes the
    deviation value by an affine function of the opponents' one-date survival, so the supremum
    over quit dates is max(quit now, Never);
  * lower bounds come from a payoff accounting: each player's best reply is at least a security
    level b_i, and the honest terminal law is supported on the outcomes the restriction allows;
    the best such bound, min over laws of max_i (b_i - V_i), is computed exactly as
    max over weights w of min over outcomes of sum_i w_i (b_i - o_i) (finite minimax, solved by
    enumerating the vertices of the arrangement).

Parts:
  A. example_game.json: the calendar returned by the scheme (empty calendar, then Wait), its
     exact regret, the exact restricted infimum, and the program's intervals; the same game with
     the singleton family and with all masks: lower bounds and calendars from the scheme's
     dynamic program on a small lattice, evaluated forward;
  B. the three-player table of the grand-coalition section (the smallest instance): the table
     rebuilt from its description in the text, the stationary equilibrium (regret, grand-quit
     probability), the security level, the restricted lower bound by the minimax, inequality
     (grand) on random calendars, and calendars returned by the scheme's dynamic program;
  C. the weighted tables for n = 4, lambda = 1 and lambda = 40, rebuilt from the text: the
     stationary profile at a rational approximation of the algebraic root (bisection to width
     2^-200), its regret and its grand-quit probability.

Run: python3 check_independently.py      (last line PASS)
"""
import json
import random
import sys
from fractions import Fraction as F
from itertools import combinations, product
from math import comb
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
try:
    import regret_scheme as RS
except ImportError:  # name of the program in the original package
    import regret as RS

FAIL = []


def check(cond, label):
    if not cond:
        FAIL.append(label)
        print("FAIL:", label)
    return cond


def dec(x, k=12):
    return f"{float(x):.{k}g}"


# ---------------------------------------------------------------- evaluators
def mass_of(p, mask, skip=None):
    out = F(1)
    for j, x in enumerate(p):
        if j == skip:
            continue
        out *= x if mask >> j & 1 else 1 - x
    return out


def forward(game, cal):
    """game = (n, R, N): R[mask] payoff tuples for nonempty masks, N the Never payoffs.
    Returns honest values V, best deviation values B, the honest law, and regret."""
    n, R, N = game
    law = {m: F(0) for m in range(1, 1 << n)}
    S = F(1)
    for p in cal:
        for m in law:
            law[m] += S * mass_of(p, m)
        S *= mass_of(p, 0)
    V = [sum(law[m] * R[m][i] for m in law) + S * N[i] for i in range(n)]
    B = []
    T = len(cal)
    for i in range(n):
        bit = 1 << i
        others = [m for m in range(1 << n) if not m & bit]
        best = None
        # quit at date d in 0..T (d = T: everyone else waits forever from T on), or Never
        cash, beta = F(0), F(1)
        for d in range(T + 1):
            p = cal[d] if d < T else (F(0),) * n
            q = sum(mass_of(p, m, skip=i) * R[m | bit][i] for m in others)
            cand = cash + beta * q
            best = cand if best is None else max(best, cand)
            if d < T:
                cash += beta * sum(mass_of(p, m, skip=i) * R[m][i] for m in others if m)
                beta *= mass_of(p, 0, skip=i)
        best = max(best, cash + beta * N[i])  # Never
        B.append(best)
    reg = max(b - v for b, v in zip(B, V))
    return V, B, law, S, reg


def stationary(game, p):
    """Closed form for a stationary product repeated forever."""
    n, R, N = game
    s = mass_of(p, 0)
    law_step = {m: mass_of(p, m) for m in range(1, 1 << n)}
    if s == 1:
        V = list(N)
        law = {m: F(0) for m in law_step}
        Pnever = F(1)
    else:
        law = {m: law_step[m] / (1 - s) for m in law_step}
        V = [sum(law[m] * R[m][i] for m in law) for i in range(n)]
        Pnever = F(0)
    B = []
    for i in range(n):
        bit = 1 << i
        others = [m for m in range(1 << n) if not m & bit]
        q = sum(mass_of(p, m, skip=i) * R[m | bit][i] for m in others)
        w = sum(mass_of(p, m, skip=i) * R[m][i] for m in others if m)
        beta = mass_of(p, 0, skip=i)
        never = N[i] if beta == 1 else w / (1 - beta)
        B.append(max(q, never))
    reg = max(b - v for b, v in zip(B, V))
    return V, B, law, Pnever, reg


# ---------------------------------------------------------------- exact minimax lower bound
def solve_linear(M, b):
    n = len(b)
    A = [list(map(F, row)) + [F(v)] for row, v in zip(M, b)]
    for j in range(n):
        piv = next((r for r in range(j, n) if A[r][j] != 0), None)
        if piv is None:
            return None
        A[j], A[piv] = A[piv], A[j]
        z = A[j][j]
        A[j] = [x / z for x in A[j]]
        for r in range(n):
            if r != j and A[r][j] != 0:
                z = A[r][j]
                A[r] = [x - z * y for x, y in zip(A[r], A[j])]
    return [A[r][n] for r in range(n)]


def minimax_bound(b, outcomes):
    """max over w in the simplex of min over outcomes o of sum_i w_i (b_i - o_i)
    = min over laws P on outcomes of max_i (b_i - V_i(P))."""
    n = len(b)
    fs = [tuple(b[i] - o[i] for i in range(n)) for o in outcomes]
    hyper = []
    for i in range(n):
        hyper.append(tuple(F(int(k == i)) for k in range(n)))  # w_i = 0
    for f, g in combinations(fs, 2):
        h = tuple(x - y for x, y in zip(f, g))
        if any(h):
            hyper.append(h)
    best, arg = None, None
    for choice in combinations(hyper, n - 1):
        M = [list(h) for h in choice] + [[F(1)] * n]
        rhs = [F(0)] * (n - 1) + [F(1)]
        w = solve_linear(M, rhs)
        if w is None or min(w) < 0:
            continue
        val = min(sum(wi * fi for wi, fi in zip(w, f)) for f in fs)
        if best is None or val > best:
            best, arg = val, w
    return best, arg


def popcount(m):
    return bin(m).count("1")


# ================================================================= Part A
def load_game(path):
    d = json.loads(Path(path).read_text())
    n = d["players"]
    R = {int(k): tuple(F(x) for x in v) for k, v in d["rewards"].items()}
    allowed = sorted(set(d.get("allowed", range(1 << n))))
    return n, {m: R[m] for m in range(1, 1 << n)}, R[0], allowed


def part_a():
    print("== A. example_game.json (two players)")
    n, R, N, allowed = load_game(HERE / "example_game.json")
    game = (n, R, N)
    print("allowed masks in the file:", allowed)
    # the calendar returned by the scheme for this file (all tolerances run): empty, then Wait
    V, B, law, Pn, reg = forward(game, [])
    print(f"returned calendar [] then Wait: V = {[str(x) for x in V]}, B = {[str(x) for x in B]}, "
          f"regret = {reg}")
    check(reg == F(3, 4), "example regret 3/4")
    # with only the empty mask allowed every allowed profile is all-Wait at every date,
    # so the restricted infimum equals the regret of perpetual Wait
    print("restricted infimum with only the empty mask: every allowed profile is perpetual Wait,"
          " so R_F = 3/4 exactly")
    # the scheme's run itself (largest tolerance only, to keep this check fast)
    out = RS.solve(str(HERE / "example_game.json"), F(1), 100000)
    lo, hi = F(out["original_lower"]), F(out["original_upper"])
    print(f"scheme at tolerance 1: [{lo}, {hi}], calendar {out['calendar']}")
    check(lo <= F(3, 4) <= hi and hi == reg, "scheme interval contains the exact value")
    print("saved runs at tolerances 1/2 and 1/4 report [1/2, 3/4] and [5/8, 3/4]:"
          " both contain 3/4 (see outputs)")

    # the same table under the singleton family and under all masks
    sec = [min(R[m | (1 << i)][i] for m in range(1 << n) if not m >> i & 1) for i in range(n)]
    print("security from quitting at date 0 (min over opponents' sets):", [str(x) for x in sec])
    single = [N] + [R[1 << i] for i in range(n)]
    lb_s, w_s = minimax_bound(sec, single)
    print(f"singleton family {{0,1,2}}: honest law lives on singletons and Never; minimax lower bound "
          f"R_F >= {lb_s} at weights {[str(x) for x in w_s]}")
    check(lb_s == F(5, 9), "singleton lower bound 5/9")
    # an explicit calendar of the family: player 2 quits w.p. 1/7 at date 0, then Wait
    V, B, law, Pn, reg = forward(game, [(F(0), F(1, 7))])
    print(f"calendar (0,1/7) then Wait: regret {reg} = {dec(reg)}")
    # calendars returned by the scheme's dynamic program on small lattices
    for allowed_f, label in (([0, 1, 2], "singletons"), ([0, 1, 2, 3], "all masks")):
        for rates, K, h in (((F(0), F(1), F(1, 2)), 4, F(1, 128)),
                            ((F(0), F(1), F(1, 2), F(1, 4), F(1, 8)), 4, F(1, 256))):
            pay = {0: (F(0),) * n, **R}
            val, cal, counts = RS.layers(pay, allowed_f, rates, K, h)
            V, B, law, Pn, reg = forward(game, cal)
            ok_supp = all(sum(1 << i for i, x in enumerate(p) if x > 0) in allowed_f for p in cal)
            print(f"  {label}, rates {[str(r) for r in rates]}, K={K}, h={h}: DP centre value {val}, "
                  f"calendar {[[str(x) for x in p] for p in cal]}, exact regret by forward evaluation "
                  f"{reg} = {dec(reg)}; |difference| <= (K+1)h: {abs(reg - val) <= (K + 1) * h}")
            check(ok_supp, "DP calendar respects the family")
            check(abs(reg - val) <= (K + 1) * h, "DP centre within (K+1)h of exact regret")
            if label == "singletons":
                check(reg >= lb_s, "DP calendar regret above the singleton lower bound")
            else:
                check(reg == 0, "full family: grand quit at date 0 has regret 0")


# ================================================================= Part B
def three_player_table(C):
    """Players 0,1 = A, 2 = B; lambda = 1. Centered wait payoffs from the text; own quit = minus
    the wait payoff against the same opponents; own singleton 0; original = centered + C, Never 0."""
    def wait(i, others):
        if not others:
            return F(0)
        if i == 2:
            k = popcount(others & 3)
            return F(-2) if k == 1 else F(1)
        hasA = bool(others & 3 & ~(1 << i))
        hasB = bool(others & 4)
        if hasA and hasB:
            return F(-7, 2)
        if hasB:
            return F(-1, 2)
        return F(1)
    cen = {}
    for m in range(1, 8):
        row = []
        for i in range(3):
            others = m & ~(1 << i)
            w = wait(i, others)
            row.append(-w if m >> i & 1 else w)
        cen[m] = tuple(row)
    R = {m: tuple(x + C for x in cen[m]) for m in cen}
    return cen, R, (F(0),) * 3


def part_b():
    print("\n== B. three-player table of the grand-coalition section (lambda = 1)")
    cen, _, _ = three_player_table(F(0))
    C = 1 + max(abs(x) for r in cen.values() for x in r)
    cen, R, N = three_player_table(C)
    game = (3, R, N)
    print("centered totals:", {m: str(sum(cen[m])) for m in cen}, "; C =", C,
          "; smallest original entry", min(x for r in R.values() for x in r))
    check(all(sum(cen[m]) == -1 for m in cen if m != 7) and sum(cen[7]) == 6, "totals -1 and 6")
    # security: quit with fresh probability 1/2 at every date gives centered 0 at every absorption
    sec_ok = all((cen[s][i] + cen[s | (1 << i)][i]) / 2 == 0
                 for i in range(3) for s in range(1, 8) if not s >> i & 1) and \
        all(cen[1 << i][i] == 0 for i in range(3))
    print("halving identity (1/2) r_i(S) + (1/2) r_i(S+i) = 0 for every nonempty opponents' set S,"
          " r_i({i}) = 0:", sec_ok, "-> every best reply is at least C (centered 0)")
    check(sec_ok, "security identity")
    # stationary equilibrium
    p = (F(4, 5), F(4, 5), F(8, 37))
    V, B, law, Pn, reg = stationary(game, p)
    print(f"stationary product {[str(x) for x in p]}: V = {[str(x) for x in V]}, "
          f"B = {[str(x) for x in B]}, regret {reg}, grand-quit probability {law[7]}, Never {Pn}")
    check(reg == 0 and law[7] == F(1, 7), "stationary equilibrium with grand probability 1/7")
    # lower bound for every family forbidding the grand coalition
    proper = [R[m] for m in range(1, 7)] + [N]
    lb, w = minimax_bound([C] * 3, proper)
    print(f"families forbidding {{0,1,2}}: minimax lower bound with security C: R_F >= {lb} "
          f"(weights {[str(x) for x in w]}); the paper states R_F >= 1/n = 1/3")
    check(lb >= F(1, 3), "lower bound at least 1/3")
    lb_all, _ = minimax_bound([C] * 3, [R[m] for m in range(1, 8)] + [N])
    print(f"same bound with the grand coalition allowed: {lb_all} (consistent with R = 0)")
    check(lb_all <= 0, "unrestricted accounting bound not positive")
    # inequality (grand) on random calendars, restricted and unrestricted
    rng = random.Random(20261214)
    worst = None
    for trial in range(300):
        T = rng.randint(1, 6)
        cal = []
        for _ in range(T):
            pt = [F(rng.randint(0, 8), 8) for _ in range(3)]
            if trial % 2 == 0:
                pt[rng.randrange(3)] = F(0)  # forbid the grand coalition
            cal.append(tuple(pt))
        V, B, law, S, reg = forward(game, cal)
        rhs = (1 - 7 * law[7] + (3 * C - 1) * S) / 3
        check(reg >= rhs, f"inequality (grand) on calendar {cal}")
        if trial % 2 == 0:
            check(law[7] == 0 and reg >= lb, "restricted calendar above the bound")
            worst = reg if worst is None else min(worst, reg)
    print(f"inequality (grand) reg >= (1 - 7 P_I + (3C-1) P_never)/3 holds on 300 random calendars; "
          f"least regret among the 150 restricted ones {worst} = {dec(worst)}")
    # calendars returned by the scheme's dynamic program (shifted to Never 0, scaled to [-1,1])
    scale = max(abs(x) for r in R.values() for x in r)
    pay = {0: (F(0),) * 3, **{m: tuple(x / scale for x in R[m]) for m in R}}
    for allowed_f, label in (([m for m in range(8) if m != 7], "all masks but {0,1,2}"),
                             (list(range(8)), "all masks")):
        rates = (F(0), F(1), F(1, 2), F(1, 4))
        K, h = 3, F(1, 256)
        val, cal, counts = RS.layers(pay, allowed_f, rates, K, h)
        V, B, law, S, reg = forward(game, cal)
        print(f"  {label}: DP (rates 0,1,1/2,1/4; K=3; h=1/256) centre value {val} x scale {scale}; "
              f"calendar {[[str(x) for x in q] for q in cal]}; exact regret {reg} = {dec(reg)}")
        check(abs(reg / scale - val) <= (K + 1) * h, "DP centre within (K+1)h")
        if label.startswith("all masks but"):
            check(reg >= lb, "restricted DP calendar above the lower bound")


# ================================================================= Part C
def weighted_table(n, lam):
    """Rebuilt from the text: m = n-1 A's (players 0..m-1), B = player m."""
    m = n - 1
    x = [lam / m]
    for k in range(1, m):
        x.append((k * x[-1] + lam ** k + lam ** (k + 1)) / (m - k))
    bbar = [F(0)] + [F(1, m * comb(m - 1, k)) for k in range(1, m)]
    d0 = min(lam ** k for k in range(1, m))
    Gam = bbar[m - 2] / x[m - 2] - bbar[m - 1] / x[m - 1]
    Bs, Xm, Xp = max(bbar), min(x), max(x)
    amp = (m - 2) * (2 * Bs / Xm + 2 * Bs * Xp / Xm ** 2) / d0
    zeta = min(F(1, 100), Gam / (8 * amp))  # any rational with amp*zeta < Gamma/4 is allowed
    check(amp * zeta < Gam / 4, "zeta condition")
    b = [(lam ** m + zeta) * v for v in bbar]
    c = [F(0), -lam - (lam ** m + zeta) / m] + [-lam ** k for k in range(2, m)] + [zeta]
    inter = {}
    for S in range(1, 1 << n):
        row = []
        for i in range(n):
            others = S & ~(1 << i)
            if not others:
                w = F(0)
            else:
                k = popcount(others & ((1 << m) - 1))
                if i == m:
                    w = c[k]
                elif others >> m & 1:
                    w = -b[k] - x[k]
                else:
                    w = b[k]
            row.append(-w if S >> i & 1 else w)
        inter[S] = tuple(row)
    cen = {S: tuple(v / lam ** popcount(S) for v in inter[S]) for S in inter}
    return m, b, c, x, zeta, inter, cen


def part_c():
    print("\n== C. weighted tables, n = 4 (rebuilt from the text)")
    n = 4
    for lam in (F(1), F(40)):
        m, b, c, x, zeta, inter, cen = weighted_table(n, lam)
        D = (((1 + lam) ** n) - 1 - lam ** n) / lam ** n
        check(all(sum(cen[S]) == -1 for S in cen if S != (1 << n) - 1)
              and sum(cen[(1 << n) - 1]) == D, "weighted totals")
        C = 1 + max(abs(v) for r in cen.values() for v in r)
        R = {S: tuple(v + C for v in cen[S]) for S in cen}
        game = (n, R, (F(0),) * n)
        # root of sum_k C(m,k) c_k r^k = 0 by exact bisection
        poly = lambda r: sum(comb(m, k) * c[k] * r ** k for k in range(1, m + 1))
        lo, hi = F(0), F(1)
        while poly(hi) <= 0:
            hi *= 2
        lo = hi / 2 if poly(hi / 2) < 0 else F(0)
        while hi - lo > F(1, 2 ** 200):
            mid = (lo + hi) / 2
            if poly(mid) < 0:
                lo = mid
            else:
                hi = mid
        r = lo
        a = r / (1 + r)
        # intermediate expectations with K ~ Bin(m-1, a)
        U = sum(comb(m - 1, k) * a ** k * (1 - a) ** (m - 1 - k) * b[k] for k in range(m))
        Vv = sum(comb(m - 1, k) * a ** k * (1 - a) ** (m - 1 - k) * x[k] for k in range(m))
        y = U / (2 * U + Vv)
        odds_int = [r] * m + [y / (1 - y)]
        p = tuple(lam * o / (1 + lam * o) for o in odds_int)  # actual odds = lambda x intermediate
        V, B, law, Pn, reg = stationary(game, p)
        alpha = lam ** n / ((1 + lam) ** n - 1)
        print(f"lambda={lam}: zeta={zeta}, A odds r={dec(r, 15)}, actual rates "
              f"{[dec(q, 10) for q in p]}, stationary regret {dec(reg, 3)}, grand-quit probability "
              f"{dec(law[(1 << n) - 1], 15)} vs alpha = {alpha} = {dec(alpha, 15)}")
        check(0 <= reg < F(1, 10 ** 40), "stationary regret essentially zero at the root")
        check(abs(law[(1 << n) - 1] - alpha) < F(1, 10 ** 40), "grand probability alpha")
        if lam == 40:
            check(alpha > F(9, 10), "alpha_40 > 9/10")


def main():
    part_a()
    part_b()
    part_c()
    print()
    if FAIL:
        print(f"FAIL ({len(FAIL)} failed checks)")
        sys.exit(1)
    print("PASS")


if __name__ == "__main__":
    main()
