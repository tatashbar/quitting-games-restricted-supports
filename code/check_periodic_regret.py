#!/usr/bin/env python3
"""Exact regret of periodic calendars used in the paper (standard library only).

A periodic calendar is a list of phases; at each phase every player quits independently with the
stated probability, and the calendar moves to the next phase (cyclically) after the all-wait outcome.
Payoffs are indexed by the mask of the first quitting set; the Never payoff is a fixed vector.

Evaluation, in exact rational arithmetic (Fraction):
  * honest value from phase 0: the cash of one period, summed with survival prefixes, divided by
    one minus the survival of a whole period (or the Never payoff if nobody ever quits);
  * best reply of player i: by linearity it is a supremum over deterministic quit dates and Never.
    Quitting at phase k of period m+1 gives (1 - P^m) W + P^m v_k, where v_k is the value of quitting
    at phase k of the first period, P the opponents' survival over one period and W the value of
    waiting forever; so the best reply is max(v_0, ..., v_{T-1}, W), with W the Never payoff if the
    opponents never quit.
The regret printed is the largest gain over all players, from the phase at which the calendar starts.

Part A: the three-player table of the grand-coalition section (lambda = 1, Never payoff -C with
C = 9/2 in centred units). The singleton calendar of period three (player 0 alone at rate e, then
player 1 alone at rate e, then player 2 alone at rate 10e) has regret 1/3 + O(e); no calendar that
never lets all three quit together has regret below 1/3 (proved in the paper).

Part B: the four-player matrix of the appendix on two equilibria of period two (centred: a quitter receives 0,
a waiter i facing quitters J receives the sum of R[i][j] over j in J, Never -100). The two calendars of
period two are computed at rational approximations of their rates (nested bisection to about 100
binary digits) and their exact regret is evaluated from both starting phases.

Run: python3 check_periodic_regret.py      (last line PASS)
"""
from fractions import Fraction as F


def mass(p, mask, skip=None):
    out = F(1)
    for j, v in enumerate(p):
        if j == skip:
            continue
        out *= v if (mask >> j) & 1 else 1 - v
    return out


def regret_from_phase0(pay, never, cal):
    n = len(cal[0])
    T = len(cal)
    full = 1 << n
    surv = [mass(p, 0) for p in cal]
    total = F(1)
    for s in surv:
        total *= s
    gains = []
    for i in range(n):
        bit = 1 << i
        # honest value
        if total == 1:
            V = never[i]
        else:
            acc, pref = F(0), F(1)
            for k, p in enumerate(cal):
                acc += pref * sum(mass(p, m) * pay[m][i] for m in range(1, full))
                pref *= surv[k]
            V = acc / (1 - total)
        # best reply
        cands = []
        acc, P = F(0), F(1)
        for p in cal:
            q = sum(mass(p, m, skip=i) * pay[m | bit][i] for m in range(full) if not m & bit)
            cands.append(acc + P * q)
            acc += P * sum(mass(p, m, skip=i) * pay[m][i] for m in range(1, full) if not m & bit)
            P *= mass(p, 0, skip=i)
        cands.append(never[i] if P == 1 else acc / (1 - P))
        gains.append(max(cands) - V)
    return max(gains)


def regret_all_phases(pay, never, cal):
    return max(regret_from_phase0(pay, never, cal[k:] + cal[:k]) for k in range(len(cal)))


FAIL = []


def check(cond, label):
    if not cond:
        FAIL.append(label)
        print("FAIL:", label)


# ---------------------------------------------------------------- part A
def three_table():
    pay = {}
    for mask in range(1, 8):
        row = []
        for i in range(3):
            own = bool(mask & (1 << i))
            others = mask & ~(1 << i)
            if not others:
                w = F(0)
            elif i == 2:
                w = F(-2) if bin(others).count("1") == 1 else F(1)
            else:
                has_b = bool(others & 4)
                has_a = bool(others & 3)
                w = F(-7, 2) if has_b and has_a else F(-1, 2) if has_b else F(1)
            row.append(-w if own else w)
        pay[mask] = tuple(row)
    return pay


def part_a():
    print("== A. three-player table, grand coalition forbidden: singleton calendars of period three")
    pay = three_table()
    C = F(9, 2)
    never = (-C,) * 3
    check(all(sum(pay[m]) == -1 for m in range(1, 7)) and sum(pay[7]) == 6, "three-player totals")
    for k in range(1, 8):
        e = F(1, 10 ** k)
        cal = [(e, F(0), F(0)), (F(0), e, F(0)), (F(0), F(0), 10 * e)]
        r = regret_from_phase0(pay, never, cal)
        excess = r - F(1, 3)
        check(excess > 0, f"regret above 1/3 at e=1e-{k}")
        if k >= 3:
            check(excess < 6 * e, f"regret below 1/3 + 6e at e=1e-{k}")
        print(f"e = 1e-{k}: exact regret {float(r):.12f}, regret - 1/3 = {float(excess):.4e} = {float(excess / e):.4f} e")
    print("every calendar here has at most one positive quit probability per date; the regret tends to 1/3")


# ---------------------------------------------------------------- part B
R = ((0, 3, -1, -15), (13, 0, -14, -13), (-14, 11, 0, -5), (-5, -3, 15, 0))


def four_table():
    pay = {}
    for mask in range(1, 16):
        pay[mask] = tuple(F(0) if mask & (1 << i) else F(sum(R[i][j] for j in range(4) if mask & (1 << j)))
                          for i in range(4))
    return pay


def disjoint_rates(b, d):
    a = (11 * b - 5 * d) / (14 + 11 * b - 5 * d)
    c = (3 * b - 15 * d) / (1 + 3 * b - 15 * d)
    return a, c


def G4(b, d):
    a, c = disjoint_rates(b, d)
    return -5 * a + 15 * c - 3 * b / (1 - b)


def G2(b, d):
    a, c = disjoint_rates(b, d)
    return 13 * a - 14 * c - 13 * d / (1 - d)


def d_on_curve(b, steps):
    lo, hi = F(33, 200) * b, F(171, 1000) * b
    assert G4(b, lo) > 0 > G4(b, hi)
    for _ in range(steps):
        mid = (lo + hi) / 2
        if G4(b, mid) > 0:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def triple_d(c):
    return c * F(445, 1404) / ((1 - F(14, 13) * c) * (1 - c / 3))


def triple_h(c):
    d = triple_d(c)
    return d / c - F(28, 65) * (1 - d) * (1 - 5 * d)


def part_b():
    print("== B. four-player matrix of the appendix on two equilibria of period two: calendars of period two")
    pay = four_table()
    never = (F(-100),) * 4
    # disjoint pairs: outer bisection on b in [1/10, 4/25] for G2 = 0 on the curve G4 = 0
    lo, hi = F(1, 10), F(4, 25)
    check(G2(lo, d_on_curve(lo, 60)) > 0 > G2(hi, d_on_curve(hi, 60)), "sign change of G2 on the curve")
    for _ in range(100):
        mid = (lo + hi) / 2
        if G2(mid, d_on_curve(mid, 110)) > 0:
            lo = mid
        else:
            hi = mid
    b = (lo + hi) / 2
    d = d_on_curve(b, 120)
    a, c = disjoint_rates(b, d)
    cal = [(a, F(0), c, F(0)), (F(0), b, F(0), d)]
    check(all(0 < v < 1 for v in (a, b, c, d)), "disjoint-pair rates interior")
    reg = regret_all_phases(pay, never, cal)
    check(0 <= reg < F(1, 10 ** 25), "disjoint-pair regret tiny")
    print(f"disjoint pairs: a = {float(a):.10f}, b = {float(b):.10f}, c = {float(c):.10f}, d = {float(d):.10f}"
          f" (d/b = {float(d / b):.6f}); exact regret of the rational calendar from either phase {float(reg):.2e}")
    parked = (13 * a - 14 * c, -5 * a + 15 * c, 3 * b - 15 * d, 11 * b - 5 * d)
    check(all(v > 0 for v in parked), "disjoint-pair parked values positive")
    print("   parked values (players 2, 4 in phase 13; players 1, 3 in phase 24):",
          ", ".join(f"{float(v):.4f}" for v in parked))
    triples_dis = sum(mass(p, m) for p in cal for m in (7, 11, 13, 14, 15))
    check(triples_dis == 0, "no triple quit in the disjoint-pair calendar")
    # overlapping triples
    lo, hi = F(8, 100), F(9, 100)
    check(triple_h(lo) < 0 < triple_h(hi), "bracket of the overlapping-triple equation")
    for _ in range(110):
        mid = (lo + hi) / 2
        if triple_h(mid) < 0:
            lo = mid
        else:
            hi = mid
    c3 = (lo + hi) / 2
    d3 = triple_d(c3)
    cal3 = [(F(14, 13) * c3, c3 / 3, c3, F(0)), (d3, 5 * d3, F(0), d3)]
    check(all(0 < v < 1 for p in cal3 for v in p if v != 0), "overlapping-triple rates interior")
    reg3 = regret_all_phases(pay, never, cal3)
    check(0 <= reg3 < F(1, 10 ** 25), "overlapping-triple regret tiny")
    print(f"overlapping triples: c = {float(c3):.10f}, d = {float(d3):.10f}; exact regret of the rational calendar"
          f" from either phase {float(reg3):.2e}")
    t123 = mass(cal3[0], 7)
    t124 = mass(cal3[1], 11)
    check(t123 > 0 and t124 > 0, "triple marks have positive probability")
    print(f"   probability of the triple {{1,2,3}} at phase 1: {float(t123):.3e}; of {{1,2,4}} at phase 2: {float(t124):.3e}")


def main():
    part_a()
    part_b()
    print("PASS" if not FAIL else "FAILED: " + "; ".join(FAIL))


if __name__ == "__main__":
    main()
