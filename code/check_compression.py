#!/usr/bin/env python3
"""Exact tests of the compression lemma and of the rate rounding of the paper (standard library only).

All payoffs, probabilities, values and law distances are Fractions. Square roots of survival
probabilities are used only to choose the chunks of the compression; they are computed as 60-digit
decimals.

Part 1. For 180 random finite calendars (n = 1, 2, 3; rates 0, 1 and interior), three evaluations
        agree exactly: a forward evaluation (honest law date by date; every deterministic first quit
        date of each player and Never against the opponents' survival), a brute-force enumeration of
        all planned first-quit dates of all players, and the backward map of Section 5 with base
        (0, max(0, own singleton payoff)).
Part 2. The compression of the compression lemma, implemented as written (the n+1 subsets I and
        I minus {i}; D(t) = sum over these subsets of 1 - sqrt(S_U(t)); dates with increment above
        theta kept; the other runs cut greedily into chunks of increase at least theta; each chunk
        replaced by at most n singleton slots with the chunk's quit probabilities). On 72 calendars
        (n = 2, 3; theta = 1/16, 1/32, 1/64; small rates, occasional large rates, singleton-only
        calendars, a sure quit inside the calendar, payoffs rewarding coincidence with opponents) it
        checks the number of dates (at most K), that new dates have at most one positive rate, and the
        bounds 32 theta (law, total variation), 64 theta (honest payoffs) and 72 theta (best replies),
        and prints the largest ratios to theta.
Part 3. The rate rounding of the proof of the approximation theorem: every positive rate is rounded
        down to the largest alphabet point not above it (up to the smallest positive point if it lies
        below it). On 20000 rates, |p - p^| <= mu p + 3 zeta holds for this rule; rounding up instead
        violates it (the count is printed). On 80 calendars the honest and best-reply values move by at
        most 2(n mu + 3 n K zeta) <= 4 n mu + 6 n (K+1) zeta.

Run: python3 check_compression.py      (last line PASS; about 10 to 20 seconds)
"""
import random
from decimal import Decimal, getcontext
from fractions import Fraction as Q
from itertools import product

getcontext().prec = 60
FAIL = []


def check(cond, label):
    if not cond:
        FAIL.append(label)
        print("FAIL:", label)


def mass(p, mask, skip=None):
    m = Q(1)
    for i, v in enumerate(p):
        if i == skip:
            continue
        m *= v if (mask >> i) & 1 else 1 - v
    return m


def honest(pay, cal, n):
    law = [Q(0)] * (1 << n)
    surv = Q(1)
    for p in cal:
        for m in range(1, 1 << n):
            law[m] += surv * mass(p, m)
        surv *= mass(p, 0)
    law[0] = surv
    V = tuple(sum(law[m] * pay[m][i] for m in range(1 << n)) for i in range(n))
    return V, law


def best_reply(pay, cal, n, i):
    T = len(cal)
    bit = 1 << i
    others = [m for m in range(1 << n) if not m & bit]
    acc, S, best = Q(0), Q(1), None
    for t in range(T + 1):
        p = cal[t] if t < T else (Q(0),) * n
        q = sum(mass(p, K, skip=i) * pay[K | bit][i] for K in others)
        cand = acc + S * q
        best = cand if best is None or cand > best else best
        if t < T:
            acc += S * sum(mass(p, K, skip=i) * pay[K][i] for K in others if K)
            S *= mass(p, 0, skip=i)
    return max(best, acc)


def values(pay, cal, n):
    V, law = honest(pay, cal, n)
    return V, tuple(best_reply(pay, cal, n, i) for i in range(n)), law


def brute(pay, cal, n):
    T = len(cal)
    dates = list(range(T)) + [None]

    def date_law(i):
        out, s = {}, Q(1)
        for t in range(T):
            out[t] = s * cal[t][i]
            s *= 1 - cal[t][i]
        out[None] = s
        return out

    laws = [date_law(i) for i in range(n)]

    def outcome(ds):
        fin = [d for d in ds if d is not None]
        if not fin:
            return 0
        f = min(fin)
        return sum(1 << j for j, d in enumerate(ds) if d == f)

    V = [Q(0)] * n
    for ds in product(dates, repeat=n):
        pr = Q(1)
        for j, d in enumerate(ds):
            pr *= laws[j][d]
        if pr:
            m = outcome(ds)
            for i in range(n):
                V[i] += pr * pay[m][i]
    B = []
    for i in range(n):
        vals = []
        for di in list(range(T + 1)) + [None]:
            tot = Q(0)
            for ds in product(dates, repeat=n - 1):
                pr, full, k = Q(1), [], 0
                for j in range(n):
                    if j == i:
                        full.append(di)
                    else:
                        full.append(ds[k])
                        pr *= laws[j][ds[k]]
                        k += 1
                if pr:
                    tot += pr * pay[outcome(full)][i]
            vals.append(tot)
        B.append(max(vals))
    return tuple(V), tuple(B)


def backward(pay, cal, n):
    V = [Q(0)] * n
    B = [max(Q(0), pay[1 << i][i]) for i in range(n)]
    for p in reversed(cal):
        s = mass(p, 0)
        nV, nB = [], []
        for i in range(n):
            bit = 1 << i
            pq = p[:i] + (Q(1),) + p[i + 1:]
            pw = p[:i] + (Q(0),) + p[i + 1:]
            g = sum(mass(p, m) * pay[m][i] for m in range(1, 1 << n))
            q = sum(mass(pq, m) * pay[m][i] for m in range(1, 1 << n) if m & bit)
            gw = sum(mass(pw, m) * pay[m][i] for m in range(1, 1 << n) if not m & bit)
            nV.append(g + s * V[i])
            nB.append(max(q, gw + mass(pw, 0) * B[i]))
        V, B = nV, nB
    return tuple(V), tuple(B)


def dsqrt(x):
    return Decimal(x.numerator).sqrt() / Decimal(x.denominator).sqrt() if x > 0 else Decimal(0)


def compress(cal, n, theta):
    T = len(cal)
    full = (1 << n) - 1
    subsets = [full] + [full & ~(1 << i) for i in range(n)]
    roots = []
    for U in subsets:
        s, ser = Q(1), [Decimal(1)]
        for p in cal:
            for j in range(n):
                if (U >> j) & 1:
                    s *= 1 - p[j]
            ser.append(dsqrt(s))
        roots.append(ser)
    inc = [sum(r[t] - r[t + 1] for r in roots) for t in range(T)]
    th = Decimal(theta.numerator) / Decimal(theta.denominator)
    new, chunks, cur = [], [], []
    state = {"acc": Decimal(0), "kept": 0}

    def flush():
        if cur:
            chunks.append(list(cur))
            A = []
            for i in range(n):
                s = Q(1)
                for t in cur:
                    s *= 1 - cal[t][i]
                A.append(1 - s)
            slots = [tuple(A[i] if j == i else Q(0) for j in range(n)) for i in range(n) if A[i] > 0]
            new.extend(slots if slots else [(Q(0),) * n])
        cur.clear()
        state["acc"] = Decimal(0)

    for t in range(T):
        if inc[t] > th:
            flush()
            new.append(cal[t])
            state["kept"] += 1
        else:
            cur.append(t)
            state["acc"] += inc[t]
            if state["acc"] >= th:
                flush()
    flush()
    maxdec = max((r[ch[0]] - r[ch[-1] + 1] for ch in chunks for r in roots), default=Decimal(0))
    return new, state["kept"], len(chunks), maxdec


def rand_pay(rng, n, coincide=False):
    pay = {0: (Q(0),) * n}
    for m in range(1, 1 << n):
        if coincide:
            pay[m] = tuple(Q(1) if (m >> i) & 1 and bin(m).count("1") > 1 else Q(-1) for i in range(n))
        else:
            pay[m] = tuple(Q(rng.randint(-8, 8), 8) for _ in range(n))
    return pay


def part1(rng):
    cnt = 0
    for n in (1, 2, 3):
        for _ in range(60):
            T = rng.randint(0, 4)
            choices = [Q(0), Q(1), Q(1, 2), Q(1, 3), Q(3, 4)]
            cal = [tuple(rng.choice(choices) for _ in range(n)) for _ in range(T)]
            pay = rand_pay(rng, n)
            V, B, _ = values(pay, cal, n)
            check((V, B) == brute(pay, cal, n) == backward(pay, cal, n), f"evaluations agree {n} {cal}")
            cnt += 1
    print(f"[1] forward evaluation = enumeration of planned dates = backward map: {cnt} calendars, exact")


def part2(rng):
    worst = {"tv": 0.0, "hon": 0.0, "br": 0.0}
    cnt = 0
    for n in (2, 3):
        for theta in (Q(1, 16), Q(1, 32), Q(1, 64)):
            for rep in range(12):
                T = rng.randint(30, 90)
                mode = rep % 4
                cal = []
                for t in range(T):
                    if mode == 0:
                        p = tuple(Q(rng.randint(0, 6), 200) for _ in range(n))
                    elif mode == 1:
                        p = tuple(Q(rng.randint(0, 6), 200) if rng.random() < 0.95 else Q(rng.randint(1, 4), 5)
                                  for _ in range(n))
                    elif mode == 2:
                        i = rng.randrange(n)
                        p = tuple(Q(rng.randint(0, 9), 200) if j == i else Q(0) for j in range(n))
                    else:
                        p = tuple(Q(rng.randint(0, 6), 200) for _ in range(n))
                        if t == T // 3:
                            p = (Q(1),) + p[1:]
                    cal.append(p)
                pay = rand_pay(rng, n, coincide=(rep % 3 == 2))
                new, kept, nch, maxdec = compress(cal, n, theta)
                Kq = (2 * n + 1) * ((n + 1) / theta + 2) + 2
                K = -((-Kq.numerator) // Kq.denominator)
                check(len(new) <= K, "number of dates")
                check(kept <= (n + 1) / theta and nch <= 2 * (n + 1) / theta + 2, "counts of kept dates and chunks")
                check(maxdec <= 2 * Decimal(theta.numerator) / theta.denominator, "chunk increase")
                for p in new:
                    if p not in cal:
                        check(sum(x > 0 for x in p) <= 1, "new dates are singleton or all-wait")
                V, B, law = values(pay, cal, n)
                V2, B2, law2 = values(pay, new, n)
                tv = sum(abs(a - b) for a, b in zip(law, law2)) / 2
                dh = max(abs(a - b) for a, b in zip(V, V2))
                db = max(abs(a - b) for a, b in zip(B, B2))
                check(tv <= 32 * theta and dh <= 64 * theta and db <= 72 * theta, "compression bounds")
                worst["tv"] = max(worst["tv"], float(tv / theta))
                worst["hon"] = max(worst["hon"], float(dh / theta))
                worst["br"] = max(worst["br"], float(db / theta))
                cnt += 1
    print(f"[2] compression: {cnt} calendars, all bounds hold; largest ratios to theta: law {worst['tv']:.4f}"
          f" (bound 32), honest payoffs {worst['hon']:.4f} (bound 64), best replies {worst['br']:.4f} (bound 72)")


def alphabet(mu, zeta):
    pts, q = [Q(1)], 1 - mu
    while q >= zeta:
        pts.append(q)
        q *= 1 - mu
    return pts


def round_rate(p, pts, rule):
    if p == 0 or p == 1:
        return p
    if p <= pts[-1]:
        return pts[-1]
    for hi, lo in zip(pts, pts[1:]):
        if lo <= p <= hi:
            return lo if rule == "down" else hi
    raise AssertionError


def part3(rng):
    mu, zeta = Q(1, 10), Q(1, 1000)
    pts = alphabet(mu, zeta)
    viol = {"down": 0, "up": 0}
    for k in range(1, 20001):
        p = Q(k, 20001)
        for rule in viol:
            r = round_rate(p, pts, rule)
            if abs(p - r) > mu * p + 3 * zeta:
                viol[rule] += 1
            if rule == "down":
                check((r > 0) and (r < 1), "rounding keeps positive rates below one")
    check(viol["down"] == 0, "rounding down obeys mu p + 3 zeta")
    print(f"[3a] 20000 rates (mu = 1/10, zeta = 1/1000): violations of |p - p^| <= mu p + 3 zeta:"
          f" rounding down {viol['down']}, rounding up {viol['up']}")
    mu, zeta = Q(1, 16), Q(1, 400)
    pts = alphabet(mu, zeta)
    worst, cnt = 0.0, 0
    for n in (2, 3):
        for _ in range(40):
            K = rng.randint(3, 14)
            cal = []
            for t in range(K):
                p = []
                for j in range(n):
                    u = rng.random()
                    if u < 0.3:
                        p.append(Q(0))
                    elif u < 0.5:
                        p.append(Q(rng.randint(1, 5), 4000))
                    elif u < 0.8:
                        p.append(Q(rng.randint(1, 999), 1000))
                    else:
                        p.append(1 - Q(rng.randint(1, 30), 1000))
                cal.append(tuple(p))
            pay = rand_pay(rng, n)
            rc = [tuple(round_rate(x, pts, "down") for x in p) for p in cal]
            for p, r in zip(cal, rc):
                check(all((x > 0) == (y > 0) and (x == 1) == (y == 1) for x, y in zip(p, r)), "supports kept")
            V, B, law = values(pay, cal, n)
            V2, B2, law2 = values(pay, rc, n)
            tight = 2 * (n * mu + 3 * n * K * zeta)
            dv = max(abs(a - b) for a, b in zip(V, V2))
            db = max(abs(a - b) for a, b in zip(B, B2))
            tv = sum(abs(a - b) for a, b in zip(law, law2)) / 2
            check(dv <= tight and db <= tight and tv <= n * mu + 3 * n * K * zeta, "rounding bounds")
            check(tight <= 4 * n * mu + 6 * n * (K + 1) * zeta, "bound comparison")
            worst = max(worst, float(max(dv, db) / tight))
            cnt += 1
    print(f"[3b] {cnt} calendars rounded down: values move by at most 2(n mu + 3nK zeta); largest ratio {worst:.3f}")


def main():
    rng = random.Random(20261214)
    part1(rng)
    part2(rng)
    part3(rng)
    print("PASS" if not FAIL else "FAILED: " + "; ".join(FAIL[:5]))


if __name__ == "__main__":
    main()
