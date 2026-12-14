#!/usr/bin/env python3
"""Sizes of the approximation scheme with the constants of the paper (standard library only).

For n players and tolerance a the proof of the approximation theorem uses
  theta = a/1024,  K = ceil((2n+1)((n+1)/theta + 2) + 2)  dates,
  mu = a/(128 n),  zeta = a/(512 n (K+1)),  h = 1/ceil(128 (K+1)/a),
the rate alphabet {0, 1} together with the powers (1-mu)^j that are at least zeta, and value grids of
mesh h on [-1, 1] in each of the 2n coordinates. The number of transitions of the dynamic program is
at most K |alphabet|^n (1 + 2/h)^(2n).

K and 1/h are computed exactly (Fractions). The alphabet size is computed from logarithms and, for
n = 2 and a = 1 (the case quoted in the paper), confirmed with exact integer powers. The last part
prints the slope of log10(transitions) against log10(1/a) between a = 1e-3 and a = 1e-4, which is
close to 5n + 1.

Run: python3 check_scheme_sizes.py      (last line PASS)
"""
import math
from fractions import Fraction as F


def params(n, a):
    a = F(a)
    theta = a / 1024
    Kq = (2 * n + 1) * ((n + 1) / theta + 2) + 2
    K = -((-Kq.numerator) // Kq.denominator)          # exact ceiling
    mu = a / (128 * n)
    zeta = a / (512 * n * (K + 1))
    hq = 128 * (K + 1) / a
    hinv = -((-hq.numerator) // hq.denominator)
    jmax = math.floor(math.log(zeta) / math.log(1 - mu))   # largest j with (1-mu)^j >= zeta
    alph = 2 + jmax
    grid = 2 * hinv + 1
    log10_trans = math.log10(K) + n * math.log10(alph) + 2 * n * math.log10(grid)
    return K, mu, zeta, hinv, jmax, alph, grid, log10_trans


def exact_alphabet_check(mu, zeta, jmax):
    # (1-mu)^jmax >= zeta > (1-mu)^(jmax+1), with integers
    p, q = (1 - mu).numerator, (1 - mu).denominator
    zn, zd = zeta.numerator, zeta.denominator
    ok1 = p ** jmax * zd >= zn * q ** jmax
    ok2 = p ** (jmax + 1) * zd < zn * q ** (jmax + 1)
    return ok1 and ok2


def main():
    ok = True
    print("n, a: K dates, alphabet size, 1/h, grid points per coordinate, log10 of the transition bound")
    for n in (1, 2, 3, 4):
        for a in (F(1), F(1, 2), F(1, 10), F(1, 100)):
            K, mu, zeta, hinv, jmax, alph, grid, lt = params(n, a)
            print(f"n={n}, a={a}: K={K}, alphabet={alph}, 1/h={hinv}, grid={grid}, log10(transitions)={lt:.1f}")
    K, mu, zeta, hinv, jmax, alph, grid, lt = params(2, 1)
    ex = exact_alphabet_check(mu, zeta, jmax)
    print(f"n=2, a=1: exact check of the alphabet size {alph} with integer powers: {ex}")
    ok = ok and ex and (K, alph, hinv) == (15372, 4236, 1967744)
    for n in (1, 2, 3, 4):
        l1 = params(n, F(1, 1000))[-1]
        l2 = params(n, F(1, 10000))[-1]
        slope = l2 - l1
        print(f"n={n}: slope of log10(transitions) in log10(1/a) between a=1e-3 and a=1e-4: {slope:.2f} (5n+1 = {5 * n + 1})")
        ok = ok and abs(slope - (5 * n + 1)) < 0.5
    print("PASS" if ok else "FAILED")


if __name__ == "__main__":
    main()
