#!/usr/bin/env python3
"""
Independent verification of the numbers reported in this package.

Uses only exact integer arithmetic (Python big integers) and the standard 3x+1 map:
    n even -> n/2      (E = number of even steps)
    n odd  -> 3n+1     (O = number of odd steps)
until n = 1. Then:
    Delay        = E + O
    Completeness = O / E
    Gamma        = E / ln(N)            (Roosendaal's definition)
    Strength     = 5*O - 3*E
    Level        = -floor(Strength / 8)

Run:  python3 verify.py
"""
import math
from decimal import Decimal, getcontext

NUMBERS = [
    # (label, N)
    ("Gamma candidate", 1756856178202836089453731718904477343),
    ("Gamma candidate", 2193593325992628142783869873687772959),
    ("Gamma > 36.716918, not a candidate", 2082199914907064994908126481664565739),
    ("Gamma > 36.716918, not a candidate", 2342474904270448119271642291872636457),
    ("Level -9", 222199973142704001614285568906687),
    ("Level -10", 426696008908602775203523787729407),
    ("Level -11", 1502571458423609863747076823563008743),
    ("Level -12", 2193593325992628142783869873687772959),
    ("Level -13", 246669687963778107578565624867546761897407),
    ("Level -14", 5343760714673417773670290724578072192177342567),
    ("Level -15", 52864725470290937762814645213010861350298292219631),
    ("Reference: Roosendaal's highest Gamma candidate", 7219136416377236271195),
]


def collatz_counts(n):
    e = o = 0
    while n != 1:
        if n & 1:
            n = 3 * n + 1
            o += 1
        else:
            n >>= 1
            e += 1
    return e, o


def ln_exact(n, digits=40):
    getcontext().prec = digits + 10
    return Decimal(n).ln()


def T(n):
    return n // 2 if n % 2 == 0 else (3 * n + 1) // 2


def main():
    print(f"{'N':>52}  {'digits':>6} {'E':>5} {'O':>5} {'delay':>6} {'O/E':>9} "
          f"{'strength':>8} {'level':>5}  gamma")
    for label, n in NUMBERS:
        e, o = collatz_counts(n)
        g = Decimal(e) / ln_exact(n)
        s = 5 * o - 3 * e
        print(f"{n:>52}  {len(str(n)):>6} {e:>5} {o:>5} {e + o:>6} {o / e:>9.6f} "
              f"{s:>8} {-(s // 8):>5}  {g:.12f}   [{label}]")

    # The two Gamma candidates lie on the same trajectory.
    a, b = 1756856178202836089453731718904477343, 2193593325992628142783869873687772959
    x, steps = b, 0
    while x != a and steps < 100:
        x = T(x)
        steps += 1
    print()
    print(f"T^{steps}({b}) = {x}  ->  {'OK, same trajectory' if x == a else 'NOT FOUND'}")


if __name__ == "__main__":
    main()
