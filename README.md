# Rational circle audit

Count the **distinct repeated complex roots** of a rational polynomial at zero,
on the unit circle, and everywhere else. Inside and outside the circle are
combined in the third count; zero is never counted there. No numerical
tolerances or numerical root finding. Python 3.10+, standard library only.

Copy `circle_audit.py` into a project. Supply coefficients in increasing
degree order, using integers or `fractions.Fraction`. Floats are deliberately
rejected. The zero polynomial has no finite answer and raises `ValueError`.

    >>> from circle_audit import repeated_roots
    >>> repeated_roots([1, 0, 2, 0, 1])  # (1 + x²)²
    Counts(zero=0, unit_circle=2, nonzero_off_circle=0)
    >>> repeated_roots([0, 0, 4, 4, 1])  # x² (x + 2)²
    Counts(zero=1, unit_circle=0, nonzero_off_circle=1)
    >>> repeated_roots([1, 2, 3]).total
    0

## Why it works

1. Compute G = gcd(P,P′) over the rationals. R = G / gcd(G,G′)
   has exactly the repeated roots of P, each once. Record and remove 0, 1
   and −1 if present.
2. Compute B = gcd(R(x), x^deg(R) R(1/x)). A non-real unit root must
   survive because its reciprocal is its complex conjugate. The converse
   is false: real reciprocal pairs can be off the circle.
3. B has simple roots in disjoint reciprocal pairs, none equal to ±1.
   Each pair contributes a monic palindromic quadratic. Write B(x) =
   x^m T(x+1/x) for deg(B) = 2m. Compute T by the recurrence
   D₀ = 2, D₁ = s, Dⱼ₊₁ = s Dⱼ − Dⱼ₋₁, representing xʲ + x⁻ʲ.
4. Each real root s of T strictly between −2 and 2 produces two unit
   roots of x² − sx + 1. All other pairs are off the circle. Count these
   real roots by the difference of Sturm sign variations at −2 and 2,
   skipping zero entries in the sign sequence.

This implementation targets moderate degrees and modest coefficient heights.
Rational Euclidean division can cause substantial intermediate growth.
It counts roots but does not isolate or approximate them.

## Tests

    python -B -m unittest -q
    python -B -m doctest README.md

Tests include all 256 subsets of eight factors with disjoint root sets,
non-integral traces, and both sides of the cutoff at distance 10⁻⁸⁰.

MIT license. See LICENSE.
