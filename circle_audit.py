"""Count distinct repeated roots by location, using only rational arithmetic.

Coefficients are in increasing degree order. See README.md for the derivation.
"""
from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction as Q
from typing import Iterable

Poly = tuple[Q, ...]


@dataclass(frozen=True)
class Counts:
    """Each location counts distinct roots, ignoring multiplicity above two."""

    zero: int
    unit_circle: int
    nonzero_off_circle: int

    @property
    def total(self) -> int:
        return self.zero + self.unit_circle + self.nonzero_off_circle


def _trim(values: Iterable[Q]) -> Poly:
    p = list(values)
    while p and not p[-1]:
        p.pop()
    return tuple(p)


def _diff(p: Poly) -> Poly:
    return tuple(i * v for i, v in enumerate(p) if i)


def _divmod(p: Poly, q: Poly) -> tuple[Poly, Poly]:
    if not q:
        raise ZeroDivisionError("zero polynomial divisor")
    r = list(p)
    out = [Q(0)] * max(len(p) - len(q) + 1, 0)
    for i in reversed(range(len(out))):
        c = r[i + len(q) - 1] / q[-1]
        out[i] = c
        for j, b in enumerate(q):
            r[i + j] -= c * b
    return _trim(out), _trim(r)


def _exact(p: Poly, q: Poly) -> Poly:
    quotient, remainder = _divmod(p, q)
    if remainder:
        raise ArithmeticError("inexact polynomial division")
    return quotient


def _gcd(p: Poly, q: Poly) -> Poly:
    while q:
        p, q = q, _divmod(p, q)[1]
    return tuple(a / p[-1] for a in p)


def _at(p: Poly, x: int) -> Q:
    value = Q(0)
    for c in reversed(p):
        value = value * x + c
    return value


def _trace_poly(p: Poly) -> Poly:
    """For palindromic p of degree 2m return t with p(x)=x^m t(x+1/x)."""
    if len(p) % 2 != 1 or p != p[::-1]:
        raise ArithmeticError("expected a normalized reciprocal polynomial")
    m = len(p) // 2
    t = [p[m]] + [Q(0)] * m
    prev, curr = (Q(2),), (Q(0), Q(1))
    for j in range(1, m + 1):
        for i, c in enumerate(curr):
            t[i] += c * p[m + j]
        nxt = [Q(0), *curr]
        for i, c in enumerate(prev):
            nxt[i] -= c
        prev, curr = curr, tuple(nxt)
    return _trim(t)


def _variation(chain: list[Poly], x: int) -> int:
    signs = [v > 0 for p in chain if (v := _at(p, x))]
    return sum(a != b for a, b in zip(signs, signs[1:]))


def _open_interval(t: Poly) -> int:
    """Count distinct real roots in (-2, 2); input has no endpoint roots."""
    if not _at(t, -2) or not _at(t, 2):
        raise ArithmeticError("endpoint must have been removed")
    if len(t) == 1:
        return 0
    chain = [t, _diff(t)]
    while True:
        r = _divmod(chain[-2], chain[-1])[1]
        if not r:
            break
        # Dividing by a positive constant preserves signs.
        chain.append(tuple(-v / abs(r[-1]) for v in r))
    return _variation(chain, -2) - _variation(chain, 2)


def repeated_roots(coefficients: Iterable[int | Q]) -> Counts:
    """Return exact counts. Reject floats, bools, empty and zero polynomials."""
    raw = tuple(coefficients)
    if any(type(c) not in (int, Q) for c in raw):
        raise TypeError("coefficients must be integers or fractions.Fraction")
    p = _trim(map(Q, raw))
    if not p:
        raise ValueError("the zero polynomial has no finite root count")
    g = _gcd(p, _diff(p))
    r = _exact(g, _gcd(g, _diff(g)))
    total = len(r) - 1

    zero = int(not r[0])
    r = r[zero:]
    unit = 0
    for a in (-1, 1):
        if not _at(r, a):
            unit += 1
            r = _exact(r, (Q(-a), Q(1)))

    # For real coefficients each non-real unit root has its reciprocal as
    # a conjugate. Reciprocal pairs need not be on the circle, however.
    paired = _gcd(r, r[::-1])
    unit += 2 * _open_interval(_trace_poly(paired))
    return Counts(zero, unit, total - zero - unit)
