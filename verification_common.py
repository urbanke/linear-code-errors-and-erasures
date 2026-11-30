"""Outward-rounded interval arithmetic for the manuscript's numerical bounds.

All interval endpoints and algebraic operations are rational. Decimal rounds
logarithms and exponentials to nearest. Applying them to directed decimal
bounds for the argument and taking one decimal neighbor on each side encloses
the result.
"""
from decimal import Context, Decimal, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction as F
from functools import lru_cache
from typing import NamedTuple


class Bounds(NamedTuple):
    lo: F
    hi: F

    def __add__(self, other):
        return Bounds(self.lo + other.lo, self.hi + other.hi)

    def __sub__(self, other):
        return Bounds(self.lo - other.hi, self.hi - other.lo)

    def __mul__(self, other):
        products = [a * b for a in self for b in other]
        return Bounds(min(products), max(products))

    def __truediv__(self, other):
        if other.lo <= 0:
            raise ValueError("division requires a positive interval")
        return self * Bounds(1 / other.hi, 1 / other.lo)


def point(x):
    return Bounds(F(x), F(x))


one = point(1)
two = point(2)
nearest = Context(prec=35)
down = Context(prec=35, rounding=ROUND_FLOOR)
up = Context(prec=35, rounding=ROUND_CEILING)


@lru_cache(maxsize=None)
def elementary(x, op):
    if op == "ln" and x == 1:
        return point(0)
    if op == "exp" and x == 0:
        return one
    n, d = Decimal(x.numerator), Decimal(x.denominator)
    fn = getattr(nearest, op)
    lo = nearest.next_minus(fn(down.divide(n, d)))
    hi = nearest.next_plus(fn(up.divide(n, d)))
    return Bounds(F(lo), F(hi))


def log_interval(x):
    return Bounds(elementary(x.lo, "ln").lo, elementary(x.hi, "ln").hi)


def power(x, q):
    if x == 0:
        if q <= 0:
            raise ValueError("positive exponent required at zero")
        return point(0)
    arg = elementary(x, "ln") * point(q)
    return Bounds(elementary(arg.lo, "exp").lo, elementary(arg.hi, "exp").hi)


def resources(p, q):
    s = 1 / q
    r = one - log_interval(power(p, s) + power(1 - p, s)) / (
        point(1 - s) * elementary(F(2), "ln")
    )
    d = one - power(p, s) * power(1 - p, 1 - s) - power(p, 1 - s) * power(1 - p, s)
    return r, d


def retention_lower_bound(p, cleaner, order):
    r, d = resources(p, order)
    cleaner_r, cleaner_d = resources(cleaner, order)
    return min((r / cleaner_r).lo, (d / cleaner_d).lo)
