"""Certify both simple achievable envelopes over the whole crossover range.

The manuscript gives analytic bounds below 2^-20 and above 249/500. Floating
point selects trial orders. Each accepted interval uses rational endpoints
and outward-rounded elementary functions.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import exp, floor, log, log1p

from verification_common import elementary, point, power, resources, retention_lower_bound

factor = F(107, 100)
gamma = F(37, 100)
tail_orders = (
    13095889, 13323824, 13702935, 14185550, 14743865, 15354438,
    15994400, 16641383, 17275057, 17879641, 18447560, 18964103,
)


def trial_order(p, c):
    def values(p,s):
        if not p:
            return 1,1
        t = log1p(-p)-log(p)
        return (1-(s*log1p(-p)+log1p(exp(-s*t)))/((1-s)*log(2)),
                1-(1-p)*(exp(-s*t)+exp(-(1-s)*t)))
    lo, hi = 1.05, 1.99999
    for _ in range(28):
        q = (lo+hi)/2
        a,b = values(p,1/q)
        x,y = values(c,1/q)
        if a*y > b*x:
            lo = q
        else:
            hi = q
    return F(round(10**7*hi),10**7)


@lru_cache(maxsize=64)
def upper_on_loss(p):
    prev, order, value = p, F(1), F(1)
    for j in reversed(range(8)):
        c = p*F(j,8)**5
        order = max(order, trial_order(float(prev),float(c)))
        assert 1 < order < 2
        lower_bound = retention_lower_bound(prev, c, order)
        assert 0 < lower_bound <= 1
        value = F(floor(10**22 * value * lower_bound), 10**22)
        prev = c
    return 1-value


def verify():
    # Check the numerical constants in the analytic endpoint bounds.
    cosh = (elementary(gamma, "exp") + elementary(-gamma, "exp")) / point(2)
    assert cosh.hi < factor
    tiny = F(1, 2**20)
    assert elementary((1 - tiny) / tiny, "ln").lo > 13
    log_two = elementary(F(2), "ln")
    tail = elementary(-gamma, "exp") / (
        point(1 - 2 * gamma / 13) * log_two * power(1 - tiny, F(1, 2))
    )
    assert tail.hi < factor
    z_tiny = power(4 * tiny * (1 - tiny), F(1, 2)).hi
    assert factor < 1 + (1 - z_tiny) * (5 - z_tiny) / 64

    end = F(249, 500)
    z0 = power(4 * end * (1 - end), F(1, 2)).lo
    orders = [F(numerator, 10**7) for numerator in tail_orders]
    assert 1 < orders[0] <= orders[-1] < 2
    assert orders == sorted(orders)
    c = F(1, 2) * F(11, 12)**5
    s = 1 / orders[0]
    r_c, d_c = resources(c, orders[0])
    B = min(s / (2 * log_two.hi * r_c.hi), 2 * s * (1 - s) / d_c.hi)
    for j, order in zip(reversed(range(11)), orders[1:]):
        cleaner = F(1, 2) * F(j, 12)**5
        B *= retention_lower_bound(c, cleaner, order)
        c = cleaner
    stated_bound = F("0.46937")
    assert B > stated_bound
    assert (1 + z0) * stated_bound > 1 - z0 * (5 - z0) / 64
    assert factor * z0 > 1

    pending = [(tiny, end)]
    passed = 0
    while pending:
        l,h = pending.pop()
        gap = upper_on_loss(h)
        assert gap >= 0
        z_squared = 4*l*(1-l)
        if gap**2 <= factor**2*z_squared and (64*gap+6*z_squared)**2 <= (69+z_squared)**2*z_squared:
            passed += 1
            if passed % 128 == 0:
                elementary.cache_clear()
            continue
        assert h-l > F(1,2**45), (l,h)
        mid = (l+h)/2
        pending.extend(((l,mid),(mid,h)))
    print(f"Verified {passed} intervals, both tails, and both uniform envelopes.")


if __name__ == "__main__":
    verify()
