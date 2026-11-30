"""Certify the one-step example and all entries in the paper's table.

Decimal bisection proposes orders. Outward-rounded intervals certify the
minimum of the two ratios at each step.
"""
from decimal import Decimal, localcontext
from fractions import Fraction as F
from math import ceil, floor

from verification_common import elementary, resources, retention_lower_bound

rows = [
    (F(1,4), (("16.22","16.93"),("14.71","15.42"),("12.06","12.74"))),
    (F(1,3), (("12.06","12.74"),("10.51","11.16"),("7.86","8.43"))),
    (F(1,2), (("6.2050828","6.69873"),("4.78","5.21"),("2.58","2.86"))),
    (F(2,3), (("2.58","2.86"),("1.53","1.71"),("0.272","0.31"))),
    (F(3,4), (("1.42","1.59"),("0.619","0.70"),(None,"0"))),
]


def trial_logs(p):
    if p == 0:
        return None
    value = Decimal(p.numerator) / Decimal(p.denominator)
    return value.ln(), (1 - value).ln()


def trial_resources(logs, s, log_two):
    if logs is None:
        return Decimal(1), Decimal(1)
    log_p, log_one_minus_p = logs
    a = (s * log_p).exp()
    b = (s * log_one_minus_p).exp()
    r = 1 - (a + b).ln() / ((1 - s) * log_two)
    d = 1 - a * ((1 - s) * log_one_minus_p).exp() - b * ((1 - s) * log_p).exp()
    return r, d


def trial_order(p, cleaner):
    with localcontext() as context:
        context.prec = 57
        log_two = Decimal(2).ln()
        noisy_logs, cleaner_logs = trial_logs(p), trial_logs(cleaner)
        lo, hi = Decimal("1.01"), Decimal("1.99999999")
        for _ in range(47):
            q = (lo + hi) / 2
            s = 1 / q
            r, d = trial_resources(noisy_logs, s, log_two)
            cleaner_r, cleaner_d = trial_resources(cleaner_logs, s, log_two)
            if r * cleaner_d > d * cleaner_r:
                lo = q
            else:
                hi = q
        return F(ceil(hi * 10**12) + 1, 10**12)


def retention(p, stages):
    previous, order, product = p, F(1), F(1)
    scale = 10**22
    for j in reversed(range(stages)):
        cleaner = p * F(j, stages)**5
        order = max(order, trial_order(previous, cleaner))
        assert 1 < order < 2 and cleaner < previous
        lower_bound = retention_lower_bound(previous, cleaner, order)
        assert 0 < lower_bound <= 1
        product = F(floor(scale * product * lower_bound), scale)
        previous = cleaner
    assert previous == 0
    elementary.cache_clear()
    return product


if __name__ == "__main__":
    r, d = resources(F(".06122"), F("1.64794182"))
    assert F(".50000033467") < r.lo <= r.hi < F(".50000033468")
    assert F(".50000033514") < d.lo <= d.hi < F(".50000033515")
    print("Verified the one-step 6.122% guarantee.")
    for rate, row in rows:
        for erasure, (guaranteed, failing) in zip((F(0), F(1, 10), F(1, 4)), row):
            a = 1 - rate / (1 - erasure)
            upper_p = F(failing) / 100
            assert 4 * upper_p * (1 - upper_p) >= a*a
            if guaranteed is None:
                assert a == 0
                continue
            p = F(guaranteed) / 100
            stages = 768 if rate == F(1, 2) and erasure == 0 else 96
            L = retention(p, stages)
            if stages == 768:
                assert L == F(625000001714049953043, 1250000000000000000000) > rate
                print("Rate-half retention lower bound:", L, flush=True)
            else:
                assert (1 - erasure) * L - rate > F(".00002"), (rate, erasure, L)
    print("Verified all 14 achievability entries and all 15 counterexample entries.")
