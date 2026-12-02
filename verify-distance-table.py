"""Certify the rate-one-half comparisons in From erasures to errors.

Run beside verification_common.py using Python's standard library:
    python3 verify-distance-table.py
The original 768-stage 6.2050828% profile is certified in verify-current-table.py.
"""
from fractions import Fraction as F

from verification_common import elementary, one, point, power, resources, two


rate = F("0.5")
alpha = F("0.05")
log_two = elementary(F(2), "ln")


def nats(x):
    if x in (0, 1):
        return point(0)
    return point(-x) * elementary(x, "ln") + point(x - 1) * elementary(1 - x, "ln")


def bits(x):
    return nats(x) / log_two


def divergence(t, x):
    return (point(t) * elementary(t/x, "ln")
            + point(1-t) * elementary((1-t)/(1-x), "ln"))


def z(p):
    return two * power(p * (1-p), F(1, 2))


def certify_erasure_only(e, guaranteed, ceiling):
    p = F(guaranteed)
    u = z(p)
    retain = point(1-e) * (one-u) * (one-u*(point(5)-u)/point(64))
    assert retain.lo > rate
    p = F(ceiling)
    assert (point(1-e) * (one-z(p))).hi <= rate


def certify_distance_ceiling(e, p, active):
    # The concentrated code exists, but its rate exceeds the active channel capacity.
    assert (point(active)*(one-bits(alpha/active))).lo > rate
    assert (point(active*(1-e))*(one-bits(p))).hi < rate


def certify_distance_only():
    johnson = (one - power(1-2*alpha, F(1, 2))) / two
    assert F(".0256583") < johnson.lo <= johnson.hi < F(".0256584")
    e, p = F(".1"), F(".00875")
    m = 1-e - 2*(1-e)*p + alpha/2
    margin = point(m)*bits(alpha/(2*m)) - point(e) - point(1-e)*bits(p)
    assert margin.lo > F(".000034")


def certify_start(eta, x, rho):
    r, d = resources(x, 1+rho)
    assert (1-eta)*min(r.lo, d.lo) > rate


def certify_list(e, eta, p, t, x, rho):
    assert 0 <= e <= eta < 1 and 0 < x < t < F(1, 2) and 0 < p < t
    certify_start(eta, x, rho)
    list_cost = point((1-eta)/rho) * divergence(t, x)
    ratios = [z(p) / z(t)]
    if eta:
        ratios.append((point(e)+point(eta-e)*z(p)) / point(eta))
    overlap_upper = max(r.hi for r in ratios)
    assert overlap_upper < 1
    fine_gain = point(-alpha) * elementary(overlap_upper, "ln")
    assert list_cost.hi < fine_gain.lo


def sphere_cost(p):
    return nats(p) - point(alpha)*log_two - point(1-alpha)*nats((p-alpha/2)/(1-alpha))


def certify_sphere():
    p, t, x, rho = map(F, (".0690", ".07641", ".061184", "11/17"))
    certify_start(F(0), x, rho)
    gain = sphere_cost(p) - sphere_cost(t)
    assert (divergence(t, x) / point(rho)).hi < gain.lo


def parity_entropy(d, e, p):
    uncertainty = point(e) + point(1-e)*bits(p)
    parity = (1-(1-2*p)**d)/2
    return point(d)*uncertainty - one + point((1-e)**d)*(one-bits(parity))


def certify_joint_ceiling():
    # Product of three length-two and one length-three even-parity codes.
    s = F(".2")
    poly = (1+s*s)**3 * (1+3*s*s)
    low_weights = (elementary(poly, "ln") - point(9*alpha)*elementary(s, "ln"))/log_two
    erasure_entropy = 3*(2*(1-rate)-1+rate**2) + 3*(1-rate)-1+rate**3
    assert erasure_entropy == F("1.375")
    assert bits(alpha).hi < 1-rate
    for check_rate, pure, mixed in (("1.3786", ".10", ".084"),
                                    ("1.37812", ".09994", ".08382")):
        b = F(check_rate)
        assert max(low_weights.hi, erasure_entropy) < b
        assert (5-b)/9 < rate
        for e,p in ((F(0), F(pure)), (F(".1"), F(mixed))):
            word_entropy = point(3)*parity_entropy(2, e, p) + parity_entropy(3, e, p)
            assert b < word_entropy.lo


if __name__ == "__main__":
    certify_erasure_only(F(0), ".0620", ".0669873")
    certify_erasure_only(F(".1"), ".0478", ".05210")
    certify_distance_only()
    for active, pure, mixed in ((".77", ".06596", ".04816"),
                                (".76666", ".06522", ".04743")):
        certify_distance_ceiling(F(0), F(pure), F(active))
        certify_distance_ceiling(F(".1"), F(mixed), F(active))
    certify_list(*map(F, ("0", "0", ".0676", ".0739", ".061184", "11/17")))
    certify_list(*map(F, (".10", ".10725", ".0532", ".0577", ".046197", ".66165")))
    certify_sphere()
    certify_joint_ceiling()
    print("Verified the erasure-only envelope, both distance-only rows, "
          "and the joint decoding bounds and counterexamples.")
