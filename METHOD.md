# Details of the numerical verification

The functions and retention probabilities below are those in the paper's
successive-comparison theorem. The Python scripts are the authoritative
record of the parameter choices and arithmetic.

## Numerical bounds for selected rates

For each lower bound in the script, let `p0` be the percentage divided by 100.
The flip probabilities are `p_j = p0 (1-j/m)^5`, with 96 comparisons,
except for the rate-one-half entry without erasures, which uses 768.

At each step, the order is proposed by bisecting `[1.01, 1.99999999]`
47 times. At a midpoint `q`, set `s = 1/q` and compare
`r_s(x) d_s(y)` with `d_s(x) r_s(y)`, where `x` and `y` are the flip
probabilities before and after the step. The proposed order is rounded up
as in `trial_order` and increased if necessary to keep the orders
nondecreasing. The interval calculation then verifies the retention
probability; it does not rely on the order search being optimal.

The partial product is rounded down to a multiple of `10^-22` at each
step. The rate-one-half calculation gives a product of at least
`0.5000000013712399624344`. For each other lower entry, the verified
margin `(1-epsilon) lambda - R` exceeds `0.00002`.

## Explicit lower bound

The script checks the numerical constants used in both analytic endpoint
ranges. Near one half it uses 12 comparisons. Their flip probabilities
and exact order numerators are recorded in `verify-uniform-envelope.py`.

The remaining range is `[2^-20, 249/500]`. At a right endpoint `h`, the
script takes eight comparisons with flip probabilities `h (j/8)^5` for
`j = 8, 7, ..., 0`. It proposes the orders by bisection and verifies a
lower bound on their product by interval arithmetic. Let `e_h` be one
minus that lower bound and `Z_l^2 = 4 l (1-l)`. For each interval
`[l,h]`, the script checks

```text
e_h^2 <= 1.07^2 Z_l^2
(64 e_h + 6 Z_l^2)^2 <= (69 + Z_l^2)^2 Z_l^2.
```

The second test is the desired inequality in the paper. The first is an
additional check. An interval that does not pass both tests is bisected.
The accepted intervals cover the range; the calculation produces 25,721
accepted intervals.

## Arithmetic

Interval endpoints and algebraic operations use exact rational arithmetic.
Logarithms and exponentials are enclosed using 35 significant decimal
digits and outward rounding. At each comparison the smaller lower endpoint
of the two retention ratios is used. Partial products are rounded down to
multiples of `10^-22`. Ordinary floating-point arithmetic proposes orders
in the uniform-bound calculation; it is not used to certify the result.
