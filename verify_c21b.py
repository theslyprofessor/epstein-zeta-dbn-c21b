#!/usr/bin/env python3
"""
Zero-float, zero-dependency exact interval verifier for a new strict lower bound
on C_21b (the de Bruijn-Newman constant of the principal Epstein zeta function
of discriminant -15, Q_15(s)).

Theorem proved by this script:
    C_21b > 0.30527071302430734025933741421668949936919662459971
          = 30527071302430734025933741421668949936919662459971 / 10^50.

Previous record lower bound ([Ray2026e]):
    C_21b > 0.305270713024307340259337414216
          = 305270713024307340259337414216 / 10^30.

Proof method:
1. Represent the heat-evolved completed Epstein zeta function by its exact
   Fourier cosine integral:
       H_t(z) = int_0^infty exp(t * u^2) * Phi(u) * cos(z * u) du,
   where
       Phi(u) = e^u * sum_{k>=1} r(k) * (4*(alpha*k*e^{2u})^2 - 8*(alpha*k*e^{2u})) * exp(-alpha*k*e^{2u}),
       alpha = 2 * pi / sqrt(15),
       r(k) = (1/2) * #{(m, n) in Z^2 : m^2 + m*n + 4*n^2 = k}.
   Because E(u) = e^u * theta_15(e^{2u}) is even and holomorphic on |Im u| < pi/4,
   Phi(u) = (E''(u) - E(u)) / 2 is even, holomorphic on |Im u| < pi/4, and decays
   double-exponentially as |Re u| -> infty.
2. Evaluate H_{t0}(z0), H'_{t0}(z0), and an enclosure of H''_{t0}(B) on the
   box B = [x0 - r, x0 + r] + i*[y0 - r, y0 + r] using outward-rounded fixed-point
   integer interval arithmetic (scale 2^P, P = 320 bits, zero floats) and the
   trapezoidal rule with rigorous analytic bounds on:
     (a) theta-series truncation in Phi(u),
     (b) continuous and discrete tail truncation for u >= U = N*h,
     (c) trapezoidal discretization error via Poisson summation on the strip
         |Im u| <= pi/8 (Trefethen-Weideman Theorem 5.1).
3. Verify Rouche's theorem on the closed disk D(z0, r) subset {Im z > 0}:
       y0 - r > 0
   and
       |H_{t0}(z0)| + (1/2) * M2 * r^2 < |H'_{t0}(z0)| * r,
   where M2 = sup_{z in B} |H''_{t0}(z)|.
   By Rouche's theorem, H_{t0} has a unique zero z_root in D(z0, r), hence
   Im(z_root) > 0, so H_{t0} has a nonreal zero.
4. By de Bruijn's monotonicity theorem for the backward heat flow
   d_t H_t = -d_z^2 H_t (if all zeros of H_{t1} are real, then all zeros of
   H_{t2} are real for every t2 > t1) and Hurwitz's theorem (the set of t with
   a nonreal zero is open), C_21b > t0 strictly.
"""

from fractions import Fraction
from math import isqrt
import sys
import time

# ---------------------------------------------------------------------------
# Fixed-point outward-rounded integer interval arithmetic (zero floats)
# ---------------------------------------------------------------------------
P = 320
SCALE = 1 << P


def _cdiv(a: int, b: int) -> int:
    """Exact integer ceiling division ceil(a / b) for b > 0."""
    return -((-a) // b)


def _isqrt_ceil(n: int) -> int:
    """Exact integer ceiling sqrt for n >= 0."""
    r = isqrt(n)
    return r if r * r == n else r + 1


class Iv:
    """Closed interval [lo / 2^P, hi / 2^P] with exact integer endpoints."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo: int, hi: int) -> None:
        if lo > hi:
            raise ValueError(f"Inverted interval: {lo} > {hi}")
        self.lo = lo
        self.hi = hi

    @staticmethod
    def from_int(n: int) -> "Iv":
        v = n << P
        return Iv(v, v)

    @staticmethod
    def from_frac(f: Fraction) -> "Iv":
        num = f.numerator << P
        den = f.denominator
        return Iv(num // den, _cdiv(num, den))

    @staticmethod
    def from_dec(s: str) -> "Iv":
        return Iv.from_frac(Fraction(s))

    def __add__(self, other: "Iv") -> "Iv":
        return Iv(self.lo + other.lo, self.hi + other.hi)

    def __sub__(self, other: "Iv") -> "Iv":
        return Iv(self.lo - other.hi, self.hi - other.lo)

    def __neg__(self) -> "Iv":
        return Iv(-self.hi, -self.lo)

    def __mul__(self, other: "Iv") -> "Iv":
        a, b, c, d = self.lo, self.hi, other.lo, other.hi
        p1 = a * c
        p2 = a * d
        p3 = b * c
        p4 = b * d
        lo = min(p1, p2, p3, p4) >> P
        hi = -((-max(p1, p2, p3, p4)) >> P)
        return Iv(lo, hi)

    def mul_int(self, k: int) -> "Iv":
        if k >= 0:
            return Iv(self.lo * k, self.hi * k)
        return Iv(self.hi * k, self.lo * k)

    def div_int(self, k: int) -> "Iv":
        if k == 0:
            raise ZeroDivisionError("Division by zero")
        if k > 0:
            return Iv(self.lo // k, _cdiv(self.hi, k))
        return Iv(self.hi // k, _cdiv(self.lo, k))

    def __truediv__(self, other: "Iv") -> "Iv":
        if other.lo <= 0 <= other.hi:
            raise ZeroDivisionError("Interval division by interval containing 0")
        a, b = self.lo << P, self.hi << P
        c, d = other.lo, other.hi
        # Compute all 4 quotients with outward rounding
        def q_lo(num: int, den: int) -> int:
            return num // den if den > 0 else (-num) // (-den)

        def q_hi(num: int, den: int) -> int:
            return _cdiv(num, den) if den > 0 else _cdiv(-num, -den)

        lo = min(q_lo(a, c), q_lo(a, d), q_lo(b, c), q_lo(b, d))
        hi = max(q_hi(a, c), q_hi(a, d), q_hi(b, c), q_hi(b, d))
        return Iv(lo, hi)

    def sqr(self) -> "Iv":
        if self.lo >= 0:
            return Iv((self.lo * self.lo) >> P, -((-(self.hi * self.hi)) >> P))
        if self.hi <= 0:
            return Iv((self.hi * self.hi) >> P, -((-(self.lo * self.lo)) >> P))
        m = max(-self.lo, self.hi)
        return Iv(0, -((-(m * m)) >> P))

    def sqrt(self) -> "Iv":
        if self.lo < 0:
            raise ValueError("sqrt of interval with negative part")
        return Iv(isqrt(self.lo << P), _isqrt_ceil(self.hi << P))

    def abs_iv(self) -> "Iv":
        if self.lo >= 0:
            return self
        if self.hi <= 0:
            return Iv(-self.hi, -self.lo)
        return Iv(0, max(-self.lo, self.hi))

    def widen(self, eps: int) -> "Iv":
        return Iv(self.lo - eps, self.hi + eps)

    def to_sci(self, sig: int = 8) -> str:
        """Format interval midpoint/bounds in decimal scientific notation without floats."""
        def fmt_int(v: int) -> str:
            if v == 0:
                return "0"
            sign = "-" if v < 0 else ""
            av = abs(v)
            # Multiply by 10^100 and shift by P
            digits_scale = 100
            scaled = (av * (10 ** digits_scale)) >> P
            if scaled == 0:
                return f"{sign}<1e-{digits_scale}"
            s = str(scaled)
            exp10 = len(s) - 1 - digits_scale
            mant = s[0] + ("." + s[1:sig] if sig > 1 else "")
            return f"{sign}{mant}e{exp10:+d}"

        return f"[{fmt_int(self.lo)}, {fmt_int(self.hi)}]"


def _atan_inv_int(m: int) -> Iv:
    """Outward-rounded arctan(1/m) for integer m >= 2 via alternating Taylor series."""
    lo = 0
    hi = 0
    m2 = m * m
    m_pow = m
    k = 0
    while True:
        denom = m_pow * (2 * k + 1)
        if denom > SCALE:
            # Alternating series: remaining tail is in [0, 1 ulp] if k even, [-1 ulp, 0] if k odd
            if k % 2 == 0:
                hi += 1
            else:
                lo -= 1
            break
        a_lo = SCALE // denom
        a_hi = _cdiv(SCALE, denom)
        if k % 2 == 0:
            lo += a_lo
            hi += a_hi
        else:
            lo -= a_hi
            hi -= a_lo
        m_pow *= m2
        k += 1
        if k > 1000:
            raise RuntimeError("atan series did not converge")
    return Iv(lo, hi)


PI_IV = _atan_inv_int(5).mul_int(16) - _atan_inv_int(239).mul_int(4)
HALF_PI_IV = PI_IV.div_int(2)
SQRT15_IV = Iv.from_int(15).sqrt()
ALPHA_IV = PI_IV.mul_int(2) / SQRT15_IV


def _exp_small_pt(x_int: int) -> Iv:
    """Outward-rounded exp(x_int / 2^P) for |x| <= 1/16."""
    # Sum x^k / k! until |x|^(K+1)/(K+1)! is negligible, with remainder <= 2 * |term|
    # Use integer fixed-point with extra guard bits
    ax = abs(x_int)
    if ax > (SCALE >> 4):
        raise ValueError("x too large for _exp_small_pt")
    lo = SCALE
    hi = SCALE
    t_lo = SCALE
    t_hi = SCALE
    k = 1
    while True:
        # Multiply [t_lo, t_hi] by x_int / (k * SCALE)
        if x_int >= 0:
            nt_lo = (t_lo * x_int) // (k * SCALE)
            nt_hi = _cdiv(t_hi * x_int, k * SCALE)
        else:
            nt_lo = (t_hi * x_int) // (k * SCALE)
            nt_hi = _cdiv(t_lo * x_int, k * SCALE)
        lo += nt_lo
        hi += nt_hi
        t_lo, t_hi = nt_lo, nt_hi
        if max(abs(t_lo), abs(t_hi)) <= 1:
            # Remainder bounded by |t_k| / (k+1) * (1 / (1 - 1/16)) <= 2 ulp
            return Iv(lo - 2, hi + 2)
        k += 1
        if k > 200:
            raise RuntimeError("exp_small did not converge")


def exp_pt(x_int: int) -> Iv:
    """Outward-rounded exp(x_int / 2^P) for any real fixed-point x_int."""
    if x_int == 0:
        return Iv(SCALE, SCALE)
    # Halve until |y| <= 1/32
    k = 0
    ax = abs(x_int)
    while (ax >> k) > (SCALE >> 5):
        k += 1
    # y in [x_int >> k, _cdiv(x_int, 1 << k)]
    y_lo = x_int >> k
    y_hi = _cdiv(x_int, 1 << k)
    r_lo = _exp_small_pt(y_lo).lo
    r_hi = _exp_small_pt(y_hi).hi
    res = Iv(r_lo, r_hi)
    for _ in range(k):
        res = res.sqr()
    return res


def exp_iv(x: Iv) -> Iv:
    """Outward-rounded exp(x) for interval x (exp is strictly increasing)."""
    return Iv(exp_pt(x.lo).lo, exp_pt(x.hi).hi)


def _cos_sin_reduced_pt(r_int: int) -> tuple[Iv, Iv]:
    """Outward-rounded (cos(r), sin(r)) for |r| <= pi/4 + 0.01."""
    r = Iv(r_int, r_int)
    r2 = r.sqr()
    # cos(r) = sum_{k>=0} (-1)^k r^(2k) / (2k)!
    # sin(r) = sum_{k>=0} (-1)^k r^(2k+1) / (2k+1)!
    c_lo = SCALE
    c_hi = SCALE
    s_lo = r_int
    s_hi = r_int
    tc = Iv(SCALE, SCALE)
    ts = r
    k = 1
    while True:
        tc = (tc * r2).div_int((2 * k - 1) * (2 * k))
        ts = (ts * r2).div_int((2 * k) * (2 * k + 1))
        if k % 2 == 1:
            c_lo -= tc.hi
            c_hi -= tc.lo
            s_lo -= ts.hi
            s_hi -= ts.lo
        else:
            c_lo += tc.lo
            c_hi += tc.hi
            s_lo += ts.lo
            s_hi += ts.hi
        if max(abs(tc.lo), abs(tc.hi), abs(ts.lo), abs(ts.hi)) <= 1:
            return Iv(max(-SCALE, c_lo - 2), min(SCALE, c_hi + 2)), Iv(
                max(-SCALE, s_lo - 2), min(SCALE, s_hi + 2)
            )
        k += 1
        if k > 200:
            raise RuntimeError("cos_sin did not converge")


def cos_sin_iv(x: Iv) -> tuple[Iv, Iv]:
    """Outward-rounded (cos(x), sin(x)) for interval x via range reduction mod pi/2."""
    # Find nearest integer q to mid(x) / (pi/2)
    mid = (x.lo + x.hi) >> 1
    hp_mid = (HALF_PI_IV.lo + HALF_PI_IV.hi) >> 1
    q = (mid + (hp_mid >> 1)) // hp_mid if mid >= 0 else -((-mid + (hp_mid >> 1)) // hp_mid)
    r = x - HALF_PI_IV.mul_int(q)
    # Check reduced interval is within [-1, 1]
    if r.lo < -SCALE or r.hi > SCALE:
        return Iv(-SCALE, SCALE), Iv(-SCALE, SCALE)
    # Evaluate at endpoints and propagate Lipschitz bound |cos'|,|sin'| <= 1 on [r.lo, r.hi]
    c_lo_iv, s_lo_iv = _cos_sin_reduced_pt(r.lo)
    rad = r.hi - r.lo
    cr = Iv(max(-SCALE, c_lo_iv.lo - rad), min(SCALE, c_lo_iv.hi + rad))
    sr = Iv(max(-SCALE, s_lo_iv.lo - rad), min(SCALE, s_lo_iv.hi + rad))
    rem = q & 3
    if rem == 0:
        return cr, sr
    if rem == 1:
        return -sr, cr
    if rem == 2:
        return -cr, -sr
    return sr, -cr


def cosh_sinh_small_iv(y: Iv) -> tuple[Iv, Iv]:
    """Outward-rounded (cosh(y), sinh(y)) for |y| <= 1/2 via Taylor series (no cancellation)."""
    ay = max(abs(y.lo), abs(y.hi))
    if ay > (SCALE >> 1):
        raise ValueError("y too large for cosh_sinh_small_iv")
    y2 = y.sqr()
    ch = Iv(SCALE, SCALE)
    sh = y
    tc = Iv(SCALE, SCALE)
    ts = y
    k = 1
    while True:
        tc = (tc * y2).div_int((2 * k - 1) * (2 * k))
        ts = (ts * y2).div_int((2 * k) * (2 * k + 1))
        ch = ch + tc
        sh = sh + ts
        if max(abs(tc.lo), abs(tc.hi), abs(ts.lo), abs(ts.hi)) <= 1:
            return ch.widen(2), sh.widen(2)
        k += 1
        if k > 200:
            raise RuntimeError("cosh_sinh did not converge")


# ---------------------------------------------------------------------------
# Exact representation counts r(k) for m^2 + m*n + 4*n^2 = k
# ---------------------------------------------------------------------------
def compute_r_table(k_max: int) -> list[tuple[int, int]]:
    """
    Exact r(k) = (1/2) * #{(m, n) in Z^2 : m^2 + m*n + 4*n^2 = k} for 1 <= k <= k_max.
    Since 4*(m^2 + m*n + 4*n^2) = (2m + n)^2 + 15*n^2 <= 4*k_max:
      |n| <= isqrt(4*k_max // 15)
      |2m + n| <= isqrt(4*k_max) => |m| <= (isqrt(4*k_max) + |n|) // 2 + 1.
    """
    counts = [0] * (k_max + 1)
    n_lim = isqrt((4 * k_max) // 15)
    s_lim = isqrt(4 * k_max)
    for n in range(-n_lim, n_lim + 1):
        m_lim = (s_lim + abs(n)) // 2 + 1
        for m in range(-m_lim, m_lim + 1):
            k = m * m + m * n + 4 * n * n
            if 1 <= k <= k_max:
                counts[k] += 1
    out: list[tuple[int, int]] = []
    for k in range(1, k_max + 1):
        c = counts[k]
        if c % 2 != 0:
            raise AssertionError(f"Parity error at k={k}: count={c}")
        if c > 0:
            out.append((k, c // 2))
    return out


# ---------------------------------------------------------------------------
# Rigorous analytic error bounds (all computed in outward-rounded intervals)
# ---------------------------------------------------------------------------
def phi_iv(
    u: Iv,
    rk: list[tuple[int, int]],
    k_max: int,
    coeff_linear: int = 8,
) -> Iv:
    """
    Outward-rounded Phi(u) = e^u * sum_{k>=1} r(k) * (4*(a*k*x)^2 - 8*(a*k*x)) * exp(-a*k*x)
    where x = e^{2u}, a = 2*pi/sqrt(15), including rigorous tail bound for k > K(u).
    """
    eu = exp_iv(u)
    x = eu.sqr()
    ax = ALPHA_IV * x  # A = alpha * e^{2u}
    total = Iv(0, 0)
    k_used = 0
    # Cutoff: stop when A * k > 235 (exp(-235) < 10^{-102}) and k >= 10
    cutoff_lo = 235 * SCALE
    for k, mult in rk:
        akx = ax.mul_int(k)
        k_used = k
        term_poly = akx.sqr().mul_int(4) - akx.mul_int(coeff_linear)
        term = (term_poly * exp_iv(-akx)).mul_int(mult)
        total = total + term
        if k >= 10 and akx.lo > cutoff_lo:
            break
    # Tail bound for k > k_used (valid for k_used >= 10, u >= 0):
    # |tail_sum| <= 24 * A^2 * (k_used + 1)^3 * exp(-A * (k_used + 1))
    # (Proof: r(k) <= 3k, |4(Ak)^2 - 8Ak| <= 4 A^2 k^2, ratio ((k+1)/k)^3 e^{-A} < 1/2)
    if k_used < 10:
        raise ValueError("k_used must be >= 10 for tail bound")
    kp1 = k_used + 1
    # Check ratio (1 + 1/(k_used+1))^3 * exp(-A_lo) <= 1/2 rigorously
    ratio_num = (kp1 + 1) ** 3
    ratio_den = kp1 ** 3
    ratio_iv = (Iv.from_frac(Fraction(ratio_num, ratio_den)) * exp_iv(Iv(-ax.lo, -ax.lo)))
    if ratio_iv.hi * 2 > SCALE:
        raise AssertionError("Geometric tail ratio check failed")
    tail_factor = ax.sqr().mul_int(24 * (kp1 ** 3)) * exp_iv(-ax.mul_int(kp1))
    tail_rad = tail_factor.hi
    return eu * total.widen(tail_rad)


def analytic_quadrature_error_rad(h_frac: Fraction, n_nodes: int) -> int:
    """
    Rigorous upper bound (in scaled integer units of 2^P) on the total quadrature
    error (continuous tail + discrete tail + Poisson summation discretization)
    for H_t(z), H'_t(z), H''_t(z) with:
      0 <= t <= 1/2, |Re z| <= 32, |Im z| <= 1, U = n_nodes * h >= 5/2.
    """
    u_frac = h_frac * n_nodes
    if u_frac < Fraction(5, 2):
        raise ValueError("U must be >= 5/2")
    u_iv = Iv.from_frac(u_frac)
    e2u = exp_iv(u_iv.mul_int(2))
    # 1. Continuous + discrete tail for u >= U:
    #    Each bounded by 24 * alpha * e^{-2U} * exp(-0.5 * alpha * e^{2U})
    #    Combined <= 48 * alpha * e^{-2U} * exp(-0.5 * alpha * e^{2U})
    half_ae2u = (ALPHA_IV * e2u).div_int(2)
    tail_iv = ALPHA_IV.mul_int(48) * exp_iv(-u_iv.mul_int(2)) * exp_iv(-half_ae2u)

    # 2. Poisson summation discretization error with c = pi/8:
    #    M_m(c) <= 1872 * alpha^2 * exp(4*pi + 10)
    #    err <= M_m(c) / (2 * (exp(2*pi*c / h) - 1)) = M_m(c) / (2 * (exp(pi^2 / (4*h)) - 1))
    #    Verify beta = alpha / sqrt(2) > 1.14 rigorously:
    beta_iv = ALPHA_IV / Iv.from_int(2).sqrt()
    if beta_iv.lo <= Iv.from_frac(Fraction(114, 100)).hi:
        raise AssertionError("beta > 1.14 check failed")
    m_bound = ALPHA_IV.sqr().mul_int(1872) * exp_iv(PI_IV.mul_int(4) + Iv.from_int(10))
    exponent = (PI_IV.sqr() / Iv.from_frac(h_frac * 4))
    denom = (exp_iv(exponent) - Iv.from_int(1)).mul_int(2)
    disc_iv = m_bound / denom

    return tail_iv.hi + disc_iv.hi + 2


# ---------------------------------------------------------------------------
# Complex interval evaluation of H_t(z), H'_t(z), H''_t(z)
# ---------------------------------------------------------------------------
def eval_H_system(
    t_iv: Iv,
    x_iv: Iv,
    y_iv: Iv,
    u_nodes: list[Iv],
    phi_nodes: list[Iv],
    h_iv: Iv,
    quad_err: int,
    eval_second_deriv: bool = False,
) -> tuple[tuple[Iv, Iv], tuple[Iv, Iv], tuple[Iv, Iv] | None]:
    """
    Evaluate outward-rounded complex intervals for:
      H_t(z), H'_t(z), and optionally H''_t(z)
    at z = x_iv + i * y_iv.
    """
    hr = Iv(0, 0)
    hi = Iv(0, 0)
    dhr = Iv(0, 0)
    dhi = Iv(0, 0)
    d2hr = Iv(0, 0)
    d2hi = Iv(0, 0)

    for j, (u, p) in enumerate(zip(u_nodes, phi_nodes)):
        u2 = u.sqr()
        w = p * exp_iv(t_iv * u2)
        if j == 0:
            w = w.div_int(2)
        cx, sx = cos_sin_iv(x_iv * u)
        cy, sy = cosh_sinh_small_iv(y_iv * u)
        # cos(z*u) = cx*cy - i*(sx*sy)
        # sin(z*u) = sx*cy + i*(cx*sy)
        cos_re = cx * cy
        cos_im = -(sx * sy)
        sin_re = sx * cy
        sin_im = cx * sy

        hr = hr + w * cos_re
        hi = hi + w * cos_im

        wu = w * u
        dhr = dhr - wu * sin_re
        dhi = dhi - wu * sin_im

        if eval_second_deriv:
            wu2 = w * u2
            d2hr = d2hr - wu2 * cos_re
            d2hi = d2hi - wu2 * cos_im

    hr = (hr * h_iv).widen(quad_err)
    hi = (hi * h_iv).widen(quad_err)
    dhr = (dhr * h_iv).widen(quad_err)
    dhi = (dhi * h_iv).widen(quad_err)
    if eval_second_deriv:
        d2hr = (d2hr * h_iv).widen(quad_err)
        d2hi = (d2hi * h_iv).widen(quad_err)
        return (hr, hi), (dhr, dhi), (d2hr, d2hi)
    return (hr, hi), (dhr, dhi), None


def c_abs_iv(re: Iv, im: Iv) -> Iv:
    """Outward-rounded |re + i*im| without intermediate underflow."""
    ra = re.abs_iv()
    ia = im.abs_iv()
    lo = isqrt(ra.lo * ra.lo + ia.lo * ia.lo)
    hi = _isqrt_ceil(ra.hi * ra.hi + ia.hi * ia.hi)
    return Iv(lo, hi)


# ---------------------------------------------------------------------------
# Main certification routine
# ---------------------------------------------------------------------------
PREV_LOWER_RECORD = Fraction("0.305270713024307340259337414216")
PREV_UPPER_RECORD = Fraction("0.305270713024307340259337414217")

NEW_LOWER_BOUND = Fraction("0.30527071302430734025933741421668949936919662459971")
WITNESS_X0 = Fraction(
    "30.434670862075221588457977061089633007614064092803457562996946117236749100411655"
)
WITNESS_Y0 = Fraction(
    "0.000000000000000000000000104833560216607276067435901779108009142415648586017889187"
)
WITNESS_R = Fraction(1, 10 ** 27)


def certify_lower_bound(
    t0: Fraction,
    x0: Fraction,
    y0: Fraction,
    r: Fraction,
    u_nodes: list[Iv],
    phi_nodes: list[Iv],
    h_iv: Iv,
    quad_err: int,
    require_record_beat: bool = True,
) -> tuple[bool, str, dict[str, str]]:
    """
    Attempt to certify C_21b > t0 by proving H_{t0} has a unique zero in the
    disk D(x0 + i*y0, r) strictly inside the upper half-plane {Im z > 0}.
    """
    info: dict[str, str] = {}

    if require_record_beat and not (t0 > PREV_LOWER_RECORD):
        return False, "t0 does not strictly beat previous lower bound record", info
    if not (Fraction(0) <= t0 <= Fraction(1, 2)):
        return False, "t0 outside analytic bound domain [0, 1/2]", info
    if r <= 0:
        return False, "radius r must be positive", info
    if y0 - r <= 0:
        return False, "disk D(z0, r) not strictly in upper half-plane (y0 - r <= 0)", info
    if abs(x0) + r > Fraction(32) or abs(y0) + r > Fraction(1):
        return False, "disk outside analytic bound domain |Re z|<=32, |Im z|<=1", info

    t_iv = Iv.from_frac(t0)
    x_iv = Iv.from_frac(x0)
    y_iv = Iv.from_frac(y0)
    r_iv = Iv.from_frac(r)

    # 1. Point evaluation of H_{t0}(z0) and H'_{t0}(z0)
    h_val, hp_val, _ = eval_H_system(
        t_iv, x_iv, y_iv, u_nodes, phi_nodes, h_iv, quad_err, eval_second_deriv=False
    )
    h_abs = c_abs_iv(*h_val)
    hp_abs = c_abs_iv(*hp_val)

    # 2. Box evaluation of H''_{t0}(B) on B = [x0 - r, x0 + r] + i*[y0 - r, y0 + r]
    x_box = Iv(Iv.from_frac(x0 - r).lo, Iv.from_frac(x0 + r).hi)
    y_box = Iv(Iv.from_frac(y0 - r).lo, Iv.from_frac(y0 + r).hi)
    _, _, hpp_box = eval_H_system(
        t_iv, x_box, y_box, u_nodes, phi_nodes, h_iv, quad_err, eval_second_deriv=True
    )
    assert hpp_box is not None
    m2_abs = c_abs_iv(*hpp_box)

    # 3. Rouche condition: |H(z0)| + (1/2) * M2 * r^2 < |H'(z0)| * r
    lhs = h_abs + (m2_abs * r_iv.sqr()).div_int(2)
    rhs = hp_abs * r_iv

    info["|H(z0)|"] = h_abs.to_sci()
    info["|H'(z0)|"] = hp_abs.to_sci()
    info["M2=sup|H''(B)|"] = m2_abs.to_sci()
    info["Rouche_LHS"] = lhs.to_sci()
    info["Rouche_RHS"] = rhs.to_sci()

    if lhs.hi < rhs.lo:
        margin = rhs.lo // max(1, lhs.hi)
        info["margin_factor"] = f">={margin}x"
        return True, "CERTIFIED", info
    return False, f"Rouche condition failed (LHS_hi >= RHS_lo)", info


def main() -> int:
    t_start = time.monotonic()

    # Quadrature setup: h = 1/90, N = 250 => U = 250/90 = 25/9 > 2.777
    h_frac = Fraction(1, 90)
    n_nodes = 250
    k_max = 160
    h_iv = Iv.from_frac(h_frac)
    rk = compute_r_table(k_max)

    # Sanity check first few r(k) for m^2 + m*n + 4*n^2
    assert rk[:6] == [(1, 1), (4, 3), (6, 2), (9, 1), (10, 2), (15, 1)], rk[:6]

    quad_err = analytic_quadrature_error_rad(h_frac, n_nodes)
    u_nodes = [Iv.from_frac(h_frac * j) for j in range(n_nodes + 1)]
    phi_nodes = [phi_iv(u, rk, k_max, coeff_linear=8) for u in u_nodes]

    # --- Primary certification ---
    ok, msg, info = certify_lower_bound(
        NEW_LOWER_BOUND,
        WITNESS_X0,
        WITNESS_Y0,
        WITNESS_R,
        u_nodes,
        phi_nodes,
        h_iv,
        quad_err,
        require_record_beat=True,
    )
    if not ok:
        print(f"PRIMARY CERTIFICATION FAILED: {msg}", file=sys.stderr)
        return 1

    # Verify consistency with published upper bound
    assert PREV_LOWER_RECORD < NEW_LOWER_BOUND < PREV_UPPER_RECORD

    gain = NEW_LOWER_BOUND - PREV_LOWER_RECORD
    print("=== C_21b CERTIFIED NEW STRICT LOWER BOUND ===")
    print(f"Previous lower bound : {PREV_LOWER_RECORD.numerator}/{PREV_LOWER_RECORD.denominator}")
    print(f"                     = 0.305270713024307340259337414216")
    print(f"New lower bound (t0) : {NEW_LOWER_BOUND.numerator}/{NEW_LOWER_BOUND.denominator}")
    print(f"                     = 0.30527071302430734025933741421668949936919662459971")
    print(f"Strict gain          : +{gain.numerator}/{gain.denominator}")
    print(f"Published upper bound: 0.305270713024307340259337414217")
    print(f"Quadrature error rad : {Iv(0, quad_err).to_sci()}")
    for k, v in info.items():
        print(f"  {k:16s} : {v}")

    # --- Planted negative controls (must ALL be rejected) ---
    phi_nodes_bad_kernel = [phi_iv(u, rk, k_max, coeff_linear=6) for u in u_nodes]

    neg_controls = [
        (
            "NC1_above_threshold_t",
            PREV_UPPER_RECORD,
            WITNESS_X0,
            WITNESS_Y0,
            WITNESS_R,
            phi_nodes,
            True,
        ),
        (
            "NC2_perturbed_x0",
            NEW_LOWER_BOUND,
            WITNESS_X0 + Fraction(1, 10 ** 20),
            WITNESS_Y0,
            WITNESS_R,
            phi_nodes,
            True,
        ),
        (
            "NC3_real_axis_y0_zero",
            NEW_LOWER_BOUND,
            WITNESS_X0,
            Fraction(0),
            WITNESS_R,
            phi_nodes,
            True,
        ),
        (
            "NC4_disk_crosses_real_axis",
            NEW_LOWER_BOUND,
            WITNESS_X0,
            WITNESS_Y0,
            WITNESS_Y0 * 2,
            phi_nodes,
            True,
        ),
        (
            "NC5_perturbed_y0_off_root",
            NEW_LOWER_BOUND,
            WITNESS_X0,
            WITNESS_Y0 + Fraction(1, 10 ** 26),
            WITNESS_R,
            phi_nodes,
            True,
        ),
        (
            "NC6_radius_too_small_noise",
            NEW_LOWER_BOUND,
            WITNESS_X0,
            WITNESS_Y0,
            Fraction(1, 10 ** 90),
            phi_nodes,
            True,
        ),
        (
            "NC7_corrupted_Phi_kernel",
            NEW_LOWER_BOUND,
            WITNESS_X0,
            WITNESS_Y0,
            WITNESS_R,
            phi_nodes_bad_kernel,
            True,
        ),
        (
            "NC8_equal_to_old_record",
            PREV_LOWER_RECORD,
            WITNESS_X0,
            WITNESS_Y0,
            WITNESS_R,
            phi_nodes,
            True,
        ),
    ]

    print("\n=== PLANTED NEGATIVE CONTROLS ===")
    rejected = 0
    for name, t_nc, x_nc, y_nc, r_nc, p_nodes, req_beat in neg_controls:
        nc_ok, nc_msg, _ = certify_lower_bound(
            t_nc, x_nc, y_nc, r_nc, u_nodes, p_nodes, h_iv, quad_err, require_record_beat=req_beat
        )
        if nc_ok:
            print(f"  FAIL (accepted negative control!): {name}", file=sys.stderr)
            return 1
        rejected += 1
        print(f"  PASS (rejected) {name:32s} -> {nc_msg}")

    elapsed = time.monotonic() - t_start
    print(f"\nNegative controls rejected: {rejected}/{len(neg_controls)}")
    print(f"Elapsed wall time         : {elapsed:.2f}s")
    print("ALL CHECKS PASSED.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
