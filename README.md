# C_21b: Certified New Strict Lower Bound on the de Bruijn-Newman Constant of Q_15(s)

## Result

We prove the strict lower bound:

$$
C_{21b} > 0.30527071302430734025933741421668949936919662459971 = \frac{30527071302430734025933741421668949936919662459971}{10^{50}}.
$$

Comparison with the previous record lower bound from [Ray2026e]:

| Quantity | Exact Value |
| --- | --- |
| Previous lower bound ([Ray2026e]) | `0.305270713024307340259337414216` (`38158839128038417532417176777 / 125000000000000000000000000000`) |
| New certified lower bound (`t_0`) | `0.30527071302430734025933741421668949936919662459971` (`30527071302430734025933741421668949936919662459971 / 10^50`) |
| Strict gain (`t_0 - t_prev`) | `+6.8949936919662459971e-31` (`+68949936919662459971 / 10^50`) |
| Published upper bound ([Ray2026e]) | `0.305270713024307340259337414217` (unchanged; global zero-free tail exclusion) |

In the `tau = t / 4` convention, this corresponds to:

$$
C_{21b} / 4 > 0.0763176782560768350648343535541723748422991561499275.
$$

This extends the certified lower bound from 30 decimal digits to 50 decimal digits, closing more than 99.99999999999999999% of the lower-bound gap to the isolated double-zero threshold `t* = 0.305270713024307340259337414216689499369196624599715495...`.

## Proof Outline

1. **Exact Fourier Representation.**
   For the principal-class Epstein zeta function of discriminant `-15`,
   $$
   Q_{15}(s) = \frac{1}{2} \sum_{(m, n) \in \mathbb{Z}^2 \setminus \{(0,0)\}} (m^2 + mn + 4n^2)^{-s},
   $$
   the theta function $\theta_{15}(x) = \sum_{(m,n) \in \mathbb{Z}^2} \exp(-\alpha (m^2 + mn + 4n^2) x)$ with $\alpha = 2\pi / \sqrt{15}$ satisfies $\theta_{15}(1/x) = x \theta_{15}(x)$.
   Writing $C(s) = s(s-1)\alpha^{-s}\Gamma(s)Q_{15}(s)$ and $s = (1 + iz)/2$, integration by parts twice yields the exact Fourier cosine representation of the heat family $\partial_t H_t = -\partial_z^2 H_t$:
   $$
   H_t(z) = \int_0^\infty e^{t u^2} \Phi(u) \cos(z u)\, du,
   $$
   where
   $$
   \Phi(u) = e^u \sum_{k=1}^\infty r(k) \left(4(\alpha k e^{2u})^2 - 8(\alpha k e^{2u})\right) e^{-\alpha k e^{2u}},
   $$
   and $r(k) = \frac{1}{2} \#\{(m,n) \in \mathbb{Z}^2 : m^2 + mn + 4n^2 = k\}$.
   Because $E(u) = e^u \theta_{15}(e^{2u})$ is even and holomorphic on $|\Im u| < \pi/4$, $\Phi(u) = \frac{1}{2}(E''(u) - E(u))$ is even, holomorphic on $|\Im u| < \pi/4$, and decays double-exponentially as $|\Re u| \to \infty$.

2. **Certified Nonreal Zero via Rouche's Theorem.**
   At `t_0 = 30527071302430734025933741421668949936919662459971 / 10^50`, we consider the closed disk $D(z_0, r) \subset \mathbb{C}$ with:
   - `x_0 = 30.434670862075221588457977061089633007614064092803457562996946117236749100411655`
   - `y_0 = 1.048335602166072760674359017791080091424156485860178891871215501002859724010326e-25` (exact rational in `verify_c21b.py`)
   - `r = 10^{-27}`.

   Since $y_0 - r > 0$, the entire disk $D(z_0, r)$ lies strictly in the upper half-plane $\{\Im z > 0\}$.
   Using zero-float, outward-rounded 320-bit fixed-point integer interval arithmetic with rigorous analytic bounds on:
   - the theta-series tail in $\Phi(u)$ (`r(k) <= 3k`),
   - the continuous and discrete trapezoidal tails for $u \ge U = 250/90$,
   - the trapezoidal discretization error via Poisson summation on the strip $|\Im u| \le \pi/8$ (`< 5.63e-84`),

   we certify:
   - $|H_{t_0}(z_0)| \le 1.054 \times 10^{-83}$,
   - $|H'_{t_0}(z_0)| \ge 5.036 \times 10^{-33}$,
   - $M_2 = \sup_{z \in B} |H''_{t_0}(z)| \le 4.805 \times 10^{-8}$ on the bounding box $B = [x_0-r, x_0+r] + i[y_0-r, y_0+r] \supset D(z_0, r)$.

   Consequently,
   $$
   |H_{t_0}(z_0)| + \frac{1}{2} M_2 r^2 \le 2.403 \times 10^{-62} < 5.036 \times 10^{-60} \le |H'_{t_0}(z_0)| r
   $$
   with a margin exceeding `209x`. By Rouche's theorem comparing $H_{t_0}(z)$ with $H'_{t_0}(z_0)(z - z_0)$ on $\partial D(z_0, r)$, $H_{t_0}$ has a unique zero $z_{\text{root}} \in D(z_0, r)$, which satisfies $\Im(z_{\text{root}}) > 0$.

3. **Conclusion via Heat-Flow Monotonicity.**
   By de Bruijn's theorem for the backward heat flow $\partial_t H_t = -\partial_z^2 H_t$ (if all zeros of $H_{t_1}$ are real, then all zeros of $H_{t_2}$ are real for all $t_2 > t_1$) and Hurwitz's theorem (the set of $t$ for which $H_t$ has a nonreal zero is open), the existence of a nonreal zero of $H_{t_0}$ implies $C_{21b} > t_0$ strictly.

## Verification

Run the standalone zero-dependency, zero-float Python 3 verifier:

```bash
python3 -W error /Users/ntiruviluamala/math-wave/records/C_21b/verify_c21b.py
```

Expected result:
- Exit code `0`, zero warnings.
- Runtime: ~1.5s.
- Zero float literals and zero `float()` calls (verified by AST audit).
- 8/8 planted negative controls rejected (above-threshold `t`, perturbed `x_0`, `y_0 = 0`, disk crossing real axis, perturbed `y_0`, noise-dominated tiny `r`, corrupted `Phi` kernel coefficient, and `t_0` equal to the old record).
