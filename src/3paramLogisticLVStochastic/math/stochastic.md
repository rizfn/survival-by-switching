# Stochastic switching with Poisson (exponential) dwell times

Here we replace the equal-time periodic switching used elsewhere with a
memoryless switching protocol. The environment is modelled as a two-state
continuous-time Markov chain: it spends an exponentially distributed time in
each state with rate parameter $\alpha$ (mean dwell time $1/\alpha$), then
switches. For the symmetric case, the stationary fraction of time in each
environment is $1/2$, so the time-averaged death rate is unchanged compared to
the periodic case.

Our goal is to derive the predator invasion exponent
$\lambda(\alpha)$ — the long-run per-capita growth rate of the predator
starting from near-extinction — and to show how the known periodic and fast/slow
limits are recovered.

---

## Setup

On the extinction boundary $y \to 0$, the predator has no effect on prey, so
prey in environment $E \in \{A, B\}$ follows the logistic equation

$$
\frac{dx}{dt} = r_E x\!\left(1 - \frac{x}{K_E}\right).
$$

The solution starting from $x_\mathrm{in}$ at time zero is

$$
x_E(t;\, x_\mathrm{in})
= \frac{K_E\, x_\mathrm{in}\, e^{r_E t}}
       {K_E + x_\mathrm{in}(e^{r_E t} - 1)}.
$$

---

## Step 1 — A useful integral identity

We will need to integrate the prey trajectory over a dwell of length $\tau$.
Integrating the logistic solution directly yields the identity

$$
\int_0^{\tau} x_E(t;\, x_\mathrm{in})\, dt
= K_E \tau - \frac{K_E}{r_E} \ln\!\left(\frac{x_E(\tau;\, x_\mathrm{in})}{x_\mathrm{in}}\right).
$$

**Derivation.** Let $u(t) = x_E(t;\, x_\mathrm{in})$. From the logistic equation,
$\dot{u} = r_E u(1 - u/K_E)$, so

$$
u = K_E - \frac{K_E}{r_E}\frac{\dot{u}}{u} = K_E - \frac{K_E}{r_E}\frac{d}{dt}\ln u.
$$

Integrating both sides from $0$ to $\tau$ gives the identity immediately.

This identity holds equally when $\tau$ is a non-negative random variable.
Taking expectations:

$$
\mathbb{E}\!\left[\int_0^{\tau} x_E(t;\, x_\mathrm{in})\, dt\right]
= K_E\, \mathbb{E}[\tau]
  - \frac{K_E}{r_E}\,\mathbb{E}\!\left[\ln\!\left(\frac{x_E(\tau;\, x_\mathrm{in})}{x_\mathrm{in}}\right)\right].
$$

---

## Step 2 — Predator log-gain over one random cycle

Label the prey density at the start of an $A$-dwell as $x_0$. After the $A$-dwell of
length $\tau_A$ and the subsequent $B$-dwell of length $\tau_B$, the prey is at

$$
x_1 = x_A(\tau_A;\, x_0), \qquad x_0' = x_B(\tau_B;\, x_1).
$$

Near $y = 0$, the predator's per-capita growth rate in environment $E$ is
$x - \gamma_E$, so the log-change of the predator over one full $A$–$B$ cycle is

$$
\Delta\ln y
= \int_0^{\tau_A} \bigl(x_A(t;\, x_0) - \gamma_A\bigr)\, dt
+ \int_0^{\tau_B} \bigl(x_B(t;\, x_1) - \gamma_B\bigr)\, dt.
$$

Applying the integral identity from Step 1 to each dwell and taking expectations
(with $\tau_A, \tau_B \overset{\mathrm{iid}}{\sim} \mathrm{Exp}(\alpha)$, so
$\mathbb{E}[\tau_{A,B}] = 1/\alpha$):

$$
\mathbb{E}[\Delta\ln y]
= \sum_{E \in \{A,B\}} (K_E - \gamma_E)\,\mathbb{E}[\tau_E]
  - \frac{K_A}{r_A}\,\mathbb{E}\bigl[\ln(x_1/x_0)\bigr]
  - \frac{K_B}{r_B}\,\mathbb{E}\bigl[\ln(x_0'/x_1)\bigr].
$$

Dividing by the expected cycle length $\mathbb{E}[\tau_A + \tau_B] = 2/\alpha$
gives the invasion exponent

$$
\lambda(\alpha)
= \frac{\mathbb{E}[\Delta\ln y]}{2/\alpha}
= \frac{K_A + K_B - \gamma_A - \gamma_B}{2}
  - \frac{\alpha}{2}\!\left(\frac{K_A}{r_A}\,\mathbb{E}[\ln(x_1/x_0)]
    + \frac{K_B}{r_B}\,\mathbb{E}[\ln(x_0'/x_1)]\right).
$$

---

## Step 3 — Simplification using stationarity

We evaluate $\lambda(\alpha)$ at the **stationary law** of $x_0$ — the distribution
that $x_0$ at the start of each $A$-dwell converges to after many cycles. Under
mild positivity conditions this stationary law exists and is unique.

A defining property of the stationary law is that $x_0$ and $x_0'$ have the
same distribution. Since the prey density has the same law at the start of each
$A$-dwell, its log cannot drift systematically over a cycle:

$$
\mathbb{E}\bigl[\ln(x_0'/x_0)\bigr] = 0.
$$

Writing $\ln(x_0'/x_0) = \ln(x_0'/x_1) + \ln(x_1/x_0)$ and taking expectations
then gives

$$
\mathbb{E}\bigl[\ln(x_0'/x_1)\bigr] = -\mathbb{E}\bigl[\ln(x_1/x_0)\bigr].
$$

Substituting this into the expression for $\lambda(\alpha)$:

$$
\lambda(\alpha)
= \frac{K_A + K_B - \gamma_A - \gamma_B}{2}
  - \frac{\alpha}{2}\left(\frac{K_A}{r_A} - \frac{K_B}{r_B}\right)
    \mathbb{E}\bigl[\ln(x_1/x_0)\bigr].
$$

It is natural to define the key quantity

$$
\mathcal{A}(\alpha)
\equiv \mathbb{E}\bigl[\ln(x_1/x_0)\bigr]
= \mathbb{E}\!\left[\ln\!\left(\frac{x_A(\tau_A;\, x_0)}{x_0}\right)\right],
$$

the stationary mean log-increment of prey during a single $A$-dwell, which
combines the randomness in $\tau_A \sim \mathrm{Exp}(\alpha)$ and in the starting
point $x_0$ drawn from the stationary density $\rho$:

$$
\mathcal{A}(\alpha)
= \int \rho(x_0)
  \left(\int_0^{\infty} \alpha e^{-\alpha t}
    \ln\!\left(\frac{x_A(t;\, x_0)}{x_0}\right) dt\right) dx_0.
$$

The invasion exponent is then

$$
\boxed{
  \lambda(\alpha)
  = \frac{K_A + K_B - \gamma_A - \gamma_B}{2}
    - \frac{\alpha}{2}\!\left(\frac{K_A}{r_A} - \frac{K_B}{r_B}\right)\mathcal{A}(\alpha).
}
$$

---

## Limits and consequences

### Fast switching ($\alpha \to \infty$)

For very short dwell times, we expand the log-increment in the inner integral to
first order in $t$:

$$
\ln\!\left(\frac{x_A(t;\, x_0)}{x_0}\right)
= r_A\!\left(1 - \frac{x_0}{K_A}\right) t + O(t^2).
$$

Averaging over $\tau_A \sim \mathrm{Exp}(\alpha)$ gives $\mathbb{E}[\tau_A] = 1/\alpha$, so

$$
\mathcal{A}(\alpha)
\approx \frac{r_A}{\alpha}\left(1 - \frac{\bar{x}}{K_A}\right),
\qquad
\alpha \to \infty,
$$

where $\bar{x}$ is the mean of $x_0$ under the stationary law (which, for fast
switching, concentrates near the averaged equilibrium $x^*$). The product
$(\alpha/2)\,\mathcal{A}(\alpha)$ thus converges to a finite limit, recovering
the fast-switching invasion exponent $\lambda_\mathrm{fast}$ derived from the
averaged dynamics. Concretely, in the fast limit the averaged prey equilibrium
satisfies

$$
0 = \left(\frac{r_A + r_B}{2} - \frac{r_A/K_A + r_B/K_B}{2}\,x^*\right)x^*
\implies
x^* = \frac{r_A + r_B}{r_A/K_A + r_B/K_B},
$$

and the fast-switching invasion exponent is

$$
\lambda_\mathrm{fast} = x^* - \frac{\gamma_A + \gamma_B}{2}.
$$

### Recovery of deterministic periodic switching

If the dwell times are deterministic with $\tau_A = \tau_B = T/2$, then
$\mathcal{A}(\alpha)$ reduces to the deterministic log-change $\ln(x_1/x_0)$
evaluated at the periodic orbit, and the boxed formula returns the periodic
Floquet exponent. This confirms internal consistency.

### Existence of a critical switching rate

If $\lambda_\mathrm{slow} < 0 < \lambda_\mathrm{fast}$, then by continuity of
$\lambda(\alpha)$ there exists at least one critical rate
$\alpha_c \in (0, \infty)$ with $\lambda(\alpha_c) = 0$. This is the analogue of
the switching-driven invasion paradox for Poisson switching: the predator can
invade at intermediate switching rates even though it cannot at very slow or
very fast ones (or vice versa). The qualitative conditions for the paradox are
the same as in the periodic case; only the precise value of $\alpha_c$ differs.

---

## The critical switching rate $\alpha_c$

### Relation to the deterministic critical period

In the deterministic (periodic) case, the critical period $T_c$ is defined by
$\lambda(T_c) = 0$. An equal-dwell periodic schedule with period $T$ switches
at rate $\alpha_\mathrm{equiv} = 2/T$, so the corresponding deterministic
critical rate is

$$
\alpha_c^\mathrm{det} = \frac{2}{T_c}.
$$

The stochastic $\alpha_c$ is the value at which $\lambda(\alpha_c) = 0$ for
Poisson switching. Because $\lambda(\alpha)$ is a continuous function with the
same slow and fast limits as in the deterministic case, $\alpha_c$ always exists
whenever $T_c$ does. However, $\alpha_c \neq \alpha_c^\mathrm{det}$ in general.

### Why $\alpha_c > \alpha_c^\mathrm{det}$ (stochastic switching needs to be faster)

Intuitively, exponential dwell times have heavy tails: even when the mean dwell
is $1/\alpha$, there is always a positive probability of spending an
anomalously long time in a damaging environment. Consider the case where
environment $B$ has $\gamma_B > K_B$ (the predator declines whenever the prey
is in its $B$-equilibrium). Very long $B$-dwells then inflict large negative
excursions on the predator, which must be compensated by faster switching on
average. Equivalently:

$$
\alpha_c > \alpha_c^\mathrm{det}
\quad \Longleftrightarrow \quad
\frac{1}{\alpha_c} < \frac{T_c}{2},
$$

the critical *mean* dwell under Poisson switching is *shorter* than the
half-period under deterministic switching.

### Numerical computation

There is no closed-form expression for $\alpha_c$, but it is straightforward to
bracket and bisect. The practical procedure is:

1. Verify that $\lambda_\mathrm{slow} < 0 < \lambda_\mathrm{fast}$ (or vice versa).

2. For a grid of $\alpha$ values, estimate $\lambda(\alpha)$ by Monte Carlo: simulate
   a long Poisson-switched trajectory and compute the time average

   $$
   \hat\lambda(\alpha)
   = \frac{1}{T_\mathrm{sim}} \int_0^{T_\mathrm{sim}} \bigl(x(t) - \gamma(t)\bigr)\, dt.
   $$

   Using the integral identity, each dwell contributes exactly
   $(K_E - \gamma_E)\tau_E - (K_E/r_E)\ln(x_\mathrm{end}/x_\mathrm{start})$,
   so no ODE integration is needed inside the loop.

3. Identify the interval $[\alpha_1, \alpha_2]$ on which $\hat\lambda$ changes sign, then
   bisect to the desired precision.

### Numerical example

With the standard parameters $r_A = K_A = \gamma_A = 1$, $r_B = 4$,
$K_B = 2$, $\gamma_B = 2.2$, the switching paradox is present:
$\lambda_\mathrm{slow} = -0.1$ and $\lambda_\mathrm{fast} \approx 0.0667$.
Numerical computation gives

$$
\alpha_c^\mathrm{det} = \frac{2}{T_c} \approx 0.716,
\qquad
\alpha_c \approx 1.555,
$$

a ratio of approximately $2.17$. Equivalently, the critical mean dwell under
Poisson switching ($1/\alpha_c \approx 0.64$) is less than half of
the deterministic half-period at criticality ($T_c/2 \approx 1.40$). The
stochastic schedule must switch substantially faster — on average — to
compensate for the tail risk of long harmful dwells.

---

## Computing $\mathcal{A}(\alpha)$ in practice

The stationary density $\rho$ satisfies the Perron–Frobenius equation for the
random map

$$
x_0 \mapsto x_0' = x_B\!\bigl(\tau_B;\, x_A(\tau_A;\, x_0)\bigr),
\quad \tau_{A,B} \overset{\mathrm{iid}}{\sim} \mathrm{Exp}(\alpha).
$$

This generally has no closed-form solution. Two practical routes are:

**Monte Carlo simulation.** Simulate a long random-switching trajectory and
estimate $\lambda(\alpha)$ directly as the time-average of $x(t) - \gamma(t)$.
This is the simplest approach and bypasses $\rho$ entirely.

**Density iteration.** Discretize the push-forward kernel induced by the
random map and find the invariant density numerically, then evaluate
$\mathcal{A}(\alpha)$ by numerical integration.

Note that $\lambda(\alpha)$ need not be monotone in $\alpha$; only continuity and
the two limits above are guaranteed. Numerical exploration is recommended when
sharp statements about monotonicity or the number of roots are required.

---

## The nature of the transition

What *kind* of transition is $\alpha_c$ — is it a genuine critical point, what is
its order parameter, and what universality class does it belong to? That discussion
(the survival problem as a first-passage process, the extinction-time scaling, the
order parameters $\rho_y$ and $\theta$, the central-limit justification, the
continuum limit, and the on–off-intermittency universality class) lives in its own
note: **`extinction_time_and_survival_transition.md`** in this directory.
