# How the threshold and the optimal duty cycle scale with the hostility

A continuation of the duty-cycle appendix. It starts from the invasion exponent
already derived there,

$$
\lambda=-\big(p\delta_1+(1-p)\delta_2\big)
+\frac\alpha2\left(\frac{K_1}{r_1}-\frac{K_2}{r_2}\right)\ln\!\left(\frac{x_b}{x_a}\right),
\qquad \delta_i=\gamma_i-K_i ,
\tag{1}
$$

says what the second term is (§1), solves the limit cycle in closed form so that
$\alpha_c$ becomes explicit (§2), and then answers the referee's question: how do
$\alpha_c$ and the optimal duty cycle scale with the hostility $\delta$, and is
there a closed-form relation? There is — $\alpha_c$ is linear in $\delta$ at small
$\delta$ and diverges as a square root at large $\delta$, and the optimal duty
cycle runs between two explicit numbers (§3).

Symbols: only $\delta_i$, the common value $\delta$ when the two are equal, and
$\Delta K=K_2-K_1$ in §4. Environments are labelled so $K_1<K_2$; the period is
$2/\alpha$, of which $2p/\alpha$ is spent in environment 1.

---

## 1. Why the second term is a boost, and why $K$ and $r$ appear in it

**It is the surplus prey the cycle creates.** Averaging
$\mathrm{d}(\ln y)/\mathrm{d}t=x-\gamma$ over one period gives
$\lambda=\langle x\rangle-\big(p\gamma_1+(1-p)\gamma_2\big)$, so the predator only
cares about the average prey level it experiences. If the prey simply sat at each
capacity in turn that average would be $pK_1+(1-p)K_2$, and $(1)$ would stop at
its first term — always negative. So the second term of $(1)$ is exactly the
amount by which the prey's average exceeds $pK_1+(1-p)K_2$.

**Where the surplus comes from.** On the $y=0$ boundary, divide
$\dot x=rx(1-x/K)$ by $x$ and solve for $x$:

$$
\frac{\mathrm{d}(\ln x)}{\mathrm{d}t}=r\left(1-\frac xK\right)
\qquad\Longrightarrow\qquad
x=K-\frac Kr\,\frac{\mathrm{d}(\ln x)}{\mathrm{d}t}.
\tag{2}
$$

The prey is never at the capacity it is heading for. While falling it sits
*above* that capacity, while rising *below*, and $(2)$ says by how much: $K/r$
times the rate of change of $\ln x$. That is the only place $K$ and $r$ enter, and
only in that combination.

Average $(2)$ over a period. Because $\ln x$ returns to where it started, the
fall and the rise are equal in size, both $\ln(x_b/x_a)$. But the fall happens in
environment 1, where $(2)$ multiplies it by $K_1/r_1$, and the rise happens in
environment 2, where it is multiplied by $K_2/r_2$. They do not cancel, and what
survives is their difference, times the number of cycles per unit time
$\alpha/2$ — the second term of $(1)$.

Two consequences. The boost is positive only if $K_1/r_1>K_2/r_2$: the
lower-capacity environment must be the one where the prey responds more slowly
(with $r_1=r_2$ the difference is $(K_1-K_2)/r<0$ and switching makes things
worse). And, read as (cycles per unit time) $\times$ (gain per cycle), it shows
why a finite rate is needed: $\ln(x_b/x_a)$ stops growing once the prey has time
to reach each capacity, so slow switching has a fixed gain per cycle but too few
cycles.

---

## 2. The limit cycle in closed form

The appendix leaves $x_a,x_b$ implicit. Inverting the logistic flow,
$1/\mathcal X_E(t;x_{\rm in})=e^{-r_Et}/x_{\rm in}+(1-e^{-r_Et})/K_E$, so in the
variable $1/x$ each half of the cycle is a straight-line map and the cycle is two
linear equations. Their solution is

$$
\frac1{x_a}=\frac{\dfrac{1-e^{-2r_1p/\alpha}}{K_1}
+e^{-2r_1p/\alpha}\,\dfrac{1-e^{-2r_2(1-p)/\alpha}}{K_2}}
{1-e^{-2\left(r_1p+r_2(1-p)\right)/\alpha}},
\tag{3}
$$

and the same with $1\leftrightarrow2$, $p\leftrightarrow1-p$ for $1/x_b$. So the
appendix's transcendental condition for $\alpha_c$ becomes a single explicit
equation: substitute $(3)$ into $(1)$ and find the root in $\alpha$. It gives
$\alpha_c=0.715987$ at $p=1/2$, the main text's $0.716$.

Note that the coefficients of $1/K_1$ and $1/K_2$ in $(3)$ are positive and add
to one, so $1/x_a$ and $1/x_b$ are weighted averages of $1/K_1$ and $1/K_2$: the
cycle always lies between the two capacities, and the weights contain the dwell
times and growth rates but no capacities.

Two limits of $(3)$, used throughout §3.

**Slow switching.** As $\alpha\to0$ both exponentials vanish, so $x_a\to K_1$ and
$x_b\to K_2$: the prey reaches each capacity in turn. Keeping the first
corrections,

$$
\ln\!\left(\frac{x_b}{x_a}\right)\simeq\ln\frac{K_2}{K_1}
-\frac{K_2-K_1}{K_2}\,e^{-2r_1p/\alpha}
-\frac{K_2-K_1}{K_1}\,e^{-2r_2(1-p)/\alpha} .
\tag{4}
$$

The two corrections are how far the prey falls short of each capacity.

**Fast switching.** As $\alpha\to\infty$, $(1)$ tends to the appendix's
$\lambda_{\rm fast}(p)=\bar r/\bar c-\bar\gamma$.

---

## 3. Scaling with the hostility

Take the two environments equally hostile, $\delta_1=\delta_2=\delta$, so that
$\delta$ is a single knob. Then the first term of $(1)$ is just $-\delta$
whatever the duty cycle, and the survival condition is

$$
\underbrace{\frac\alpha2\left(\frac{K_1}{r_1}-\frac{K_2}{r_2}\right)\ln\!\left(\frac{x_b}{x_a}\right)}_{\text{the boost: depends on }\alpha\text{ and }p\text{ only}}\;=\;\delta .
\tag{5}
$$

This is the structural point. **The hostility enters only as an additive
constant, so the boost is one fixed function of the timing and $\alpha_c$ is
simply its inverse.** The boost rises monotonically with $\alpha$, from $0$ to a
ceiling, so:

* $\alpha_c(\delta)$ is increasing, and rises from $0$;
* $\delta$ can be no larger than the ceiling of the boost, which is a purely
  geometric quantity;
* the optimal duty cycle is the one that *maximises the boost at fixed $\alpha$* —
  and, importantly, it therefore depends on $\delta$ only through $\alpha_c$.

Both ends of $(5)$ can be done in closed form.

### Small hostility: $\alpha_c$ is linear in $\delta$

If $\delta$ is small the boost needed is small, so $\alpha_c$ is small and the
slow-switching limit applies. At leading order $\ln(x_b/x_a)\to\ln(K_2/K_1)$, and
$(5)$ gives immediately

$$
\boxed{\ \alpha_c\;\simeq\;\frac{2\,\delta}
{\left(\dfrac{K_1}{r_1}-\dfrac{K_2}{r_2}\right)\ln\dfrac{K_2}{K_1}}\ }
\tag{6}
$$

For the paper's parameters the denominator is $\tfrac12\ln2$, so
$\alpha_c\simeq5.771\,\delta$. Solving $(1)$ and $(3)$ exactly gives
$\alpha_c/\delta=5.7708$ at $\delta\le0.02$ — four digits — and $5.80$ at
$\delta=0.05$.

### Small hostility: the optimal duty cycle tends to $r_2/(r_1+r_2)$

At leading order the boost in $(6)$ does not contain $p$ at all, so the optimum
comes from the corrections in $(4)$. Maximising the boost means minimising the two
shortfalls there, and setting the derivative with respect to $p$ to zero,

$$
\frac{r_1}{K_2}e^{-2r_1p/\alpha}=\frac{r_2}{K_1}e^{-2r_2(1-p)/\alpha}
$$

(the common factor $K_2-K_1$ cancels). Taking logarithms and solving for $p$,

$$
\boxed{\ p_{\rm opt}\;\simeq\;\frac{r_2}{r_1+r_2}
-\frac{\alpha_c}{2\,(r_1+r_2)}\ln\!\left(\frac{r_2K_2}{r_1K_1}\right)\ }
\tag{7}
$$

and substituting $(6)$ makes it linear in $\delta$ as well. For the paper's
parameters $(7)$ reads $p_{\rm opt}\simeq0.800-0.208\,\alpha_c=0.800-1.200\,\delta$,
against exact values $0.7880$ at $\delta=0.01$, $0.7760$ at $0.02$ and $0.7400$ at
$0.05$ — four digits in each case.

The limit has a plain meaning. $p_{\rm opt}\to r_2/(r_1+r_2)$ says
$p/(1-p)\to r_2/r_1$, i.e. the two dwell times are in *inverse* proportion to the
growth rates. Equivalently $r_1\times(\text{dwell in }1)=r_2\times(\text{dwell in
}2)$: each environment gets the same number of *its own* relaxation times, which
is exactly what makes the prey fall equally short of both capacities.

One caveat worth stating in the paper: as $\delta\to0$ this optimum becomes very
shallow, because the leading boost is $p$-independent. At $\delta=0.001$, every
duty cycle from $p=0.2$ to $0.8$ gives the same $\alpha_c$ to four digits; at
$\delta=0.05$, $p=0.2$ already costs 43% more than the optimum; at $\delta=0.1$
it fails outright. **The duty cycle matters more, not less, as the environments
get more hostile.**

### Large hostility: a ceiling, and a square-root divergence

The boost cannot exceed its fast-switching ceiling, so there is a largest
rescuable hostility,

$$
\delta_{\max}=\max_p\left(\frac{\bar r(p)}{\bar c(p)}-pK_1-(1-p)K_2\right),
$$

purely geometric. For the paper's parameters $\delta_{\max}=3-2\sqrt2=0.17157$.
Near it, the boost approaches its ceiling like $1/\alpha^2$, so $(5)$ gives

$$
\boxed{\ \alpha_c\;\propto\;\frac{1}{\sqrt{\delta_{\max}-\delta}}\ }
\tag{8}
$$

Numerically $\alpha_c\sqrt{\delta_{\max}-\delta}=0.238,\,0.250,\,0.260,\,0.2637,\,
0.2642$ at $\delta=0.150,\,0.160,\,0.168,\,0.1712,\,0.17156$ — converging, and the
fitted exponent is $0.501$.

In this limit the duty cycle tends to the appendix's fast-switching optimum,
$p^\lambda_{\rm opt}=0.5858$, since $(5)$ is being solved right at the ceiling of
the boost. Numerically $p_{\rm opt}=0.5859$ at $\delta=0.1715$.

### Summary of the scaling

As $\delta$ runs from $0$ to $\delta_{\max}$:

$$
\alpha_c:\quad \frac{2\delta}{\left(\frac{K_1}{r_1}-\frac{K_2}{r_2}\right)\ln\frac{K_2}{K_1}}
\;\longrightarrow\;\frac{\text{const}}{\sqrt{\delta_{\max}-\delta}},
\qquad
p_{\rm opt}:\quad \frac{r_2}{r_1+r_2}\;\longrightarrow\;p^\lambda_{\rm opt} .
$$

For the paper's parameters: $\alpha_c$ from $5.77\,\delta$ to a divergence at
$\delta=0.1716$, and $p_{\rm opt}$ from $0.800$ down to $0.586$.

| $\delta$ | $\alpha_c$ | $\alpha_c/\delta$ | $p_{\rm opt}$ | $(7)$ |
|---|---|---|---|---|
| 0.01 | 0.0577 | 5.771 | 0.7880 | 0.7880 |
| 0.02 | 0.1154 | 5.771 | 0.7760 | 0.7760 |
| 0.05 | 0.2901 | 5.803 | 0.7400 | 0.7397 |
| 0.10 | 0.6527 | 6.527 | 0.6791 | 0.6643 |
| 0.15 | 1.6205 | 10.80 | 0.6151 | — |
| 0.1712 | 13.66 | 79.8 | 0.5863 | — |

### If only one environment is gentle

The above kept the two hostilities equal. If instead $\delta_1$ is held fixed and
only $\delta_2\to0$, the first term of $(1)$ is a *weighted* average, and it can
be shrunk by pushing $p\to0$ — spending nearly all the time in the gentle
environment and visiting the hostile one in short bursts. Writing the dwell in
environment 1 as $\tau=2p/\alpha$ and taking long stays (so the prey relaxes to
$K_2$ between visits, $x_b\to K_2$, and one visit is a single step of the flow,
$1/x_a=(1-e^{-r_1\tau})/K_1+e^{-r_1\tau}/K_2$), multiplying $(1)$ by the period
gives

$$
\frac2\alpha\lambda
=\underbrace{\left(\frac{K_1}{r_1}-\frac{K_2}{r_2}\right)\ln\!\left(\frac{K_2}{x_a}\right)-\delta_1\tau}_{\text{what one visit is worth}}
-\underbrace{\left(\frac2\alpha-\tau\right)\delta_2}_{\text{lost while waiting}} .
$$

Maximising the first bracket over $\tau$ gives $e^{-\tau}=1/3$, i.e.
$\tau=\ln3=1.0986$, at which a visit is worth
$\tfrac12\ln\tfrac53-\tfrac1{10}\ln3=0.1456$. Setting the two brackets equal,

$$
\alpha_c=\frac{2\delta_2}{0.1456+\delta_2\ln3}\simeq13.7\,\delta_2,
\qquad
p_{\rm opt}=\frac{\alpha_c\ln3}{2}\simeq7.5\,\delta_2 ,
$$

against $13.730\,\delta_2$ and $7.548\,\delta_2$ from the exact solution at
$\delta_2=10^{-4}$. So $\alpha_c$ is again linear in the small hostility, but with
a different slope, and now $p_{\rm opt}\to0$ instead of $r_2/(r_1+r_2)$: the
visits stay $\ln3$ long and it is the waiting time between them that grows. The
mirror case ($\delta_1\to0$ at fixed $\delta_2$) gives visits of length
$\tfrac14\ln19=0.736$, $\alpha_c\simeq8.1\,\delta_1$ and $p_{\rm opt}\to1$.

So the rule across both cases: **$\alpha_c$ vanishes linearly in the hostility,
and the optimal duty cycle tends to a definite number that says what the best
schedule looks like** — comparable dwells when the two environments are equally
hostile, brief bursts when one is much gentler.

---

## 4. The capacity separation

For completeness, the other direction of the $(\gamma,K)$ plane. It enters $(1)$
only through the boost, and it changes both factors of the boost at once. Hold the
mean capacity fixed and vary $\Delta K$.

$\ln(x_b/x_a)$ grows in proportion to $\Delta K$ — by $(3)$ the cycle sits at
fixed fractions of the interval between $1/K_1$ and $1/K_2$, so stretching that
interval at a fixed rate stretches the cycle with it. Meanwhile the other factor
shrinks, exactly linearly:

$$
\frac{K_1}{r_1}-\frac{K_2}{r_2}
=\frac{K_1+K_2}{2}\left(\frac1{r_1}-\frac1{r_2}\right)
-\frac{\Delta K}{2}\left(\frac1{r_1}+\frac1{r_2}\right),
$$

reaching zero at $\Delta K=(K_1+K_2)(r_2-r_1)/(r_2+r_1)$, which is $1.8$ for the
paper's mean capacity and rates. There the two environments have equal $K/r$ and,
by $(2)$, the prey's fall earns exactly what its rise costs.

The product of the two factors is therefore a downward parabola in $\Delta K$
with roots at $0$ and at $1.8$, so the boost is largest — and $\alpha_c$
smallest — near the midpoint $\Delta K\simeq0.9$. Exactly, the minimum is at
$\Delta K=0.939$ (the difference is the higher-order terms in $\Delta K$), so the
paper's $\Delta K=1$ sits $0.7\%$ above the lowest achievable $\alpha_c$. With
$\delta=0.1$ the predator can be rescued only for $0.36<\Delta K<1.53$.

**The figure.** [`../plots/env_distance/`](../plots/env_distance/) shows both
directions at once. Environment 1 is held at the paper's values and every point
of the plane is a possible environment 2: its capacity $K_2$ across and its own
hostility $\gamma_2-K_2$ up. The left panel is $\alpha_c$ minimised over the duty
cycle, the right panel the duty cycle that achieves it; both come from $(1)$ and
$(3)$, with a bisection for the root as the only numerical step. Vertical cuts are
§3 — $\alpha_c$ falling to zero and the duty cycle sliding as the partner
approaches its own bifurcation. Horizontal cuts are §4 — nothing works at
$K_2=K_1$ or once $K_2$ reaches $K_1r_2/r_1=4$, with a best capacity in between.

---

## 5. What was checked

Running `../scripts/switching_pair.py`:

1. $(1)$ with $(3)$ against brute-force RK4 of the same switching cycle: agrees
   to $10^{-9}$ at a dozen $(\alpha,p)$, and $\alpha_c$ agrees to five digits with
   a root-find on the simulated cycle.
2. Both limits of $(1)$, and $\alpha_c=0.715987$ at $p=1/2$ against $0.716$.
3. The small-$\delta$ laws $(6)$ and $(7)$: $\alpha_c/\delta=5.7708$ against the
   predicted $5.7708$ for $\delta\le0.02$, and $p_{\rm opt}$ to four digits at
   $\delta=0.01,0.02,0.05$.
4. The large-$\delta$ law $(8)$: fitted exponent $0.501$, and
   $p_{\rm opt}\to0.5858$.
5. The burst calculation against the exact solution down to $\delta_2=10^{-4}$.
6. The full two-species flow: integrating $x$ and $\ln y$ together reproduces
   $\lambda$ to six digits.
7. Random switching with the same mean dwell times, by simulation
   (`../scripts/scan_telegraph.py`): $\alpha_c$ is about twice as large, and the
   advantage of the optimal duty cycle over $p=1/2$ is essentially unchanged — a
   factor $2.41$ against $2.58$ at $\delta_2=0.01$, $1.20$ against $1.22$ at
   $0.03$, $1.07$ against $1.10$ at $0.1$.
