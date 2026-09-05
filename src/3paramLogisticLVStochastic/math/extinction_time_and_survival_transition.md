# What kind of transition is the survival transition? Barrier height, scaling, and the thermodynamic limit

This note is the single home for "what kind of transition is the survival
transition." It explains, carefully:

1. what the **barrier height** $\Delta$ is, and why it is *not* a property of $\alpha$;
2. what **"scaling"** means and why it (not the shape of $S(t)$) is where the transition lives;
3. what the **thermodynamic limit** is here (it is *not* the number of simulations);
4. whether the **central limit theorem** is even legitimate, given the randomness is only in the switch times (§1.5);
5. how the transition is a genuine **critical point** with an **order parameter** (§7.5), what **universality class** it sits in (§9), and how the percolation-style "always dies / always survives" dichotomy is recovered in the continuum limit (§5.5).

The companion derivation of $\lambda(\alpha)$ and $\alpha_c$ lives in `stochastic.md`;
this note assumes only that there are two environments and a critical switching
rate $\alpha_c\approx1.554$.

**Notation.** $T$ is reserved for the deterministic switching *period* and
$\tau_A,\tau_B$ for the stochastic *dwell* times. The quantity of interest here is
the **mean extinction (escape) time** — the mean first-passage time of $\log y$ to
the barrier — which we write $\bar{t}_{\mathrm{ext}}$ to avoid any clash.

---

## 1. The object that matters: $\log y$ is a biased random walk

On the edge of extinction ($y\to 0$) the prey no longer feels the predator, so the predator's log-abundance is a pure running integral of its instantaneous growth rate:

$$
\log y(t) \;=\; \log y_0 \;+\; \int_0^t \big(x(s)-\gamma(s)\big)\,ds .
$$

The integrand is a **stationary random process**: one weakly-correlated "kick" per switching cycle. Summing many such kicks, the central limit theorem says $\log y(t)$ behaves like a **random walk with drift and diffusion**:

$$
\boxed{\;\log y(t) \;\approx\; \log y_0 \;+\; \lambda\,t \;+\; \sqrt{V\,t}\;\xi\;}
$$

- **drift** $\lambda = \lambda(\alpha)$ is the invasion exponent (the long-run growth rate of the predator). This is exactly the quantity whose zero defines $\alpha_c$: $\lambda(\alpha_c)=0$.
- **diffusion rate** $V$ is the variance of $\log y$ accumulated per unit time, $\mathrm{Var}[\log y(t)] = V\,t$. Measured directly from the model: $V\approx 0.039$ for all three $\alpha$ near $\alpha_c$.
- $\xi$ is a unit Gaussian.

I measured the drift directly:

| $\alpha$ | regime | $\lambda$ (drift / time) | $V$ (diffusion / time) |
|---|---|---|---|
| 1.245 | sub-critical | $-0.0086$ | 0.039 |
| 1.557 | critical | $+0.0002$ | 0.039 |
| 1.868 | super-critical | $+0.0071$ | 0.038 |

So the only difference between the three runs is the **sign of a tiny drift** on top of a much larger diffusion.

---

## 1.5 Is the central limit theorem legitimate here? (Is it really diffusive?)

A sharp objection: the CLT is for sums of *many* random variables, but here the
only randomness is the *timing of the switches*. Can we really call $\log y(t)$
diffusive — and in particular claim Brownian $t^{-1/2}$ behaviour at $\alpha_c$?

**Yes, and the relevant sum is over switching cycles, not over a continuum.** Write
the integral in §1 as a sum of per-cycle increments. Cycle $k$ (one $A$-dwell plus
one $B$-dwell) changes the log-abundance by

$$
\Xi_k \;=\; \int_{\text{cycle }k}\!\big(x(s)-\gamma(s)\big)\,ds
\;=\;\sum_{E\in\{A,B\}}\Big[(K_E-\gamma_E)\,\tau_E - \tfrac{K_E}{r_E}\ln\tfrac{x_{\text{end}}}{x_{\text{start}}}\Big]_k ,
$$

using the integral identity of `stochastic.md`. Then

$$
\log y(t) - \log y_0 \;=\; \sum_{k=1}^{n(t)} \Xi_k , \qquad n(t)\approx \tfrac{\alpha}{2}\,t .
$$

So over a time $t$ there are $n(t)\sim \alpha t/2 \to\infty$ terms — the sum *is*
long. Each $\Xi_k$ is random because both dwell times $\tau_{A},\tau_{B}\sim\mathrm{Exp}(\alpha)$
and the prey state it acts on are random. For the CLT we need two properties, and
both hold:

1. **Finite variance.** $\Xi_k$ is dominated by the $(K_E-\gamma_E)\tau_E$ terms,
   linear in exponential dwell times, which have finite mean and variance. The
   logarithmic terms are *bounded* (the prey stays trapped in $[K_1,K_2]$, so
   $\ln(x_{\text{end}}/x_{\text{start}})$ cannot diverge even for a very long
   dwell). Hence $\mathrm{Var}(\Xi_k)<\infty$.
2. **Weak (summable) correlations.** The prey density at the start of successive
   cycles follows the random map $x_b\mapsto x_b'$ of `stochastic.md`. Both logistic
   flows are *contractions* toward their fixed points, so this is an iterated random
   contraction: it has a unique stationary density and **forgets its past
   geometrically** (exponentially decaying correlations). Consecutive increments
   are therefore correlated only over $O(1)$ cycles.

A stationary sequence with finite variance and summable correlations obeys the
**central limit theorem for weakly dependent sequences** (equivalently, the
Markov-chain / functional CLT, Donsker's theorem for mixing sequences). Hence

$$
\log y(t)\;\approx\;\log y_0 + \lambda\,t + \sqrt{V\,t}\;\xi,\qquad
\lambda=\frac{\mathbb{E}[\Xi]}{\mathbb{E}[\tau_A+\tau_B]},\quad
V=\frac{1}{\mathbb{E}[\tau_A+\tau_B]}\Big(\mathrm{Var}(\Xi)+2\!\sum_{m\ge1}\mathrm{Cov}(\Xi_0,\Xi_m)\Big).
$$

This is exactly the Furstenberg/Lyapunov picture for products of random maps: the
mean gives the Lyapunov exponent $\lambda$, and its fluctuations are Gaussian with
a **long-run (Green–Kubo) variance** $V$ that *includes* the inter-cycle
correlations — not just the single-cycle variance. (This is why the crude
single-cycle estimate of $V$ used for the numbers above is only approximate; it
ignores the $\mathrm{Cov}$ terms. It does not change that $0<V<\infty$.)

Two consequences:

- The discreteness of switch events is irrelevant — what matters is that there are
  many weakly-correlated, finite-variance increments. So the diffusive scaling, and
  the **$t^{-1/2}$ survival at $\alpha_c$**, are on solid ground.
- The CLT only controls the *typical* (Gaussian core) fluctuations. Crossing a
  barrier $\Delta$ that is many standard deviations away (§3) is a *large
  deviation*, governed by the tails of $\Xi_k$, not the CLT — which is precisely why
  the escape time is exponential/activated rather than naively diffusive away from
  criticality.

---

## 2. The barrier height $\Delta$ (and why there are many of them at one $\alpha$)

"Extinction" in the simulation does **not** mean $y=0$ exactly (in log-space that is $-\infty$ and is never reached in finite time). It means $y$ has fallen below a chosen threshold $y_{\mathrm{ext}}$. In log-space the walk starts at $\log y_0$ and dies when it first reaches $\log y_{\mathrm{ext}}$. The distance it must fall is the **barrier height**:

$$
\boxed{\;\Delta \;=\; \log\!\frac{y_0}{y_{\mathrm{ext}}}\;}
$$

This is the key point you asked about:

- **$\Delta$ is set by the *initial condition* $y_0$ and the *extinction threshold* $y_{\mathrm{ext}}$ — both of which are modelling choices.** It has nothing to do with $\alpha$.
- That is why, **for a single fixed $\alpha$, I produced many barrier heights**: I held $\alpha$ fixed and swept $y_{\mathrm{ext}}$ ($10^{-1},10^{-2},\dots,10^{-5}$). Each value of $y_{\mathrm{ext}}$ is a different barrier $\Delta=\log(y_0/y_{\mathrm{ext}})$.

**Why $y_{\mathrm{ext}}$ is physically meaningful and not arbitrary.** In a real population, "extinct" means *one individual left*. If the carrying number of individuals is $N$ (the system size), then one individual corresponds to a density $y_{\mathrm{ext}}\sim 1/N$. Hence

$$
\Delta \;=\; \log\frac{y_0}{y_{\mathrm{ext}}} \;\sim\; \log\!\big(N\,y_0\big)\;\approx\;\log N .
$$

So **deeper barrier $\Longleftrightarrow$ larger population**. Sweeping $y_{\mathrm{ext}}$ is sweeping the effective system size $N$.

---

## 3. First-passage: three different ways extinction happens

Extinction $=$ first time the biased random walk falls by $\Delta$. Standard first-passage theory gives three regimes, depending on the sign of the drift $\lambda$. Let $\bar{t}_{\mathrm{ext}}$ be the characteristic extinction time.

### (a) Sub-critical, $\lambda<0$ — *ballistic* descent
The walk drifts steadily downward at speed $|\lambda|$. It covers the distance $\Delta$ in

$$
\bar{t}_{\mathrm{ext}} \;\approx\; \frac{\Delta}{|\lambda|}\qquad\text{(linear in }\Delta\text{).}
$$

Extinction is "downhill" and typical. $S(t)$ has a short exponential tail.

### (b) Critical, $\lambda=0$ — *diffusive* wandering (marginal)
No drift; the walk only diffuses. The *typical* time to wander a distance $\Delta$ follows from $V\,t\sim\Delta^2$, i.e. a characteristic scale $\Delta^2/V$. But beware: at exactly $\lambda=0$ the first-passage-time distribution is heavy-tailed (survival $S(t)\sim t^{-1/2}$, density $\sim t^{-3/2}$), so its **mean is formally infinite** — the $\Delta^2$ law is the *median/typical* time, not the mean. In the simulation the critical curve is therefore best read as the **marginal separatrix**: it grows faster than any polynomial of the sub-critical kind but has not turned exponential. (Because our "critical" $\alpha=1.5565$ sits a hair above $\alpha_c$, with $\lambda\approx+2\times10^{-4}$, its mean-based $\bar{t}_{\mathrm{ext}}$ even curves slowly *upward* toward the exponential law at the largest barriers.)

This is **critical slowing down**. The $t^{-1/2}$ survival decay is the only place a power law in *time* appears, and only *exactly* at $\lambda=0$.

### (c) Super-critical, $\lambda>0$ — *activated* (Kramers) escape
The drift now pushes the walk **up, away** from the barrier. Extinction requires a *rare downward fluctuation against the drift*. The probability of ever reaching the barrier is the classic gambler's-ruin result

$$
P_{\mathrm{ext}} \;=\; e^{-2\lambda\Delta/V},
$$

so the persistence time grows **exponentially** with the barrier:

$$
\bar{t}_{\mathrm{ext}} \;\sim\; e^{\,c\,\Delta}\qquad\text{(exponential in }\Delta\text{).}
$$

Here is the table I measured ($\bar{t}_{\mathrm{ext}} = $ exposure$/$extinctions, an ensemble of 20 000, $t_{\max}=12000$, sweeping the barrier in one pass via the running minimum of $\log y$):

| $\Delta=\log(y_0/y_{\mathrm{ext}})$ | $\bar{t}_{\mathrm{ext}}$ sub (1.245) | $\bar{t}_{\mathrm{ext}}$ crit (1.557) | $\bar{t}_{\mathrm{ext}}$ super (1.868) |
|---|---|---|---|
| 5.0  | 72  | 97   | 137 |
| 7.3  | 245 | 509  | 1 723 |
| 9.6  | 492 | 1 584 | 26 745 |
| 11.9 | 756 | 3 521 | 419 903 |

Fitting the large-barrier tail ($\Delta\ge 6$):
- **sub:** linear, $\bar{t}_{\mathrm{ext}}\approx \Delta/|\lambda|$ — fitted slope $107.7$ vs $1/|\lambda|=116$, $R^2=0.998$. ✓ (polynomial)
- **super:** exponential, $\bar{t}_{\mathrm{ext}}\propto e^{c\Delta}$ — fitted $c=1.19$, $R^2=0.9997$. ✓ (Kramers / activated)
- **crit:** marginal. Neither a clean $\Delta^2$ nor exponential — the mean-based $\bar{t}_{\mathrm{ext}}$ is heavy-tailed here (see §3b), so it sits as the separatrix between the polynomial and exponential laws.

**This is what "scaling" means:** not the value of $\bar{t}_{\mathrm{ext}}$ at one point, but the *functional law* by which $\bar{t}_{\mathrm{ext}}$ grows as the barrier $\Delta$ (equivalently $\log N$) increases. The robust signature of the transition is the switch from **polynomial** growth (sub-critical) to **exponential** growth (super-critical), with the critical point as the boundary — and *that* is how you tell which phase you are in.

---

## 4. Why $S(t)$ is *always* exponential, and why there's no plateau

Two facts that look contradictory but aren't:

- **At any finite $y_{\mathrm{ext}}$ (finite $N$), everything goes extinct eventually**, and $S(t)\sim e^{-t/\bar{t}_{\mathrm{ext}}}$ in every regime. This is generic for a **zero-dimensional** (single, well-mixed) system with one absorbing state: the long-time decay is the slowest Poisson escape mode, which is exponential.

- The simple random-walk-to-one-barrier picture in §3(c) predicts a *plateau* $S_\infty = 1-e^{-2\lambda\Delta/V}>0$ above $\alpha_c$ (some walks escape to $+\infty$ and never die). The **full simulation shows no plateau** — it keeps decaying, just very slowly. Why? Because $y$ cannot run away to $+\infty$: the predator–prey feedback **caps** $y$ at a coexistence attractor. So above $\alpha_c$ the system sits in a *metastable well*, and extinction is an **activated escape** that recurs ("try, fall back to the attractor, try again"). That converts the plateau into a slow exponential with $\bar{t}_{\mathrm{ext}}\sim e^{c\Delta}$.

Both descriptions encode the same transition; the bounded one is the physically correct version. The take-away for your question *"won't everything go extinct if you wait long enough?"*: **yes, at finite $N$.** The transition is not about *whether* you go extinct, but about *how the extinction time scales with system size.*

---

## 5. The thermodynamic limit (it is **not** the number of simulations)

> Is the thermodynamic limit having the number of simulations go to infinity?

**No.** The number of trajectories in the ensemble (`n_traj`) only controls the *statistical error* on the estimate of $S(t)$. Running $10^6$ instead of $10^4$ trajectories gives you a smoother curve, but the *same* curve — it changes nothing about the physics and creates no phase transition.

The thermodynamic limit is the limit that makes the transition **sharp**, and here that is the **system-size / abundance limit**:

$$
\boxed{\;N\to\infty \quad\Longleftrightarrow\quad y_{\mathrm{ext}}\to 0 \quad\Longleftrightarrow\quad \Delta\to\infty.\;}
$$

Insert $\Delta\sim\log N$ into the scalings of §3:

| regime | $\bar{t}_{\mathrm{ext}}$ vs barrier | $\bar{t}_{\mathrm{ext}}$ vs system size $N$ | as $N\to\infty$ |
|---|---|---|---|
| sub-critical | $\Delta/\lvert\lambda\rvert$ | $\sim \log N$ | dies on any fixed timescale → **absorbing phase** |
| critical | $\Delta^2/V$ | $\sim (\log N)^2$ | marginal → **critical** |
| super-critical | $e^{c\Delta}$ | $\sim N^{c}$ | persists essentially forever → **active phase** |

So a genuine, sharp phase boundary at $\alpha_c$ appears **only as $N\to\infty$**. At any finite $N$ the crossover is smooth and $S(t)$ is exponential. This is completely standard: *a phase transition is a property of a thermodynamic limit.* What is special here is **which** limit — it is the population-size limit (how far the absorbing boundary is from the living state), not a spatial system-size limit.

---

## 5.5 The continuum limit, and the percolation-style "dies vs survives" order parameter

Two sharp objections about the thermodynamic limit, and their resolution.

**Objection A — "$\Delta$ mixes the (arbitrary, finite) initial condition with the cutoff, so the limit is not intrinsic."** Since $\Delta=\log(y_0/y_{\mathrm{ext}}) = \log N + \log y_0$ (using $y_{\mathrm{ext}}\sim1/N$), the initial condition enters only as an **$O(1)$ additive offset** $\log y_0$; the divergent part is $\log N$. An $O(1)$ shift in $\Delta$ rescales prefactors but cannot change the scaling *laws* (linear vs $\Delta^2$ vs $e^{c\Delta}$) or the exponent $\theta$. So the limit is controlled by $N$ alone, and $y_0$ is irrelevant.

(A clarification on "setting $y_{\mathrm{ext}}=0$": that sends $\Delta=\log(y_0/y_{\mathrm{ext}})\to+\infty$, **not** to a finite value. At $y_{\mathrm{ext}}=0$ "extinction" means $y$ reaching exactly $0$, which in log-space is $-\infty$ and is never attained in finite time — so the *extinction time* is no longer the right observable in that limit. The next paragraph gives the observable that is.)

**Objection B — "even taking $N\to\infty$, it seems to always die. Where is the 'always survives' phase?"** This is the heart of it. At any finite $N$, yes, $S(t)\to0$ eventually — that is the finite-size rounding. The clean "dies vs survives" dichotomy lives in the **continuum ($N\to\infty$, $y_{\mathrm{ext}}=0$) model**, but you must look at the right quantity. The escape *time* is the wrong one there (it is $+\infty$ in both phases, since $y=0$ is unreachable in finite time). The right one — the exact analogue of percolation's infinite-cluster fraction — is the **stationary predator density**

$$
\boxed{\;\rho_y \;=\; \lim_{t\to\infty}\big\langle\, y(t)\,\big\rangle \quad\text{in the continuum model.}\;}
$$

Its two phases follow directly from the sign of the drift $\lambda(\alpha)$:

- **$\alpha<\alpha_c$ ($\lambda<0$): $\rho_y=0$ — the absorbing/dead phase.** With negative drift everywhere near the boundary, $\log y \to -\infty$ as $t\to\infty$: the density decays to zero (the predator dies, asymptotically). $y=0$ is the global attractor.
- **$\alpha>\alpha_c$ ($\lambda>0$): $\rho_y>0$ — the active/alive phase.** Now $y=0$ is repelling; a coexistence attractor exists at finite density, and $\langle y\rangle$ settles to a positive stationary value. The predator survives **forever**. The probability of $\log y$ ever reaching $-\infty$ (against a positive drift) is zero — so this "survives forever" is exact, not just long-lived.

This is precisely the percolation picture you wanted: below threshold the order parameter is exactly zero; above it, it is a positive fraction of the system. And $\rho_y$ is **intrinsic** — it does not depend on $y_0$ or on any cutoff (it is a property of the attractor, reached from any initial condition in its basin). The onset is continuous: the coexistence comes in through a transcritical-type bifurcation as $\lambda$ crosses zero, so $\rho_y\to0$ continuously as $\alpha\to\alpha_c^+$ (expected mean-field $\rho_y\propto(\alpha-\alpha_c)_+$).

**How this reconciles with "it always dies" at finite $N$.** The finite-$N$ system is the rounding of this sharp picture. Above $\alpha_c$ the continuum says "live forever at density $\rho_y$"; a finite-$N$ realisation sits in that metastable state but eventually escapes across the $y_{\mathrm{ext}}\sim1/N$ cutoff, after a time $\bar{t}_{\mathrm{ext}}\sim N^{\theta}\to\infty$. So "always dies, eventually" at finite $N$ and "survives forever" at $N=\infty$ are the **same statement** read at the two ends of the limit: the survival lifetime diverges as a power of $N$ in the active phase, and only logarithmically in the absorbing phase. The order of limits is what matters — $\lim_{N\to\infty}\lim_{t\to\infty}S_N(t)$ versus $\lim_{t\to\infty}\lim_{N\to\infty}S_N(t)$ — exactly as for the absorbing-state order parameter in any finite-size scaling analysis.

> **Summary of the two order parameters.** They vanish together at $\alpha_c$ and describe the same transition from complementary angles:
> - $\rho_y$ — *static, defined directly at $N=\infty$* — the percolation analogue (dead density $0$ vs live density $>0$);
> - $\theta=\max(0,2\lambda/V)$ — *dynamic, defined via finite-$N$ scaling* (§7.5) — the rate at which the survival lifetime grows with system size.

---

## 6. Why this is not directed percolation (but the analogy is closer than it looks)

In directed percolation (DP) at the critical point, the survival probability decays as a power law $S(t)\sim t^{-\delta}$, and above criticality there is a non-zero asymptotic survival. Your intuition — "below $p_c$ it dies, above it survives, at $p_c$ a power law" — is the **infinite-system** statement. Three points reconcile it with what we see:

1. **A *finite* DP system is also exponential.** The DP power law requires the *spatial* thermodynamic limit $L\to\infty$; a finite lattice has an exponential cutoff just like ours. So "always exponential at finite size" is not special to this model.
2. **This model is zero-dimensional** (one well-mixed patch). There is no spatial length $L$. The role of the diverging variable is played by **abundance $N$** (§5). That is why the transition shows up in $\bar{t}_{\mathrm{ext}}$-vs-$\log N$ scaling rather than in a spatial correlation length.
3. **The noise is different**, so even the critical exponent differs. Our noise is *environmental / multiplicative* (it is additive in $\log y$), giving the Brownian first-passage exponent $\delta=\tfrac12$ at $\lambda=0$ — not the DP value. DP's exponents come from *demographic* $\sqrt{N}$ noise. To land in the DP universality class you would have to add demographic birth–death noise **and** spatial structure.

---

## 7. How to actually *display* the transition

Plotting $S(t)$ at fixed $y_{\mathrm{ext}}$ is the wrong diagnostic — it is exponential everywhere. Two clean diagnostics:

- **Order-parameter / scaling plot:** $\ln\bar{t}_{\mathrm{ext}}$ versus $\Delta=\log(1/y_{\mathrm{ext}})$ for the three $\alpha$ (the table in §3). The three curves fan out into a straight line of slope $\sim 1/|\lambda|$ on a log–linear barrier axis (sub), a parabola (crit), and a straight line on a *log–log-of-$\bar{t}_{\mathrm{ext}}$* axis (super). The qualitative change in slope *is* the transition.
- **Critical power law:** sit exactly at $\lambda=0$ and use a **shallow** barrier (start $y_0$ close to $y_{\mathrm{ext}}$, so the walk is in its diffusive core rather than the large-deviation tail). Then $S(t)\sim t^{-1/2}$ appears on log–log axes. With the deep barrier $\Delta\approx7.3$ used originally, this is masked by the exponential cutoff.

---

## 7.5 Is $\alpha_c$ *really* a critical point, if the crossover looks smooth?

A fair objection: if $\bar{t}_{\mathrm{ext}}(\Delta)$ deforms *continuously* from linear (sub) to exponential (super) as $\alpha$ is swept, with no jump, what is special about $\alpha_c$? Three things resolve this.

**(i) It is not a tower of increasing polynomial powers.** The asymptotic ($\Delta\to\infty$) law is *linear* for the **whole** sub-critical phase (mean first-passage time of a drift-dominated walk is exactly $\bar{t}_{\mathrm{ext}}=\Delta/|\lambda|$, independent of the diffusion), and *exponential* for the **whole** super-critical phase. In terms of the system size $N\sim e^{\Delta}$ this is the difference between

$$
\bar{t}_{\mathrm{ext}} \sim \log N \quad(\alpha<\alpha_c) \qquad\text{vs}\qquad \bar{t}_{\mathrm{ext}} \sim N^{\theta}\quad(\alpha>\alpha_c),
$$

a qualitative change (poly-logarithmic vs power-law in $N$), not a gradual increase of an exponent.

**(ii) There is a genuine non-analytic order parameter.** Define the exponential
growth rate of the escape time with system size,

$$
\theta(\alpha) \;=\; \lim_{\Delta\to\infty}\frac{\ln\bar{t}_{\mathrm{ext}}(\alpha,\Delta)}{\Delta}
\;=\; \max\!\Big(0,\ \tfrac{2\lambda(\alpha)}{V}\Big).
$$

*Where the $\max$ comes from.* Evaluate $(\ln\bar{t}_{\mathrm{ext}})/\Delta$ in each phase using the laws of §3:

$$
\text{super: } \tfrac{1}{\Delta}\ln\!\big(e^{2\lambda\Delta/V}\big)=\tfrac{2\lambda}{V},
\qquad
\text{sub: } \tfrac{1}{\Delta}\ln\!\big(\Delta/|\lambda|\big)\to 0,
\qquad
\text{crit: } \tfrac{1}{\Delta}\ln\!\big(\Delta^2/V\big)\to 0 .
$$

So the rate is $2\lambda/V$ when the drift is repelling, and $0$ otherwise (the escape time then grows only *polynomially* in $\Delta$, whose exponential rate is zero). The two branches combine to $\max(0,2\lambda/V)$.

*Why the clamp is physical, not a fudge.* A deeper barrier can only make escape *harder*, so $\bar{t}_{\mathrm{ext}}$ is non-decreasing in $\Delta$ and its growth rate cannot be negative. For $\lambda<0$ the bare gambler's-ruin exponent $2\lambda/V$ *is* negative — but it came from the eventual-extinction probability $e^{-2\lambda\Delta/V}$, which for $\lambda<0$ exceeds $1$, i.e. extinction is *certain* (probability saturates at $1$) and the time grows only polynomially. The positive part $\max(0,\cdot)$ encodes exactly that saturation.

$\theta$ is therefore **identically zero on the entire interval $\alpha\le\alpha_c$** and lifts off **continuously** for $\alpha>\alpha_c$ (the rate $\to0$ as $\lambda\to0^+$). This is precisely a continuous (second-order-like) transition with a mean-field order parameter $\theta\propto(\alpha-\alpha_c)_+$ — non-analytic at $\alpha_c$, exactly like a magnetization $M\propto(T_c-T)_+$. It is the *dynamical* twin of the static order parameter $\rho_y$ of §5.5; both vanish at $\alpha_c$. So the transition is **continuous, not discontinuous**, yet still a true critical point.

**(iii) The sharp, size-independent signature is $\lambda(\alpha)$.** The invasion exponent $\lambda(\alpha)$ is analytic and crosses zero *transversally* (nonzero slope, measured $\approx0.036$) at $\alpha_c\approx1.554$. That sign change — $y=0$ flipping from attracting ($\lambda<0$) to repelling ($\lambda>0$) — needs no barrier and no $N$; it is what *defines* $\alpha_c$. Everything else (polynomial vs exponential $\bar{t}_{\mathrm{ext}}$) follows from it.

**Why the simulation looks smooth: finite-size rounding.** At fixed finite $\Delta$ the transition is *rounded*, exactly as in any finite system. The crossover sits where $\lambda(\alpha)\,\Delta \sim \mathcal{O}(1)$, so its width in $\alpha$ shrinks as $\sim 1/\Delta \to 0$. With $\Delta\lesssim12$ and $\lambda'(\alpha_c)\approx0.036$, the window is $\Delta\alpha\sim 1/(\lambda'\Delta)\sim 2$ — i.e. *wider than the whole range we scan*, which is why the family looks like a smooth fan. The sharpness is recovered only as $\Delta\to\infty$ ($N\to\infty$), the same thermodynamic limit as in §5. This is the content of panel (b) of the critical-point figure: $\lambda(\alpha)$ and $\theta(\alpha)$ are sharp; panel (a)'s $\bar{t}_{\mathrm{ext}}(\Delta)$ family is the rounded shadow of it.

---

## 8. Universality class

The defining ingredients are: a single, well-mixed (**zero-dimensional**) variable
$y$; an **absorbing state** at $y=0$; and **multiplicative** (environmental) noise
— the noise multiplies $y$, equivalently it is *additive in $\log y$*. The control
parameter is the transverse Lyapunov exponent $\lambda(\alpha)$ of the absorbing
state, and criticality is $\lambda=0$.

This is the mean-field / zero-dimensional **multiplicative-noise absorbing-state
transition**, which in dynamical-systems language is exactly **on–off
intermittency** (Fujisaka & Yamada 1985; Platt, Spiegel & Tresser 1993). The
boundary $y=0$ is an invariant subspace; as its transverse stability $\lambda$
changes sign, $y$ alternates between long quiescent ("off") epochs hugging the
boundary and intermittent bursts ("on"). Its hallmarks all appear here:

- the order parameter ($\rho_y$ of §5.5, or equivalently $\theta$ of §7.5) vanishes **linearly**, $\propto(\alpha-\alpha_c)_+$, i.e. mean-field $\beta=1$;
- the first-passage / "laminar interval" statistics are the **universal random-walk (Sparre Andersen) ones** — at criticality survival $S(t)\sim t^{-1/2}$ and interval density $\sim t^{-3/2}$, independent of microscopic detail.

This is a **different** class from directed percolation (DP), for the reason in §6:
DP is driven by *demographic* ($\sqrt{y}$) noise, which vanishes at the absorbing
state, whereas ours is multiplicative and does not. They differ already at
mean-field level — survival decays with $\delta=\tfrac12$ here (the random-walk
value) versus $\delta=1$ for DP. Two deformations move between classes:

- adding **demographic noise** (a finite-$N$ birth–death process) restores the $\sqrt{y}$ term and pushes the transition toward **DP**;
- adding **spatial structure** (coupled patches with migration) turns $\log y$ into a fluctuating height field, and the Cole–Hopf map $h=\log y$ sends it to the **KPZ equation** — the spatial version then sits in the multiplicative-noise / KPZ-related classes (Grinstein, Muñoz & Tu), still not DP.

As it stands — one patch, environmental switching — the model sits at the
mean-field **on–off-intermittency** point. The cleanest falsifiable check of this
assignment is the **Sparre Andersen $t^{-3/2}$** law in the distribution of
extinction times at $\alpha_c$ (with a shallow barrier, in the diffusive core); it
is microscopics-independent and has not yet been measured here.

---

## 9. Scripts and figures

- `scripts/simulate_trajectories.cpp` + `scripts/plot_trajectories.py` → `plots/trajectories/logy_trajectories.{svg,pdf}`: example $\log y(t)$ random walks for the three regimes, with the extinction barrier marked (the picture of §1–3).
- `scripts/simulate_extinction_scaling.cpp` + `scripts/plot_extinction_scaling.py` → `plots/extinction_scaling/extinction_time_scaling.{svg,pdf}`: mean extinction time $\bar{t}_{\mathrm{ext}}$ vs barrier height $\Delta$ for the three regimes — the polynomial-vs-exponential diagnostic of §3/§5. The C++ scores one ensemble pass against many barrier depths at once via the running minimum of $\log y$.
- `scripts/simulate_survival.cpp` + `scripts/plot_survival_prob.py` → `plots/survival_prob/`: the raw (always-exponential) survival curves $S(t)$ at fixed barrier.
- `scripts/compute_lambda_of_alpha.py` + `scripts/plot_critical_point.py` → `plots/critical_point/critical_point_order_parameter.{svg,pdf}`: panel (a) the $\bar{t}_{\mathrm{ext}}(\Delta)$ family over a dense $\alpha$ grid (smooth, finite-$\Delta$ rounding); panel (b) the sharp signature — $\lambda(\alpha)$ crossing zero at $\alpha_c$ and the order parameter $\theta=\max(0,2\lambda/V)$ turning on (the answer to §7.5).
- `scripts/run_survival_visualizations.sh` compiles and runs all of the above for the dense $\alpha$ sweep.
