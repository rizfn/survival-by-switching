# A minimal three-species *ecosystem* in which only finite-rate switching works

`scripts/minimal_ecosystem.py`, figure in `plots/minimalEcosystem/`.

A variant with a two-sided invader — one parameter fewer — is in
[`minimal_ecosystem_signflip.md`](minimal_ecosystem_signflip.md).

The old minimal example (`scripts/minimal_3species.py`) made the point with a linear vector field,
which has the fatal cosmetic flaw that its "abundances" go negative. This is the same point made
with three genuine populations. It is strictly better: everything stays positive, every term is a
recognisable ecological process, the key statement is an *exact* identity rather than an algebraic
coincidence, and the whole answer comes out in closed form. The old model turns out to be exactly
this one's linearisation.

## The equations

One resource, two consumers of it, and a two-state environment $E\in\{1,2\}$:

$$\boxed{\begin{aligned}
\dot x &= x\,(r_E - x - y - z) \\
\dot y &= y\,(x - m) \\
\dot z &= z\,(c_E\,x - d_E)
\end{aligned}}$$

* $x$ — the **resource** (a plant, a nutrient-limited alga). It grows at rate $r_E$, limits itself
  at unit strength ($-x$), and is eaten by both consumers.
* $y$ — the **resident consumer**. It converts resource to growth at unit rate and dies at rate $m$.
* $z$ — the **invader**. Same, but with an environment-dependent attack rate $c_E$ and death rate
  $d_E$.

Each species has exactly one interaction term per partner and one death (for $x$, the death is
folded into the net growth rate $r_E$). All three variables are strictly positive for all time:
each right-hand side is $(\text{variable})\times(\text{something})$, so no trajectory can cross
zero.

The environment enters in two places:

$$r_E = 1 \pm \varepsilon, \qquad c_E = 1 \pm \kappa$$

with the upper sign in environment 1. So environment 1 is the **productive** one (more resource
growth) *and* the one in which the invader forages well. Read $\varepsilon$ as "how much the weather
swings primary production" and $\kappa$ as "how much the weather swings the invader's activity".
Units of time and of resource are already used up: the mean of $r$ is $1$ and the resource's
self-limitation coefficient is $1$.

The last parameter is the invader's death rate, which we set to

$$d_E = c_E\,m + \delta .$$

That looks tuned, and it is: it is exactly the premise this whole project works under — *the invader
loses, by the same amount $\delta$, in each fixed environment*. Section 4 shows what it buys and
section 9 shows that nothing qualitative depends on it. It is easier to read in the equivalent form

$$h_E(x) \;\equiv\; c_E x - d_E \;=\; c_E\,(x-m) \;-\; \delta ,$$

"the invader's per-capita growth rate, measured from the resource level $m$ that the resident
maintains".

Four numbers in total: $\varepsilon, m, \kappa, \delta$.

## 1. A fixed environment: where everything sits

Set $z=0$ (the invader is rare — see section 8) and look for a steady state of the residents with
both alive. From $\dot y = 0$ with $y>0$:

$$x - m = 0 \quad\Longrightarrow\quad x^\star = m .$$

That is the whole trick, and it is worth pausing on. The resource's steady level is set **by the
consumer's death rate alone**. Nothing else in the model appears. Then from $\dot x=0$ with $x>0$:

$$r_E - x^\star - y^\star = 0 \quad\Longrightarrow\quad y^\star_E = r_E - m .$$

So

$$(x^\star, y^\star) = (m,\; 1+\varepsilon-m) \ \text{ in env 1}, \qquad
(m,\; 1-\varepsilon-m) \ \text{ in env 2}.$$

**The environment moves the consumer and not the resource.** Enriching the system ($r$ up) buys the
consumer more biomass and leaves the resource exactly where it was — the familiar statement that a
consumer with a fixed death rate exerts top-down control on its resource. Both residents are
feasible in both environments provided $m < 1-\varepsilon$.

Is that state stable, and does the pair oscillate on the way in? Linearise. Write $x = m+u$,
$y = y^\star_E + v$ and drop products of small quantities:

$$\dot u = (m+u)\big(r_E - m - u - y^\star_E - v\big) \approx m\,(-u - v),$$
$$\dot v = (y^\star_E + v)\,u \approx y^\star_E\,u .$$

So near the equilibrium

$$\frac{d}{dt}\begin{pmatrix}u\\v\end{pmatrix} = J\begin{pmatrix}u\\v\end{pmatrix},
\qquad J = \begin{pmatrix}-m & -m\\ y^\star & 0\end{pmatrix}.$$

Its trace is $-m<0$ and its determinant is $m y^\star>0$, so the state is always stable. The
eigenvalues are

$$\alpha_\pm = -\frac{m}{2} \pm i\,\omega,\qquad \omega = \sqrt{m y^\star - \tfrac{m^2}{4}},$$

complex whenever $m < \tfrac45 r_E$. So the residents are a **damped oscillator**: decay rate $m/2$,
ringing frequency $\omega$, and undamped natural frequency

$$\omega_0 = \sqrt{m\,y^\star} = \sqrt{m(r_E-m)} .$$

Remember these three numbers; the answer is a resonance and they are what it resonates with.

## 2. Why the invader loses in either fixed environment

The invader grows when $c_E x > d_E$, i.e. when the resource exceeds its break-even level

$$R^\star_E = \frac{d_E}{c_E} = m + \frac{\delta}{c_E} .$$

The resident's break-even level is $R^\star_y = m$. Since $\delta>0$,

$$R^\star_1 = m + \frac{\delta}{1+\kappa} \;>\; m, \qquad
R^\star_2 = m + \frac{\delta}{1-\kappa} \;>\; m .$$

This is the textbook $R^\star$ rule: **the consumer that can persist on the least resource wins, and
it wins by drawing the resource down to a level on which the other one starves.** The resident holds
$x = m$, which is below both of the invader's requirements, so in either fixed environment

$$h_E(m) = -\delta < 0$$

and the invader dies at rate $\delta$. Both environments, the same rate — that is what the choice
$d_E = c_E m + \delta$ means.

## 3. The pinning identity: the resident fixes the resource's *average*

Now switch the environment periodically: hold environment 1 for $pT$, then environment 2 for
$(1-p)T$, repeat. Suppose the residents settle onto a cycle of period $T$ (they do; see section 7).

Take the resident's own equation and divide by $y$:

$$\frac{d}{dt}\ln y = x - m .$$

Integrate over exactly one period. The left side is $\ln y(T) - \ln y(0) = 0$, because $y$ is
periodic. Therefore

$$\int_0^T \big(x(t)-m\big)\,dt = 0
\qquad\Longleftrightarrow\qquad
\boxed{\ \langle x\rangle = m\ }$$

where $\langle\cdot\rangle$ is the time average over the cycle. **Exactly**, for every period, every
duty cycle, every $\varepsilon$ — and no linearisation. The resource can swing as wildly as it likes;
its mean is nailed to the resident consumer's death rate.

Two remarks. First, the identity never used the $x$ equation, so it survives any modification of it —
including keeping the $-z$ term, so it holds even when the invader is *not* rare. Second, this is why
the invader cannot win on the mean: the only currency it has left is *timing*.

It is worth recording the same identity split by environment. Let $\langle\cdot\rangle_E$ be the
average over the environment-$E$ stretches, and $u = x-m$. Then $\langle u \rangle = 0$ reads

$$p\,\langle u\rangle_1 + (1-p)\,\langle u\rangle_2 = 0 . \tag{3.1}$$

A resource surplus while environment 1 acts is paid for, exactly, by a deficit while environment 2
acts.

## 4. Infinitely fast switching is worthless — at *every* duty cycle

In the fast limit, the residents cannot follow the flicker and feel only the time-averaged field.
Because the environment only enters the $x$ equation through $r$, averaging is trivial:

$$\dot x = x(\bar r - x - y), \qquad \dot y = y(x-m), \qquad
\bar r = p\,r_1 + (1-p)\,r_2 = 1 + \varepsilon(2p-1).$$

This is the *same model* with a blended growth rate, so section 1 applies verbatim: its equilibrium
is

$$(x^\star,y^\star) = \big(m,\ \bar r - m\big).$$

**The resource sits at $m$ for every duty cycle $p$.** The set of states fast switching can reach is
the vertical segment $x=m$, $y\in[1-\varepsilon-m,\,1+\varepsilon-m]$ — the dashed line in panel (a)
of the figure. The invader eats only the resource, so it does not care where on that segment we are.
Its growth rate in the fast limit is the average of $h_E$ evaluated at $x=m$:

$$\Phi(p) = p\,h_1(m) + (1-p)\,h_2(m) = p(-\delta) + (1-p)(-\delta) = -\delta .$$

$$\boxed{\ \Phi(p) = -\delta \quad \text{for every } p \in [0,1].\ }$$

Not "fast switching is a bit worse" — fast switching is worth **exactly nothing**, at any duty cycle,
for any $\varepsilon,\kappa,\delta$. Verified numerically in the script to $10^{-10}$ (it is exact
algebra).

## 5. What a finite-rate cycle buys: a covariance

Now the same calculation on a cycle of period $T$. Let $c(t)$ be the attack rate the invader actually
experiences — $c_1$ during environment-1 stretches, $c_2$ during environment-2 stretches. Then

$$\lambda(T,p) \;=\; \Big\langle \frac{d\ln z}{dt}\Big\rangle
\;=\; \big\langle\, c(t)\,\big(x(t)-m\big)\,\big\rangle - \delta .$$

Use the definition of covariance, $\langle AB\rangle = \langle A\rangle\langle B\rangle +
\mathrm{Cov}(A,B)$, on the first term:

$$\big\langle c\,(x-m) \big\rangle = \langle c\rangle\,\underbrace{\langle x-m\rangle}_{=\,0 \text{ by (3)}} + \mathrm{Cov}\big(c,\,x\big) = \mathrm{Cov}(c,x).$$

The pinning identity has killed the mean term outright. Writing $c(t) = 1 + \kappa\sigma(t)$ with
$\sigma = \pm1$ the environment indicator,

$$\boxed{\ \lambda(T,p) \;=\; \mathrm{Cov}\big(c,x\big) - \delta \;=\; \kappa\,\mathrm{Cov}\big(\sigma,x\big) - \delta\ } \tag{5.1}$$

exact, nonlinear, no approximation anywhere. Compare with $\Phi(p)=-\delta$: **the entire benefit of
switching at a finite rate is the covariance between the environment and the resource.** The invader
does not need more food on average — it cannot have more food on average. It needs the food to arrive
*while it is the better forager*.

Using (3.1), the covariance has an even more concrete form. Since $\langle\sigma\rangle = 2p-1$ and
$\langle x\rangle = m$,

$$\mathrm{Cov}(\sigma,x) = \langle \sigma u\rangle = p\langle u\rangle_1 - (1-p)\langle u\rangle_2
\overset{(3.1)}{=} 2p\,\langle u\rangle_1,$$

$$\boxed{\ \mathrm{Cov}(\sigma,x) = 2p\,\big(\langle x\rangle_1 - m\big)\ }$$

— twice the duty cycle, times the average resource *surplus* during the good environment. At the
optimum found below, $\langle x\rangle_1 - m = 0.190$, i.e. the resource runs $76\%$ above its pinned
mean while the invader is active.

This is the mechanism known in coexistence theory as the environment–competition covariance (the
$\Delta(EC)$ term, the storage effect's engine). What is unusual here is that it appears alone: the
mean-density term is not small, it is exactly zero by (3), and the fast-switching term is not small,
it is exactly zero by (4).

## 6. Both limits give nothing, so the optimum is at intermediate $T$

$\mathrm{Cov}(\sigma,x)\to 0$ as $T\to0$: the residents cannot respond to a flicker, $x$ becomes
constant, and a constant has zero covariance with anything.

$\mathrm{Cov}(\sigma,x)\to 0$ as $T\to\infty$: each dwell is long enough for the residents to relax
onto that environment's equilibrium and *wait* there. But that equilibrium has $x = m$ in **both**
environments (section 1), so $x-m$ is non-zero only during the transients, a fixed $O(1/m)$ slice of
an ever-longer period. The covariance decays like $1/T$.

Slow switching fails for the same reason fast switching does, and for a specifically ecological
reason: the resource's equilibrium does not move when the environment changes, only the consumer's
does. Something must happen *in between*, and section 7 says what.

## 7. The linear theory: it is a driven damped oscillator, and it resonates

Take $\varepsilon$ small and linearise about the averaged fixed point $(m,\bar r - m)$. Put
$x = m+u$, $y = \bar r - m + v$, and split the growth rate into its mean and its swing,
$r_E = \bar r + \varepsilon\tilde\sigma_E$ with

$$\tilde\sigma_1 = 2(1-p), \qquad \tilde\sigma_2 = -2p$$

(so that $p\tilde\sigma_1 + (1-p)\tilde\sigma_2 = 0$; indeed
$\tilde\sigma = \sigma - \langle\sigma\rangle$ exactly). Then, as in section 1 but keeping the
forcing,

$$\dot u = m\big(\varepsilon\tilde\sigma(t) - u - v\big), \qquad \dot v = \bar y\,u,
\qquad \bar y \equiv \bar r - m .$$

Differentiate the first and substitute the second:

$$\ddot u = -m\dot u - m\dot v + m\varepsilon\dot{\tilde\sigma}
= -m\dot u - m\bar y\,u + m\varepsilon\dot{\tilde\sigma},$$

$$\boxed{\ \ddot u + m\,\dot u + m\bar y\,u \;=\; m\varepsilon\,\dot{\tilde\sigma}(t)\ } \tag{7.1}$$

A damped harmonic oscillator in the resource deviation: natural frequency $\omega_0=\sqrt{m\bar y}$,
damping coefficient $m$, ringing frequency $\omega = \sqrt{m\bar y - m^2/4}$. The forcing is the
*derivative* of a square wave — that is, an impulse of strength $\pm2m\varepsilon$ delivered to
$\dot u$ at every environment switch. **The environment kicks the resource once per switch and the
predator–prey pair rings.**

Everything follows from (7.1).

**Where the peak is.** $\tilde\sigma$ is a square wave of period $T$; its fundamental sits at
frequency $2\pi/T$. Resonance is when that matches the oscillator, $2\pi/T = \omega_0$:

$$\boxed{\ T^\star \simeq \frac{2\pi}{\omega_0} = \frac{2\pi}{\sqrt{m(1-m)}}\ }$$

(at $p=\frac12$, where $\bar y = 1-m$). For $m=1/4$ this is $14.51$; the measured optimum of the full
nonlinear model is $15.80$, and at $p=\frac12$ it is $15.59$. So the best switching period is the
predator–prey cycle period — *slow* switching, several consumer generations per environment.

**How big the peak is.** Read the transfer function of (7.1) at a driving frequency $\nu$:

$$\frac{\hat u}{\hat{\tilde\sigma}} = \frac{m\varepsilon\,(i\nu)}{-\nu^2 + im\nu + m\bar y}.$$

At resonance, $\nu = \omega_0$ and $\nu^2 = m\bar y$, so the two real parts of the denominator cancel
and it reduces to $im\omega_0$:

$$\left.\frac{\hat u}{\hat{\tilde\sigma}}\right|_{\nu=\omega_0}
= \frac{m\varepsilon\,i\omega_0}{i m \omega_0} = \varepsilon .$$

**The damping cancels exactly.** At resonance the resource tracks the environment with gain
$\varepsilon$ and zero phase lag, no matter how strongly damped the pair is. A square wave of unit
amplitude has fundamental $\frac{4}{\pi}\sin(\nu t)$, so $u \approx \varepsilon\frac4\pi\sin(\nu t)$
in phase with $\tilde\sigma$, and

$$\max_T \mathrm{Cov}(\sigma,x) = \langle \tilde\sigma u\rangle
\approx \varepsilon\Big(\frac4\pi\Big)^2\big\langle \sin^2\big\rangle
= \boxed{\ \frac{8\varepsilon}{\pi^2} = 0.8106\,\varepsilon\ }$$

Combining with (5.1), the invader is rescued when

$$\boxed{\ \delta \;<\; \frac{8}{\pi^2}\,\kappa\,\varepsilon \;\approx\; 0.81\,\kappa\varepsilon\ }$$

and $m$ has dropped out. For $\kappa=\tfrac12,\varepsilon=\tfrac15$ this predicts $\delta<0.0811$;
the measured threshold is $0.0771$, i.e. $5\%$ high. The prediction needs the response to be small
compared with the resource level itself, $\varepsilon \lesssim m$; when $\varepsilon \gg m$ the
resource cannot swing by $\varepsilon$ (it would go negative) and the nonlinearity caps the
covariance well below $8\varepsilon/\pi^2$ — measured ratios to the prediction: $0.997$ at
$(m,\varepsilon)=(0.25,0.05)$, $0.884$ at $(0.25,0.2)$, $0.119$ at $(0.02,0.2)$.

**The full closed form.** Solving (7.1) over one cycle rather than keeping only the fundamental gives
the whole curve. At $p=\frac12$, with $\alpha = -\frac m2 + i\omega$ the eigenvalue from section 1,

$$\boxed{\ G(T) \;\equiv\; \mathrm{Cov}(\sigma,x)\big|_{\text{linear}} \;=\;
\frac{2\varepsilon m}{\omega}\ \mathrm{Im}\!\left[\frac{\tanh u}{2u}\right],
\qquad u = \frac{\alpha T}{4}\ }$$

*Derivation.* Write the linear system as $\dot w = J(w - w_E)$ with $w=(u,v)$ and
$w_E = (0,\varepsilon\tilde\sigma_E)$, so the two environments share one matrix and differ only in
where their fixed point sits — a displacement of $2\varepsilon$ along the $v$ axis. Over a dwell $s$
the flow is affine, $w \mapsto w_E + e^{Js}(w-w_E)$, and the cycle is that map's fixed point. At
$p=\frac12$ (so $s=T/2$, $\tilde\sigma_{1,2}=\pm1$) the cycle is antisymmetric under
$w\to-w$ combined with $1\leftrightarrow2$, hence $w_0 = -\big(w_1 + e^{Js}(w_0-w_1)\big)$, giving

$$w_0 - w_1 = -2(I+e^{Js})^{-1}w_1 .$$

The environment-1 average is $\langle w\rangle_1 = w_1 + M\,(w_0-w_1)$ with
$M = \frac1s\int_0^s e^{Jt}dt = \frac1s J^{-1}(e^{Js}-I)$, and antisymmetry gives
$\langle w\rangle_2 = -\langle w\rangle_1$, so $\langle\sigma u\rangle = \langle u\rangle_1$. Since
$w_1 = \varepsilon e_v$ has no $u$ component,

$$G = -2\varepsilon\,\Big[\,M\,(I+e^{Js})^{-1}\Big]_{uv}.$$

Any analytic function of a real $2\times2$ matrix with eigenvalues $\alpha,\bar\alpha$ is
$g(J) = aI + bJ$ with $b = \mathrm{Im}\,g(\alpha)/\mathrm{Im}\,\alpha$; here
$g(\alpha) = \frac{1}{s}\frac{e^{\alpha s}-1}{\alpha}\frac{1}{1+e^{\alpha s}} = \frac{\tanh(\alpha s/2)}{\alpha s}$,
and the off-diagonal entry we need is $b\,J_{uv} = -mb$. Hence
$G = 2\varepsilon m\,\mathrm{Im}[\tanh(\alpha s/2)/(\alpha s)]/\omega$, which is the box with
$s=T/2$. $\square$

Two checks and two limits:

* Against the nonlinear simulation at $m=1/4$, $p=1/2$: at $\varepsilon=0.02$ the closed form and the
  simulated cycle agree to $0.1\%$ ($0.005954$ vs $0.005949$ at $T=10$); at $\varepsilon=0.1$ to
  $3\%$; at $\varepsilon=0.5$ they part company, as they must.
* Small $T$: expanding $\tanh u/2u = \frac12(1-\frac{u^2}{3}+\dots)$ and using
  $\mathrm{Im}\,\alpha^2 = -m\omega$ gives $G \approx \varepsilon m^2T^2/48$ — **quadratic**, not
  linear, in $T$. (Checked: $2.604\times10^{-4}$ vs $2.625\times10^{-4}$ at $T=1$.) The linear term
  cancels because to first order in $T$ the resource is a symmetric triangle wave, whose mean over
  each half-period is the same.
* Large $T$: $\tanh u \to -1$ (note $\mathrm{Re}\,u<0$), so
  $G \approx \mathrm{Im}[-2/(\alpha T)]\cdot 2\varepsilon m/\omega = 4\varepsilon m/(|\alpha|^2T) = 4\varepsilon/\big((1-m)T\big)$,
  using $|\alpha|^2 = \det J = m(1-m)$. (Checked: $1.0667\times10^{-3}$ both ways at $T=1000$.)

**And this is where the old model came from.** The linearised residents are two variables obeying one
matrix $J$ with a complex pair of eigenvalues, two environments differing only by a displacement of
their fixed point, and an invader coupled to the direction *orthogonal* to that displacement. That is
precisely `minimal_3species.py`, whose answer was $\mathrm{Im}[\tanh u/(2u)]$ with $\alpha=-1+i$ —
the same function of the same variable. The linear model was right; it just was not an ecosystem.

## 8. The one approximation: the invader is rare

Everything above computes $\lambda = \langle d\ln z/dt\rangle$ along the *residents'* cycle, i.e. with
the $-z$ dropped from the $\dot x$ equation. This is exact for the question asked — "can the invader
get in from nothing?" — because $\lambda$ is then literally the Floquet exponent of the invasion
boundary $z=0$, and its sign decides whether that boundary repels. It says nothing about where the
system ends up once $z$ is large. Note that the pinning identity of section 3 does **not** need this
approximation.

The script checks the invasion criterion the honest way as well, by integrating
$d\ln z/dt = c_E x - d_E$ along the located cycle: drift $+0.027074$ against the predicted
$\lambda = +0.027082$ (panel (b), green curve — $\ln z$ ratchets up one step per cycle).

## 9. Results at $\varepsilon=\tfrac15,\ m=\tfrac14,\ \kappa=\tfrac12,\ \delta=\tfrac1{20}$

| quantity | value |
|---|---|
| resource level in either fixed environment | $x^\star = m = 0.25$ |
| consumer level | $y^\star = 0.95$ (env 1), $0.55$ (env 2) |
| invader's requirement | $R^\star_1 = 0.2833$, $R^\star_2 = 0.35$ (resident's: $0.25$) |
| growth rate in either fixed environment | $-\delta = -0.05$ |
| growth rate under *any* fast switching | $-0.05$ (exactly, all $p$) |
| best finite-rate cycle | $T^\star = 15.80$, $p^\star = 0.405$ |
| $\mathrm{Cov}(\sigma,x)$ there | $0.1542$ |
| **growth rate there** | $\boldsymbol{\lambda = +0.0271}$ |
| $T^\star$ in units of $2\pi/\omega_0$ | $1.09$ |
| rescue threshold (measured) | $\delta < 0.0771$ |
| rescue threshold ($8\kappa\varepsilon/\pi^2$) | $\delta < 0.0811$ |
| population range on the cycle | $x\in[0.074,\,0.582]$, $y\in[0.355,\,1.211]$ |

The populations stay a long way from zero, so this is a cycle a real community could sit on rather
than a near-extinction excursion. Raising $\varepsilon$ makes the effect stronger and the excursion
deeper — at $\varepsilon=0.5$ the covariance doubles to $0.31$ but the resource dips to $x=0.005$,
which no stochastic system would survive. $\varepsilon\lesssim m$ is both the honest-ecology regime
and the regime where the closed form works.

**Verification, all in the script's output:** $\langle x\rangle - m$ on the located cycle is
$\le10^{-13}$; equation (5.1) matches direct integration of $d\ln z/dt$ to $10^{-13}$; $\Phi(p)=-\delta$
to $10^{-10}$ at seven duty cycles; the closed form matches the nonlinear cycle to $0.1\%$ at
$\varepsilon=0.02$; both asymptotic limits match to three digits.

**What the tuning $d_E = c_Em+\delta$ is and is not doing.** Repeat section 5 with $d_1,d_2$ free.
Define $-\delta_E = h_E(m) = c_Em-d_E$, so $h_E(x) = c_E(x-m)-\delta_E$. Then the same two lines give

$$\lambda(T,p) = \mathrm{Cov}(c,x) - \big[p\delta_1 + (1-p)\delta_2\big]
= \Phi(p) + \mathrm{Cov}(c,x), \qquad
\Phi(p) = -\big[p\delta_1+(1-p)\delta_2\big].$$

So for *any* parameters: (i) the finite-rate gain over the fast limit is exactly the
environment–resource covariance, and (ii) $\Phi$ is **linear** in $p$, hence maximised at $p=0$ or
$p=1$ — fast switching is never better than just staying in the better environment. Setting
$\delta_1=\delta_2$ only flattens that line so the statement can be made in its sharpest form
("*every* duty cycle gives exactly $-\delta$") instead of its general one ("no duty cycle beats not
switching").

## 10. Summary

$$\begin{array}{ll}
\text{the resident pins the resource:} & \langle x\rangle = m \ \text{ exactly, on any cycle}\\
\text{so fast switching gains nothing:} & \Phi(p) = -\delta \ \text{ for all } p\\
\text{and finite rate gains a covariance:} & \lambda = \kappa\,\mathrm{Cov}(\sigma,x) - \delta\\
\text{which resonates with the pair:} & T^\star = 2\pi/\sqrt{m(1-m)},\quad
\mathrm{Cov} \to 8\varepsilon/\pi^2\\
\text{giving a closed-form threshold:} & \delta < 8\kappa\varepsilon/\pi^2
\end{array}$$

Three ODEs, four parameters, no negative populations, and one sentence: *a species whose activity
tracks the environment can invade a community that excludes it in every constant environment and
under every fast alternation, provided the environment turns over at the resident community's own
oscillation period — because then, and only then, is the food abundant while the invader is active.*
