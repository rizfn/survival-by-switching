# Does switching *speed* matter more when there are more species?

With two species, switching at a finite rate can never rescue a species that infinitely fast switching
cannot. That is a theorem: the rescue function $R(x)$ settles the question, and "some switching cycle
works" turns out to be the same statement as "some duty cycle works in the fast limit".

The reason is geometric. With one resident species the environment can only drag it up and down a
line, so the trip out and the trip back cover the same points — the cycle encloses no area, and the
outcome depends only on *where* the resident goes, not on the path. Add a second resident and that
fails: the two environments push the residents along different curves, the cycle becomes a loop with
area, and the path itself starts to matter. Finite-rate switching then gets access to something the
fast limit cannot reach.

**This measures how often that actually happens, against the number of species.**

It is done **twice**, by two independent methods with different weaknesses. Both are required to give
exactly zero at two species, which is the check that neither is manufacturing the effect.

| | Model A | Model B |
|---|---|---|
| system | Lotka–Volterra communities | scale-free linear fields |
| interpretation | ecological | geometric only |
| free parameters | five | **none** |
| numerics | time stepping (RK4) | exact linear algebra |
| answer at 2 species | $0.0\%$ | $0.0\%$ |
| answer above that | rises to $\approx20\%$, or $\approx4\%$ once a coupling artifact is fixed | flat at $\approx17\%$ |

---

# Model A — Lotka–Volterra communities

`scripts/simulate_dimscan.cpp`, figure in `plots/lotkaVolterra/`.

## The equations

$n$ resident species and one invader $y$, environment $E$ flipping between 1 and 2:

$$\frac{dx_i}{dt}=x_i\Big(r_i^E-\sum_j A_{ij}^E x_j\Big),\qquad
\frac{dy}{dt}=y\Big(g^E-\sum_j c_j^E x_j\Big)$$

so the invader's per-capita growth rate while rare is $h^E(\mathbf{x})=g^E-\mathbf{c}^E\cdot\mathbf{x}$.
Total species is $n+1$, so "2 species" means one resident.

## How a system is drawn

Interaction scale $\sigma=s/\sqrt{n}$ with $s=0.9$, so the *community's* total interaction strength is
held fixed as species are added rather than each pair's. Without this, larger communities would simply
be harsher and "more species" would be confounded with "stronger interactions". Then for each pair
$i<j$:

* one number $b\sim\mathrm{Normal}(0,\sigma)$ per pair;
* $A_{ij}$ built from $+b$ and $A_{ji}$ from $-b$ — **predator–prey pairs**, which is what makes the
  resident flow spiral, and spiralling is what lets a cycle enclose area;
* each of the four entries ($A_{ij}$, $A_{ji}$, in each environment) is multiplied by $(1+\eta u)$
  with a fresh $u$ uniform on $[-1,1]$ and $\eta=0.9$. Since $|\eta u|<1$, **no interaction ever
  changes sign** between environments — only its strength;
* diagonal $A_{ii}=1$ in both environments.

Growth rates: one $\xi_i\sim\mathrm{Normal}(0,1)$ per species, then $r_i^1=1+\varepsilon\xi_i$ and
$r_i^2=1-\varepsilon\xi_i$ with $\varepsilon=0.3$, floored at $0.05$. Invader attack rates: base $c_i$
uniform on $[0.5,1.5]$, each environment's copy multiplied by $(1+\eta u)$.

## The algorithm, per system

1. **Run environment 1 alone** from all abundances at $0.1$ for $250$ time units; same for environment
   2. If either loses a resident (any $x_i<10^{-9}$) or blows up ($>10^6$), discard the system. Both
   environments must support **all** $n$ residents.
2. **Force the premise.** Set $g^E$ so the invader's growth rate at that environment's endpoint is
   exactly $-\delta_E$, with $\delta_E$ uniform on $[0.01,0.2]$. The invader therefore definitely dies
   in each environment alone — imposed algebraically, not hoped for.
3. **Test infinitely fast switching.** For 15 duty cycles $p$ from $0.05$ to $0.95$, run the
   *averaged* equations (growth rates and interactions both blended $p:1-p$) for $250$ time units and
   average the invader's growth rate over the last third. If any duty cycle exceeds $-0.003$, discard
   the system: fast switching already works, or is too close to call.
4. **Test finite-rate switching.** For the survivors: 13 periods $T$ log-spaced from $0.05$ to $40$,
   crossed with the *same* 15 duty cycles. Each run holds environment 1 for $pT$, then environment 2
   for $(1-p)T$, repeating. Discard $150$ time units as burn-in, then average over the next $80$. If
   any of the 195 protocols exceeds $+0.003$, the system counts as **rescued by finite rate only**.

Reported: step-4 successes over step-3 survivors.

## Numerical choices

* Fixed-step RK4, step $\min(0.005,\ \mathrm{dwell}/32)$, computed **separately for each dwell** so a
  lopsided duty cycle does not force tiny steps through the long half.
* Attractors are found by running long and averaging, never by eigenvalues — so limit cycles and chaos
  are handled the same way as fixed points, and nothing assumes the residents settle to a point.
* Burn-in and measurement are counted in **time**, not periods.
* The $\pm0.003$ decision margin is deliberate blunting: these averages are only accurate to about
  $10^{-3}$, so a system counts as rescued only if fast switching fails by more than the margin at
  *every* duty cycle **and** some finite period beats it by more than the margin. This makes the
  reported share a **lower bound**.
* Checkpointing is per system: each system appends one line and flushes, and re-running the same
  command resumes from what is on disk.

## Interactions must differ between environments, or the effect is exactly zero

Lotka–Volterra obeys an exact identity. On any periodic orbit each $\ln x_i$ returns to where it
started, so the time-average of its growth rate is zero:

$$p\Big(r_i^1-\sum_j A^1_{ij}m^1_j\Big)+(1-p)\Big(r_i^2-\sum_j A^2_{ij}m^2_j\Big)=0$$

with $m^E$ the average abundance during the environment-$E$ stretches. If both environments share the
same interaction matrix and the same attack rates, this pins the averaged abundances to
$\bar A^{-1}\bar r$ — **exactly the fast-switching value, for every period.** Finite-rate switching
then buys nothing, at any number of species. Hence the knob $\eta$. Measured directly:

| interaction contrast $\eta$ | $0$ | $0.5$ | $0.9$ |
|---|---|---|---|
| % rescued at 4 species | $0.0$ | $2.5$ | $7.5$ |

At $\eta=0$ the answer is exactly zero at every dimension, as the identity demands.

## Results, and the coupling artifact

| species | 2 | 4 | 6 | 8 | 10 | 12 | 14 | 16 | 18 | 20 | 22 | 25 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| invader coupling **unscaled** | $0.0$ | $3.2$ | $7.2$ | $11.5$ | $13.1$ | $13.4$ | $16.4$ | $17.6$ | $18.2$ | $18.4$ | $18.8$ | $20.5$ |
| coupling **scaled like residents** | $0.0$ | $1.2$ | $2.3$ | $4.3$ | $3.3$ | $4.5$ | $4.7$ | $4.8$ | – | – | – | – |

$\approx1200$ systems per size, so $\pm1\%$.

The first row was the original run and it is **misleading**. The resident couplings are scaled by
$1/\sqrt{n}$, but the invader's are not, so at 24 residents the invader feels couplings of $\approx1$
while the residents feel $\approx0.18$ — about $\sqrt{n}$ times stronger. The *mean* is tuned away by
$g^E$, but the **swing** is not: as the residents move around their cycle the invader's growth rate
varies by $\sum_j c_j\delta x_j$, which grows like $\sqrt{n}$ while the barrier it must clear stays at
$\delta\sim0.1$. A bigger community therefore hands the invader ever-wilder swings against an
unchanged target, which raises the rescue rate with $n$ for reasons that have nothing to do with loop
geometry.

The second row scales $c_j$ by $1/\sqrt{n}$ too. The climb collapses from $0\to20\%$ to $0\to\approx4\%$,
rising only to about 8 species and then flat. **Roughly three quarters of the apparent dimensional
trend was this artifact.**

## The best switching period does not scale

$T^*$ sits at $4$–$13$ with a median of $7.5$ at **every** size tested. Since the species' own growth
rates are of order $1$, that is *slow* switching — dwells of several generations. That fits the
mechanism: it needs the residents to have time to travel around their loop. The period grid is coarse
($\times1.75$ steps) so this is "no detectable trend", not "exactly constant".

## Weaknesses

* Five knobs ($s$, $\varepsilon$, $\eta$, the predator–prey structure, the $c$ distribution), and the
  headline number moves a lot with at least two of them.
* **Feasibility collapses with dimension**: at 25 species only $1929$ of $1.63$ million draws
  ($0.12\%$) give communities where both environments support every resident. The high-dimension
  points therefore describe an ever-rarer slice of random communities, and no amount of compute fixes
  that.
* The margin blunts small real effects into zeros; only 195 protocols are tried; only periodic
  two-state switching.

---

# Model B — scale-free geometry

`scripts/clean_dimscan.py`, figure in `plots/cleanGeometry/`. This is the same question with every
knob removed. The price is that the residents are no longer populations, just a smooth dynamical
system — which is the setting the general theory is written in, and it isolates the geometry instead
of mixing it with ecology.

## The equations

$$\dot{\mathbf{x}}=J_E(\mathbf{x}-\mathbf{K}_E),\qquad \dot y=y\,h_E(\mathbf{x}),\qquad
h_E(\mathbf{x})=\mathbf{b}_E\cdot\mathbf{x}+g_E$$

## Every scale is fixed by a symmetry rather than chosen

* **Space** — shift and rotate so $\mathbf{K}_1=\mathbf{0}$ and $\mathbf{K}_2=(1,0,\dots,0)$.
* **Time** — each $J$ is the standard Ginibre ensemble ($n\times n$ Gaussians over $\sqrt n$), shifted
  so its slowest decay rate is exactly $1$.
* **The invader** — $\mathbf{b}_E$ are random unit vectors.
* **The premise** — $g_E$ set so $h_E(\mathbf{K}_E)=-\delta$: the invader dies in each environment on
  its own, by the same amount in both.

**And $\delta$ then cancels exactly.** Since $h_E(\mathbf{x})=\mathbf{b}_E\cdot(\mathbf{x}-\mathbf{K}_E)-\delta$,
every time average of $h$ is shifted by precisely $-\delta$ regardless of $T$ and $p$, so it drops out
of the difference measured below. Verified by running $\delta=0.03,\,0.1,\,0.3$: the outputs are
identical to the last digit. **So this model has no free parameter at all** beyond the choice of matrix
ensemble. The one modelling choice hiding here is that the invader is equally doomed in both
environments; with $\delta_1\neq\delta_2$ the cancellation fails.

## What is measured

$$\text{excess}\;=\;\max_{T,p}\lambda(T,p)\;-\;\max_p\Phi(p)$$

$\lambda$ is the invader's growth rate averaged over a cycle of period $T$ with fraction $p$ in
environment 1; $\Phi$ is the infinitely-fast limit. The excess is $\ge0$ because the fast limit is one
end of the finite-rate family, and it is **exactly zero in one dimension** — that is the theorem, and
it is the calibration.

This needs no threshold, no conditioning on "fast switching fails", and no discarding: the excess is
defined for every system drawn, so no acceptance rate can bias it. There is no feasibility rejection
either.

## Both numbers are exact — no time stepping anywhere

**Fast limit.** The averaged field is $pJ_1+(1-p)J_2$; solve for its fixed point directly, skip any
$p$ where that field has no attractor, then $\Phi(p)=p\,h_1+(1-p)\,h_2$ there.

**Finite rate.** Because the fields are linear, the map "run environment 1 for $pT$, then environment 2
for $(1-p)T$" is affine, so the cycle is its fixed point, solved in one step. The growth integral
along each arc is closed form via $\int_0^s e^{Jt}dt=J^{-1}(e^{Js}-I)$. Cycles that are not attracting
(spectral radius $\ge1$) are rejected. Eigendecompositions are cached so $e^{Js}$ is cheap.

So there is **no step size, no burn-in, no run length and no integration error** — everything is at
machine precision.

## Finding the two maxima

* **Fast side**: a 401-point grid in $p$, then golden-section refinement of **every local maximum**,
  not just the best grid point.
* **Finite side**: a $34\times49$ grid in $(T,p)$ to bracket, then six sweeps of alternating
  golden-section in $\log T$ and in $p$.

The asymmetry is deliberate — the fast side is found essentially exactly, the finite side only to
grid-plus-local accuracy — so the excess is a **lower bound** and one dimension cannot come out
spuriously positive.

## Results

| species | 2 | 3 | 5 | 7 | 9 | 11 | 13 | 15 | 17 | 19 | 21 | 23 | 25 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| % where finite rate wins | **0.0** | $13.7$ | $20.0$ | $18.0$ | $15.3$ | $20.3$ | $19.7$ | $17.0$ | $16.3$ | $13.7$ | $17.7$ | $15.7$ | $16.7$ |
| 99th pct excess | $2.6\!\times\!10^{-6}$ | $0.091$ | $0.045$ | $0.029$ | $0.022$ | $0.026$ | $0.032$ | $0.017$ | $0.014$ | $0.012$ | $0.014$ | $0.016$ | $0.014$ |

$300$ systems per size, so $\pm2.2\%$. Mean over three species and up: $\mathbf{17.3\%}$, range
$13.7$–$21.7\%$.

**A step, then a flat line.** The effect is switched on the moment a second resident exists and then
shows no trend at all over 3 to 25 species — the scatter is entirely consistent with the counting
error. Going from one resident to two is the whole qualitative change: it takes the enclosed area from
zero to nonzero.

**And the size of the gain shrinks.** The 99th-percentile excess falls from $0.091$ at three species
to about $0.014$ by fifteen and stays there — a sevenfold decline. So finite-rate switching matters
*most* in small communities, the opposite of what Model A suggested.

**For most systems it buys nothing at all.** The median excess is $\approx-5\times10^{-10}$ at every
dimension: the finite-rate optimum simply is the fast limit. It is a minority of roughly one system in
six where finite rate wins, and there it is worth up to $\approx0.1$ in growth rate.

## Validation

* **Two species gives zero.** The largest excess over all systems is $2.6\times10^{-6}$: pure
  numerical floor, the theorem reproduced to six digits with nothing fitted. That floor is then the
  threshold for "clearly positive" at higher dimensions.
* **The median excess is $\approx-5\times10^{-10}$ at every dimension.** For most systems the
  finite-rate optimum simply *is* the fast limit — and two completely different computations (an
  eigenvalue solve at $T=0$ versus a cycle fixed point at finite $T$) agree on it to nine decimals.
* Results are checkpointed after each dimension and the run resumes from what is on disk.

## Weaknesses

* Not populations: nothing constrains $\mathbf{x}$ to be positive, so this is a statement about the
  geometry of switched systems, not about ecology.
* Linear fields only, so no limit cycles or chaos in the resident dynamics.
* The invader is treated as infinitely rare (see below); only periodic two-state switching, in a
  fixed environment order; Ginibre is an arbitrary ensemble; grid resolutions are a convergence
  question.

---

# The one approximation common to both

The invader is treated as **infinitely rare**: it never appears in the resident equations, so only the
residents are evolved and the invader's growth rate is averaged along their path. This is exact for
the question "can it get in from nothing" — the sign of that average is exactly the invader's Floquet
exponent across the extinction surface — but it says nothing about what happens once the invader
becomes abundant.

# What to believe

The claim that survives both models is narrow and solid:

> **Finite-rate switching can rescue a species that no infinitely fast switching can, the moment a
> second resident species exists, and it is not rare — of order one system in five to one in
> twenty-five depending on the ensemble.**

The claim that does **not** survive is that this grows with dimension. Model A's apparent growth was
mostly the coupling artifact; Model B, with no knobs, gives a step at three species and then a flat
line, with the *size* of the gain shrinking slowly as dimensions are added. So dimension switches the
effect on and does not amplify it.

---

# The minimal example: [`minimal_ecosystem.md`](minimal_ecosystem.md)

Both scans above are statistics over random systems. The companion note builds the smallest
*single* system that shows the effect, with three genuine populations — one resource, the resident
consumer that controls it, and an invading consumer whose activity tracks the environment:

$$\dot x = x(r_E-x-y-z),\qquad \dot y=y(x-m),\qquad \dot z=z(c_Ex-d_E)$$

Everything is exact. The resident's own equation forces $\langle x\rangle=m$ on any cycle; both
environments share the resource equilibrium $x^\star=m$, so *every* duty cycle of infinitely fast
switching gives the invader exactly $-\delta$; and the entire finite-rate gain is the
environment–resource covariance, $\lambda=\kappa\,\mathrm{Cov}(\sigma,x)-\delta$. Linearising turns
the residents into a damped oscillator kicked once per switch, whose resonance gives the optimal
period $T^\star=2\pi/\sqrt{m(1-m)}$ and the closed-form rescue condition
$\delta<8\kappa\varepsilon/\pi^2$.

It supersedes `scripts/minimal_3species.py`, which is exactly its small-$\varepsilon$ linearisation
(same $\mathrm{Im}[\tanh u/2u]$), but with abundances that could go negative.

## Variant: [`minimal_ecosystem_signflip.md`](minimal_ecosystem_signflip.md)

**A two-sided invader.** Let the coupling flip sign instead of merely changing strength,
$\dot z = z[\sigma_E(x-m)-\delta]$ with $\sigma_E=\pm1$: the resource is food in environment 1 and a
competitor in environment 2. This *removes* a parameter, gives the invader two winning windows
$x>m+\delta$ and $x<m-\delta$ straddling the level the resident pins, doubles the threshold to
$\delta<8\varepsilon/\pi^2$, and leaves $(T^\star,p^\star)$ unchanged — the optimal protocol belongs
to the resident pair, not the invader.

# Files

```
scripts/simulate_dimscan.cpp        Model A, the Lotka-Volterra scan
scripts/plot_dimscan.py             Model A figure and tables
scripts/clean_dimscan.py            Model B, the scale-free scan
scripts/plot_clean.py               Model B figure and tables
scripts/minimal_ecosystem.py        the minimal three-species example + all checks
scripts/minimal_ecosystem_signflip.py   the two-sided variant
scripts/minimal_3species.py         the linear ancestor (superseded)

scripts/rescue_rates.py             Q1 / Q2 / the rescue function vs N  (supersedes Model A)
scripts/plot_high_dimensional_phenomena.py   the four-panel summary figure
scripts/plot_rescue_stack.py        Q1 and Q2 stacked on a shared axis
scripts/plot_candidates.py          finite-rate-only communities, for picking an example
rescue_rates.md                     model, algorithm, results, caveats
```

`rescue_rates.py` replaces the Model A scan above: same question, but every species of every
community is tested, coexistence and the fast-switching limit are computed exactly rather than
integrated, and the high-dimensional rescue function $R(\vec x)$ is measured alongside. **The Model
A sections below predate it and its numbers are superseded by**
[`rescue_rates.md`](rescue_rates.md).

```bash
g++ -O3 -march=native -fopenmp -o scripts/simulate_dimscan scripts/simulate_dimscan.cpp
# args: n_min n_max n_target out.tsv seed s_int eps ensemble eta secs_per_n cscale
./scripts/simulate_dimscan 1 24 1200 outputs/dimscan_detail.tsv  20260908 0.9 0.30 1 0.9 900 0
./scripts/simulate_dimscan 1 16  600 outputs/dimscan_cmatched.tsv  555001 0.9 0.30 1 0.9 600 1
./scripts/simulate_dimscan 2  4  100 outputs/eta0.tsv                 777 0.9 0.30 1 0.0 600 0
python scripts/plot_dimscan.py

# args: n_max n_systems delta   (delta cancels; any value gives the same answer)
python scripts/clean_dimscan.py 24 300 0.1
python scripts/plot_clean.py

# the minimal example and its variant: each prints every verification
python scripts/minimal_ecosystem.py
python scripts/minimal_ecosystem_signflip.py
```

The theory this tests is in [../../general/math/higher_dimensions.md](../../general/math/higher_dimensions.md).
