# How often does alternating environments save a species that both environments kill?

Methods for `scripts/rescue_rates.py`, figures in `plots/rescueRates/`.

> **Status.** The ensemble was revised: interaction strength $s=1$ rather than $0.9$, and the
> contrast now enters the growth rate and the carrying capacity by the same bounded rule, with no
> floor and no exponential. Because that bounded rule is a *milder* environment than the old
> unbounded one at the same $\varepsilon$, the contrast was then scanned (§2) and set to
> $\varepsilon=0.75$. All numbers below are from that run: $s=1$, $\varepsilon=0.75$,
> $N=2\dots20$, at least $3000$ feasible communities at every $N$ ($67\,769$ in total).

Two quantities are measured, as a function of the number of species $N$, among species
that die out in **each** of two environments held fixed forever:

* **$Q_1$** — the fraction that survive when the two environments are alternated, at *any* rate.
* **$Q_2$** — the fraction that survive **only** at a finite alternation rate: they still die
  when the environments are alternated infinitely fast, at every possible duty cycle, and yet
  survive at some intermediate rate. $Q_2$ is a subset of $Q_1$.

$Q_1-Q_2$ is the share that infinitely fast alternation already saves, which is what the rescue
function predicts. $N=2$ is the case solved analytically in
[`3paramLogisticLV`](../../3paramLogisticLV/) and must give $Q_2=0$; that is the calibration.

Everything below describes the **population model**. A second, knob-free ensemble of switched
linear fields (`clean_dimscan.py`) is run through the same measurement as a control; it is
described in [`readme.md`](readme.md) under Model B.

---

## 1. The model

$N$ species with population sizes $x_i \ge 0$. Every species has the same form — logistic
growth on its own, plus one interaction term with each other species:

$$\frac{dx_i}{dt} \;=\; x_i\left[\, r_i^E\Big(1-\frac{x_i}{K_i^E}\Big) \;-\; \sum_{j\neq i} A_{ij}\,x_j \,\right],
\qquad i = 1\dots N$$

$E\in\{1,2\}$ labels which environment is currently acting. $r_i^E$ is species $i$'s growth rate
and $K_i^E$ the population it would reach alone; both depend on the environment. $A_{ij}$ is how
strongly species $j$ presses on species $i$.

With $N=2$ this is exactly the model solved analytically elsewhere in this project
($\dot x = rx(1-x/K)-xy$, $\dot y = y(x-\gamma)$), so the $N=2$ point is a check against known
results rather than a new measurement.

For computation it is convenient to fold the self-limitation into the interaction matrix. Writing
$M^E_{ii} = r_i^E/K_i^E$ and $M^E_{ij} = A_{ij}$ for $i\neq j$,

$$\frac{dx_i}{dt} = x_i\Big(r_i^E - \sum_j M^E_{ij}x_j\Big).$$

Note that the diagonal $r/K$ depends on the environment, so the *interaction matrix itself*
differs between the two environments even though the off-diagonal terms do not. This matters: if
both environments shared the same matrix **and** the same couplings, an exact Lotka–Volterra
identity would pin the cycle-averaged abundances to the fast-switching values and $Q_2$ would be
exactly zero for every $N$. In the two-species model this same thing happens through $r/K=1$ in
one environment against $2$ in the other.

## 2. How one community is drawn

Two numbers control the whole ensemble: an interaction strength $s=1$ and an environmental
contrast $\varepsilon=0.75$ (which must be less than $1$).

**Interactions.** For each pair $i<j$, one number $b \sim \mathrm{Normal}(0,\ s/\sqrt N)$ is
drawn and entered antisymmetrically: $A_{ij}=+b$ and $A_{ji}=-b$. So each pair is exploitative —
one member gains at the other's expense — which makes the community's flow spiral rather than
settle monotonically. Spiralling is what allows a switching cycle to enclose area, which is the
mechanism under test. The $1/\sqrt N$ holds the *total* pressure a species feels roughly fixed as
species are added, so that "more species" does not silently mean "harsher community".

**Interactions do not change with the environment.** They are the same $A_{ij}$ in both — the
matrix still differs between environments through its diagonal $r/K$.

**Growth rates and carrying capacities.** The environment swings both by the **same** rule. For
each species two independent numbers $u_i,v_i$ are drawn uniformly on $[-1,1]$, and

$$r_i^{1} = 1+\varepsilon u_i, \quad r_i^{2} = 1-\varepsilon u_i,
\qquad K_i^{1} = 1+\varepsilon v_i, \quad K_i^{2} = 1-\varepsilon v_i.$$

Because $\varepsilon<1$ and the draw is bounded, both stay positive automatically: there is no
floor and no exponential, and $\varepsilon$ has a single meaning — the two environments differ by at
most a factor $(1+\varepsilon)/(1-\varepsilon)$ in each quantity, which is $7$ at
$\varepsilon=0.75$. (An earlier version used a normal draw with a floor at $0.05$ for $r$ and an
exponential for $K$; both are gone.) The environments are still mirror images of each other, since
the same $u_i,v_i$ enter with opposite signs.

Results depend on $\varepsilon$ strongly, so it is measured rather than assumed:
`python rescue_rates.py epsscan` runs the whole measurement at
$\varepsilon\in\{0.25,0.5,0.75,0.9\}$ and writes `plots/rescueRates/rescue_rates_eps.svg`.
Measured (at $\approx1500$ communities per point, $N\le10$):

| $\varepsilon$ | ratio between environments | $Q_1$ | $Q_2$ |
|---|---|---|---|
| $0.25$ | $1.7$ | $0.3$–$0.7\%$ | $\approx0$ |
| $0.5$ | $3$ | $3$–$7\%$ | $0.02$–$0.07\%$ |
| $0.75$ | $7$ | $13$–$19\%$ | $0.05$–$0.23\%$ |
| $0.9$ | $19$ | $25$–$29\%$ | $0.05$–$0.40\%$ |

$\varepsilon=0.75$ is used as the default: strong enough that both quantities are measurable, a
factor-$7$ swing (comparable to the solved two-species example, $\times4$ in $r$ and $\times2$ in
$K$), and far enough from the singular limit $\varepsilon\to1$ where the carrying capacity in one
environment goes to zero. The choice is a choice, and the table above is the evidence for it.

**Units.** The mean of $r$ is $1$, which sets the unit of time; the mean of $K$ is $1$, which sets
the unit of population. So $s$ and $\varepsilon$ really are the only numbers in the model.

**Checkpoint files carry the parameters** (`rescue_raw_communities_s1_eps0.5.tsv`), so runs with
different settings are never pooled by accident, and the $\varepsilon$-scan gets one file per
$\varepsilon$ for free.

**No species is special.** All $N$ are drawn from the same distribution. The species whose
survival we test is simply species $N$; the other $N-1$ are the "residents". In particular the
tested species' couplings carry the same $1/\sqrt N$ scaling as everyone's — an earlier version of
this scan did not do that, and the resulting mismatch by itself manufactured a trend with $N$.

## 3. The question asked of each community

Set $x_N=0$ and let the other $N-1$ species run. The tested species' growth rate while it is still
rare is what is left of its equation when its own population is negligible:

$$h_E(\mathbf x) \;=\; r_N^E - \sum_{j\neq N} A_{Nj}\,x_j$$

(its own self-limitation term vanishes with $x_N$). If the residents follow some trajectory
$\mathbf x(t)$ under a switching protocol, the tested species' long-run growth rate is the time
average

$$\lambda \;=\; \frac1T\int_0^T h_{E(t)}\big(\mathbf x(t)\big)\,dt .$$

This is exact for the question "can it grow back from nothing?" — it is the Floquet exponent
across the extinction boundary. $\lambda>0$ means it invades; $\lambda<0$ means it dies out.

## 4. Which communities are used

A drawn community is used only if **both** of the following hold.

1. **The residents coexist in both environments.** Starting every resident at $x_i=0.1$, run
   $250$ time units (times `TMULT`, see §7) in environment 1 and check that all $N-1$ are still
   above $10^{-9}$ and below $10^{6}$; then the same for environment 2.
2. **The tested species is a loser in both.** Its growth rate at each environment's resident state
   is negative: $h_1<0$ and $h_2<0$.

Condition 2 is a **selection**, not a tuning: nothing is adjusted to make the species doomed, so
there is no "how doomed is it" parameter. The price is that the depth of doom is uncontrolled, and
most selected species are deeply rather than marginally doomed.

**The algebraic screen.** Testing conditions 1 and 2 by integration for every draw is far too slow
at large $N$, so a cheap screen runs first. For these equations a positive interior equilibrium is
necessary for the residents to coexist, and it is obtained by one linear solve per environment:
$M^E\mathbf x = \mathbf r^E$ restricted to the $N-1$ residents. If either solution has a
non-positive entry, or if $h_E$ evaluated there is non-negative in either environment, the draw is
discarded — two linear solves instead of two $250$-time-unit runs. Candidates that pass are then
integrated exactly as described above, so the acceptance criterion is unchanged.

This screen is empirically lossless: of the candidates that passed it, the subsequent integration
rejected 1 or 2 per few thousand (e.g. $3275$ candidates and $3274$ accepted at $N=5$). That is
expected — an interaction matrix with a positive diagonal and an antisymmetric off-diagonal part
has a globally attracting equilibrium whenever that equilibrium is positive — but it is worth
stating that the screen could in principle discard communities whose residents coexist on a cycle
rather than at a fixed point, and that such communities are therefore absent from the ensemble.

**Rejection rates.** The fraction of draws whose residents coexist falls roughly geometrically,
by about $\times0.72$ per species added: $100\%$ at $N=2$, $49\%$ at $N=4$, $13\%$ at $N=8$,
$1.9\%$ at $N=14$, $0.26\%$ at $N=20$. Of those viable communities, the tested species is a
loser in both environments $2.2\%$ of the time at $N=2$ and $3.5$–$5.1\%$ from $N=3$ up. In total
$8.6\times10^7$ communities were drawn to obtain $67\,769$ usable ones — at least $3000$ at every
$N$ from $2$ to $20$, at a cost of $\approx7400$ draws per usable community at $N=20$.

## 5. The two protocols

Alternation holds environment 1 for a fraction $p$ of each period $T$, then environment 2 for the
rest, and repeats. Two families are compared.

**Infinitely fast alternation.** In the limit $T\to0$ the residents cannot follow the flicker and
feel only the time-averaged equations, i.e. the same model with $M^E$ and $r^E$ each replaced by
$p\,(\cdot)^1+(1-p)(\cdot)^2$. That averaged system is integrated for $250$ time units from the
midpoint $\tfrac12(\mathbf x^*_1+\mathbf x^*_2)$ of the two fixed-environment states, and then
$h$ (also blended $p:1-p$) is averaged over the next $80$ time units. This is done for $11$ duty
cycles $p=0.05,0.14,\dots,0.95$, and

$$\Phi_{\max} = \max_p \Phi(p)$$

is recorded. Integrating rather than solving algebraically means that if the averaged system ends
on a cycle instead of a point, the average around that cycle is used — which is the correct
generalisation.

**Finite rate.** For each of $11$ periods $T$ spaced logarithmically from $0.05$ to $40$ crossed
with $9$ duty cycles $p=0.1,0.2,\dots,0.9$ — $99$ protocols in all — the residents are run from
the same midpoint start, a transient is discarded, and $h$ is averaged over a measurement window,
weighting each moment by the environment then acting. Both windows are
$\max(150,\,20T)$ and $\max(80,\,20T)$ time units: long enough in absolute time *and* at least
$20$ periods, so that the longest periods are not averaged over two cycles. The best is recorded:

$$\lambda_{\max} = \max_{T,p} \lambda(T,p).$$

Since the fast limit is itself a protocol, $\lambda_{\max}$ is finally replaced by
$\max(\lambda_{\max},\Phi_{\max})$ so that the nesting is respected exactly.

**The two probabilities.** With a decision margin $\theta = 3\times10^{-3}$,

$$Q_1 = P\big(\lambda_{\max} > \theta\big), \qquad
Q_2 = P\big(\lambda_{\max} > \theta \ \text{and}\ \Phi_{\max} \le \theta\big),$$

both over the usable communities. A third quantity is also recorded for comparison,
$P(\lambda_{\max}-\Phi_{\max}>\theta)$ — "finite rate is merely *better*". It is $6\%$ at $N=3$
rising to $13\%$ at $N=20$, i.e. $40$–$90$ times larger than $Q_2$, because in almost all of those
cases finite rate only makes an already-negative growth rate less negative. Conflating the two is
easy and would overstate the effect by nearly two orders of magnitude.

## 6. From fractions to numbers of species

$Q_1$ is a fraction of doomed species, so it can fall while the *number* of species saved rises.
Because all $N$ species are drawn from the same distribution, testing one is equivalent to testing
any, and the expected count per community follows from the per-species probabilities:

$$\mathbb{E}[\text{doomed in both}] = N\cdot P(\text{loser}\mid\text{viable}), \qquad
\mathbb{E}[\text{saved}] = N\cdot P(\text{loser}\mid\text{viable})\cdot Q_1 ,$$

both conditioned on the community being viable. These are expectations reconstructed from one
tested species per community, not a direct count over all $N$ — that is the one place where the
exchangeability of the species is used quantitatively.

## 7. Numerical settings

* Fixed-step RK4. Step $\min(0.005,\ \text{dwell}/32)$, computed separately for each of the two
  dwells so that a lopsided duty cycle does not force tiny steps through the long half.
* Every integration window is multiplied by a factor `TMULT`, following the convention in
  `generalizedLV/scripts/simulate_generic_ode.cpp`: going $1\to2\to4$ must change the answer by
  less than the counting error. `python rescue_rates.py audit` reports, per $N$, the distance
  between the settled state and the algebraic equilibrium, the distribution of the smallest
  equilibrium abundance, and $Q_1,Q_2$ plus the fraction of *individual* verdicts that change at
  `TMULT` $=1,2,4$.
* Switching windows are also floored at $20$ periods (see §5), so slow protocols are averaged over
  many cycles rather than two.
* Populations are clamped at $10^{-300}$ to avoid underflow. A protocol run is discarded if any
  resident exceeds $10^{6}$, becomes NaN, or falls below $10^{-12}$ ($10^{-9}$ in the
  fixed-environment runs).
* Every measurement is an average over a trajectory, never an eigenvalue, so resident limit cycles
  and chaos are handled the same way as fixed points.
* One line per usable community (its $\Phi_{\max}$ and $\lambda_{\max}$) is appended to
  `outputs/rescue_raw_communities_s1_eps0.75.tsv` and flushed, with draw counts in
  `rescue_draws_*.tsv`. The parameters are in the filename so that different ensembles cannot be
  averaged together by accident. Re-running the script adds systems to what is on disk rather than
  starting over.
* Work is split into a cheap screening pass over many draws and a separate pass that fully
  evaluates only the candidates, because mixing microsecond rejections and second-long protocol
  scans in one parallel loop leaves almost every core idle.

## 8. Approximations, choices and shortcuts — stated plainly

Things that are **exact**: the growth-rate formula of §3 (it is a Floquet exponent, not a
linear-response approximation); the nesting $\lambda_{\max}\ge\Phi_{\max}$; and the $N=2$ result,
which reproduces the analytically solved case.

Things that are **approximations of the intended quantity**, all of which push $Q_1$ and $Q_2$
*down*, so the reported values are lower bounds:

* **The protocol grid is finite.** $11$ duty cycles for the fast limit, $99$ protocols for finite
  rate, with periods only between $0.05$ and $40$. Both maxima are therefore underestimates. The
  fast side is sampled less densely than in the linear-field control, where it is optimised
  properly.
* **The decision margin** $3\times10^{-3}$ discards effects smaller than the accuracy of the time
  averages. Genuine but tiny rescues are counted as failures.
* **One initial condition.** Every protocol starts from the midpoint of the two fixed-environment
  states. If a switched system has several attractors, only the one reached from there is sampled.

Things that are **modelling choices**, which a different choice would change:

* **The two environments are mirror images.** The same $u_i,v_i$ enter with opposite signs,
  so a species favoured in one environment is disfavoured in the other by construction. They are
  not two independent draws.
* **Interactions do not change with the environment**; only $r$ and $K$ do. The interaction matrix
  still differs between environments through its diagonal $r/K$, which is what keeps $Q_2$ from
  being identically zero. A spot check with the interaction strengths also swinging changed $Q_2$
  by less than $1\%$, but this was not scanned systematically.
* **Every species can grow on its own** ($r>0$ always). So a species doomed in both environments is
  always one that the rest of the community suppresses, never one that starves for lack of prey —
  which is the mechanism in the solved two-species model. Covering that second kind would need
  self-limitation written as its own coefficient, $\dot x = x(g-cx-\sum Ax)$, so that $g$ could be
  negative; the population would still be capped by $c>0$. This is a known gap, deliberately left
  open for now.
* **$\varepsilon$ matters a lot for $Q_1$** and little for $Q_2$: over $\varepsilon=0.25\to0.9$,
  $Q_1$ moves from under $1\%$ to about $27\%$ — a factor of $40$ — while $Q_2$ stayed under
  $0.4\%$ at every contrast tried (§2). This is why it is scanned rather than fixed.
* **Interactions are purely exploitative and zero-mean** (antisymmetric pairs). There is no net
  competition, and no mutualism.
* **The environment is a deterministic square wave** with two states in a fixed order. Random
  switching is not tested here.
* **The tested species is treated as infinitely rare.** This is exact for whether it can get back
  in, and says nothing about the community it would form afterwards.

The one that limits interpretation most:

* **Feasibility rejection.** Only communities whose residents coexist in both environments are
  used, and that becomes very rare as species are added — $0.26\%$ of draws at $N=20$. The
  large-$N$ points therefore describe an increasingly special slice of random communities. This is
  a known pathology of random Lotka–Volterra systems rather than anything to do with switching,
  and the conditional quantities of §6 are unaffected by it (they are conditioned on viability),
  but the communities themselves get less typical as $N$ grows. Reaching much beyond $N\approx22$
  would require *constructing* feasible communities rather than rejecting infeasible ones, which
  would change the ensemble.
