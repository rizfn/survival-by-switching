# How often does alternating two environments save a species that both of them kill?

Methods for `scripts/rescue_rates.py`. Figures in `plots/rescueRates/`.

Among species that die out in **each** of two environments held fixed forever, two fractions are
measured as a function of the number of species $N$:

* **$Q_1$** — survive when the two environments are alternated, at *any* rate.
* **$Q_2$** — survive **only** at a finite alternation rate: they still die when the environments
  are alternated infinitely fast, at every duty cycle, and yet survive at some intermediate rate.
  $Q_2$ is a subset of $Q_1$.

$Q_1-Q_2$ is what infinitely fast alternation already saves, which for this model is exactly where
the rescue function $R$ is positive (§6). At $N=2$ the two-species theorem forces $Q_2=0$; that is
the calibration.

Current run: $s=1$, $\varepsilon=0.75$, $N=2\dots20$, $311\,208$ tested species from
$1.4\times10^7$ communities ($1.7\times10^8$ species screened), plus $\approx2.8\times10^5$ tested
species across the other three contrasts of the $\varepsilon$-scan.

---

## 1. The model

$N$ species with populations $x_i \ge 0$, all of the same form — logistic growth plus one
interaction term per other species:

$$\frac{dx_i}{dt} = x_i\left[\, r_i^E\Big(1-\frac{x_i}{K_i^E}\Big) - \sum_{j\neq i} A_{ij}x_j \,\right],
\qquad i = 1\dots N$$

$E\in\{1,2\}$ is the environment currently acting. Folding the self-limitation into the matrix,
with $M^E_{ii}=r^E_i/K^E_i$ and $M^E_{ij}=A_{ij}$,

$$\frac{dx_i}{dt} = x_i\Big(r_i^E - \sum_j M^E_{ij}x_j\Big).$$

At $N=2$ this is the model solved analytically in [`3paramLogisticLV`](../../3paramLogisticLV/).

## 2. How a community is drawn

Two numbers control the ensemble: interaction strength $s=1$ and environmental contrast
$\varepsilon=0.75$ (which must be $<1$). Draws happen in this order, which is part of the
definition since it is what makes a seed reproducible.

**Interactions.** For each pair $i<j$ one number $b\sim\mathrm{Normal}(0,\,s/\sqrt N)$, entered
antisymmetrically: $A_{ij}=+b$, $A_{ji}=-b$. Every pair is exploitative, so the flow spirals rather
than settling monotonically. They are the **same in both environments**. The $1/\sqrt N$ holds the
total interaction pressure on a species fixed as species are added.

**Growth rates and carrying capacities.** Two independent $u_i,v_i\sim\mathrm{Uniform}(-1,1)$ per
species, and

$$r_i^{1,2} = 1\pm\varepsilon u_i, \qquad K_i^{1,2} = 1\pm\varepsilon v_i .$$

Both stay positive automatically for $\varepsilon<1$: no floor, no exponential. The two environments
differ by at most $(1+\varepsilon)/(1-\varepsilon)$ in each quantity, which is $7$ at
$\varepsilon=0.75$. They are mirror images, since the same $u_i,v_i$ enter with opposite signs.

Because the diagonal is $r/K$, the interaction *matrix* differs between environments even though the
off-diagonal entries do not. If it did not differ at all, an exact Lotka–Volterra identity would pin
the cycle-averaged abundances to the fast-switching values and force $Q_2\equiv0$ for every $N$.

**Units.** Mean $r=1$ sets the time scale, mean $K=1$ the abundance scale, so $s$ and $\varepsilon$
are the only numbers in the model.

**Choice of $\varepsilon$.** `python rescue_rates.py epsscan` runs the whole measurement at
$\varepsilon\in\{0.25,0.5,0.75,0.9\}$, $N=2\dots20$, with $1200$–$115\,000$ tested species per
point:

| $\varepsilon$ | ratio between environments | $Q_1$ | $Q_2$ at large $N$ | $Q_2$ at $N=2$ |
|---|---|---|---|---|
| $0.25$ | $1.7$ | $0.15$–$0.70\%$ | $\le0.05\%$ | $0.00$ |
| $0.5$ | $3$ | $2.6$–$7.2\%$ | $0.05$–$0.15\%$ | $0.00$ |
| $0.75$ | $7$ | $12.2$–$20.7\%$ | $0.25$–$0.33\%$ | $0.00$ |
| $0.9$ | $19$ | $23.6$–$31.3\%$ | $0.5$–$0.8\%$ | $0.00$ |

$\varepsilon=0.75$ is the default: both quantities are measurable, the factor-$7$ swing is
comparable to the solved two-species example ($\times4$ in $r$, $\times2$ in $K$), and it is far
from the singular limit $\varepsilon\to1$ where one environment's carrying capacity vanishes.

## 3. The question asked of each species

Every one of the $N$ species is tested in turn, against the other $N-1$ as residents. Set the tested
species to zero density; what is left of its equation is

$$h_E(\mathbf x) = r_i^E - \sum_{j\neq i} M^E_{ij}x_j .$$

Under a switching protocol the residents follow some $\mathbf x(t)$ and the tested species' long-run
growth rate is the time average

$$\lambda = \frac1T\int_0^T h_{E(t)}\big(\mathbf x(t)\big)\,dt .$$

This is the Floquet exponent across the extinction boundary — exact at every switching rate, not a
linear-response approximation. $\lambda>0$ means it invades, $\lambda<0$ that it dies out.

Because interactions do not change with the environment, the coupling vector is the same in both and
only the intercept differs: $h_E(\mathbf x) = g_E - \mathbf a\cdot\mathbf x$ with
$g_E = 1\pm\varepsilon u_i$. The two break-even surfaces are therefore **parallel hyperplanes**, and
the plane splits into three bands — the invader grows in both environments, in the favourable one
only, or in neither — with the gain region of one environment always containing the other's. Getting
rescued means spending the favourable environment's share of the cycle inside the middle band.

A species is tested only if the other $N-1$ coexist in both environments **and** it is a loser in
both, $h_1<0$ and $h_2<0$ at their respective resident states. The second condition is a
*selection*, not a tuning: nothing is adjusted to make a species doomed, so there is no "how doomed
is it" parameter, but the depth of doom is uncontrolled and most selected species are deeply rather
than marginally doomed.

## 4. Three exact identities

These are specific to this ensemble and are what remove integration from most of the algorithm.
`python rescue_rates.py audit` verifies all three.

### 4a. One matrix inverse tests all $N$ species

With $B=(M^E)^{-1}$ and $\mathbf x^*=B\mathbf r^E$ (the full $N$-species equilibrium), the
equilibrium of the sub-community omitting species $i$, and that species' invasion growth rate into
it, are

$$\mathbf e^{(i)} = \Big(\mathbf x^* - \frac{x^*_i}{B_{ii}}B_{:,i}\Big)_{-i},
\qquad h_i = \frac{x^*_i}{B_{ii}} .$$

*Proof.* Let $\mathbf z$ have $z_i=0$ and $z_{-i}=\mathbf e^{(i)}$. Then $(M\mathbf z)_j=r_j$ for
$j\ne i$, so $M\mathbf z = \mathbf r + (\rho-r_i)\mathbf u_i$ with $\rho\equiv(M\mathbf z)_i$.
Multiplying by $B$ gives $\mathbf z = \mathbf x^* + (\rho-r_i)B_{:,i}$, and $z_i=0$ fixes
$\rho-r_i=-x^*_i/B_{ii}$. Since $z_i=0$,
$h_i = r_i-\sum_{j\ne i}M_{ij}z_j = r_i-(M\mathbf z)_i = x^*_i/B_{ii}$. $\square$

One inverse per environment, $O(N^3)$, therefore replaces $N$ separate solves, $O(N^4)$, and tests
every species of the community. Verified to $5\times10^{-16}$ against direct solves.

Further, $M = D + A$ with $D>0$ diagonal and $A$ antisymmetric, so
$\mathbf x^{\mathsf T}M\mathbf x = \mathbf x^{\mathsf T}D\mathbf x > 0$. Hence for
$\mathbf y = B\mathbf u_i$, $B_{ii} = \mathbf y^{\mathsf T}M\mathbf y > 0$ (smallest value measured
over 4000 communities: $0.066$), and therefore

$$\mathrm{sign}\,h_i = \mathrm{sign}\,x^*_i$$

— a species is a loser in environment $E$ exactly where the full $N$-species equilibrium is negative
in its coordinate. One consequence constrains the design: if all $N$ coexist then every $h_i>0$ and
no species is a loser, so an ensemble keeping only communities in which all $N$ survive would
contain no test cases. The condition must be applied one species at a time.

### 4b. Coexistence is decided exactly by a sign

$M+M^{\mathsf T} = 2\,\mathrm{diag}(r_i/K_i)$, since the antisymmetric part cancels. With
$V(\mathbf x)=\sum_i(x_i-x^*_i\ln x_i)$ and $\mathbf u = \mathbf x-\mathbf x^*$,

$$\dot V = -\mathbf u^{\mathsf T}M\mathbf u
        = -\tfrac12\mathbf u^{\mathsf T}(M+M^{\mathsf T})\mathbf u
        = -\sum_i \frac{r_i}{K_i}u_i^2 < 0 .$$

$V$ is a strict Lyapunov function on the positive orthant, so a positive interior equilibrium is
**globally** attracting, and when none exists there is no interior attractor at all — some species
goes extinct. Coexistence is the sign of a linear solve, with no integration and no dependence on a
starting point.

Audited against integration from three very different starts ($0.01$, $0.1$, $3.0$) at $N=2,4,10$:
of $802$ cases with a positive equilibrium, $802$ had every species survive and converge to it, and
$0$ lost a species. The converse is slower to see numerically because extinction is exponential: at
$N=7$, $326$ of $334$ non-positive cases had lost a species by $t=400$, and $333$ of $334$ by
$t=4000$.

### 4c. The infinitely fast limit is algebraic

In the limit $T\to0$ the residents feel only the time-averaged equations: the same model with $M^E$
and $r^E$ replaced by $p(\cdot)^1+(1-p)(\cdot)^2$. That averaged system has the *same* antisymmetric
off-diagonal part and a positive diagonal, so 4b applies to it: its equilibrium
$\bar{\mathbf x}(p)=\bar M(p)^{-1}\bar{\mathbf r}(p)$ is globally attracting whenever positive, and

$$\Phi(p) = p\,h_1(\bar{\mathbf x}(p)) + (1-p)\,h_2(\bar{\mathbf x}(p))$$

exactly — one linear solve instead of tens of thousands of integration steps. Audited:
$|\Phi_{\text{algebraic}}-\Phi_{\text{integrated}}|\le 8.6\times10^{-14}$ at $N=2$ and
$3.0\times10^{-5}$ at $N=10$, the residual being the integration's error.

## 5. The algorithm, step by step

Constants, in full:

| symbol | code | value | what it is |
|---|---|---|---|
| $s$ | `S_INT` | $1.0$ | interaction strength |
| $\varepsilon$ | `EPS` | $0.75$ | environmental contrast |
| $\Delta t$ | `DT` | $0.005$ | RK4 step ceiling |
| $\theta$ | `MARGIN` | $3\times10^{-3}$ | decision margin, on $\lambda$ only |
| — | `POS` | $10^{-9}$ | what counts as a positive abundance |
| — | `NP_FAST`, `GOLD_IT` | $201$, $60$ | duty-cycle grid for $\Phi$, then golden-section iterations |
| $p$, $T$ | `PS_FIN`, `TS_FIN` | $9\times13$ | finite-rate grid, $p\in[0.1,0.9]$, $T\in[0.05,40]$ geometric |
| — | `REFINE_GAP` | $0.1$ | band around $\theta$ within which $\lambda$ is refined |
| — | `CONV` | $10^{-10}$ | relative convergence of the period map |
| — | `BURN`, `MEAS`, `PERIODS` | $150$, $80$, $20$ | fallback caps for a protocol that does not converge |
| — | `TMULT` | $1$ | multiplier on those caps (audit knob) |
| — | `block`, `want` | $10^5$, $600$ | draws screened per call, candidates gathered per visit |

**1. Screen (two inverses per community).** Compute $B^E$ and $\mathbf x^{*E}$ for $E=1,2$. For each
species $i$: if any component of $\mathbf e^{(i),E}$ is $\le10^{-9}$ in either environment, the
others do not coexist — discard. Else if $h^E_i\ge0$ for either $E$, it is not a loser in both —
discard. Otherwise it is a test case.

**2. The fast limit and the rescue function (algebraic).** Evaluate $\Phi(p)$ and
$R(\bar{\mathbf x}(p))$ on $201$ duty cycles spanning $(0,1)$, dropping any $p$ whose
$\bar{\mathbf x}$ has a non-positive component. Then golden-section refine **every local maximum**
of $\Phi$, not merely the best grid point, to $10^{-13}$ in $p$. Record $\Phi_{\max}$ and $\max R$.

**3. Finite rate (the only integration).** For each of the $13\times9=117$ protocols $(T,p)$:

* Dwells $s_1=pT$, $s_2=(1-p)T$; substeps $n_k=\max(1,\lfloor s_k/\min(\Delta t, s_k/32)\rfloor)$,
  so each dwell gets at least $32$ steps *and* a step $\le0.005$, computed separately per dwell.
* Start at $\tfrac12(\mathbf e^{(i),1}+\mathbf e^{(i),2})$ and run whole periods until the period map
  stops moving, $\|\mathbf x(t+T)-\mathbf x(t)\|\le10^{-10}\|\mathbf x(t+T)\|$, capped at
  $\max(150,20T)\cdot$`TMULT`.
* Once converged, average $h$ over **one period** — then the exact cycle average. If the cap was hit
  without converging, fall back to averaging over $\max(80,20T)$ time units.
* Reject the protocol if the final state has any $x_i<10^{-12}$, $x_i>10^6$, or NaN. Rejected
  protocols are dropped from the maximum while the tested species stays in the denominator; if all
  are dropped it scores as not saved.

Then refine the best $(T,p)$ by coordinate-wise golden section in $\log T$ and in $p$, 5 alternating
sweeps with shrinking spans. Finally $\lambda_{\max}\leftarrow\max(\lambda_{\max},\Phi_{\max})$,
since the fast limit is itself a protocol.

Two exact short-cuts skip work that cannot change an answer. If $\Phi_{\max}>\theta$ the species is
already saved and not finite-rate-only, so the protocol scan is skipped entirely (worth $14.5\%$ of
cases). And since refinement can only raise $\lambda$, it is skipped when
$\max(\lambda_{\text{grid}},\Phi_{\max})$ is above $\theta$ (verdict settled) or below
$\theta-0.1$ (unreachable). The $0.1$ is a calibrated choice, not a proof: the largest refinement
gains measured are $3.7\times10^{-4}$, $5.5\times10^{-3}$ and $7.5\times10^{-3}$ at $N=2,6,10$, and
refinement changed $0.000\%$ of verdicts at all three.

**4. The probabilities.**

$$Q_1 = P\big(\Phi_{\max}>0 \ \text{ or }\ \lambda_{\max}>\theta\big), \qquad
  Q_2 = P\big(\lambda_{\max}>\theta \ \text{ and }\ \Phi_{\max}\le0\big).$$

The margin applies to $\lambda$ but **not** to $\Phi$: $\Phi$ is algebraic and exact, so a margin on
it guards against nothing, while $\lambda$ is integrated and needs one. Applying $\theta$ to both
counts every case with $0<\Phi_{\max}\le\theta$ as finite-rate-only when the fast limit has already
saved it — that was $16\%$ of all such events ($56$ of $352$), and all three that appeared at $N=2$,
each with $\Phi_{\max}$ between $2.91$ and $2.99\times10^{-3}$ and an excess of order $10^{-4}$.

Errors are a **bootstrap over communities**, not over tested species: several species of one
community are tested, so the tests are not independent and a binomial bar would be too narrow.

A third quantity is recorded for comparison: $P(\lambda_{\max}-\Phi_{\max}>\theta)$, "finite rate is
merely *better*". It is much larger than $Q_2$ — in nearly all of those cases finite rate only makes
an already-negative growth rate less negative — and conflating the two overstates the effect badly.
It is exactly zero at $N=2$, as the theorem requires, and is a mild lower bound elsewhere because
$\lambda$ is left at its grid value wherever refinement was skipped.

**5. Counts per community.**

$$\mathbb E[\text{doomed}] = N\cdot P(\text{loser}\mid\text{testable}), \qquad
  \mathbb E[\text{saved}] = \mathbb E[\text{doomed}]\cdot Q_1 .$$

$Q_1$ is a fraction of doomed species, so it can fall while the number saved rises.

**6. Sampling and checkpointing.** Round-robin over $N$, revisiting dimensions below target until the
deadline, with an adaptive time slice $\min(150,\max(10,(\text{deadline}-\text{now})/\#\text{todo}))$
seconds. Screening runs $10^5$ draws at a time in a numba `prange` loop; seeds are
$\texttt{seed0}+7919k$ with $\texttt{seed0}=1000003N+7(\texttt{base}+\texttt{drawn})+11$, `base` read
back from the checkpoint, so restarts extend the sample rather than repeat it. Candidates are
evaluated in one balanced parallel pass, capped at $5000$ per visit so no single $N$ monopolises the
budget. Screening and evaluation are split because mixing microsecond rejections with second-long
protocol scans in one parallel loop leaves almost every core idle.

Each accepted test case appends one line — $N$, community seed, species index, $\Phi_{\max}$,
$\lambda_{\max}$, $\max R$, and whether the protocol scan ran — to
`outputs/rescue_raw_allspecies_s1_eps0.75.tsv`, flushed immediately. Keeping the seed and index
means any system is exactly reconstructible and the figures can be redrawn or re-thresholded without
re-running anything. Parameters are in the filename so different ensembles cannot be pooled.

## 6. The rescue function in $N$ dimensions

$$R(\vec x) = \frac{\partial_y G_1(\vec x,0)}{\lvert F_1(\vec x,0)\rvert}
            + \frac{\partial_y G_2(\vec x,0)}{\lvert F_2(\vec x,0)\rvert}
          = \frac{h_1(\vec x)}{\lvert F_1(\vec x)\rvert} + \frac{h_2(\vec x)}{\lvert F_2(\vec x)\rvert},$$

since the tested species obeys $\dot y = G_E = y\,h_E(\vec x)$, so $\partial_yG_E|_{y=0}=h_E$. It is
defined on the **tug-of-war set** $\mathcal C$, the points where $F_1$ and $F_2$ are antiparallel so
that alternating can hold the residents still.

For this model $\mathcal C$ is exactly the curve of averaged equilibria $\bar{\mathbf x}(p)$: by
construction $pF_1(\bar{\mathbf x})+(1-p)F_2(\bar{\mathbf x})=0$, which is antiparallelism, and
taking norms gives $p=|F_2|/(|F_1|+|F_2|)$ — verified to $10^{-12}$. Substituting,

$$\Phi(p) = \frac{\lvert F_1\rvert\lvert F_2\rvert}{\lvert F_1\rvert+\lvert F_2\rvert}\,
            R\big(\bar{\mathbf x}(p)\big),$$

a strictly positive multiple, verified to $8.9\times10^{-16}$. So $\mathrm{sign}\,\Phi(p) =
\mathrm{sign}\,R(\bar{\mathbf x}(p))$ pointwise and $\max_p\Phi>0 \iff \max_{\mathcal C}R>0$: **$R$
decides the infinitely-fast question exactly.** Zero sign disagreements in $900$ audited cases.

Both $\Phi_{\max}$ and $\max R$ are computed and stored separately for every tested species, so the
identity is checked on every system rather than assumed. In the figures this means the
"predicted by $R$" curve and the "saved by alternating" curve differ by $Q_2$ **by identity**, not
by agreement: it demonstrates the mechanism and catches coding errors, but is not independent
evidence that $R$ works. What *is* independent is that $R$'s prediction is reachable — the parked
state has to be an attractor, which 4b guarantees here and would not in an ensemble with general
interactions.

## 7. Results

At $\varepsilon=0.75$: $Q_1$ falls from $20.7\%$ at $N=2$ to $\approx12.5\%$ by $N=8$ and then
plateaus to $N=20$. $Q_2$ rises roughly linearly, from $0$ at $N=2$ to $0.33\%$ at $N=20$: a
weighted fit gives a slope of $0.016\pm0.002$ percentage points per species ($z=9.7$), and a
constant $Q_2$ is rejected ($\chi^2=113$ on $17$ degrees of freedom). The fraction of species whose
complement coexists falls by about $\times0.72$ per species added — $100\%$ at $N=2$, $13\%$ at
$N=8$, $0.27\%$ at $N=20$ — while of those, $2.2\%$ ($N=2$) to $5.1\%$ are losers in both. The
number of doomed species per community rises from $0.044$ to $1.007$, and the number switching saves
from $0.009$ to $0.127$.

**The $N=2$ calibration.** The theorem forbids any finite-rate-only rescue there. The algorithm
returns $0$ events in $115\,005$ tested species, bounding $Q_2$ below $0.0026\%$; at the $N=20$ rate
of $0.33\%$ that same sample would have produced about $380$. The largest excess
$\lambda_{\max}-\Phi_{\max}$ seen at $N=2$ is $4.9\times10^{-4}$, pure RK4 residue and six times
under $\theta$ — that is the false-positive floor of the whole pipeline. The zero holds at all four
contrasts, as does the "merely better" figure.

**Which species is tested does not matter.** Comparing the last species of each community against
all the others gives $-0.25\pm0.24$ percentage points at $N=2$ (on $115\,005$ tests, $z=-1.07$) and
is consistent with zero at every other $N$; the largest deviation anywhere is $2.1\sigma$, which for
$19$ comparisons is unremarkable. `python rescue_rates.py indexcheck` reproduces the table.

## 8. Approximations and choices

**Exact:** the growth-rate formula of §3; the nesting $\lambda_{\max}\ge\Phi_{\max}$; coexistence
and the fixed-environment states (4b); the sub-community equilibria and invasion rates (4a); the
fast-switching limit and the identity $\Phi=\kappa R$ (4c, §6).

**Approximate:**

* **The finite-rate optimum is gridded** — $13\times9$ protocols with $T\in[0.05,40]$, plus local
  refinement that can walk outside that bracket but does not start outside it. This is the only
  quantity that is not exact. Underestimating $\lambda_{\max}$ pushes $Q_1$ and $Q_2$ *down*, so it
  can hide finite-rate rescues but never invent them.
* **The refinement skip** (§5) is exact on one side and calibrated on the other.
* **The decision margin** $\theta=3\times10^{-3}$ discards effects smaller than the accuracy of the
  time averages; genuine but tiny rescues count as failures.
* **One initial condition per protocol**, the midpoint of the two fixed-environment states. If a
  switched system has several attracting cycles, only the one reached from there is seen. In a fixed
  environment this cannot happen, by 4b.
* **Fixed-step RK4**, populations clamped at $10^{-300}$. Verified rather than argued: $0.00\%$ of
  verdicts change at `TMULT` $=1,2,4$ or with the step size halved.

**Modelling choices** that a different choice would change:

* **Every species can grow alone** ($r>0$ always), so a doomed species is always one the community
  *suppresses*, never one that *starves* for lack of prey — the mechanism of the solved two-species
  model is absent from this ensemble. Covering it needs self-limitation as its own coefficient,
  $\dot x = x(g-cx-\sum Ax)$, so that $g$ can be negative while $c>0$ still caps the population.
  A known gap, deliberately left open.
* **The two environments are exact mirror images**, not independent draws.
* **Interactions are identical in both environments**, so the matrices differ only through the
  diagonal $r/K$. Their antisymmetry is also what supplies the Lyapunov function of 4b, so this
  choice buys the exactness of the coexistence test; an ensemble with general interactions would
  need that test back in integrated form.
* **Interactions are purely exploitative and zero-mean** — no net competition, no mutualism.
* **The environment is a deterministic square wave**; random switching is not tested.
* **The tested species is infinitely rare.** Exact for whether it can invade, silent about the
  community it would form afterwards.
* **The $\varepsilon$-scan uses paired communities**: the seed formula ignores $\varepsilon$, so at a
  given $N$ and draw index the interaction matrix and the $u_i,v_i$ are the same across
  $\varepsilon$. Common random numbers sharpen the comparison, but the four curves are not
  independent samples.

**What limits interpretation most:** feasibility rejection. The fraction of species whose complement
coexists falls steeply with $N$, so the large-$N$ points describe an increasingly special slice of
random communities. Testing all $N$ species recovers a factor of $N$ in statistics but does not
change which communities are in the ensemble. This is a known pathology of random Lotka–Volterra
systems rather than anything to do with switching.

## 9. Files

```
scripts/rescue_rates.py          the measurement; modes run / audit / epsscan / epsplot / plot / indexcheck
scripts/plot_high_dimensional_phenomena.py   the ensemble, and one community of it in detail
scripts/plot_candidates.py       every finite-rate-only community found, for picking an example
scripts/plot_rescue_stack.py     rescue_rates_stack: Q1 and Q2 stacked, shared axis
outputs/rescue_raw_allspecies_s1_eps*.tsv    one row per tested species
outputs/rescue_rates_allspecies_s1_eps*.tsv  the summary tables
```

A second, knob-free ensemble of switched linear fields (`clean_dimscan.py`) is run through the same
measurement as a control; it is described in [`readme.md`](readme.md) under Model B.
