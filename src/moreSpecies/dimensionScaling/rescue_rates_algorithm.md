# The algorithm, in full

What `scripts/rescue_rates.py` actually executes for the **logistic-population ensemble**
(the `communities` tag). Companion to [`rescue_rates.md`](rescue_rates.md), which explains *why*;
this file is the *what*, step by step, with every constant and every shortcut named.

The switched-linear-field control (`clean_dimscan.py`) is a separate algorithm and is not
described here.

---

## 0. Constants

Every number the program contains, in one place:

| symbol | code | value | what it is |
|---|---|---|---|
| $s$ | `S_INT` | $1.0$ | interaction strength; pair couplings scale as $s/\sqrt N$ |
| $\varepsilon$ | `EPS` | $0.75$ | environmental contrast, must be $<1$ |
| $\Delta t$ | `DT` | $0.005$ | RK4 step ceiling |
| $\theta$ | `MARGIN` | $3\times10^{-3}$ | decision margin on a growth rate |
| — | `SETTLE` | $250$ | transient in a fixed (or averaged) environment |
| — | `BURN` | $150$ | transient for a switching protocol |
| — | `MEAS` | $80$ | measurement window |
| — | `PERIODS` | $20$ | minimum number of periods in a protocol window |
| — | `TMULT` | $1$ | global multiplier on all four windows above (audit knob) |
| $p$ (fast) | `PS_FAST` | $11$ points, $\mathrm{linspace}(0.05,0.95)$ | duty cycles for the fast limit |
| $p$ (finite) | `PS_FIN` | $9$ points, $\mathrm{linspace}(0.1,0.9)$ | duty cycles for finite rate |
| $T$ | `TS_FIN` | $11$ points, $\mathrm{geomspace}(0.05,40)$ | periods for finite rate |
| — | `block` | $2\times10^5$ | draws screened per parallel call |
| — | `want` | $600$ | candidates gathered before an evaluation pass |
| — | `slice_max` | $150\ \mathrm{s}$ | cap on one dimension's time slice |

$s$ and $\varepsilon$ are the model. Everything else is numerics, resolution, or scheduling.

## 1. Indexing

$N$ species. **Species $N-1$ is the one being tested**; the other $n = N-1$ are the residents.
The residents are integrated; the tested species is never integrated — it is held at exactly zero
density and only its per-capita growth rate is evaluated.

Residents:
$$\dot x_i = x_i\Big(r_i^E - \sum_{j=0}^{n-1} M^E_{ij}x_j\Big), \qquad i=0\dots n-1$$

Tested species, at zero density:
$$h_E(\mathbf x) = r^E_{N-1} - \sum_{j=0}^{n-1} M^E_{N-1,j}\,x_j$$

$E\in\{1,2\}$ is the environment currently acting.

## 2. Drawing one community — `draw(N, seed, eps, s_int)`

Seed the generator with `seed`, then draw **in this exact order** (the order is part of the
definition, since it is what makes a seed reproducible):

1. $\sigma = s/\sqrt N$.
2. For each pair $i<j$, in row-major order: draw one $b\sim\mathrm{Normal}(0,\sigma)$ and set
   $$M^1_{ij}=M^2_{ij}=+b, \qquad M^1_{ji}=M^2_{ji}=-b .$$
   Antisymmetric, and **identical in the two environments**.
3. For each species $i=0\dots N-1$: draw two independent $u_i,v_i\sim\mathrm{Uniform}(-1,1)$ and set
   $$r_i^1 = 1+\varepsilon u_i, \quad r_i^2 = 1-\varepsilon u_i, \qquad
     M^1_{ii} = \frac{r^1_i}{1+\varepsilon v_i}, \quad M^2_{ii} = \frac{r^2_i}{1-\varepsilon v_i}.$$
   The diagonal is $r_i/K_i$ with $K_i^{1,2}=1\pm\varepsilon v_i$, so writing it this way is the
   same model as $r(1-x/K)$ with the self-limitation folded into the matrix.

Return $(M^1,M^2,\mathbf r^1,\mathbf r^2)$.

Note what is drawn but never used: $M^E_{N-1,N-1}$ (the tested species' own self-limitation — it is
infinitely rare, so it does not limit itself) and $M^E_{j,N-1}$ for $j<n$ (the residents never feel
the tested species). Only row $N-1$'s off-diagonal entries matter for the tested species.

## 3. One community, start to finish — `one(N, seed, eps, s_int, tmult)`

Returns a status and, if accepted, two numbers $\Phi_{\max}$ and $\lambda_{\max}$.

### 3a. Algebraic screen — two linear solves

Solve $M^E_{[0:n,0:n]}\,\mathbf e^E = \mathbf r^E_{[0:n]}$ for $E=1,2$ by LU (`np.linalg.solve`).

* If any $e^E_i \le 10^{-9}$ → **status 0**, "no positive interior equilibrium". Discard.
* Else if $h_1(\mathbf e^1)\ge 0$ **or** $h_2(\mathbf e^2)\ge 0$ → **status 1**, "not a loser in
  both". Discard.

This is the whole point of the screen: it costs two $n\times n$ solves instead of two
$250$-time-unit integrations, and it rejects $\ge 95\%$ of draws at every $N$ (and $99.7\%$ at
$N=20$).

### 3b. Settle the residents in each fixed environment

For $E=1$ then $E=2$, independently:

1. $\mathbf x \leftarrow (0.1,0.1,\dots,0.1)$ — always the same start, never the algebraic answer.
2. Take $\lfloor 250\,\texttt{tmult}/\Delta t\rfloor = 50\,000$ RK4 steps of step $\Delta t=0.005$.
   After every step, clamp $x_i \leftarrow \max(x_i,10^{-300})$.
3. During: if any $x_i>10^6$ or NaN → **status 2**, discard.
4. After: if any $x_i<10^{-9}$ → **status 2**, discard.

Call the results $\mathbf x^*_1$ and $\mathbf x^*_2$.

Then re-test the premise on the *integrated* states: if $h_1(\mathbf x^*_1)\ge0$ or
$h_2(\mathbf x^*_2)\ge0$ → **status 2**, discard. (Same test as 3a, now on the trajectory rather
than the algebra; it agrees with 3a to $1$–$2$ per few thousand.)

### 3c. Infinitely fast alternation — $\Phi_{\max}$

Initialise $\Phi_{\max}=-10^{18}$. For each of the $11$ duty cycles $p\in\{0.05,0.14,\dots,0.95\}$:

1. Average the model: $\bar M = pM^1+(1-p)M^2$, $\bar{\mathbf r}=p\mathbf r^1+(1-p)\mathbf r^2$.
   (This is exact in the limit $T\to0$: the residents cannot follow the flicker and feel only the
   time-averaged equations.)
2. $\mathbf x \leftarrow \tfrac12(\mathbf x^*_1+\mathbf x^*_2)$.
3. Take $50\,000$ steps ($250$ time units) to settle the averaged system.
4. Take $n_s=16\,000$ further steps ($80$ time units), accumulating $\bar h(\mathbf x)$ **before**
   each step, where $\bar h$ uses $\bar M,\bar{\mathbf r}$. Set $\Phi(p) = \mathrm{acc}/n_s$.
5. Reject this $p$ if the final state has any $x_i<10^{-9}$, $x_i>10^6$, or NaN.
6. $\Phi_{\max}\leftarrow\max(\Phi_{\max},\Phi(p))$.

The averaged system is *integrated* rather than solved algebraically, so that if it lands on a limit
cycle the average around the cycle is used.

### 3d. Finite rate — $\lambda_{\max}$

Initialise $\lambda_{\max}=-10^{18}$. For each of the $11\times9=99$ protocols
$(T,p)$, $T\in\{0.05,\dots,40\}$ geometric and $p\in\{0.1,\dots,0.9\}$:

1. Dwell times $s_1=pT$, $s_2=(1-p)T$. Substeps
   $$n_k=\max\!\Big(1,\Big\lfloor \frac{s_k}{\min(\Delta t,\,s_k/32)}\Big\rfloor\Big), \qquad
     \delta t_k = s_k/n_k .$$
   So each dwell gets **at least $32$ steps** *and* a step no larger than $0.005$ — computed
   separately per dwell, so a lopsided duty cycle does not force tiny steps through the long half.
2. Windows, period-aware:
   $$\texttt{burn}=\max(150,\,20T), \qquad \texttt{meas}=\max(80,\,20T).$$
3. $\mathbf x \leftarrow \tfrac12(\mathbf x^*_1+\mathbf x^*_2)$. Run **whole periods** —
   $n_1$ steps in environment 1, then $n_2$ in environment 2 — until elapsed $t\ge\texttt{burn}$.
4. Measure, again in whole periods until $t\ge\texttt{meas}$: at every substep add
   $h_E(\mathbf x)\,\delta t_E$ to `acc` and $\delta t_E$ to `tot`, using whichever environment is
   then acting, then step. Set $\lambda(T,p)=\mathrm{acc}/\mathrm{tot}$.
5. Reject this protocol if the final state has any $x_i<10^{-12}$, $x_i>10^6$, or NaN.
6. $\lambda_{\max}\leftarrow\max(\lambda_{\max},\lambda(T,p))$.

$\lambda(T,p)$ is the **Floquet exponent** of the tested species: its density obeys
$\frac{d}{dt}\ln z = h_E(\mathbf x(t))$, so the time average of $h$ over the residents' cycle is
exactly the exponential rate at which $z$ grows or decays. This is not a linear-response
approximation — it is exact at every switching rate.

Finally, since the fast limit is itself a protocol, enforce the nesting exactly:
$$\lambda_{\max}\leftarrow\max(\lambda_{\max},\Phi_{\max}).$$

Return **status 3** with $\Phi_{\max},\lambda_{\max}$.

## 4. The two probabilities — `rates(phi, lam, margin)`

Over accepted communities only, with $\theta=3\times10^{-3}$:

$$Q_1 = P\big(\lambda_{\max}>\theta\big), \qquad
  Q_2 = P\big(\lambda_{\max}>\theta \ \wedge\ \Phi_{\max}\le\theta\big).$$

Two more are recorded: $P(\Phi_{\max}>\theta)$ ("fast alternation alone works") and
$P(\lambda_{\max}-\Phi_{\max}>\theta)$ ("finite rate is merely *better*" — **not** a rescue rate;
it is $40$–$90\times$ larger than $Q_2$ and conflating them is the easy mistake).

## 5. Sampling loop — `run_communities`

Round-robin over $N=2\dots N_{\max}$, revisiting only dimensions with fewer than `target`
accepted systems, until the wall-clock deadline:

1. Time slice for this visit: $\min\big(150,\ \max(10,\ (\text{deadline}-\text{now})/\#\text{todo})\big)$
   seconds. Adaptive, because coexistence gets geometrically rarer with $N$ and a fixed draw cap
   would starve the largest $N$.
2. Until $600$ candidates are held or the slice expires: call `screen(N, 200000, seed0)`, which runs
   `prescreen` (§3a only) over $2\times10^5$ draws in a parallel loop. Seeds are
   $$\texttt{seed0} + 7919k,\qquad \texttt{seed0} = 1000003\,N + 7(\texttt{base}+\texttt{drawn}) + 11,$$
   with `base` the total already drawn for this $N$ read back from the checkpoint. Deterministic,
   and non-overlapping across restarts.
3. Keep the seeds with status $2$; these are the candidates.
4. `evaluate` them in one parallel pass — every iteration now costs the same, which is what keeps
   all cores busy. (Mixing microsecond rejections with second-long protocol scans in a single
   parallel loop left ~2 of 32 cores busy; splitting the passes was a $\sim13\times$ speed-up.)
5. Append one line $(N,\Phi_{\max},\lambda_{\max})$ per status-3 system to
   `outputs/rescue_raw_communities_s1_eps0.75.tsv`, and one line
   $(N,\ \texttt{drawn},\ \#\{\text{st}\ge1\},\ \#\{\text{st}\ge2\},\ \#\{\text{st}=3\})$ to
   `rescue_draws_…tsv`. Both flushed immediately, so an interrupt loses at most the batch in
   flight and re-running the command extends the sample.

Parallelism is numba `prange` inside one process; the parameters are in the filenames so two
ensembles can never be pooled by accident.

## 6. Aggregation — `aggregate`

Per $N$, from the two checkpoint files:

$$\text{coex\%} = \frac{\#\{\text{st}\ge1\}}{\#\text{drawn}}, \qquad
  P(\text{loser}\mid\text{viable}) = \frac{\#\{\text{st}\ge2\}}{\#\{\text{st}\ge1\}},$$

$$\mathbb E[\text{doomed per community}] = N\cdot P(\text{loser}\mid\text{viable}), \qquad
  \mathbb E[\text{saved per community}] = N\cdot P(\text{loser}\mid\text{viable})\cdot Q_1 .$$

Error bars are binomial, $\sqrt{q(1-q)/n_{\text{sys}}}$, and the two factors in `saved` are
combined in quadrature.

---

## Where the shortcuts are — stated plainly

**Exact, no approximation:** the growth-rate formula of §3d (a Floquet exponent); the nesting
$\lambda_{\max}\ge\Phi_{\max}$; the fast-switching limit as the $T\to0$ average.

**The single most important calibration.** At $N=2$ the two-species theorem says $Q_2$ is *exactly*
zero. The algorithm returns $0.02\%$ — one system in $4339$. **That number is the false-positive
rate of this entire pipeline**: grid resolution, margin, integration error, all of it. Any $Q_2$ of
the same size at larger $N$ is noise, and the measured $0.15$–$0.4\%$ for $N\ge5$ is about ten times
that floor.

**Selection, not construction.** Both premises — residents coexist, tested species is a loser in
both — are imposed by *throwing draws away*, at a cost of $8.6\times10^7$ draws for
$6.8\times10^4$ usable communities. So $Q_1,Q_2$ are conditional probabilities and mean nothing
without the base rate ($2$–$5\%$ of viable communities), which is why §6's absolute numbers are
reported alongside them.

**Coexistence is tested by a necessary condition, not a sufficient one.** §3a accepts a community if
the interior equilibrium exists and is positive. For Lotka–Volterra that is necessary for
coexistence, not sufficient. Communities whose residents coexist on a **limit cycle** rather than a
fixed point are therefore absent from the ensemble by construction. The follow-up integration in
§3b rejects only $1$–$2$ per few thousand candidates, so the screen is empirically near-lossless —
but "near-lossless" is measured against §3b's own criterion, which is the same criterion.

**Grid resolution cuts both ways.** $11$ duty cycles for the fast limit and $99$ protocols for
finite rate, with $T$ only in $[0.05,40]$. Underestimating $\lambda_{\max}$ pushes $Q_1$ and $Q_2$
*down*; underestimating $\Phi_{\max}$ pushes $Q_2$ *up*, because $Q_2$ requires $\Phi_{\max}\le\theta$.
So $Q_2$ is not a clean lower bound — and the fast side here is gridded rather than optimised,
unlike the linear-field control where it is refined by golden section. The $N=2$ row above is the
only real bound on the resulting error.

**One trajectory per community.** Every protocol starts from $\tfrac12(\mathbf x^*_1+\mathbf x^*_2)$.
If a switched system has several attractors, only the one reached from that point is seen.

**Rejected protocols vanish silently.** A protocol whose residents blow up or lose a species is
dropped from the maximum, but the community stays in the denominator. If *every* protocol is
dropped, $\Phi_{\max}=\lambda_{\max}=-10^{18}$ and the community is scored as "not saved" rather
than excluded. Conservative, but it is a choice.

**Inconsistent death thresholds:** $10^{-9}$ in the fixed-environment settle and the fast limit,
$10^{-12}$ in the finite protocols. The looser threshold for finite protocols is the permissive
direction for $Q_1$.

**Inconsistent transients:** the fast limit settles for $250$ time units, the finite protocols for
$\max(150,20T)$. Conservative on the fast side; the $20$-period floor was added after the fact,
and windows run in whole periods, so the true window is $\lceil\texttt{meas}/T\rceil T$.

**Fixed-step RK4, no error control**, with populations clamped at $10^{-300}$. Justified by the
audit rather than by theory: `python rescue_rates.py audit 4 10 20` gives median
$|\mathbf x-\mathbf x^*|/|\mathbf x^*| = 1.5\times10^{-14}$ (worst of $300$: $8\times10^{-4}$) and
**$0.00\%$ of individual verdicts flip at `TMULT` $=1,2,4$** at every $N$.

**One species tested per community.** The per-community counts of §6 are *reconstructed* from a
single tested species by exchangeability — all $N$ species come from the same distribution — not
counted directly. That is the one place exchangeability is used quantitatively.

**The tested species is infinitely rare.** $h$ is evaluated at zero density. This is exact for
whether it can invade, and says nothing about the community it would form if it did.

**Modelling choices** that a different choice would change: $r_i>0$ always, so a doomed species is
always one the community *suppresses*, never one that *starves* for lack of prey — the mechanism in
the solved two-species model is absent, and covering it needs self-limitation as its own
coefficient so $r$ can go negative (known gap, deliberately left open); the two environments are
exact mirror images ($\pm$ the same $u_i,v_i$), not independent draws; interactions are identical in
both environments, so the matrices differ *only* through the diagonal $r/K$ — if they did not differ
at all, an exact Lotka–Volterra identity would force $Q_2\equiv0$ for every $N$; interactions are
purely exploitative and zero-mean, so there is no net competition and no mutualism; the environment
is a deterministic square wave, never random.

**The $\varepsilon$-scan uses paired communities.** The seed formula in §5 ignores $\varepsilon$, so
at a given $N$ and draw index the interaction matrix and the $u_i,v_i$ are *the same* across
$\varepsilon$ — only their scaling changes. Common random numbers make the comparison between
$\varepsilon$ values sharper, but the four curves are not independent samples.

**Feasibility rejection is what limits interpretation most.** Coexistence falls by $\approx\times0.72$
per species added: $100\%$ at $N=2$, $13\%$ at $N=8$, $0.26\%$ at $N=20$. The large-$N$ points
describe an increasingly special slice of random communities. This is a known pathology of random
Lotka–Volterra systems rather than anything to do with switching, and §6's conditional quantities
are unaffected by it, but the communities themselves get less typical as $N$ grows. Reaching much
past $N\approx22$ would need *constructing* feasible communities rather than rejecting infeasible
ones — a different ensemble.
