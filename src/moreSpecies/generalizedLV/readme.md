# 02 — can switching save the species a community throws out?

Take a random community of competing species and two environments. Some species die out in
environment $A$ held fixed, and also die out in $B$ held fixed. Ask: if the environment keeps
flipping between the two, can any of those species survive?

**Yes — and usually most of them.**

## The model

$$\frac{dn_i}{dt}=n_i\Big(g_i^E-n_i-\sum_{j\neq i}a_{ij}\,n_j\Big)$$

Ordinary Lotka–Volterra. Two knobs, nothing hidden:

* $S$ — how many species there are.
* $a$ — how strongly a pair competes: $a_{ij}$ drawn uniformly between $0$ and $2a$.

Each species limits itself with strength $1$, which just fixes the scale of abundances. There is no
$1/S$ or $1/\sqrt S$ buried anywhere, so "more species" and "stronger competition" are two separate
moves. A species that falls below $10^{-8}$ is dead and stays dead — no immigration, no reseeding.

The two environments differ only in growth rates: $g_i^{A}=1+0.4\,\xi_i$ and $g_i^{B}=1-0.4\,\xi_i$,
with $\xi_i$ random. Competition is identical in both. That is on purpose: with only two species,
changing growth rates alone gives *no* benefit from switching at all, so anything we see here is new.

## What we measure

Start every species at $0.1$ and let the system run: in $A$ held fixed, in $B$ held fixed, and with
the environment flipping.

* **eliminated in both** — dies out in $A$, and dies out in $B$.
* **rescued** — eliminated in both, but still alive when the environment flips.

$12800$ species are tested at each point, whatever $S$ is.

## Result 1 — how many, and what fraction

`plots/generic_vs_a_*`: the fraction of species eliminated in both environments (left), and the
fraction of *those* that switching brings back (right), against competition strength, one line per
community size.

| $S$ | $a$ | eliminated in both | of those, rescued |
|---|---|---|---|
| 16 | 0.207 | $4.6\%$ | $58\%$ |
| 16 | 0.288 | $15.9\%$ | $43\%$ |
| 64 | 0.107 | $14.3\%$ | $84\%$ |
| 64 | 0.149 | $29.6\%$ | $68\%$ |
| 128 | 0.056 | $11.6\%$ | $98\%$ |
| 128 | 0.107 | $40.6\%$ | $75\%$ |

Reading the two panels:

* **Stronger competition throws out more species, and saves a smaller share of them.** At $S=64$ the
  rescued share falls from $95\%$ to $52\%$ as $a$ goes from $0.077$ to $0.207$.
* **Bigger communities throw out more species at a given competition strength**, because each species
  is being pushed on by more neighbours.
* **The effect only ever runs one way.** The opposite event — a species that lives in both fixed
  environments but dies when they alternate — is rare: usually $0\%$ of such species and at worst
  $6\%$, against rescue shares of $20$–$100\%$.
* **It needs real competition.** If the interactions are made zero on average (helping as often as
  harming), the effect disappears completely: under $1.6\%$ rescued at every size.

## Result 2 — does having more species help or hurt?

**It helps, strongly.** In a large enough community, essentially *every* species that both fixed
environments eliminate is brought back by switching.

The comparison has to be made carefully, though, and that is why the two panels of Result 1 look like
they disagree. At a fixed competition strength $a$, a bigger community is automatically far harsher —
going from $S=16$ to $S=128$ at $a=0.15$ takes the fraction eliminated from $0.6\%$ to $53\%$. So
comparing at fixed $a$ confounds "more species" with "much harsher", and there is no way to read off
whether diversity itself helps.

The fair comparison is at **matched harshness**: put communities side by side that eliminate the same
fraction of their species, and ask what switching then does. Three things can be counted:

* $R$ — of the species eliminated in both, the share switching saves
* $P=E\times R$ — the share of *all* species that live only because of switching
* $k=P\times S$ — how many such species there are per community

`plots/generic_collapse_*`, and the numbers:

| harshness $E$ | | $S=16$ | $S=32$ | $S=64$ | $S=128$ | $S=256$ |
|---|---|---|---|---|---|---|
| $0.05$ | $R$ | $0.53$ | $0.75$ | $0.91$ | $0.99$ | $1.00$ |
| | $P$ | $0.027$ | $0.038$ | $0.045$ | $0.050$ | $0.050$ |
| | $k$ | $0.4$ | $1.2$ | $2.9$ | $6.4$ | $12.8$ |
| $0.10$ | $R$ | $0.47$ | $0.70$ | $0.87$ | $0.98$ | $1.00$ |
| | $P$ | $0.047$ | $0.070$ | $0.087$ | $0.098$ | $0.100$ |
| | $k$ | $0.8$ | $2.2$ | $5.6$ | $12.6$ | $25.6$ |
| $0.20$ | $R$ | $0.42$ | $0.60$ | $0.77$ | $0.94$ | $0.99$ |
| | $P$ | $0.084$ | $0.119$ | $0.154$ | $0.188$ | $0.199$ |
| | $k$ | $1.3$ | $3.8$ | $9.9$ | $24.1$ | $50.9$ |
| $0.30$ | $R$ | – | $0.48$ | $0.66$ | $0.86$ | $0.97$ |
| | $P$ | – | $0.145$ | $0.198$ | $0.257$ | $0.291$ |
| | $k$ | – | $4.6$ | $12.6$ | $32.9$ | $74.4$ |

All three go **up**. $R$ climbs to $1$; $P$ climbs and levels off at $E$ (once every reject is saved,
the share of the community living on switching is just the share that gets eliminated); and $k$ ends
up growing in proportion to $S$.

**Is harshness the whole story? No — and that is the result.** `plots/generic_collapse_*` panel (a)
plots the rescued share against harshness for every community size. The curves are cleanly separated
and ordered by size, with a $28\%$ spread. So knowing how harsh a community is does *not* tell you how
well switching works; the number of species matters on its own.

**What does collapse.** Panel (b): take the share switching *fails* to save, $1-R$, and form
$-\ln(1-R)/S^{p}$. With $p$ fitted from the data ($72$ points, $S=16\dots256$), every community size
falls on one curve — the spread drops from $28\%$ to $\mathbf{1.9\%}$. So, empirically over this
range,

$$1-R \;\approx\; \exp\!\big[-c(E)\,S^{p}\big],\qquad p=0.83\ (0.81\text{--}0.84),$$

with $c$ a function of harshness alone. (This is a good description of the data but not the true law
— see below.) The exponent is sharply determined and neither round number
comes close: at $p=1/2$ the spread is $31.9\%$ and at $p=1$ it is $17.6\%$, against $1.9\%$ at
$p=0.83$.

| $p$ | $0.5$ | $0.6$ | $0.7$ | $0.8$ | $\mathbf{0.83}$ | $0.9$ | $1.0$ | $1.2$ |
|---|---|---|---|---|---|---|---|---|
| spread across $S$ | $31.9\%$ | $22.3\%$ | $12.5\%$ | $3.3\%$ | $\mathbf{1.9\%}$ | $7.9\%$ | $17.6\%$ | $36.9\%$ |

### What the law really is

The equations of Result 4 have no upper limit on community size, so they can be run at $S=200{,}000$
and the law read off directly rather than fitted. `plots/generic_tail_*`, working in
[math/tractability.md](math/tractability.md) §5b.

**A species is sunk by two kinds of bad luck: a bad environment, and a bad draw of competitors.
Switching cancels the first one. The second is an average over $S$ competitors, so it shrinks like
$1/\sqrt S$.** A species is therefore left behind only if competitive luck *alone* is enough to sink
it, and the chance of being that unlucky is an ordinary bell-curve tail, cut off further and further
out as the community grows:

$$1-R\;\propto\;\frac{e^{-b(E)^{2}S/2}}{\sqrt S}$$

with $b$ set by harshness alone. Measured directly: the mean abundance under switching holds steady
($0.107\to0.094$ from $S=16$ to $2\times10^{5}$) while its spread across species collapses
($0.191\to0.0012$, i.e. as $1/\sqrt S$).

So the true dependence on community size is $e^{-\text{const}\times S}$, not $S^{0.83}$. The exponent
$0.83$ fits well up to $S=256$ because the bell-curve tail is only two or three standard deviations
deep there, and the $1/\sqrt S$ out front is still competing with it; by $S=10^{5}$ the effective
exponent has climbed to $0.997$. Fitting up to $S=256$ and predicting $S=200{,}000$: the truth is
$3216$, the bell-curve law gives $3211$, the $S^{0.83}$ fit gives $1078$.

The practical content: **failure dies off exponentially with community size**, far faster than any
power law, which is why $R$ is already $0.99$ at $S=128$ and $1.00$ at $S=256$.

**Why.** The suppression a species feels is a sum of $S$ separate competitive pushes. Its average
grows with the total competition $C=a(S-1)$, but its *spread from species to species* grows only like
$C/\sqrt S$ — the more competitors, the more the luck averages out. So in a bigger community the
species that fall below the line fall only just below it. Meanwhile the boost switching gives is set
by the total $C$ and does not shrink. A boost of unchanged size fills a shallower hole, and past some
size it fills essentially all of them.

**The one thing that does go down.** At fixed *total* competition $C$ rather than fixed harshness, the
share of all species living on switching falls with $S$ ($0.057\to0.037\to0.015$ for $S=16,32,64$ at
$C=4$). That is not the effect weakening: at fixed $C$ a bigger community eliminates fewer species in
the first place, so there are fewer to rescue. Conditioned on the same number being eliminated,
everything points the same way.

## Result 3 — how fast must the environment switch?

`plots/generic_vs_alpha_*`. The environment switches at rate $\alpha$: **deterministic**, holding
each environment for exactly $1/\alpha$, and **random**, flipping at rate $\alpha$ so dwell times are
exponential with mean $1/\alpha$ — the two protocols in the paper. Every curve uses the same
competition strength $a=0.2$, so only the community size changes between them. The scan runs from
$\alpha=10^{-4}$ to $20$.

| $S$ | eliminated in both | rescued at fast switching | $\alpha_c$ (deterministic) | $\alpha_c$ (random) |
|---|---|---|---|---|
| 16 | $3.2\%$ | $0.46$ | $0.0054$ | $0.0061$ |
| 32 | $19.9\%$ | $0.62$ | $0.0090$ | $0.0083$ |
| 64 | $40.8\%$ | $0.56$ | $0.0134$ | $0.0274$ |
| 128 | $62.0\%$ | $0.42$ | $0.0187$ | $0.0736$ |

**Very slow switching saves nobody**, as it must: by $\alpha=10^{-4}$ the rescued fraction is $0.000$
in every case. Slow alternation is in fact *worse* than either fixed environment on its own, because
you suffer both sets of deaths one after the other.

**The rate needed is small, and grows with community size.** $\alpha_c$ runs
$0.005\to0.019$ as the community grows from $16$ to $128$ species. Since the species themselves grow
at rates of order $1$, even the largest of these is slow switching: flipping fifty times more slowly
than a species grows is still fast enough. What has to be outrun is not the community settling down
but a species actually dying out, and falling from $0.1$ to nothing takes far longer than growing.
Bigger communities need faster switching because more species are on the edge at once.

**Random switching needs to be much faster, increasingly so with size.** Both protocols reach the
same ceiling, but reaching $95\%$ of it takes $\alpha\approx0.012$ to $0.043$ with regular switching
and $\alpha\approx0.07$ to $5.6$ with random switching — a gap that widens from five-fold at $S=16$ to
a hundred-fold at $S=128$. With random dwell times you occasionally draw a long spell in one
environment, and one long spell finishes off a species that regular switching would have carried
through. The bigger the community, the more species are exposed to that risk. This is the same
conclusion the paper reaches for two species.

## Result 4 — can any of this be derived, or is it only numbers?

**Most of it can be derived.** Full working in [math/tractability.md](math/tractability.md);
`plots/generic_theory_*` compares it to the simulations.

The idea is short. Each species is pushed down by the sum of its competitors' abundances. That sum has
many independent terms, so across species it is bell-shaped, and a species is described by just two
numbers: how hard it is pushed on average, and how much that push varies from species to species. A
species survives an environment when its own push happens to be small enough. Writing down that the
abundances make the pushes and the pushes make the abundances gives a small closed set of equations —
not solvable with pen and paper, but solvable in seconds on a laptop, with **no community simulated at
all**. One piece of luck makes this exact rather than approximate: $a_{ij}$ and $a_{ji}$ are drawn
independently, so the usual feedback correction drops out.

Comparing the two curves of Result 1 against the equations, over $77$ points spanning five community
sizes and the whole range of competition strength:

| | mean error |
|---|---|
| fraction eliminated in both | $0.030$ |
| of those, fraction rescued | $0.039$ |

So both curves come out of the equations to within a few per cent.

The equations also say *why* the effect is one-sided, without any simulation. Being eliminated in both
fixed environments means being pushed hard in both; the average of two large pushes is large, but the
species is compared against a line that has also moved, and the truncation at zero — dead species
contribute nothing — makes the averaged push smaller than the average of the two pushes. That gap is
the whole rescue, and it can only have one sign.

**What is not derived.** The *rate* the environment must switch at is a different question, handled by
Floquet theory in the same note. The scaling comes out right — $\alpha_c$ is set by how fast a doomed
species decays against how far it has to fall to die, and that combination is constant to $3\%$ over
four decades of extinction threshold — but the predicted number is about $3\times$ too large at every
community size. The likely reason is that a species must lose ground over several cycles, not one
dwell.

## What the code actually does

Worth being explicit, because the two results are computed in different ways.

**Result 3 is plain numerical integration** of the coupled equations — fixed-step RK4 on
$\dot n_i = n_i(g_i^E - n_i - \sum_j a_{ij}n_j)$, with the environment's $g^E$ swapped on schedule.
There are exactly two departures from that:

1. **A hard extinction threshold.** A species falling below $10^{-8}$ is set to zero and stays there.
   This is a modelling choice, not a numerical trick: a differential equation never reaches zero, so
   without it nothing ever goes extinct and the question cannot be asked. It stands in for a finite
   population.
2. **A shortcut for long dwells.** Once every surviving species has a per-capita growth rate below
   $10^{-7}$, nothing more will change before the environment flips, so the code jumps to the end of
   that dwell instead of integrating a stationary state. This is what makes $\alpha=10^{-4}$
   affordable. It is checked below and changes nothing.

That is all. There is no immigration, no reseeding, no averaging, no linearisation, and no analytic
shortcut anywhere in Result 3.

**Result 1 is not integration at all.** It solves for equilibria with linear algebra — find the set
of species that can all coexist at positive abundance with no excluded species able to invade — and
it represents fast switching by the *averaged* system, $\bar g=\tfrac12(g^A+g^B)$. That is exact only
in the limit of infinitely fast switching. It is used because it is thousands of times cheaper, which
is what makes the wide scan over $S$ and $a$ possible. Its justification is that it agrees with the
honest integration, which is checked below.

## Verification

Everything in `outputs/checks/`, all at $S=64$, $a=0.2$, comparing the rescued fraction over the
whole $\alpha$ range against the production settings.

| what was changed | largest change, deterministic | random |
|---|---|---|
| stationary-shortcut turned off (brute force) | $0.000$ | $0.000$ |
| time step halved ($0.005\to0.0025$) | $0.000$ | $0.000$ |
| every run made $4\times$ longer | $0.023$ | $0.044$ |
| extinction threshold $10^{-8}\to10^{-6}$ | $0.106$ | $0.066$ |
| extinction threshold $10^{-8}\to10^{-10}$ | $0.088$ | $0.033$ |

* **The shortcut is exact** — identical to brute-force integration to three decimals.
* **The integration is converged** — halving the step changes nothing, and no run ever hit the
  blow-up guard ($0$ of $1080$).
* **The runs are long enough**, to a few per cent. The random protocol drifts a little more: with
  random dwell times, the longer you watch the more likely a marginal species eventually meets a
  spell long enough to kill it, so there is no exactly steady state, only a very slowly decaying one.
  That is physics, not numerics.
* **The one thing that genuinely matters is the extinction threshold**, at the $0.1$ level for a
  hundred-fold change either way. That is expected rather than worrying: the threshold decides how
  long a doomed species can hang on, which is exactly what the mechanism trades on. It stands in for
  population size, so the honest statement is that larger populations are rescued more easily and
  tolerate slower switching.

**Result 1 against direct integration.** At $S=16$, $a=0.267$:

| | equilibrium calculation | direct integration |
|---|---|---|
| fraction eliminated in both | $0.133$ | $0.136$ |
| of those, fraction rescued | $0.463$ | $0.471$ |

## Why it works

Full argument in [math/generic.md](math/generic.md). In short: each fixed environment kills off a
large slice of the community — a *different* slice each time, because a species that grows well in
one environment grows badly in the other. When the environment keeps flipping, every species gets a
mixture of good and bad times, hardly anyone is unlucky enough to die, and the community stays large
with everyone at low abundance. Measured at $S=64$, $a=0.127$: about $25$ species out of $64$ survive
each fixed environment, but about $57$ survive when it flips. A crowd of small competitors presses less hard on an
outsider than a few large ones do, so the species sitting just outside can get in.

This also explains why it only runs one way. Thinning the competition lifts everyone a little, which
can let a marginal outsider in but gives no reason to push an established species out.

## Why this does not contradict `randomMatrix`

That earlier attempt found no effect, and the two results agree. Run this model with the interactions
it used — zero on average, helping as often as harming — and the effect vanishes here too
(under $1.6\%$ rescued, mean benefit $\pm0.001$). Three things differ in the competitive case:

1. **Species can actually die here.** `randomMatrix` is a linear model of small wobbles about a
   coexisting state; nothing is ever removed. Extinction is the whole mechanism, and a linear model
   has no room for it.
2. **It is a different question** — whether one rare species can get in, not whether the whole
   community is stable.
3. **It is not the "averaging shrinks the variance" effect** that `randomMatrix` dismissed as
   trivial. Here the competition matrix is *identical* in the two environments, so there is no
   variance to shrink. The benefit exists only because who survives is not a smooth function of the
   growth rates — it jumps when a species dies.

What is still true, and worth being honest about, is that this is an averaging effect: the rescued
share never rises above its fast-switching value. `randomMatrix`'s sharpest negative — that switching
at a finite rate buys nothing on top of averaging — is not contradicted.

## Caveats

* When competition is strong the community has more than one possible outcome and the equilibrium
  calculation stops having a single answer. Points where that happens for more than $5\%$ of draws
  are dropped, which is why each $S$ covers a different range of $a$.

## Files

```
scripts/simulate_generic.cpp       scan over community size and competition strength
scripts/simulate_generic_ode.cpp   switching rate, deterministic and stochastic
scripts/theory_cavity.py           the self-consistent equations of Result 4
scripts/tail_analysis.py           the same equations at huge S, for the tail law
scripts/plot_generic.py            all four figures and the tables
```

```bash
g++ -O3 -march=native -fopenmp -o scripts/simulate_generic     scripts/simulate_generic.cpp
g++ -O3 -march=native -fopenmp -o scripts/simulate_generic_ode scripts/simulate_generic_ode.cpp
./scripts/simulate_generic 0.4 0.0 0 outputs/generic_competitive.tsv        # main
./scripts/simulate_generic 0.4 0.0 1 outputs/generic_mixed.tsv              # zero-mean control
./scripts/simulate_generic 0.4 0.2 0 outputs/generic_competitive_eK0.2.tsv  # + carrying capacity
./scripts/simulate_generic 0.4 0.0 0 outputs/generic_competitive_S256.tsv 256  # one more size
./scripts/simulate_generic_ode 80 0.4 outputs/generic_alpha.tsv 1 0.005 1 0   # switching rate
# convergence checks.  Arguments after the filename are: run-length multiplier,
# time step, stationary-shortcut on/off, which case, extinction threshold.
./scripts/simulate_generic_ode 40 0.4 outputs/checks/chk_t1.tsv     1 0.005  1 2
./scripts/simulate_generic_ode 40 0.4 outputs/checks/chk_t4.tsv     4 0.005  1 2
./scripts/simulate_generic_ode 40 0.4 outputs/checks/chk_noskip.tsv 1 0.005  0 2
./scripts/simulate_generic_ode 40 0.4 outputs/checks/chk_dt2.tsv    1 0.0025 1 2
./scripts/simulate_generic_ode 40 0.4 outputs/checks/chk_ext6.tsv   1 0.005  1 2 1e-6
./scripts/simulate_generic_ode 40 0.4 outputs/checks/chk_ext10.tsv  1 0.005  1 2 1e-10
python scripts/theory_cavity.py curve   # tabulate the equations (~15 min)
for E in 0.05 0.1 0.2 0.3; do python scripts/tail_analysis.py $E; done   # tail law
python scripts/tail_analysis.py check   # exact solver vs the sampled one
python scripts/plot_generic.py
```
