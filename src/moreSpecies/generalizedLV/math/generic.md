# Why a community's rejects can be saved by switching

Companion to [../readme.md](../readme.md), which has the model, the knobs and the numbers.
This note is just the argument.

---

## 1. The starting point: a null result

From `2specEmbedding/math/embedding.md`, the extra growth rate switching buys an invader —
call it the **boost** —

$$\mathcal B=\lambda_{\text{fast}}-\tfrac12(\lambda_A+\lambda_B)
=\tfrac14\Big[\delta M_i-\langle M_i\rangle\,\bar M^{-1}\,\delta M\Big]\cdot\delta n ,$$

where $\langle\cdot\rangle$ is the average over the two environments and $\delta$ the difference.
Here the two environments have the **same** interaction matrix, so $\delta M=0$ and $\delta M_i=0$,
and therefore

$$\mathcal B=0\quad\text{exactly}.$$

For two species, alternating growth rates and nothing else does nothing whatsoever. So if we see an
effect in a big community, it is not the paper's mechanism.

## 2. Where the null leaks: species turnover

The derivation of that formula quietly assumed something: that the three equilibria — environment
$A$, environment $B$, and the averaged (fast-switching) system — are solved on the **same set of
surviving species**. Only then are they all solutions of $M n=g$ with the same $M$, so that
$\bar n=\tfrac12(n_A+n_B)$ and everything cancels.

In a big community that assumption fails, essentially always. With $\varepsilon_g=0.4$ and $S=20$
the surviving set was identical in all three cases in $0$ out of $3000$ draws. Different
environments starve different species.

Splitting the measured boosts by whether the surviving set happened to match (using small
$\varepsilon_g$ so that it sometimes does):

| surviving set | $\max\lvert\mathcal B\rvert$ |
|---|---|
| identical in $A$, $B$ and switched | $\sim5\times10^{-16}$ (machine zero) |
| not identical | $\sim10^{-2}$ |

**The whole effect is species turnover.** Nothing else contributes a thing.

## 3. Why the sign is consistent

With $M$ the same in both environments, the boost reduces to

$$\mathcal B_i=\sum_{j\neq i} a_{ij}\Big[\underbrace{\tfrac12\big(n_j^A+n_j^B\big)}_{\text{alternating}}-\underbrace{n_j^{\text{fast}}}_{\text{averaged}}\Big].$$

Read this as: *does the invader face more competitors when the environment alternates, or when it
sits at the average?* Measured over $3000$ draws, the bracket summed over all residents was
**positive every single time** (it is not positive species by species — only in total).

The reason is that abundances cannot go below zero. Suppose a competitor's "wanted" level is $-0.1$
in $A$ and $+0.5$ in $B$. It cannot be at $-0.1$; it is at $0$. So alternating between the two
static communities, its time-average is $\tfrac12(0+0.5)=0.25$. But the averaged environment wants
$\tfrac12(-0.1+0.5)=0.2$, which is positive and so is actually attained. Truncation at zero bends
the alternating average *upwards*.

Summed over a whole community this is a real gap: alternating environments carry more competitor
biomass than the averaged environment does. Fast switching therefore thins the competition, and the
species sitting just outside the community are the ones that benefit.

That gives the sign rule directly:

* **Net competition** ($a_{ij}>0$): the weights $a_{ij}$ are all positive, the positive sum is
  weighted positively, $\mathcal B>0$ systematically. Switching helps the excluded.
* **Zero-mean interactions** ($a_{ij}\sim N(0,a^2)$): the weights have random signs, and the sum is
  a coin flip. Measured mean $\mathcal B\approx0$, and under $2\%$ of eliminated species rescued —
  the same verdict as [`src/randomMatrix`](../../../randomMatrix/).

It also explains the asymmetry seen in the numbers. Thinning the competition lifts everybody's
growth rate a little, so it can push a marginal outsider in, but it has no reason to push an
established species out. Hence "rescued" is common and "lost by switching" is near zero.

## 4. Two steps, two different control parameters

There are two questions, and they are governed by different combinations of $S$ and $a$. Whether a
species is rescued comes down to a race between the **boost** $\mathcal B$ and the **depth of the
hole**, $\tfrac12(\lvert\lambda_A\rvert+\lvert\lambda_B\rvert)$, that it has to fill.

**The boost follows the total competition $C=a(S-1)$.** From §3, $\mathcal B_i=\sum_j a_{ij}[\cdots]_j$
is a sum of $S-1$ terms each of size $a$, so it scales with their product. Measured at matched $C=6$:
$0.178,\,0.156,\,0.142$ for $S=32,64,128$ — near enough constant. At matched $a=0.13$ it runs
$0.114,\,0.207,\,0.316$ — a factor of three.

**The depth follows the spread of the suppression, which is $C/\sqrt S$.** The suppression on species
$i$ is $h_i=\sum_j a_{ij}n_j$, a sum of $S-1$ random terms. Its *mean* over species grows like $C$, but
its *spread* grows only like $C/\sqrt S$: more competitors means more self-averaging. Since a species
is eliminated when $h_i$ exceeds its growth rate, the eliminated ones live in the upper tail of that
spread, and the tail is narrower in a bigger community.

Putting the two together explains both scalings we measure:

* **At fixed $C$, more species helps.** The boost stays put while the hole gets shallower, so the
  rescued fraction climbs.
* **At fixed $a$, more species barely changes the odds** for any one species, but far more species
  are eliminated, so the number living on switching grows steeply.
* **Elimination itself is a tail event**, which is why its threshold moves logarithmically: the
  curves collapse best on $C/\ln S$ rather than on $C$.

This is the same bookkeeping as model 01, where the boost was pinned at $1/6$ and only the hole depth
moved. **The community changes how deep the hole is, never how big the boost is.**

### The collapse

Comparing communities at matched harshness $E$ (the fraction they eliminate in both environments)
does *not* make the curves coincide: the rescued share $R$ is still cleanly ordered by community
size, with a $28\%$ spread. Size matters in its own right.

What does collapse is the *failure* share. Over $72$ points spanning $S=16$ to $256$,

$$1-R\approx\exp\!\big[-c(E)\,S^{p}\big],\qquad p=0.83\ (0.81\text{--}0.84),$$

with $c$ depending on harshness alone; the spread across sizes falls from $28\%$ to $1.9\%$. Both
round numbers are excluded over this range — $p=1/2$ gives $31.9\%$ and $p=1$ gives $17.6\%$.

That fit describes the simulated range, but the underlying law is simpler. Running the equations out
to $S=2\times10^{5}$ (free, since $S$ enters them only through the total competition) gives

$$1-R\;\propto\;\frac{e^{-b(E)^{2}S/2}}{\sqrt S}.$$

Rescue fails only when a species' competitive luck alone is bad enough to sink it — switching has
already cancelled its environmental luck — and competitive luck is an average over $S$ competitors, so
its spread shrinks like $1/\sqrt S$ while the mean holds steady. The failure share is then a
bell-curve tail cut off $b\sqrt S$ standard deviations out. The $S^{0.83}$ of the collapse is the local
slope of this law at sizes where the tail is only two or three standard deviations deep; by
$S=10^{5}$ that slope has climbed to $0.997$. Details in [tractability.md](tractability.md) §5b.

Either way the physical statement is the same, and now derived rather than fitted: failure dies off
**exponentially in community size**, far faster than any power law.

## 5. How fast must the environment switch?

Write the switching rate as $\alpha$, as in the paper: the environment is held for $1/\alpha$
(deterministic) or for an average of $1/\alpha$ (stochastic). Measured directly, with a hard
extinction threshold and no immigration:

| | rescued at fast switching | $\alpha$ for half of that | $\alpha$ for $95\%$ of it |
|---|---|---|---|
| $S=16$, $a=0.267$, deterministic | $0.47$ | $0.009$ | $0.017$ |
| $S=16$, $a=0.267$, stochastic | $0.47$ | $0.010$ | $0.092$ |
| $S=64$, $a=0.127$, deterministic | $0.80$ | $0.009$ | $0.023$ |
| $S=64$, $a=0.127$, stochastic | $0.81$ | $0.016$ | $0.539$ |

Two things to note.

**$\alpha_c$ is small.** The species grow at rates of order $1$, yet switching a hundred times more
slowly than that is already enough. The reason is that the thing which has to be outrun is not the
community relaxing but a species actually **dying out**. A species declining at per-capita rate
$\rho$ takes $\rho^{-1}\ln(n_0/n_{\text{ext}})$ to fall from its starting abundance to the
extinction threshold, and with $n_0=0.1$, $n_{\text{ext}}=10^{-8}$ that logarithm is about $16$. As
long as the environment turns over before then, the doomed species gets a reprieve and the community
never actually loses it — which is exactly the crowded, thin state that lets outsiders in. So
$\alpha_c$ is smaller than the growth rates by roughly that logarithm, and it depends only
logarithmically on how small an abundance counts as extinct.

**Random switching needs to be faster.** Both protocols reach the same ceiling and cross halfway at
much the same rate, but the approach differs: deterministic switching is at $95\%$ of the ceiling by
$\alpha\approx0.02$, whereas random switching needs $\alpha\approx0.5$. With exponential dwell
times you occasionally draw a long spell in one environment, and one long spell is enough to finish
off a species that regular switching would have carried through. This is the same conclusion the
paper reaches for two species.
