# Is this analytically tractable, and does Floquet theory help?

Short answers, and they differ by question.

* **How the rescue probability scales with the number of species** (Results 1 and 2): tractable, but
  *not* by Floquet. That question lives in the fast-switching limit, where Floquet has already done
  its job and degenerates. What is left is the statistical mechanics of random Lotka–Volterra
  equilibria — the cavity method — which is well developed and directly applicable (§§1–6).
* **The critical switching rate $\alpha_c$** (Result 3): this *is* a Floquet question, and Floquet
  gives an exact reduction — all of the $\alpha$-dependence sits in the residents' time-averaged
  abundances. Combined with one extra ingredient it predicts how $\alpha_c$ *scales*, correctly, but
  overshoots its absolute value by a factor of about three (§7).

---

## 1. Where Floquet theory ends

Floquet theory gives us the survival criterion, and it is the reason the criterion has the form it
does. With a species rare, its log-abundance obeys $\frac{d}{dt}\ln n_i = G_i(t)$, and over a period
of the resident community's cycle the growth is the time average of $G_i$. That average is the
Floquet exponent transverse to the resident orbit, and it decides survival. Nothing about that
changes when you go from two species to many — it is the same statement with a bigger resident
attractor.

But everything in Results 1 and 2 lives in the **fast-switching limit**, where the resident cycle
shrinks to a point: the community sits at the equilibrium of the time-averaged system. There is no
periodic orbit left, so the Floquet exponent degenerates into an ordinary invasion growth rate at a
fixed point,

$$\lambda_i=\bar g_i-\sum_j \bar M_{ij}\,\bar n_j .$$

Floquet theory tells us this is the right quantity, and then has nothing further to say. It would
have more to say at finite switching rate, where the resident attractor really is a limit cycle —
that is Result 3, and it is exactly where the $\alpha$-dependence comes from.

So the question "how does the rescue probability scale with the number of species?" is not a Floquet
question at all. It is a question about the equilibria of a random competition matrix.

## 1b. The equations, written down and solved

Sections 2–6 set this up; `scripts/theory_cavity.py` carries it out. The result is that the whole
community reduces to **one species facing a random load**, with the load's mean and variance closed
self-consistently on the abundances. Solved numerically (no community is ever simulated), it
reproduces the measurements:

| quantity | mean error against simulation |
|---|---|
| surviving fraction, one fixed environment | $3.1\%$ |
| surviving fraction, averaged environment | $4.3\%$ |
| fraction eliminated in both, $E$ | $3.0\%$ |
| of those, fraction rescued, $R$ | $3.9\%$ |

The last two are measured over $77$ points spanning $S=16$–$256$ and competition strength
$0.03$–$0.35$, with nothing fitted. The residual error
is systematic — the equations slightly overestimate survival everywhere — which is the expected
finite-community correction to a large-$S$ theory.

## 2. What the remaining problem is

That problem has a standard tool: the **cavity method** for random Lotka–Volterra communities
(Bunin; Galla; Barbier, Arnoldi, Bunin & Loreau). It works because the quantity that decides each
species' fate is a sum of many weak independent contributions and is therefore Gaussian.

Write the competitive load on species $i$,

$$h_i=\sum_{j\neq i}a_{ij}\,n_j .$$

With $a_{ij}$ drawn independently from $\mathrm{U}(0,2a)$ — mean $a$, variance $a^2/3$ — and the $n_j$
effectively independent of the particular row $i$, the central limit theorem gives, across species,

$$\langle h\rangle = a\,N_{\text{tot}}\;=\;C\,\langle n\rangle ,\qquad
\mathrm{sd}(h)=\frac{a}{\sqrt3}\sqrt{\textstyle\sum_j n_j^{2}}
=\frac{C}{\sqrt3}\,\sqrt{\frac{\langle n^{2}\rangle}{S}},$$

using $C=a(S-1)$. **The mean load is set by the total competition $C$; the spread from species to
species shrinks like $C/\sqrt S$.** That is the self-averaging statement asserted in
[generic.md](generic.md), now derived.

## 3. The three conditions become one inequality

Our two environments are deliberately antisymmetric, $g_i^{A,B}=1\pm\varepsilon\,\xi_i$, so the
averaged growth rate is exactly $\bar g_i=1$ for **every** species. The three conditions are then

$$\underbrace{h_i^{A}>1+\varepsilon\xi_i}_{\text{dies in }A},\qquad
\underbrace{h_i^{B}>1-\varepsilon\xi_i}_{\text{dies in }B},\qquad
\underbrace{\bar h_i<1}_{\text{survives switching}} .$$

Add the first two. The $\xi_i$ cancels, leaving

$$\tfrac12\big(h_i^{A}+h_i^{B}\big)>1 .$$

So define the **excess** and the **boost**

$$\delta_i=\tfrac12\big(h_i^{A}+h_i^{B}\big)-1>0,\qquad
\Delta_i=\tfrac12\big(h_i^{A}+h_i^{B}\big)-\bar h_i\;\ge 0 ,$$

and the whole problem reduces to a single comparison:

$$\boxed{\ \text{rescued}\iff \delta_i<\Delta_i\ }$$

$\delta_i$ is how far past the line the species was pushed; $\Delta_i$ is how much less competition it
feels in the averaged community than in the alternating one. This is the "boost versus hole depth"
bookkeeping used throughout, derived rather than asserted. It also makes the sign rule obvious:
$\Delta_i\ge0$ because of the truncation at zero (§3 of [generic.md](generic.md)), so switching can
only ever help.

## 4. What that predicts for the scaling

Now put in the scales.

* $\delta$ is Gaussian across species with spread $\propto C/\sqrt S$, conditioned to be positive. So
  a typical eliminated species sits an amount $\delta\sim C/\sqrt S$ past the line.
* $\Delta$ is the truncation gap. It is built from the total competition and does **not** shrink with
  $S$; measurements give $\Delta$ nearly constant at fixed $C$ ($0.178,0.156,0.142$ for
  $S=32,64,128$ at $C=6$).

Therefore $\Delta/\delta\propto\sqrt S$, and

$$1-R=\Pr(\delta>\Delta)\;=\;Q\!\left(\frac{\Delta}{\mathrm{sd}(\delta)}\right)
\;\sim\;Q\big(b(E)\sqrt S\big)
\;\simeq\;\frac{e^{-b^{2}S/2}}{b\sqrt{2\pi S}},$$

with $Q$ the Gaussian tail. **The prediction is a Gaussian tail evaluated at an argument growing like
$\sqrt S$** — that is, failure falling like $e^{-\text{const}\times S}$ with an algebraic $1/\sqrt S$
prefactor.

## 5. How that compares with the measurement

Fitting the data to a pure stretched exponential $1-R=\exp[-c(E)S^{p}]$ gives $p\approx0.8$, stable
across sub-ranges ($0.83$ for $S=16$–$64$, $0.83$ for $32$–$128$, $0.80$ for $64$–$256$). On the full
five-size data the best fit is $p=0.83$, tightly bounded at $0.81$–$0.84$ (spread across sizes
$1.9\%$, against $31.9\%$ at $p=1/2$ and $17.6\%$ at $p=1$).

That is *not* in conflict with §4, and the reason is the prefactor. Over a finite range of $S$, the
predicted form $e^{-b^{2}S/2}/\sqrt S$ has local slope

$$\frac{d\ln[-\ln(1-R)]}{d\ln S}=1-\frac{\ln S+\text{const}}{b^{2}S/2+\ldots}<1,$$

so it *looks* like a stretched exponential with an exponent somewhat below $1$. Getting $p\approx0.8$
from a law whose true asymptotic exponent is $1$ is exactly what a $1/\sqrt S$ prefactor does over a
decade and a half in $S$.

## 5b. What the law is

The equations have no upper limit on $S$: community size enters only through $C=a(S-1)$ and
$v_0=C^2/3(S-1)$, so they can be solved at $S=2\times10^5$ and the law read off rather than fitted.
`scripts/tail_analysis.py` does this, with the fixed point solved by exact quadrature and the tail
kept in log space so $1-R$ stays accurate down to $10^{-300}$.

**The mechanism in one line.** A species is sunk by two kinds of bad luck: a bad environment
($\pm\epsilon\xi_i$), and a bad draw of competitors. Switching to the averaged environment cancels the
first exactly, leaving only the second — and competitive luck is an average over $S$ competitors, so
it shrinks like $1/\sqrt S$ while the mean abundance stays put. At $E=0.20$:

| $S$ | $16$ | $64$ | $256$ | $4595$ | $2\times10^{5}$ |
|---|---|---|---|---|---|
| mean abundance under switching | $0.107$ | $0.101$ | $0.096$ | $0.094$ | $0.0938$ |
| its spread across species | $0.191$ | $0.080$ | $0.035$ | $0.0077$ | $0.0012$ |
| spread $\times\sqrt S$ | $0.764$ | $0.637$ | $0.557$ | $0.525$ | $0.523$ |

So the threshold measured in standard deviations is $q=b(E)\sqrt S$, and a species is left behind only
if competitive luck alone can sink it. That is a bell-curve tail, cut off further out as the community
grows:

$$-\ln(1-R)=\frac{q^{2}}{2}+\ln q+c(E),\qquad q=b(E)\sqrt S,$$

equivalently $1-R\propto e^{-b^{2}S/2}/\sqrt S$. The remainder after subtracting the first two terms
is constant to four digits over the top three decades — at $E=0.10$ it runs
$-0.3537,-0.3555,-0.3553,-0.3529$ from $S=4.6\times10^3$ to $2\times10^5$. Fitted values:

| harshness $E$ | $0.05$ | $0.10$ | $0.20$ | $0.30$ |
|---|---|---|---|---|
| $b$ | $0.2490$ | $0.2238$ | $0.1792$ | $0.1414$ |
| $c$ | $-0.97$ | $-0.35$ | $+0.20$ | $+0.48$ |

**So the size dependence is $e^{-\text{const}\times S}$, not $S^{0.83}$.** The $S^{0.83}$ of §5 fits
the simulated range because the tail is only two or three standard deviations deep there and the
$1/\sqrt S$ prefactor still competes with the leading term. The local slope
$d\ln[-\ln(1-R)]/d\ln S$ gives it away by drifting upward, in the equations and in the simulations
alike:

| $S$ range | $16$–$32$ | $32$–$64$ | $64$–$128$ | $128$–$256$ | $10^3$–$10^4$ | $10^4$–$2\times10^5$ |
|---|---|---|---|---|---|---|
| simulation | $0.795$ | $0.794$ | $0.862$ | $0.841$ | – | – |
| equations | $0.751$ | $0.794$ | $0.837$ | $0.872$ | $0.97$ | $0.995$ |

It reaches $0.997$–$0.999$ at every harshness tested. Fitting on $S\le256$ and predicting
$S=2\times10^5$ at $E=0.20$: the truth is $3216$, the bell-curve law gives $3211$, the $S^{0.83}$ fit
gives $1078$.

`plots/generic_tail_*` shows the law with both fits extrapolated, and the local slope running to $1$.

## 6. Caveat on the numerics

Different community sizes reach different ranges of harshness: at $S=16$ the accessible range is
$E\in[0.003,0.20]$, while at $S=256$ it is $E\in[0.15,0.64]$. The window common to all sizes,
$E\in[0.15,0.20]$, is therefore narrow, and a collapse tested only there is weak evidence — over a
short interval a single fitted exponent can line up almost any monotone family. That is exactly why
§5b does not rely on a collapse at all: it reads the exponent off directly at sizes no simulation
reaches.

## 7. Floquet and the critical switching rate

This is where Floquet theory does earn its keep, and it gives an exact reduction.

Under deterministic switching the resident community settles onto an orbit $n(t)$ of period
$T=2/\alpha$. The invader's Floquet exponent is the time average of its per-capita rate,

$$\lambda_i(\alpha)=\frac1T\int_0^{T}\Big[g_i^{E(t)}-\sum_j M_{ij}n_j(t)\Big]dt
=\langle g_i\rangle-\sum_j M_{ij}\,\overline{n_j}^{\,\alpha},$$

where $\overline{n_j}^{\,\alpha}$ is species $j$'s abundance averaged over one cycle. Two features of
this model make it collapse further: the competition matrix is the same in both environments, and the
environmental contrast is antisymmetric so $\langle g_i\rangle=1$ exactly. Hence

$$\boxed{\ \lambda_i(\alpha)=1-\sum_j M_{ij}\,\overline{n_j}^{\,\alpha}\ }$$

**All of the switching-rate dependence sits in the time-averaged resident abundances.** Three things
follow immediately.

1. $\alpha_c$ is a property of the **resident community**, not of the invader. Every species that the
   fixed environments eliminate shares the same crossover, differing only in where its own threshold
   sits. That is why the measured curves for different species collapse onto one $\alpha$-dependence.
2. As $\alpha\to\infty$, $\overline{n}^{\,\alpha}\to\bar n$, the equilibrium of the averaged system —
   the fast limit used in Results 1 and 2.
3. As $\alpha\to0$, the residents track each fixed environment in turn, and $\overline{n}^{\,\alpha}$
   becomes the average of the two static communities. The whole crossover is the journey between
   those two averages.

### What sets the scale

The naive Floquet answer is that $\overline{n}^{\,\alpha}$ stops being the averaged-system value once
$\alpha$ drops below the slowest relaxation rate of the resident community, which is of order the
growth rates, i.e. $O(1)$. But the measured $\alpha_c\approx0.005$–$0.02$ is a hundred times smaller
than that. The missing factor is extinction.

A resident doomed in environment $A$ does not merely relax — it has to fall all the way from its
abundance $n$ to the extinction threshold $n_{\text{ext}}$ before the community actually loses it,
and that takes

$$t_{\text{death}}=\frac{1}{|\lambda_{\text{doomed}}|}\,\ln\frac{n}{n_{\text{ext}}} .$$

If the dwell $1/\alpha$ is shorter than this, the doomed species is reprieved, the community keeps its
members, and $\overline{n}^{\,\alpha}$ stays near the averaged-system value. So

$$\alpha_c\;\simeq\;\frac{|\lambda_{\text{doomed}}|}{\ln(n/n_{\text{ext}})} .$$

The large logarithm is the whole explanation for why switching a hundred times slower than the
species' own growth rates is still fast enough.

### Test 1: the logarithm

Changing only the extinction threshold, at $S=64$, $a=0.2$:

| $n_{\text{ext}}$ | $\ln(0.1/n_{\text{ext}})$ | measured $\alpha_c$ | $\alpha_c\times\ln$ |
|---|---|---|---|
| $10^{-6}$ | $11.5$ | $0.0184$ | $0.2115$ |
| $10^{-8}$ | $16.1$ | $0.0135$ | $0.2171$ |
| $10^{-10}$ | $20.7$ | $0.0110$ | $0.2287$ |

The product is constant to $3\%$ across four decades of threshold. Predicting the outer rows from the
middle one gives $0.0189$ and $0.0105$ against measured $0.0184$ and $0.0110$ — agreement to a few
per cent. Since the threshold stands in for a finite population, this also says $\alpha_c$ falls only
logarithmically with population size.

### Test 2: the decay rate

The other half of the formula is the numerator. Measuring directly, for each community size, the
decline rate of residents that die in one environment but live in the other, and how far they must
fall from their abundance in the good environment ($a=0.2$ throughout):

| $S$ | decline rate | $\ln(n/n_{\text{ext}})$ | predicted $\alpha_c$ | measured $\alpha_c$ | ratio |
|---|---|---|---|---|---|
| 16 | $0.353$ | $17.6$ | $0.0200$ | $0.0054$ | $3.7$ |
| 32 | $0.482$ | $17.2$ | $0.0281$ | $0.0090$ | $3.1$ |
| 64 | $0.683$ | $16.9$ | $0.0404$ | $0.0134$ | $3.0$ |
| 128 | $0.912$ | $16.7$ | $0.0547$ | $0.0187$ | $2.9$ |

So the formula **gets the trend right and the absolute value wrong**. The predicted values rise with
community size by a factor $2.7$ across this range against a measured $3.5$, and the ratio of
predicted to measured drifts only from $3.7$ to $2.9$ over an eight-fold change in $S$. The picture — a doomed resident has to fall a
logarithmically large distance, and that is what makes $\alpha_c$ small — is therefore right in
structure, with one missing constant.

The most likely source of that constant is that the estimate assumes a species dies within **one**
dwell. It does not: a resident doomed in $A$ partially regrows during the following spell in $B$, so
what has to accumulate is the *net* decline over a whole cycle, which is smaller than the decline
during one dwell. That makes the true $\alpha_c$ smaller than the single-dwell estimate, which is the
direction observed. Turning that into the factor of three quantitatively is the obvious next step.

## 8. What would need doing to close it

The pieces above are all standard; assembling them is a finite amount of work rather than a research
programme:

1. Solve the cavity equations for the single averaged community to get $\langle n\rangle$,
   $\langle n^{2}\rangle$ and the surviving fraction as functions of $C$ — textbook.
2. Do the same for the two static communities, which are the same problem with growth rates
   $1\pm\varepsilon\xi$.
3. Compute the joint Gaussian statistics of $(h^{A},h^{B},\bar h)$. These three are correlated
   because they share the same $a_{ij}$; the correlations are what make $\Delta$ nonzero, and they
   follow from the same cavity calculation.
4. $E$ and $R$ are then explicit Gaussian orthant probabilities in three correlated variables — no
   simulation needed.

The one genuinely awkward step is (3): $\Delta$ comes from the *difference* between truncating twice
and truncating once, which is precisely the non-Gaussian part of the problem. That is the piece worth
thinking hardest about.
