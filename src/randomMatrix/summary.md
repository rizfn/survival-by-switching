# Can switching between two random matrices boost survival?

*A random-matrix (May) analogue of "a loser in both environments can survive by switching."*

---

## 1. The question, stated precisely

Robert May's community matrix describes a large ecosystem linearised about a coexistence
equilibrium,

$$\dot{\mathbf{x}} = M\,\mathbf{x},\qquad M = -d\,I + A,$$

where $-d\,I$ is self-regulation (each species damps its own perturbation at rate $d$) and $A$ is a
random interaction matrix with i.i.d. entries of mean $0$ and variance $\sigma^2/S$ for $S$ species.
By the circular law the eigenvalues of $A$ fill a disk of radius $\sigma$, so the rightmost
eigenvalue of $M$ sits near $-d+\sigma$. **The community survives (coexistence is stable) iff**

$$\mu_{\max}(M) \equiv \max_k \operatorname{Re}\lambda_k(M) < 0 \quad\Longleftrightarrow\quad d>\sigma .$$

A community with $d<\sigma$ is a *loser*: it collapses. Now let the environment alternate between two
community matrices $M_1,M_2$,

$$\dot{\mathbf{x}} = M_{\sigma(t)}\,\mathbf{x},\qquad \sigma(t)\in\{1,2\},$$

each held for a dwell time $\tau=1/\alpha$ before switching. **The precise question:** if $M_1$ and
$M_2$ are *each* unstable ($d<\sigma$ in both), can the switching stabilise the community — and is
there anything beyond the trivial variance-reduction that May himself would have anticipated?

This is exactly the linear, $S$-dimensional shadow of the Noronha–Kaneko mechanism. There, near the
extinction boundary the invader's growth rate is set by a transient excursion of the fast variable;
here, "transient excursion" becomes **non-normality** of the community matrix, and "switching rescue"
becomes stability of a **product of matrix exponentials**.

---

## 2. Survival of a switched linear system: the monodromy matrix

Over one full period (env 1 for time $\tau$, then env 2 for time $\tau$) the state is mapped linearly:

$$\mathbf{x}(2\tau) = e^{M_2\tau}\,e^{M_1\tau}\,\mathbf{x}(0) \;\equiv\; P\,\mathbf{x}(0).$$

$P$ is the **monodromy** (period-map) matrix. After $n$ periods $\mathbf{x}=P^{\,n}\mathbf{x}(0)$, so the
long-term fate is governed by the spectral radius $\rho(P)=\max_k|\lambda_k(P)|$. Define the growth
(Floquet) exponent

$$\boxed{\;\lambda(\tau) \;=\; \frac{1}{2\tau}\,\ln \rho\!\left(e^{M_2\tau}e^{M_1\tau}\right)\;}
\qquad\Longrightarrow\qquad \text{survival} \iff \lambda(\tau)<0 .$$

Two limits bracket everything.

**Fast switching ($\tau\to0$).** Use the Baker–Campbell–Hausdorff (BCH) expansion, keeping the first
correction:

$$e^{M_2\tau}e^{M_1\tau}
=\exp\!\Big(\tau(M_1+M_2)+\tfrac{\tau^2}{2}[M_2,M_1]+O(\tau^3)\Big),$$

where $[M_2,M_1]=M_2M_1-M_1M_2$. Dividing the exponent by the period $2\tau$ gives the **effective
generator**

$$M_{\text{eff}}(\tau)=\underbrace{\tfrac12(M_1+M_2)}_{\bar M}\;+\;\frac{\tau}{4}\,[M_2,M_1]\;+\;O(\tau^2).
\tag{$\star$}$$

So $\lambda(0^+)=\mu_{\max}(\bar M)$: **infinitely fast switching = the frozen, time-averaged field.**

**Slow switching ($\tau\to\infty$).** Each factor is dominated by its own leading mode,
$\|e^{M_i\tau}\|\sim e^{\mu_{\max}(M_i)\tau}$, and
$\lambda(\infty)=\tfrac12\big(\mu_{\max}(M_1)+\mu_{\max}(M_2)\big)$ — the average of the two *static*
verdicts. If both environments are losers, slow switching is a loser.

---

## 3. The trivial effect: averaging lowers $\sigma$ (May would have known this)

Set $\tau\to0$. The relevant matrix is $\bar M=-d\,I+\tfrac12(A_1+A_2)$. The averaged interaction
$\tfrac12(A_1+A_2)$ has entries of variance

$$\operatorname{Var}\!\Big[\tfrac12(A^{(1)}_{ij}+A^{(2)}_{ij})\Big]
=\tfrac14\Big(\tfrac{\sigma^2}{S}+\tfrac{\sigma^2}{S}\Big)=\frac{\sigma^2}{2S},$$

so its eigenvalue disk has radius $\sqrt{S\cdot \sigma^2/(2S)}=\sigma/\sqrt2$. Hence

$$\text{fast-switching survival} \iff d>\frac{\sigma}{\sqrt2}\approx 0.707\,\sigma .$$

Two independent draws of a noisy environment partially cancel; the effective interaction strength
drops by $\sqrt2$. A community with $\sigma/\sqrt2<d<\sigma$ dies in each static environment yet
coexists under fast switching. **Figure 1** shows the two eigenvalue clouds and their circles of radius
$\sigma$ and $\sigma/\sqrt2$.

This is genuine "loser-in-both survives," but it is *just variance reduction* — bet-hedging by
averaging. One can even ask whether an **asymmetric duty cycle** $p$ (fraction of time in env 1) does
better: the averaged variance is $[p^2+(1-p)^2]\sigma^2$, minimised at $p=\tfrac12$. For i.i.d.
environments, **50/50 is optimal and asymmetry buys nothing.** (This is the linear counterpart of the
duty-cycle optimisation in the paper's Supplement — there it helps because the environments are
*structured*, not i.i.d.)

The real question is whether one can do better than the $\sigma/\sqrt2$ line by using a **finite**
switching rate.

---

## 4. What "beyond averaging" requires — and why it lives in non-normality

Return to the effective generator $(\star)$. The finite-$\tau$ correction is
$\frac{\tau}{4}[M_2,M_1]$. If the two matrices **commute**, $[M_2,M_1]=0$, the correction vanishes to all
orders and averaging is *exact*: switching rate is irrelevant, only the average matters. Commuting
matrices are simultaneously diagonalisable — they share eigen-directions and are, in the relevant
sense, **normal/aligned**. Therefore:

> Any effect beyond averaging is carried entirely by the commutator $[M_2,M_1]$ — i.e. by the
> **non-normality / mismatch of eigenvectors** between the two environments.

This is the exact linear image of the paper's transient-growth requirement. A non-normal matrix can be
stable yet transiently amplify a perturbation (its eigenvectors are non-orthogonal); reversed, an
unstable non-normal matrix can transiently *contract* along some directions. Switching at the right
moment can chain those transient contractions.

Quantitatively, perturbing the rightmost eigenvalue $\mu$ of $\bar M$ (right/left eigenvectors
$v,w$, $w^\dagger v=1$) by $(\star)$:

$$\lambda(\tau)\;=\;\mu_{\max}(\bar M)\;+\;\frac{\tau}{4}\,\operatorname{Re}\!\big(w^\dagger[M_2,M_1]\,v\big)\;+\;O(\tau^2).
\tag{4.1}$$

The sign of the linear term decides whether *slowing down slightly from infinite speed* helps
(negative) or hurts (positive).

---

## 5. Result for i.i.d. random matrices: **no systematic free lunch**

For i.i.d. May environments, $[M_2,M_1]=[A_2,A_1]$ is antisymmetric under the swap $1\leftrightarrow2$
and has zero ensemble mean, so the linear coefficient in (4.1) averages to zero:

$$\mathbb{E}\big[\lambda'(0^+)\big]=0.$$

**Numerically confirmed** (Fig. 3, right): the ensemble-mean of $\lambda(\tau)-\mu_{\max}(\bar M)$ is
$\approx 0$ at fast switching and rises monotonically to positive values as $\tau$ grows (slow switching
$\to$ the average of two unstable verdicts). *On average, the fast-switching / averaging value is the
best you can do; every finite rate is equal-or-worse in expectation.*

But (4.1) is not zero *per realisation* — it is a fluctuation of random sign, of magnitude set by the
typical non-normality of the pair. So finite-rate switching is a genuine extra **lever** that lands
either way:

- For a fraction of communities near the $\sigma/\sqrt2$ threshold, a finite rate pushes $\lambda$
  below zero — rescued *beyond* averaging.
- For a comparable fraction it pushes $\lambda$ up — switching *worse* than the average.

In a scan of marginal (unstable-average) i.i.d. communities, roughly half were rescued by some finite
rate and half were not; the histogram of the finite-rate gain (Fig. 3, left) is centred near zero with
a spread of order the non-normality. **Figure 2** shows the upshot as a survival phase diagram: the
"best finite-rate switch" curve essentially coincides with the averaging curve at $d=\sigma/\sqrt2$,
with only a thin fluctuation tail poking to smaller $d$.

> **Verdict for random matrices à la May:** the systematic, ensemble-level benefit of switching is
> *exactly* the trivial variance reduction $\sigma\to\sigma/\sqrt2$. There is **no** generic,
> mean-positive analogue of "loser in both survives" beyond that — unlike the paper, whose environments
> are *engineered* to make the transient work in one direction. Non-normality still matters, but for
> unstructured randomness it is a zero-mean gamble.

---

## 6. The non-trivial effect exists — you have to build the correlations in

To get a *systematic* rescue that beats averaging you must correlate the two environments so the
commutator term in (4.1) has a consistent stabilising sign — i.e. so that each environment transiently
pushes the state into the next environment's contracting directions. Then finite-rate switching
survives where **no** averaging can. Here is an explicit, fully-checked $2\times2$ pair:

$$M_1=\begin{pmatrix}\;\;2.464 & -1.853\\ \;\;0.846 & \;\;0.518\end{pmatrix},\qquad
M_2=\begin{pmatrix}-2.137 & \;\;2.422\\ \;\;2.924 & -1.429\end{pmatrix}.$$

Properties (all verified directly from the monodromy):

| object | eigenvalues | verdict |
|---|---|---|
| $M_1$ | $1.49\pm0.79\,i$ | **unstable** (spiral) |
| $M_2$ | $-4.47,\;+0.90$ | **unstable** (saddle) |
| average $\bar M$ | $\mu_{\max}=+0.649$ | **unstable** |
| *every* convex combo $\alpha M_1+(1-\alpha)M_2$ | $\min_\alpha\mu_{\max}=+0.165$ | **all unstable** |

So no static environment, no averaged environment, and **no duty cycle whatsoever** yields survival.
Yet the switched Floquet exponent $\lambda(\tau)$ dips **below zero for a finite band**
$\tau\in[0.84,\,1.12]$ (switching rate $\alpha\in[0.89,\,1.19]$), reaching $\lambda_{\min}=-0.146$
($\rho(P)=0.73$). **Figure 4.**

This is the sharpest matrix analogue of the paper — and in one respect *stronger*: the paper's rescue
uses a stable fast-switching limit (an averaged/duty-cycle argument would also detect it), whereas here
switching beats **all** averages. Note the shape difference: because even the average is unstable,
survival is a **band** — both too-fast ($\to$ unstable average) and too-slow ($\to$ unstable statics)
kill the community, and only an intermediate tempo works. In the paper the fast limit is favourable, so
survival is a one-sided **threshold** ("switch fast enough").

---

## 7. Two sharp structural lessons (why most naive attempts fail)

**(i) Only *anisotropic* instability can be rescued.** Since $\det P = e^{(\operatorname{tr}M_1+\operatorname{tr}M_2)\tau}$
and $\rho(P)<1\Rightarrow|\det P|<1$, a necessary condition for *any* switched stabilisation is

$$\operatorname{tr}M_1+\operatorname{tr}M_2<0 .$$

The total phase-space dissipation must be net-negative. Combined with instability of each matrix
(a positive-real-part eigenvalue) in 2D, this forces both to be **saddles**: the growth must live in a
*direction*, so that switching can steer the state away from it. An **isotropic** instability
$M=+c\,I+(\text{traceless})$ can *never* be rescued — the traceless part has determinant-one
propagators, so $\rho(P)\ge e^{2c\tau}>1$ for all schedules. (This is why my first "two unstable
spirals" attempt provably failed.) In May's language: switching cannot fight a uniform lack of
self-damping $d$; it can only exploit *structured*, direction-dependent instability.

**(ii) Non-normality is necessary.** Commuting (in particular, jointly diagonalisable / normal-aligned)
environments make averaging exact; the entire beyond-averaging effect is the commutator. Random
matrices are strongly non-normal, which is why the *fluctuation* lever exists at all — it is just
zero-mean.

---

## 8. Relation to Noronha–Kaneko, and the dual (drug cycling)

The paper's boundary criterion — the sign of $\int_{K_1}^{K_2}\!R(x)\,dx$ with
$R(x)=\partial_yG_2/F_2-\partial_yG_1/F_1$ — is precisely the scalar, one-invader version of
$\lambda=\frac{1}{2\tau}\ln\rho(P)$: it integrates the per-capita boundary growth
$\partial_yG_i$ weighted by the residence time $dt=dx/F_i$, i.e. the log of the boundary monodromy.
The matrix statement here is its multidimensional generalisation, with $\rho(P)$ replacing the scalar
exponential and non-normality replacing the transient overshoot of $x$ past $\gamma$.

The **dual** framing (time-reverse $M\to-M$) reproduces the paper's warning about drug cycling: two
environments in which an invading mode *decays* (pathogen cleared / community stable) can, under
switching, make that mode *grow* — coexistence lost, infection persists — with **both** static
environments individually safe. "Stabilise two unstable" and "destabilise two stable" are the same
phenomenon read in opposite time directions; May's ensemble supplies a natural stage for both.

---

## 9. Summary

1. **Trivially yes.** Fast switching = averaging; two independent environments cut the effective
   interaction strength $\sigma\to\sigma/\sqrt2$, expanding the coexistence region. May would have known
   this, and $50/50$ is the optimal duty cycle for i.i.d. environments.
2. **Non-trivially, for *random* matrices: no.** The systematic, ensemble-mean benefit is *exactly*
   that variance reduction. Finite-rate switching adds only a **zero-mean fluctuation** (some
   communities rescued below $\sigma/\sqrt2$, an equal share pushed above). There is no generic
   "loser-in-both survives" beyond averaging.
3. **Non-trivially, with structure: yes, and stronger than the paper.** Correlate the environments so
   their non-normal transients chain, and finite-rate switching survives where **no** static, averaged,
   or duty-cycled environment can (explicit $2\times2$ pair above; survival is a finite band in the
   switching rate). The effect is carried entirely by the commutator $[M_2,M_1]$ — i.e. non-normality —
   and requires *anisotropic* (saddle-type) instability with net-negative total trace.

**Files.** `switching_random_matrices.py` reproduces every number and figure;
`switching_applet.html` is an interactive $2\times2$ explorer (build two matrices, watch the switched
trajectory, the $\ln\|\mathbf{x}\|$ growth, and the $\lambda$-vs-rate survival curve live).

---

## Appendix A. Why finite-rate switching rescues extra communities — the $O(\tau^2)$ theory

*(Answers: is the "extra ~10% rescued at finite rate" a fluke or genuine, why, and what sets the critical rate.)*

**It is genuine, not sampling noise, but it is fluctuation-driven (mean zero).** Write the two
environments as a common part plus a contrast, $M_{1,2}=\bar M\pm B$ with $\bar M=\tfrac12(M_1+M_2)$,
$B=\tfrac12(M_1-M_2)$. BCH gives the per-period generator
$$G(\tau)=\bar M+\tfrac{\tau}{2}[\bar M,B]-\tfrac{\tau^2}{6}[B,[\bar M,B]]+O(\tau^3).$$

**First order vanishes identically.** The linear term $\tfrac12[\bar M,B]$ is a commutator *with $\bar M$*,
so for the rightmost eigenpair ($\bar M v=\mu_0 v$, $w^\dagger\bar M=\mu_0 w^\dagger$, $w^\dagger v=1$),
$w^\dagger[\bar M,B]v=\mu_0 w^\dagger Bv-\mu_0 w^\dagger Bv=0$. (A commutator with $\bar M$ is tangent to
the similarity orbit of $\bar M$ and cannot move its spectrum to first order; equivalently, swapping the
switch order gives a *similar* monodromy, forbidding any odd-in-$\tau$ term.) So the finite-rate effect
is genuinely second order:
$$\lambda(\tau)=\mu_{\max}(\bar M)+\operatorname{Re}(\mu_2)\,\tau^2+O(\tau^4),\qquad
\boxed{\;\mu_2=\frac{1}{12}\sum_{k\neq0}(\mu_0-\mu_k)\,(w^\dagger B\,v_k)(w_k^\dagger B\,v)\;}$$
with $\{\mu_k,v_k,w_k\}$ the rest of the biorthonormal spectrum of $\bar M$. This closed form reproduces
the measured curvature of $\lambda(\tau)$ to 4 digits per realisation.

**Why the mean is zero.** $\mu_2$ is the environmental contrast $B$ coupling the least-stable mode of the
average to every other mode, weighted by the spectral gap $(\mu_0-\mu_k)$. For Gaussian May environments,
$B=\tfrac12(A_1-A_2)$ and $\bar M=-dI+\tfrac12(A_1+A_2)$ are **statistically independent** (sum and
difference of i.i.d. Gaussians are independent), so the coupling has no preferred sign:
$\operatorname{Re}\mu_2$ has ensemble mean $\approx0$ with an $O(1/\sqrt S)$-scale spread and $\approx50\%$
negative (Fig. 5, left: mean $-0.001$, std $0.021$, $50\%$ favorable). A community is rescued **iff its
average is marginally unstable** ($0<\mu_{\max}(\bar M)$ small) **and** $\operatorname{Re}\mu_2<0$. Near the
May transition an $O(1)$ fraction sit within a curvature-width of the edge, and half of those have
favorable sign — hence a finite fraction (the extra $\sim$10%) are rescued. This is exactly why it is
real yet mean-zero: **no systematic free lunch, but a genuine realisation-specific one.**

**Critical switching rate.** Setting $\lambda(\tau_c)=0$ in the quadratic gives the fast edge of the
survival band,
$$\tau_c=\sqrt{\frac{\mu_{\max}(\bar M)}{|\operatorname{Re}\mu_2|}},\qquad
\alpha_c=\frac1{\tau_c}=\sqrt{\frac{|\operatorname{Re}\mu_2|}{\mu_{\max}(\bar M)}}.$$
(For an unstable average the survival region is a *band*: too fast $\to$ unstable average, too slow $\to$
unstable statics.) Fig. 5 (right) confirms $\tau_c$ against the measured band edge, sharpest exactly where
the expansion holds — for a marginally unstable average.

**Consequence for structured environments.** The mean vanishes *only* because $B\perp\bar M$ for Gaussian
i.i.d. draws. Correlated environments break that independence: if the contrast $B$ is arranged so its
coupling of $\bar M$'s dominant mode is biased toward $\operatorname{Re}\mu_2<0$, the rescue becomes
**systematic** — which is precisely the engineered regime of §6.

---

## Appendix B. Correlated environments and structured tradeoffs

*(Real environments are the same community perturbed: $M_{1,2}=\bar M\pm B$ with $B$ small. Can a
structured tradeoff in $B$ make switching help?)*

**The round-trip form.** In the biorthonormal eigenbasis of $\bar M$ (matrix elements
$B_{jk}=w_j^\dagger B v_k$), the second-order coefficient of §Appendix A collapses to
$$\mu_2=\frac{1}{12}\sum_{k\neq0}(\mu_0-\mu_k)\,B_{0k}B_{k0}.$$
$B_{0k}B_{k0}$ is the amplitude to leave the least-stable mode into mode $k$ and return, weighted by the
spectral gap $\mu_0-\mu_k$. Its sign is set entirely by the *structure* of the tradeoff:

- **Rotational tradeoff** ($B_{0k}$ and $B_{k0}$ opposite signs — the environment shifts the coupling
  between the marginal mode and another *antisymmetrically*): $B_{0k}B_{k0}<0\Rightarrow\mu_2<0$,
  switching **helps**.
- **Symmetric tradeoff** ($B_{0k}=B_{k0}$ — the environment just strengthens/weakens a coupling both
  ways): $B_{0k}B_{k0}>0\Rightarrow\mu_2>0$, switching **hurts**.

Optimising the quadratic form $\mu_2(B)$ over $\|B\|=1$ gives symmetric extremes ($\pm0.098$ for a
representative base), confirming the sign is a free structural choice (Fig. 6, left). This is why
independent random environments wash out ($\mathbb E[\mu_2]=0$) but a *chosen* tradeoff need not.

**The obstruction for a genuine loser-in-both.** The same round-trip that sets $\mu_2$ also shifts each
*static* abscissa by $\sum_k B_{0k}B_{k0}/(\mu_0-\mu_k)$ — the identical quantity with inverse-gap
weighting. For the symmetric split $M_{1,2}=\bar M\pm B$ the two statics shift equally, and numerically
the switched $\min_\tau\lambda$ tracks the resulting static abscissa almost exactly (Fig. 6, right: the
points lie on $y=x$). Consequently the switched growth rate crosses zero **only once the statics are
already stable** — there is no tradeoff magnitude that rescues a community which is unstable in both
environments. Routing the coupling to a distant, large-gap mode (which maximises $\mu_2$ per unit static
shift, ratio $\text{gap}^2$) does not escape this: $\min_\tau\lambda$ still meets the floor.

**Interpretation.** A structured (rotational) tradeoff genuinely lowers the switched growth rate — real,
sign-controllable help — but for small, correlated environments it is a *perturbative* benefit that
relaxes $\lambda$ toward the slow-switching floor $\tfrac12(\mu_{\max}(M_1)+\mu_{\max}(M_2))$ without
beating it. Beating the floor — the actual "loser survives" effect (e.g. §6, Fig. 4) — requires the two
environments to have substantially *different eigenvector geometry*, i.e. $\|B\|$ comparable to the
spectral gaps so the dominant eigenvector rotates appreciably between environments. The critical rate,
where a rescue is possible, is set by that gap, $\alpha_c\sim\text{gap}/\sqrt{12}$.

**Bottom line.** *Because a frog stays a frog*, the environmental contrast is small, the dominant
eigenvector barely rotates, and switching can only perturbatively help — never rescue. The dramatic
effect needs environments that differ a lot; the magnitude of any switching benefit is tied directly to
how different the two environments actually are.