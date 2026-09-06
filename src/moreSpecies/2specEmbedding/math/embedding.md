# Embedding the pair in a larger community

**Question (referee).** Our rescue works for two species. If the same pair sits inside a
bigger community that also interacts with it, does it still work, and how often?

**Answer.** The size of the community does not matter. Only the total strength of the
interactions does. And the *boost* that switching gives is essentially untouched by the
community — what changes is how big a hole the boost has to fill.

---

## 1. Setup

Write everything as generalised Lotka–Volterra, with $n_i$ the abundance of species $i$:

$$\frac{dn_i}{dt} \;=\; n_i\Big(g_i^E-\sum_j M_{ij}^E\,n_j\Big),$$

where $E\in\{A,B\}$ is the current environment. Our pair is species $0$ (resource $x$) and
species $1$ (consumer $y$). Choosing

$$g_0^E=r_E,\quad M_{00}^E=\frac{r_E}{K_E},\quad M_{01}=1,\qquad
  g_1^E=-\gamma_E,\quad M_{10}=-1,\quad M_{11}=0$$

reproduces the paper exactly:
$\dot x = r_E x(1-x/K_E)-xy$, $\dot y=y(x-\gamma_E)$.
Then we add $S$ more species, $i=2,\dots,S+1$, each self-limiting ($M_{ii}=1$, $g_i=1$) and
coupled to everything else — including our pair — by random numbers of size $\sigma/\sqrt S$.
The $\sqrt S$ is May's scaling: it keeps the *total* interaction pressure on any one species
equal to $\sigma$ as $S$ grows, so we can separate "more species" from "stronger interactions".

## 2. The survival criterion in any number of species

Set the consumer $y$ to zero. Everything else — the resource and the $S$ extras — is the
**resident community**. Under a repeating environment it settles onto a cycle $n(t)$ of period
$T$. Near $y=0$,

$$\frac{d\ln y}{dt}=g_1^{E(t)}-\sum_{j\neq 1} M_{1j}^{E(t)}n_j(t),$$

so averaging over one period gives the growth rate of a rare consumer,

$$\lambda=\Big\langle\, g_1^{E(t)}-\sum_{j\neq1}M_{1j}^{E(t)}\,n_j(t)\,\Big\rangle_{T}.$$

$\lambda>0$ means it invades and persists; $\lambda<0$ means it dies. This *is* the Floquet
exponent transverse to the resident cycle, and it answers the referee's Floquet question: the
two-species criterion generalises with no change of form. All the extra species do is enter
through their **time-averaged abundances** $\langle n_j\rangle$, because $y$'s growth rate is
linear in them:

$$\lambda=\langle g_1\rangle-\sum_{j\neq1}\big\langle M_{1j}\,n_j\big\rangle .$$

So the whole question becomes: *does switching change the average abundances of the residents
in a way that helps $y$?*

## 3. Fast switching = the averaged community

If the environment flips much faster than anything can respond, the trajectory follows the
average of the two vector fields. That average is just another Lotka–Volterra system with

$$\bar M=\tfrac12(M^A+M^B),\qquad \bar g=\tfrac12(g^A+g^B),$$

whose equilibrium is $\bar n=\bar M^{-1}\bar g$ (on the set of species that stay positive).
So all three cases — static $A$, static $B$, fast switching — are equilibrium problems, and no
integration is needed. This is what `simulate_fast.cpp` does; `simulate_ode.cpp` checks it by
integrating the real switching ODE.

For the bare pair: $\bar M_{00}=\tfrac12(1+2)=\tfrac32$, $\bar g_0=\tfrac12(1+4)=\tfrac52$, so
$\bar x=5/3$, while $\bar\gamma=1.6$. Hence $\lambda_{\text{fast}}=5/3-1.6=+1/15$, against
$\lambda_A=\lambda_B=-0.1$. That is the paper's effect.

## 4. An exact formula for the boost

Define the **boost**: how much better switching is than simply averaging the two static verdicts,

$$\mathcal B \;=\;\lambda_{\text{fast}}-\tfrac12(\lambda_A+\lambda_B).$$

Write $\langle a\rangle=\tfrac12(a_A+a_B)$ and $\delta a=a_A-a_B$. For any two quantities,
$\tfrac12(a_Ab_A+a_Bb_B)=\langle a\rangle\langle b\rangle+\tfrac14\,\delta a\,\delta b$ (just
expand both sides). Applying that to $\sum_j M_{1j}n_j$,

$$\tfrac12(\lambda_A+\lambda_B)=\langle g_1\rangle-\langle M_1\rangle\!\cdot\!\langle n\rangle
-\tfrac14\,\delta M_1\!\cdot\!\delta n,\qquad
\lambda_{\text{fast}}=\langle g_1\rangle-\langle M_1\rangle\!\cdot\!\bar n .$$

Now we need $\bar n-\langle n\rangle$. Each equilibrium satisfies $M^An_A=g^A$, $M^Bn_B=g^B$ and
$\bar M\bar n=\bar g$. Subtract:

$$\bar M\big(\bar n-\langle n\rangle\big)
=\tfrac12(g^A+g^B)-\tfrac14(M^A+M^B)(n_A+n_B)
=\tfrac14\big(M^A-M^B\big)\big(n_A-n_B\big),$$

where the last step just uses $g^A=M^An_A$, $g^B=M^Bn_B$ and cancels. Note the growth rates
$g$ have dropped out entirely. Putting the pieces together:

$$\boxed{\;\mathcal B=\tfrac14\Big[\;\delta M_1-\langle M_1\rangle\,\bar M^{-1}\,\delta M\;\Big]\cdot\delta n\;}$$

(verified against direct simulation to machine precision). Three things follow immediately.

**(i) No rescue without the residents moving.** Every term carries $\delta n=n_A-n_B$, the change
in resident abundances between environments. If the community sits at the same abundances in both
environments, switching does nothing, in any number of species.

**(ii) The original mechanism is the second term.** $\delta M$ is how the environments differ in the
residents' own interactions (for us: the resource's self-limitation $r_E/K_E$ changes). $\bar M^{-1}$
propagates that difference through the whole community, and $\langle M_1\rangle$ says how $y$ feels
the result. For the bare pair this collapses to $\tfrac14\cdot 1\cdot\tfrac{1}{3/2}\cdot 1=1/6$,
which is exactly $\bar x-\tfrac12(K_A+K_B)=5/3-3/2$.

**(iii) With more species there is a *second*, new channel.** The first term $\delta M_1\cdot\delta n$
exists only if $y$'s sensitivity to some resident *itself* depends on the environment. Then $y$ gains
whenever it is hurt least by a competitor exactly when that competitor is most abundant. This channel
does not exist in the two-species model. Drawn at random it averages to zero, but its sign can be
chosen — so higher dimensions offer *more* ways to get the effect, not fewer.

## 5. What the numbers say

`simulate_fast.cpp`, $2\times10^4$ communities per point, $S=1\dots128$, $\sigma=0\dots1.2$.
Classify each draw: is $y$ a loser in both static environments, and is it a winner under fast
switching?

* **The curves for different $S$ lie on top of each other** (Fig. 1a; $S=2$ through $128$ agree to
  within Monte-Carlo error). Adding species does nothing by itself. Only $\sigma$ matters. This is
  the direct answer to the referee.
* **The boost is pinned at its two-species value.** Mean $\mathcal B=1/6$ to four digits for all
  $\sigma\lesssim0.5$ and all $S$, with a spread of only $\approx0.085\,\sigma$ (Fig. 1b). The
  community adds a small, zero-mean wobble and nothing more.
* **What decays is the margin, not the mechanism.** Conditioning on "loser in both" in a random
  community means $y$ is typically a *much deeper* loser than the paper's $-0.1$: the required boost
  grows as $\approx0.1+1.14\,\sigma$. A fixed boost of $1/6$ can only fill a shallow hole, so
  $P(\text{rescued}\mid\text{loser in both})$ falls from $1$ at $\sigma=0$ to $0.60$ at $\sigma=0.1$,
  $0.35$ at $0.2$, $0.22$ at $0.3$, and levels off near $0.05$–$0.1$.
* Put the other way: **if the consumer is re-tuned so it is still a marginal loser in both
  environments (as in the paper), switching rescues it essentially always**, for any $S$ and any
  $\sigma\lesssim0.5$, because $1/6$ comfortably exceeds the $0.1$ it has to beat.
* Letting the extra species respond to the environment too (`fast_scan_eps0.3.tsv`) leaves the mean
  boost at $1/6$ and only widens the wobble ($0.0114$ vs $0.0084$ at $\sigma=0.1$).

## 6. Finite switching rate

`simulate_ode.cpp` integrates the real periodic system and measures the Floquet exponent as a
function of the period $T$. It reproduces $\lambda\to1/15$ as $T\to0$ and reproduces the fast-limit
rescue fractions (e.g. $0.347$ measured vs $0.350$ predicted at $S=4$, $\sigma=0.2$). $\lambda(T)$
decreases monotonically with $T$ and crosses zero at $T_c\approx2.8$ for the bare pair: you still
have to switch faster than the community can relax. Embedding shifts $T_c$ but does not change the
shape.

## 7. Caveat

The exact boost formula assumes the same set of species survives in static $A$, static $B$ and under
switching. When the environments drive different species extinct, the equations are solved on
different supports and the formula no longer applies term by term. That happens increasingly often
above $\sigma\approx0.7$, which is also where the background community stops being stable at all;
we therefore only report $\sigma\le0.7$.
