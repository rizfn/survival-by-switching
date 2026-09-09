# A variant: the two-sided invader

Companion to [`minimal_ecosystem.md`](minimal_ecosystem.md), which sets up

$$\dot x = x\,(r_E-x-y-z),\qquad \dot y = y\,(x-m),\qquad \dot z = z\,(c_Ex-d_E),
\qquad r_E = 1\pm\varepsilon$$

and proves the three facts everything rests on: the resident pins the resource
($\langle x\rangle = m$ exactly, on any cycle), both environments and every averaged
environment share the resource equilibrium $x^\star=m$ (so infinitely fast switching gives the
invader exactly $-\delta$ at every duty cycle), and the entire finite-rate gain is the
environment–resource covariance.

This changes the invader so that it has a winning region in **both** environments, at the cost of one
parameter fewer.

`scripts/minimal_ecosystem_signflip.py`, figure `plots/minimalEcosystem/signflip_*.svg`.

## The change

In the one-sided model both $c_1$ and $c_2$ are positive: the invader always wants more resource, it
just wants it *more* in environment 1. Push the contrast to its natural extreme and let the coupling
change **sign**:

$$\boxed{\ \dot z = z\,\big[\sigma_E\,(x-m)-\delta\big],\qquad \sigma_1=+1,\ \sigma_2=-1\ }$$

The residents are untouched. Written out per environment, with $d_E = \sigma_E m+\delta$:

$$\text{env 1:}\quad \dot z = z\,\big(x-(m+\delta)\big), \qquad\qquad
\text{env 2:}\quad \dot z = z\,\big((m-\delta)-x\big).$$

In environment 1 the invader is a consumer of the resource, as before. In environment 2 the resource
*suppresses* it: $z$ grows on its own at rate $m-\delta$ and is held back by $x$ — interference,
shading, allelopathy, or simply competition for something else that $x$ also draws down. So

> **the resource is food when the environment is productive and a competitor when it is not.**

Sign-flipping interactions with environmental context are ordinary in ecology (the same neighbour
facilitates at one end of a stress gradient and competes at the other). Here it costs nothing extra:
it *removes* a parameter, because there is no longer a contrast $\kappa$ to choose — the contrast is
maximal by construction.

## Two windows, straddling the pinned mean

The break-even resource levels are now symmetric about the resident's own $R^\star=m$:

$$R^\star_1 = m+\delta \quad(\text{needs } x>R^\star_1), \qquad\qquad
R^\star_2 = m-\delta \quad(\text{needs } x<R^\star_2).$$

That is the geometry of the old linear `minimalModel` — two opposite half-lines with a dead band of
width $2\delta$ between them — except that here the dead band is centred on the level the resident
consumer pins the resource to, and the fast-switching set is the *whole* of that centre line. The
invader must be fed in environment 1 and starved of competition in environment 2, and the resident
guarantees that on average it gets exactly the boundary value $m$.

This needs

$$\delta < m$$

or environment 2's window $x<m-\delta$ would ask for a negative resource and the model degenerates
back to one-sided.

## What the algebra becomes

Because $\sigma_E = \pm1$, write $c(t)=\sigma(t)$ and repeat section 5 of the main note verbatim:

$$\lambda = \big\langle \sigma\,(x-m)\big\rangle-\delta
= \underbrace{\langle\sigma\rangle\langle x-m\rangle}_{=\,0\ \text{since}\ \langle x\rangle=m}
+\ \mathrm{Cov}(\sigma,x)-\delta,$$

$$\boxed{\ \lambda(T,p) = \mathrm{Cov}(\sigma,x)-\delta\ }$$

with no $\kappa$ anywhere, and $\Phi(p)=p(-\delta)+(1-p)(-\delta)=-\delta$ for every $p$ exactly as
before. Since the residents are unchanged, $\mathrm{Cov}(\sigma,x)$ is the *same function of
$(T,p)$* as in the one-sided model, so:

* the optimal protocol $(T^\star,p^\star)$ is **identical** — it is a property of the resident pair
  alone, not of the invader;
* the resonance results carry over unchanged, $T^\star\simeq2\pi/\sqrt{m(1-m)}$ and
  $\max_T\mathrm{Cov}=8\varepsilon/\pi^2$;
* the rescue threshold is exactly **twice** the one-sided model's at $\kappa=\tfrac12$, because the
  coupling contrast $c_1-c_2$ went from $2\kappa$ to $2$:

$$\boxed{\ \delta \;<\; \frac{8\varepsilon}{\pi^2} \approx 0.81\,\varepsilon\ }$$

Three parameters: $\varepsilon$, $m$, $\delta$, of which $m$ has dropped out of the threshold.

## Results at $\varepsilon=\tfrac15,\ m=\tfrac14,\ \delta=\tfrac1{10}$

| quantity | value |
|---|---|
| invader, env 1 / env 2 | $\dot z = z(x-0.35)$ / $\dot z=z(0.15-x)$ |
| break-even levels | $R^\star_1=0.35>m=0.25>R^\star_2=0.15$ |
| growth rate in either fixed environment | $-\delta=-0.1$ |
| growth rate under *any* fast switching | $-0.1$ (exactly, all $p$) |
| best cycle | $T^\star=15.795$, $p^\star=0.405$ — same as the one-sided model |
| $\mathrm{Cov}(\sigma,x)$ there | $0.15416$ |
| **growth rate there** | $\boldsymbol{\lambda=+0.0542}$ |
| fraction of the cycle with $\dot z>0$ | $0.746$ |
| rescue threshold, measured | $\delta<0.15416$ |
| rescue threshold, $8\varepsilon/\pi^2$ | $\delta<0.16211$ |
| population range on the cycle | $x\in[0.074,\,0.582]$, $y\in[0.355,\,1.211]$ |

Checks in the script's output: $\langle x\rangle-m\le10^{-12}$ on every located cycle;
$\lambda=\mathrm{Cov}-\delta$ against direct integration of $d\ln z/dt$ to six decimals; the drift of
$\ln z$ along the plotted trajectory $+0.054149$ against $\lambda=+0.054163$.

Both windows are genuinely used: on the optimal cycle the resource runs up to $0.582$ (well above
$R^\star_1=0.35$) during environment 1 and down to $0.074$ (well below $R^\star_2=0.15$) during
environment 2 — panel (b) of the figure, where the green ribbon marks the $74.6\%$ of the cycle on
which the invader is actually growing.
