# Rescue with more than one resident species

With one resident species the question is settled completely by a single function of position, the
rescue function $R(x)$. With two or more it is not, because the two environments now push the
residents along *different* curves: a switching cycle encloses an area instead of retracing itself, so
the outcome depends on the path taken and not on position alone.

**The rescue function itself survives unchanged.** What shrinks is its domain. For any number of
resident species, $R$ still decides the question — but only on the curve where the two environments
pull the residents in exactly opposite directions, rather than on the whole region between the
equilibria. That gives a sufficient condition for rescue, derived below; §5 is the short version, and
§1–4 are how it is obtained.

---

## 1. Setup

$n$ resident species $\mathbf{x}=(x_1,\dots,x_n)$ and one invader $y$, switching between environments
$\sigma(t)\in\{1,2\}$:

$$\dot{\mathbf{x}}=\mathbf{F}_\sigma(\mathbf{x},y),\qquad \dot y=y\,g_\sigma(\mathbf{x},y)$$

Writing $\dot y$ with $y$ factored out just says the invader cannot appear from nothing: if $y=0$ it
stays $0$. So the surface $y=0$ is invariant, and on it the residents obey

$$\mathbf{f}_i(\mathbf{x}):=\mathbf{F}_i(\mathbf{x},0)$$

The invader's per-capita growth rate while it is still rare is

$$h_i(\mathbf{x}):=g_i(\mathbf{x},0)$$

Two assumptions, matching the two-species case:

* **(A1)** In environment $i$ alone the residents settle at a stable point $\mathbf{K}_i$, so
  $\mathbf{f}_i(\mathbf{K}_i)=\mathbf{0}$.
* **(A2)** The invader dies in each environment on its own: $h_1(\mathbf{K}_1)<0$ and
  $h_2(\mathbf{K}_2)<0$.

---

## 2. The invader's growth rate is exactly a time average

This is the Floquet step, and it is exact rather than an approximation.

Take any switching protocol that is periodic with period $T$, and suppose the residents have settled
onto a periodic orbit $\mathbf{x}_T(t)$ on the surface $y=0$. Linearise about it: let $\delta y$ be a
small amount of invader and $\delta\mathbf{x}$ a small displacement of the residents. The invader
equation gives

$$\dot{\delta y}=\frac{\partial (y g_\sigma)}{\partial \mathbf{x}}\bigg|_{y=0}\!\!\cdot\delta\mathbf{x}
\;+\;\frac{\partial (y g_\sigma)}{\partial y}\bigg|_{y=0}\delta y$$

The first term vanishes: $y g_\sigma(\mathbf{x},0)=0$ for *every* $\mathbf{x}$, so differentiating it
with respect to $\mathbf{x}$ gives zero. The second is $g_\sigma(\mathbf{x},0)=h_\sigma(\mathbf{x})$.
So

$$\dot{\delta y}=h_{\sigma(t)}\big(\mathbf{x}_T(t)\big)\,\delta y$$

**The invader equation closes on itself** — the residents' wobble $\delta\mathbf{x}$ never feeds into
it. Dividing by $\delta y$ and integrating over one period,

$$\delta y(T)=\delta y(0)\,\exp\!\left[\int_0^T h_{\sigma(t)}\big(\mathbf{x}_T(t)\big)\,dt\right]
= \delta y(0)\,e^{\lambda T}$$

$$\boxed{\;\lambda=\frac{1}{T}\int_0^T h_{\sigma(t)}\big(\mathbf{x}_T(t)\big)\,dt\;}$$

That exponential factor is the Floquet multiplier in the $y$ direction and $\lambda$ its exponent. The
other multipliers describe only whether the resident orbit is itself attracting — needed for the orbit
to be what the system actually does, but they never enter $\lambda$.

**If $\lambda>0$ the invader grows from rare, and (given the populations stay bounded) persists.**
Nothing here used $n=1$.

---

## 3. Fast switching: the averaged system

Let the protocol spend a fraction $p$ of each period in environment 1 and $1-p$ in environment 2.

Over one period the residents move by

$$\Delta\mathbf{x}=pT\,\mathbf{f}_1(\mathbf{x})+(1-p)T\,\mathbf{f}_2(\mathbf{x})+O(T^2)$$

so as $T\to0$ they follow the **averaged field**

$$\bar{\mathbf{f}}_p(\mathbf{x})=p\,\mathbf{f}_1(\mathbf{x})+(1-p)\,\mathbf{f}_2(\mathbf{x})$$

Suppose this has a stable fixed point $\mathbf{x}^*(p)$:

$$p\,\mathbf{f}_1(\mathbf{x}^*)+(1-p)\,\mathbf{f}_2(\mathbf{x}^*)=\mathbf{0}
\qquad(n\text{ equations, }n\text{ unknowns})$$

The residents then sit still at $\mathbf{x}^*$, and the time average in Step 2 is just the weighted
average of the two growth rates there:

$$\Phi(p):=p\,h_1\big(\mathbf{x}^*(p)\big)+(1-p)\,h_2\big(\mathbf{x}^*(p)\big)$$

### Where the duty cycle can be removed

With one resident, $p f_1(x^*)+(1-p)f_2(x^*)=0$ is a *single* equation, so it can be solved for the
duty cycle,

$$\frac{p}{1-p}=-\frac{f_2(x^*)}{f_1(x^*)}$$

and substituted back to remove $p$ entirely — which is exactly how $R(x)$ is obtained, valid at every
$x$ between the equilibria. With $n\ge2$ residents the same $n$ equations cannot be solved for one
number $p$ at an arbitrary point, so $p$ cannot be removed everywhere. It *can* still be removed at
the points where a solution does exist, and those points form a curve; doing so is §5.

---

## 4. The sufficient condition

> **If for some $p\in(0,1)$ the averaged field $\bar{\mathbf{f}}_p$ has a stable fixed point
> $\mathbf{x}^*(p)$ with $\Phi(p)>0$, then switching fast enough at that duty cycle lets $y$ invade
> and persist.**

Because $\lambda\to\Phi(p)$ as $T\to0$, and $\lambda$ depends continuously on $T$, $\Phi(p)>0$ gives
$\lambda>0$ for all sufficiently small $T$. Step 2 then does the rest.

---

## 5. The same criterion, written as a rescue function

Steps 3 and 4 look like brute force — solve for the averaged system's fixed points, then test the
invader at each. They condense into a single function, and it is the same rescue function as before.

The averaged field vanishes, $p\mathbf{f}_1+(1-p)\mathbf{f}_2=\mathbf{0}$ with $0<p<1$, exactly when

$$\mathbf{f}_1(\mathbf{x})=-c\,\mathbf{f}_2(\mathbf{x}),\qquad c>0$$

that is, when **the two environments pull the residents in exactly opposite directions**. Call that
set $\mathcal{C}$ — the tug-of-war set. Once a point of $\mathcal{C}$ is chosen, nothing is left free:
matching lengths gives $c=|\mathbf{f}_1|/|\mathbf{f}_2|$, and $p\mathbf{f}_1=-(1-p)\mathbf{f}_2$ gives
$pc=1-p$, so

$$p=\frac{1}{1+c}=\frac{|\mathbf{f}_2|}{|\mathbf{f}_1|+|\mathbf{f}_2|}$$

— spend less time in whichever environment pulls harder. Substituting into $\Phi$:

$$\Phi=p\,h_1+(1-p)\,h_2=\frac{h_1+c\,h_2}{1+c}$$

The denominator is positive, so the sign of $\Phi$ is the sign of $h_1+c\,h_2$. Dividing by
$|\mathbf{f}_1|>0$ and using $c=|\mathbf{f}_1|/|\mathbf{f}_2|$:

$$\boxed{\;R(\mathbf{x})=\frac{h_1(\mathbf{x})}{|\mathbf{f}_1(\mathbf{x})|}
+\frac{h_2(\mathbf{x})}{|\mathbf{f}_2(\mathbf{x})|}\;}$$

> **The invader is rescued if $R>0$ at some point of $\mathcal{C}$ where the averaged fixed point is
> stable**, by switching fast at the duty cycle $p$ that point fixes.

### It is the two-species rescue function

With one resident, $f_1<0$ and $f_2>0$ everywhere in $(K_1,K_2)$, so $|f_1|=-f_1$ and $|f_2|=f_2$:

$$R=\frac{h_1}{-f_1}+\frac{h_2}{f_2}=\frac{h_2}{f_2}-\frac{h_1}{f_1}$$

which is the original function exactly. Each term also keeps its meaning: $h_i/|\mathbf{f}_i|$ is the
invader's growth rate divided by the speed the residents are moving — the gain per unit distance
travelled.

### Why one resident is special

$R$ itself does not change. What changes is **where you are allowed to evaluate it.**

Pointing in opposite directions is a condition on directions only: in $n$ dimensions two vectors are
antiparallel when their directions agree up to sign, which is $n-1$ equations. So $\mathcal{C}$ is a
curve through $n$-dimensional resident space, running from $\mathbf{K}_1$ to $\mathbf{K}_2$ (at those
two endpoints one of the fields vanishes).

With one resident that is **zero** equations — any two nonzero numbers of opposite sign are already
antiparallel, and $f_1<0<f_2$ holds throughout $(K_1,K_2)$. The tug-of-war set is then the entire
interval between the equilibria, $R$ becomes an honest function of position on all of it, and its sign
alone settles the question. That single counting argument, $n-1$ versus $0$, is the whole of the
special structure in two species.

## 6. The two ends of the curve

At $p=1$ the averaged field is $\mathbf{f}_1$, so $\mathbf{x}^*(1)=\mathbf{K}_1$; at $p=0$ it is
$\mathbf{f}_2$, so $\mathbf{x}^*(0)=\mathbf{K}_2$. Therefore

$$\Phi(1)=h_1(\mathbf{K}_1)<0,\qquad \Phi(0)=h_2(\mathbf{K}_2)<0$$

by assumption (A2). **$\Phi$ is negative at both ends**, so rescue requires it to bulge above zero
somewhere in between — the same picture as the two-species case, now along a curve instead of an
interval.

---

## 7. Where to look: the slope at the ends

To know which way to move $p$, differentiate the fixed-point condition. Let

$$\bar{J}_p=p\,D\mathbf{f}_1(\mathbf{x}^*)+(1-p)\,D\mathbf{f}_2(\mathbf{x}^*)$$

be the matrix of derivatives of the averaged field at $\mathbf{x}^*$ (invertible whenever
$\mathbf{x}^*$ is a proper stable fixed point). Differentiating
$p\mathbf{f}_1(\mathbf{x}^*(p))+(1-p)\mathbf{f}_2(\mathbf{x}^*(p))=\mathbf{0}$ with respect to $p$:

$$\mathbf{f}_1(\mathbf{x}^*)-\mathbf{f}_2(\mathbf{x}^*)+\bar{J}_p\,\frac{d\mathbf{x}^*}{dp}=\mathbf{0}
\qquad\Longrightarrow\qquad
\frac{d\mathbf{x}^*}{dp}=-\bar{J}_p^{-1}\big[\mathbf{f}_1(\mathbf{x}^*)-\mathbf{f}_2(\mathbf{x}^*)\big]$$

Differentiating $\Phi$ by the chain rule,

$$\Phi'(p)=h_1(\mathbf{x}^*)-h_2(\mathbf{x}^*)
+\big[p\,\nabla h_1(\mathbf{x}^*)+(1-p)\,\nabla h_2(\mathbf{x}^*)\big]\cdot\frac{d\mathbf{x}^*}{dp}$$

**At $p=1$.** Here $\mathbf{x}^*=\mathbf{K}_1$ and $\mathbf{f}_1(\mathbf{K}_1)=\mathbf{0}$, so
$\mathbf{f}_1-\mathbf{f}_2=-\mathbf{f}_2(\mathbf{K}_1)$ and $\bar{J}_1=D\mathbf{f}_1(\mathbf{K}_1)=:J_1$.
Then $d\mathbf{x}^*/dp=J_1^{-1}\mathbf{f}_2(\mathbf{K}_1)$ and

$$\Phi'(1)=h_1(\mathbf{K}_1)-h_2(\mathbf{K}_1)
+\nabla h_1(\mathbf{K}_1)\cdot J_1^{-1}\mathbf{f}_2(\mathbf{K}_1)$$

Lowering $p$ below $1$ (adding environment 2) raises $\Phi$ when $\Phi'(1)<0$.

**At $p=0$.** Here $\mathbf{x}^*=\mathbf{K}_2$, $\mathbf{f}_2(\mathbf{K}_2)=\mathbf{0}$,
$\bar{J}_0=D\mathbf{f}_2(\mathbf{K}_2)=:J_2$, so
$d\mathbf{x}^*/dp=-J_2^{-1}\mathbf{f}_1(\mathbf{K}_2)$ and

$$\Phi'(0)=h_1(\mathbf{K}_2)-h_2(\mathbf{K}_2)
-\nabla h_2(\mathbf{K}_2)\cdot J_2^{-1}\mathbf{f}_1(\mathbf{K}_2)$$

Raising $p$ above $0$ raises $\Phi$ when $\Phi'(0)>0$.

These say which end to search from. They do **not** on their own guarantee $\Phi$ ever reaches zero —
that still has to be checked.

---

## 8. If the averaged system cycles instead of settling

With two or more residents the averaged field can circle forever instead of coming to rest. Then
replace the value at the fixed point by the average around that cycle: if the averaged field has an
attracting periodic orbit $\bar{\mathbf{x}}(t)$ of period $T_c$,

$$\Phi(p)=\frac{1}{T_c}\int_0^{T_c}\Big[p\,h_1\big(\bar{\mathbf{x}}(t)\big)
+(1-p)\,h_2\big(\bar{\mathbf{x}}(t)\big)\Big]dt$$

and the condition in Step 4 is unchanged. This integral is still not a switching-path integral: the
path is the averaged system's own orbit, fixed by the equations, not something the protocol chooses.

---

## 9. Finite switching rates, and why slow switching never works

Step 2 is exact at any rate, so for a periodic protocol of period $T$ with resident orbit
$\mathbf{x}_T(t)$, the sufficient condition is simply $\lambda(T)>0$. Both ends of the rate range are
computable:

* **$T\to0$:** $\mathbf{x}_T\to\mathbf{x}^*(p)$ and $\lambda\to\Phi(p)$, which is Step 3.
* **$T\to\infty$:** the residents have time to reach $\mathbf{K}_1$ during the first stretch and
  $\mathbf{K}_2$ during the second, so

$$\lambda\;\longrightarrow\;p\,h_1(\mathbf{K}_1)+(1-p)\,h_2(\mathbf{K}_2)\;<\;0$$

both terms being negative by (A2). **Slow switching cannot rescue anything, at any number of
species.** If rescue happens it happens at fast or moderate rates.

---

## 10. Recipe

1. Write down $\mathbf{f}_i(\mathbf{x})=\mathbf{F}_i(\mathbf{x},0)$ and $h_i(\mathbf{x})=g_i(\mathbf{x},0)$.
2. Confirm the premise: $h_1(\mathbf{K}_1)<0$ and $h_2(\mathbf{K}_2)<0$.
3. Find the tug-of-war curve $\mathcal{C}$: the states where $\mathbf{f}_1$ and $\mathbf{f}_2$ point in
   exactly opposite directions ($n-1$ equations). It runs from $\mathbf{K}_1$ to $\mathbf{K}_2$.
4. Along it, evaluate

   $$R(\mathbf{x})=\frac{h_1}{|\mathbf{f}_1|}+\frac{h_2}{|\mathbf{f}_2|}$$

   keeping only points where every eigenvalue of $\bar{J}_p$ has negative real part. (If none is
   stable, use the averaged system's cycle instead — Step 8.)
5. If $R>0$ anywhere on $\mathcal{C}$, switching fast rescues $y$, at duty cycle
   $p=|\mathbf{f}_2|/(|\mathbf{f}_1|+|\mathbf{f}_2|)$.

If $R\le0$ everywhere on $\mathcal{C}$, **no conclusion follows.** The test is only sufficient: a finite-rate cycle
roams a whole region of resident space, while $\mathbf{x}^*(p)$ is only a curve through it, so a
slower protocol may still work where every averaged fixed point fails. With one resident the curve
*is* the region, which is why $R$ settles the question completely there and only half of it here.
