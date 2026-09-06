# 01 — embedding the working pair in a bigger community

The referee's literal question: take the two-species pair that works, put it inside a larger
community that also interacts with it, and see whether the effect survives.

## The model

Everything is generalised Lotka–Volterra, $\dot n_i = n_i(g_i^E-\sum_j M_{ij}^E n_j)$.
The focal pair keeps the paper's dynamics exactly:

$$\dot x = r_E\,x\Big(1-\frac{x}{K_E}\Big)-xy,\qquad \dot y = y\,(x-\gamma_E),$$

with $A$: $r{=}1,K{=}1,\gamma{=}1.1$ and $B$: $r{=}4,K{=}2,\gamma{=}2.1$. On its own, $y$ dies in
both ($\lambda_A=\lambda_B=-0.1$) and survives under fast switching ($\lambda=+1/15$).

Then we add $S$ background species, each self-limiting, coupled to everything — including $x$ and
$y$ — by random numbers.

## The two knobs

* $S$ — how many extra species.
* $\sigma$ — how strong the coupling is **in total**. Each individual link is drawn with standard
  deviation $\sigma/\sqrt S$, so a species feels $S$ random pushes of size $\sigma/\sqrt S$, which
  add up to a disturbance of size $\sigma$ regardless of $S$.

The $\sqrt S$ is there on purpose. Without it, "add more species" and "make interactions stronger"
would be the same move and we could not tell them apart. With it, they are separate, and the
question "does community *size* matter?" has a meaningful answer. (In raw per-link terms: if each
link has strength $a$, then $\sigma = a\sqrt S$.)

## What we measure

Set $y$ to zero. The resident community ($x$ plus the $S$ extras) settles onto a cycle. The growth
rate of a rare $y$ averaged over that cycle is its Floquet exponent,

$$\lambda=\Big\langle\, g_y^{E(t)}-\sum_{j\neq y} M_{yj}^{E(t)}\,n_j(t)\,\Big\rangle .$$

We compute it in static $A$, static $B$, and under switching, and count how often $y$ is a loser in
both but a winner when switching. $2\times10^4$ communities per point, $S=1\dots128$,
$\sigma=0\dots1.2$.

## Results

**Community size does not matter; total interaction strength does.** The curves for $S=4,8,16,32,64,128$
lie on top of each other to three decimals. Only $\sigma$ moves them.

**The mechanism is untouched.** The boost switching gives,
$\mathcal B=\lambda_{\text{fast}}-\tfrac12(\lambda_A+\lambda_B)$, stays pinned at its two-species
value $1/6$ for every $S$ and every $\sigma\lesssim0.5$, with a spread of only $\approx0.085\sigma$.
There is an exact formula for it, valid in any number of species and verified to machine precision:

$$\mathcal B=\tfrac14\big[\delta M_y-\langle M_y\rangle\,\bar M^{-1}\,\delta M\big]\cdot\delta n .$$

**What decays is the margin, not the mechanism.** A randomly embedded species is usually a much
deeper loser in each static environment; the boost needed for rescue grows as $\approx0.1+1.14\sigma$
while the boost available stays at $1/6$. So $P(\text{rescued}\mid\text{loser in both})$ falls from
$1$ at $\sigma=0$ to $0.60$ at $\sigma=0.1$, $0.35$ at $0.2$, $0.22$ at $0.3$. Turned around: if the
consumer is re-tuned so it is still a *marginal* loser in both environments, as in the paper, then
switching rescues it essentially always, at any $S$ and any $\sigma\lesssim0.5$.

**Floquet.** Direct integration of the real switching ODE reproduces the fast-switching limit
($0.347$ measured against $0.350$ predicted at $S{=}4$, $\sigma{=}0.2$) and gives a critical period
$T_c\approx2.8$ for the bare pair: you still have to switch faster than the community can relax.
Embedding shifts $T_c$ but not the shape.

Derivation and all numbers: [math/embedding.md](math/embedding.md).

## Files

```
scripts/simulate_fast.cpp   fast-switching limit; all three cases are equilibrium problems
scripts/simulate_ode.cpp    the honest finite-period Floquet calculation, by integration
scripts/plot_embedding.py   both figures
```

```bash
g++ -O3 -march=native -fopenmp -o scripts/simulate_fast scripts/simulate_fast.cpp
g++ -O3 -march=native -fopenmp -o scripts/simulate_ode  scripts/simulate_ode.cpp
./scripts/simulate_fast scan 20000 0.0 outputs/fast_scan_eps0.tsv
./scripts/simulate_fast scan 20000 0.3 outputs/fast_scan_eps0.3.tsv   # background also feels the environment
./scripts/simulate_ode 300 0.0 outputs/ode_scan.tsv
python scripts/plot_embedding.py
```
