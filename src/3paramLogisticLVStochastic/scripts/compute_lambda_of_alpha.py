"""Invasion exponent lambda(alpha) and log-y diffusion rate V(alpha) on a grid.

Near extinction the prey decouples, so one A-B cycle changes log y by the exact
identity increment  (K_E - gamma_E) tau_E - (K_E/r_E) ln(x_end/x_start).  We
Monte-Carlo the stationary prey map and report

    lambda = E[dlog y] / E[cycle length]      (drift of the log-y random walk)
    V      = Var[increment] / E[cycle length]  (its diffusion rate per unit time)

Written to outputs/extinctionScaling/lambda_of_alpha.tsv, consumed by
plot_critical_point.py.
"""
from pathlib import Path

import numpy as np

ROOT_DIR = Path(__file__).resolve().parent.parent
OUT = ROOT_DIR / 'outputs' / 'extinctionScaling' / 'lambda_of_alpha.tsv'

rA, KA, gA = 1.0, 1.0, 1.0
rB, KB, gB = 4.0, 2.0, 2.2


def x_flow(t, x, r, K):
    rt = r * t
    if rt > 700.0:
        return K
    e = np.exp(rt)
    return K * x * e / (K + x * (e - 1.0))


def lam_and_V(alpha, n=300000, seed=0, burn=20000):
    rng = np.random.default_rng(seed)
    x = 1.0
    for _ in range(burn):
        x = x_flow(rng.exponential(1 / alpha), x, rA, KA)
        x = x_flow(rng.exponential(1 / alpha), x, rB, KB)
    incs = np.empty(n)
    times = np.empty(n)
    for i in range(n):
        tA = rng.exponential(1 / alpha); x0 = x; x1 = x_flow(tA, x0, rA, KA)
        d = (KA - gA) * tA - (KA / rA) * np.log(x1 / x0); x = x1
        tB = rng.exponential(1 / alpha); x0 = x; x1 = x_flow(tB, x0, rB, KB)
        d += (KB - gB) * tB - (KB / rB) * np.log(x1 / x0); x = x1
        incs[i] = d; times[i] = tA + tB
    return incs.sum() / times.sum(), incs.var() / times.mean()


def main():
    alphas = np.linspace(1.2, 1.95, 40)
    rows = []
    for a in alphas:
        lam, V = lam_and_V(a, seed=int(a * 1000))
        rows.append((a, lam, V))
        print(f"  alpha={a:.3f}  lambda={lam:+.5f}  V={V:.4f}")
    OUT.parent.mkdir(parents=True, exist_ok=True)
    np.savetxt(OUT, np.array(rows), header='alpha\tlambda\tV',
               delimiter='\t', comments='')
    print(f"Saved {OUT}")


if __name__ == '__main__':
    main()
