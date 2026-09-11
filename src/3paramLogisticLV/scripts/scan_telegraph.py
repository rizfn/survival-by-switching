r"""Does the asymmetry gain survive *random* switching?

The balance sheet of `switching_pair.py` never assumed the environment was
periodic, so it should also hold for a telegraph environment: exponential dwells
with means p T and (1-p) T, so the same mean duty cycle p and the same mean
switching rate alpha = 2/T.  What it cannot tell us in closed form is the mean
log-swing per unit time, so we get it by simulation.

Exponential dwells blunt the "kick of length tau*" strategy of the near-critical
limit: a kick drawn much shorter than tau* opens little swing, and one drawn much
longer keeps paying the harsh environment's hole.  The question is whether the
gain from being lopsided survives that smearing.  It does, essentially intact.

Runtime: a few minutes.  Usage:  python scan_telegraph.py
"""

from __future__ import annotations

import numpy as np

from switching_pair import (E1_STD, alpha_c, alpha_c_telegraph, best_duty,
                            lam, lam_sim_telegraph)

E1 = E1_STD
D2_LIST = (0.01, 0.03, 0.1)
P_LIST = (0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.85)
SIM = dict(t_trans=3e3, t_meas=8e3, dt=2e-3, n_runs=4)


def env2(d2):
    return (4.0, 2.0, 2.0 + d2)


def main():
    print("=" * 78)
    print("periodic vs telegraph switching, same mean dwells")
    print("(1) lambda at a few points -- the same balance sheet, smaller credit")
    print(f"    {'alpha':>7} {'p':>5} {'periodic':>11} {'telegraph':>11}")
    e2 = env2(0.1)
    for a in (0.7, 2.0, 8.0):
        for q in (0.3, 0.5, 0.7):
            print(f"    {a:7.2f} {q:5.2f} {lam(a, q, E1, e2):11.6f}"
                  f" {lam_sim_telegraph(a, q, E1, e2, **SIM):11.6f}")

    print("\n(2) critical rate against duty cycle")
    for d2 in D2_LIST:
        e2 = env2(d2)
        pb, ab = best_duty(E1, e2)
        print(f"\n  delta_2 = {d2}:   periodic best p* = {pb:.4f},"
              f" alpha_c = {ab:.4f}"
              f"   (equal dwells {alpha_c(0.5, E1, e2):.4f})")
        print(f"    {'p':>6} {'periodic':>10} {'telegraph':>11}")
        rows = []
        for q in P_LIST:
            at = alpha_c_telegraph(q, e1=E1, e2=e2, hi=50.0, **SIM)
            rows.append((q, at))
            print(f"    {q:6.2f} {alpha_c(q, E1, e2):10.4f} {at:11.4f}")
        finite = [(q, a) for q, a in rows if np.isfinite(a)]
        qb, at_b = min(finite, key=lambda r: r[1])
        at_half = dict(rows)[0.5]
        print(f"    -> telegraph: best of the scan is p = {qb:.2f} at"
              f" alpha_c = {at_b:.4f}, against {at_half:.4f} at p = 1/2"
              f"   (factor {at_half/at_b:.2f};"
              f" periodic factor {alpha_c(0.5, E1, e2)/ab:.2f})")


if __name__ == "__main__":
    main()
