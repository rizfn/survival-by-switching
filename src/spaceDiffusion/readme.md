## 1. Initial System of Equations

The original system describes the dynamics of two patches with state variables $x_i$ and $y_i$ ($i = 1, 2$) and diffusion coefficients $D_x$ and $D_y$:

$$
\frac{dx_1}{dt} = r_1 x_1 \left(1 - \frac{x_1}{K_1}\right) - x_1 y_1 + D_x(x_2 - x_1)
$$

$$
\frac{dy_1}{dt} = x_1 y_1 - \gamma_1 y_1 + D_y(y_2 - y_1)
$$

$$
\frac{dx_2}{dt} = r_2 x_2 \left(1 - \frac{x_2}{K_2}\right) - x_2 y_2 + D_x(x_1 - x_2)
$$

$$
\frac{dy_2}{dt} = x_2 y_2 - \gamma_2 y_2 + D_y(y_1 - y_2)
$$

---

## 2. Limiting Behavior ($D_x \to \infty, D_y \to \infty$)

To investigate the system's behavior under infinitely fast diffusion ($D_x \to \infty$ and $D_y \to \infty$), we first sum the equations for each species:

$$
\frac{d(x_1 + x_2)}{dt} = r_1 x_1 \left(1 - \frac{x_1}{K_1}\right) - x_1 y_1 + r_2 x_2 \left(1 - \frac{x_2}{K_2}\right) - x_2 y_2
$$

$$
\frac{d(y_1 + y_2)}{dt} = x_1 y_1 + x_2 y_2 - \gamma_1 y_1 - \gamma_2 y_2
$$

Since the diffusion rates are infinitely large, the spatial concentrations homogenize instantly across both patches:
$$
D \to \infty \implies x_1 = x_2 = x, \quad y_1 = y_2 = y
$$

Substituting these relations back into the summed equations yields the reduced well-mixed system:

$$
\frac{d(2x)}{dt} = x \left[ r_1 \left(1 - \frac{x}{K_1}\right) + r_2 \left(1 - \frac{x}{K_2}\right) - 2y \right]
$$

$$
\frac{d(2y)}{dt} = y \left[ 2x - \gamma_1 - \gamma_2 \right]
$$

---

## 3. Fixed Point Analysis and Persistence Condition

For the system's steady states (fixed points), both time derivatives must equal zero. 

We look for a non-trivial coexistence equilibrium where $y^\star \neq 0$. From the $\frac{d(2y)}{dt}$ equation:

$$
2x^\star - \gamma_1 - \gamma_2 = 0 \implies x^\star = \frac{\gamma_1 + \gamma_2}{2}
$$

Using this steady-state value $x^\star$ in the first equation for $\frac{d(2x)}{dt} = 0$:

$$
0 = x^\star \left[ r_1 \left(1 - \frac{x^\star}{K_1}\right) + r_2 \left(1 - \frac{x^\star}{K_2}\right) - 2y^\star \right]
$$

Since $x^\star \neq 0$, we can solve for $2y^\star$:

$$
2y^\star = \left[ r_1 + r_2 - x^\star \left( \frac{r_1}{K_1} + \frac{r_2}{K_2} \right) \right]
$$

Let us define the average growth rate $\bar{r}$ and an effective carrying-capacity-related scaling parameter $\bar{C}$ as follows:
- $\bar{r} = \frac{r_1 + r_2}{2}$
- $\bar{C} = \frac{1}{2} \left( \frac{r_1}{K_1} + \frac{r_2}{K_2} \right)$

Dividing the expression for $2y$ by 2 and applying these definitions gives:

$$
y^\star = \bar{r} - \bar{x}\bar{C}
$$

### Persistence Condition
For the population/system to survive (persistence), the steady-state value of $y$ must be strictly positive:

$$
\text{Persistence} \implies y^\star > 0 \implies \bar{r} > \bar{x}\bar{C}
$$