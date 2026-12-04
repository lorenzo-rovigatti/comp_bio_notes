---
title: The depletion interaction
---

:::{attention}
Remember to read the [homeworks](#sec:homeworks) section to understand what you need to submit for this assignment.
:::

# The main assignment

The [depletion interaction](#fig:depletion) is one of the few cases where the potential of mean force (PMF) of Eq. [](#eq:CG_H) can be computed exactly. In the Asakura-Oosawa (AO) model, two large hard spheres of diameter $\sigma$ are immersed in a "sea" of small spheres of diameter $q\sigma$ that do not interact with each other (they behave as an ideal gas), but cannot overlap with the large ones. If we integrate out the small particles, the large spheres feel the effective attraction given by Eq. [](#eq:AO). The aim of this assignment is to obtain this PMF from a "fine-grained" simulation in which the small particles are simulated explicitly, and to compare it with the theoretical prediction.

Write a Monte Carlo code that simulates two large spheres and $N_s$ small spheres in a cubic box of side $L$ with periodic boundary conditions, and use it to:

1. Compute the histogram $H(R)$ of the distance $R$ between the two large spheres.
2. Obtain the PMF from the histogram (see [below](#sec:depletion_pmf)) and compare it with Eq. [](#eq:AO).
3. Do this for $q = 0.2$ and at least two values of the activity, *e.g.* $z\sigma^3 = 30$ and $z\sigma^3 = 60$, and comment on the agreement.

Use reduced units, *i.e.* lengths in units of $\sigma$ and energies in units of $k_BT$. A box of side $L = 3\sigma$ is large enough for the values of $q$ suggested here.

# Possible extensions

* **The free-volume route.** Since the small particles are ideal, the PMF is just $-k_BT$ times $z$ times the change in the volume available to them, $\beta V_\text{CG}(R) = -z \left[ V_\text{free}(R) - V_\text{free}(\infty) \right]$. Estimate $V_\text{free}(R)$ on a grid of $R$ values by Monte Carlo integration (throw random points in the box and count those that do not overlap with either large sphere), and compare with your simulation results and with Eq. [](#eq:AO). Which method is cheaper, and why?
* **Many-body effects.** Put three large spheres at the vertices of an equilateral triangle of side $\sigma$ (all in contact) and use the free-volume route to compute the three-body PMF. Compare it with the sum of the three pair contributions given by Eq. [](#eq:AO), for some values of $q$ below and above $q^* = 2\sqrt{3}/3 - 1 \approx 0.155$. Explain the result geometrically.
* **Beyond AO.** Make the small particles hard spheres also among themselves (this requires moving them one at a time with standard Metropolis moves) and compare the resulting PMF with the AO prediction at the same small-particle density. What changes, and why?
* **Smaller small particles.** Repeat the main assignment for $q = 0.1$. How must $z$ change to obtain a well of similar depth, and what does this imply for the cost of the simulation?

# Additional details

## Choosing the number of small particles

In the AO model, $z$ is the activity of the small particles, which for an ideal gas coincides with their number density in a reservoir in equilibrium with the system. In a simulation with a fixed number of small particles, $N_s$, it is the density in the volume they can access when the large spheres are far apart:

$$
N_s = z \left( L^3 - 2 v_\text{ex} \right), \qquad v_\text{ex} = \frac{\pi}{6} (1 + q)^3 \sigma^3,
$$

where $v_\text{ex}$ is the volume from which a single large sphere excludes the *centres* of the small particles (a sphere of radius $(1+q)\sigma/2$). With $L = 3\sigma$ and $q = 0.2$, $z\sigma^3 = 30$ and $60$ correspond to $N_s = 756$ and $N_s = 1511$, respectively. Keeping $N_s$ fixed introduces small finite-size corrections, which are negligible for these parameters.

## The algorithm

The fact that the small particles are ideal makes it possible to use a very efficient scheme. For fixed positions of the large spheres, the small particles are independent of each other, and their equilibrium distribution is uniform in the free volume. Therefore, instead of moving them one at a time, we can **draw all of them from their exact equilibrium distribution** (this is a so-called *heat-bath* or Gibbs-sampling move, which is a valid Monte Carlo move). A simulation cycle is then:

1. Regenerate all the small particles uniformly in the box, re-drawing those that overlap with a large sphere until none does.
2. With the small particles fixed, attempt a few (*e.g.* 10) displacements of a randomly chosen large sphere. A move is accepted if the large sphere does not overlap with the other large sphere nor with any small particle (since all the interactions are hard, there is no Boltzmann factor to evaluate).
3. After each attempt, add the current distance $R$ between the large spheres to the histogram (only if $R < L/2$, see below).

Tune the maximum displacement $\delta$ to have an acceptance ratio of $20-30\%$: with the parameters suggested above, $\delta \approx 0.04\sigma$ for $z\sigma^3 = 30$ and $\delta \approx 0.025\sigma$ for $z\sigma^3 = 60$.

Here are the main building blocks of a Python implementation. Note that all the operations on small particles are vectorised with `numpy`: looping over the small particles with a Python `for` loop would make the code 10-100 times slower.

```python
import numpy as np

rng = np.random.default_rng()

L = 3.0               # box side, in units of sigma
q = 0.2               # size ratio
z = 30.0              # activity of the small particles
r_ex = (1 + q) / 2    # minimum large-small centre-centre distance
v_ex = np.pi * (1 + q)**3 / 6
N_s = int(round(z * (L**3 - 2 * v_ex)))

def pbc(d):
    """minimum-image convention for an array of distance vectors"""
    return d - L * np.rint(d / L)

def regenerate_small(big):
    """Draw all small particles from their exact equilibrium distribution,
    given the positions of the large ones (uniform in the free volume)."""
    small = rng.random((N_s, 3)) * L
    while True:
        bad = np.zeros(N_s, dtype=bool)
        for b in big:
            bad |= np.sum(pbc(small - b)**2, axis=1) < r_ex**2
        if not bad.any():
            return small
        small[bad] = rng.random((bad.sum(), 3)) * L

def try_move(big, small, delta):
    """Attempt to displace one of the two large particles; return True if accepted."""
    k = rng.integers(2)
    new = big[k] + delta * (2 * rng.random(3) - 1)
    if np.sum(pbc(new - big[1 - k])**2) < 1.0:                   # large-large overlap
        return False
    if np.any(np.sum(pbc(small - new)**2, axis=1) < r_ex**2):    # large-small overlap
        return False
    big[k] = new % L
    return True
```

The main loop is left to you: initialise the two large spheres at some distance $\sigma < R < L/2$, and then alternate calls to `regenerate_small` and `try_move`, updating the histogram after each attempted move.

(sec:depletion_pmf)=
## From the histogram to the PMF

The probability of finding the two large spheres at a distance between $R$ and $R + dR$ is proportional to the volume of the spherical shell times the Boltzmann factor of the PMF, $P(R) \propto R^2 e^{-\beta V_\text{CG}(R)}$. Therefore

$$
\beta V_\text{CG}(R) = -\ln \frac{H(R)}{R^2} + \text{const},
$$

where $H(R)$ is the histogram (use the centre of each bin for $R$). The constant can be fixed by requiring that $V_\text{CG} = 0$ beyond the range of the interaction, *e.g.* by setting to zero the average of $\beta V_\text{CG}$ over the bins with $R > (1 + q)\sigma$. Note that in a cubic box with periodic boundary conditions the shell volume is $4\pi R^2 dR$ only if $R < L/2$, which is why the histogram should be restricted to this range.

## How long should I run?

The table below reports the root-mean-squared deviation between the simulated PMF and Eq. [](#eq:AO) (60 bins between $\sigma$ and $L/2$), as a function of the total number of attempted large-sphere moves, obtained with the code above (10 attempts per cycle) on a laptop. The times are only indicative.

| $z\sigma^3$ | $\delta / \sigma$ | Acceptance | Attempts | Time | RMS deviation ($k_BT$) |
| :---: | :---: | :---: | :---: | :---: | :---: |
| 30 | 0.04 | 0.29 | $3 \times 10^5$ | $\approx 10$ s | 0.10 |
| 30 | 0.04 | 0.29 | $10^6$ | $\approx 40$ s | 0.04 |
| 60 | 0.025 | 0.22 | $3 \times 10^5$ | $\approx 15$ s | 0.34 |
| 60 | 0.025 | 0.22 | $10^6$ | $\approx 50$ s | 0.10 |

Shorter runs give PMFs that are qualitatively wrong (*e.g.* a contact value off by a factor of two), so plan for at least $10^6$ attempted moves, and more ($3 \times 10^6$ or so) for the deeper well. Repeating the simulation with different random seeds is a cheap way of estimating the statistical error.

## Reference values

For $q = 0.2$, Eq. [](#eq:AO) gives the following values of $\beta V_\text{CG}(R)$:

| $R / \sigma$ | 1.00 | 1.05 | 1.10 | 1.15 |
| :--- | :---: | :---: | :---: | :---: |
| $z\sigma^3 = 30$ | $-1.07$ | $-0.61$ | $-0.27$ | $-0.07$ |
| $z\sigma^3 = 60$ | $-2.14$ | $-1.22$ | $-0.55$ | $-0.14$ |

and $\beta V_\text{CG} = 0$ for $R \geq 1.2\sigma$.
