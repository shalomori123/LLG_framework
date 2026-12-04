# 5. Introduction

**Background.** When light interacts with matter, its electromagnetic field
carries both an electric and a magnetic component. Conventional optics treats
the interaction almost exclusively through the electric field, and the optical
magnetic field is neglected as insignificant. Recent work by our supervisors
shows that this neglect is not always justified: the optical magnetic field
alone, entered into the Landau-Lifshitz-Gilbert equation, produces a
helicity-dependent torque on the magnetization [1], and it contributes to the
Faraday and inverse Faraday effects [2]. Studying this interaction
computationally requires solving Maxwell's equations and the magnetization
dynamics as one coupled system, with numerical noise far below effects that
are many orders of magnitude smaller than the driving field.

**Starting point.** The lab's previous simulation was a CPU (NumPy) code that
was very slow and hard to work with. A full run of all twelve material cases
took about 24 hours, and because the program kept its whole output in memory,
it exceeded the RAM of every computer we tried before the run could finish.
The code itself was spread over many files, with configuration values mixed
into the core of the algorithm, so changing a parameter meant editing the
solver. Making the program run to the end at all was the first obstacle of
this project.

**Objectives.** The goal of this project is to build a fast, validated
simulation framework for the coupled light-magnetization problem: (i) solve
Maxwell's equations and the Landau-Lifshitz-Gilbert (LLG) equation as a
two-way coupled system in one dimension; (ii) accelerate the computation on a
GPU so that production runs complete in minutes rather than hours; (iii)
resolve magneto-optical signatures at the 10⁻⁹ level of the field, choosing
the arithmetic precision by measuring its accuracy-performance trade-off; and
(iv) validate the results against the lab's previous CPU method and its
reference results.

**Scope.** The framework treats one-dimensional layered geometries: a thin
magnetic film (Co, Fe, or Ni) with a conductive cap (Au or Pt) in vacuum,
excited by a sub-picosecond to picosecond Gaussian pulse (FWHM 0.22-1.1 ps)
at λ = 784 nm. Two
simulation presets are provided: a subwavelength high-resolution grid for
in-material magnetization dynamics, and a propagation-scale grid for
reflection/transmission analysis. The implementation targets a single NVIDIA
GPU. Multi-dimensional geometries, thermal effects, and quantum corrections
are outside the scope of this work.

**Organization.** Chapter 6 reviews the relevant literature. Chapter 7
summarizes the theoretical background. Chapter 8 describes the numerical
method, the GPU implementation and how it developed. Chapter 9 presents the
testing methodology, validation, and performance results. Chapter 10
discusses the results and their limitations, and Chapter 11 concludes.

---

# 6. Literature and State-of-the-Art Review

The finite-difference time-domain (FDTD) method is the standard direct solver
for Maxwell's equations in the time domain; our formulation follows
Sullivan's textbook treatment [3]. The Landau-Lifshitz-Gilbert equation
[4, 5] is the established description of magnetization dynamics in
ferromagnets. Their combination into a mutually coupled FDTD-LLG scheme,
in which the optical magnetic field drives the magnetization and the
magnetization acts back on the field, was demonstrated by Choi et al. [6],
whose one-dimensional formulation is the methodological basis of this work.
Our supervisors showed that for ultrashort, circularly polarized pulses the
optical magnetic field in the LLG equation produces a helicity-dependent
torque whose strength scales as αγH/f_opt [1], and that the magnetic
component of light also contributes to the Faraday effect, accounting for
about 17% of the measured Verdet constant of terbium-gallium-garnet at
800 nm [2]. These results motivate resolving the coupling quantitatively in
layered metallic films. Within the lab, the coupled scheme was previously
implemented as a CPU (NumPy) simulation, which produced reference
reflection/transmission and light-induced magnetization values for the
material systems considered here; that method is our baseline and
validation target.

On the computational side, FDTD is a canonical GPU workload: the per-cell
update is local (nearest-neighbour stencil), making one-thread-per-cell
mappings natural, with performance bounded by memory bandwidth on large grids
and by launch overhead on small ones. However, the available GPU-FDTD
literature and tooling address the electromagnetic problem alone. To our
knowledge, no openly available implementation couples FDTD to the LLG
equation on the GPU with the accuracy needed for sub-10⁻⁹ magneto-optical
signatures, which is the gap this project addresses.

---

# 7. Theoretical Background

The simulated system couples two sets of equations (Figure 7.1): Maxwell's
equations carry the light through the layered structure, and the LLG equation
evolves the magnetization of the magnetic film. A pulse enters from vacuum and
meets the metal stack (Figure 7.2), where part of it is reflected, part
absorbed and part transmitted.

![Figure 7.1: The two-way coupling: Maxwell's equations give the optical field H that drives the LLG equation, and the magnetization M returns to Maxwell's equations through B = μ₀(H + M).](figures/fig7_1_coupling.png)

![Figure 7.2: The one-dimensional geometry: a Gaussian pulse (E_y shown, z in m) propagates through vacuum toward the metal layers.](figures/fig7_2_geometry.png)

**The FDTD method (after Sullivan [3], Sections 1.1-1.3 and 1.7).** For a plane wave
propagating along z, Maxwell's curl equations reduce to two scalar equations
per polarization. For $(E_x, H_y)$:

$$\frac{\partial E_x}{\partial t} = -\frac{1}{\varepsilon_0 \varepsilon_r}\frac{\partial H_y}{\partial z} - \frac{\sigma}{\varepsilon_0 \varepsilon_r} E_x, \qquad \frac{\partial H_y}{\partial t} = -\frac{1}{\mu_0}\frac{\partial E_x}{\partial z}$$

and the same pair, with the opposite sign, couples $(E_y, H_x)$. Both the time
and the space derivatives are replaced by central differences. For these to
be centred, E and H are *interleaved in space and time*: E is evaluated at
whole cells k and half time steps, H at half cells k ± ½ and whole time
steps. Each field is then advanced from its own previous value and the two
neighbouring values of the other field, so the simulation alternates: all H
values, then all E values, then H again.

Sullivan normalizes the electric field,

$$Ẽ = \sqrt{\frac{\varepsilon_0}{\mu_0}}\, E$$

so that both equations carry the same coefficient $c_0 \Delta t / \Delta z$.
Stability requires that a wave not cross more than one cell per time step
(the Courant condition, [3], Section 1.2). Like Sullivan, we choose

$$\Delta t = \frac{\Delta z}{2 c_0}$$

which makes the vacuum coefficient exactly ½. In our indexing H[k] sits half
a cell to the left of E[k], and one time step of the field update is:

```c
hx[k] = hx[k] + 0.5*(ey[k] - ey[k-1]);
hy[k] = hy[k] - 0.5*(ex[k] - ex[k-1]);
ey[k] = ca[k]*ey[k] + cb[k]*(hx[k+1] - hx[k]);
ex[k] = ca[k]*ex[k] - cb[k]*(hy[k+1] - hy[k]);
```

In a lossy dielectric the conduction term is averaged over the two time
levels, which gives the coefficients ([3], Section 1.7)

$$ca = \frac{1-\eta}{1+\eta}, \qquad cb = \frac{0.5}{\varepsilon_r (1+\eta)}, \qquad \eta = \frac{\sigma \Delta t}{2 \varepsilon_0 \varepsilon_r}$$

In vacuum $ca = 1$ and $cb = 0.5$; in the metal layers they make the film
reflect and absorb.

The grid must end without reflecting. With $\Delta t = \Delta z / 2c_0$ a wave
needs exactly two time steps to cross one cell, so the edge value is the
neighbour's value from two steps earlier, and likewise at the far end (the
one-dimensional absorbing boundary condition, [3], Section 1.3):

$$E^{n}(0) = E^{n-2}(1)$$

**The LLG equation.** The magnetization M of a ferromagnetic cell precesses
around the local magnetic field H and relaxes toward it with the
dimensionless Gilbert damping α:

$$\frac{d\mathbf{M}}{dt} = -\gamma \mu_0 \, \mathbf{M} \times \mathbf{H} + \frac{\alpha}{|\mathbf{M}|}\, \mathbf{M} \times \frac{d\mathbf{M}}{dt}$$

where γ is the gyromagnetic ratio. We integrate the equivalent explicit
(Landau-Lifshitz) form, which has no $d\mathbf{M}/dt$ on the right-hand side:

$$\frac{d\mathbf{M}}{dt} = -\gamma_{LL} \mu_0 \, \mathbf{M} \times \mathbf{H} - \frac{\lambda \mu_0}{|\mathbf{M}|}\, \mathbf{M} \times (\mathbf{M} \times \mathbf{H})$$

with

$$\gamma_{LL} = \frac{\gamma}{1+\alpha^2}, \qquad \lambda = \alpha \gamma_{LL}$$

Two properties matter here. First, the equation preserves |M| exactly (both
terms are perpendicular to M), which provides a sharp numerical invariant.
Second, the effects of interest are of order 10⁻⁹ of the magnetization, so
the integration error of M must stay far below that level. This is why we
use fourth-order Runge-Kutta rather than the second-order leapfrog scheme
used for the fields: at the field time step M precesses by only
10⁻⁸-10⁻⁷ rad per step, so the RK4 truncation error, which scales as the
fifth power of this angle, lies far below double-precision rounding. The
equation is not stiff at this step, so an explicit method suffices.
M is stored at the positions of H, and each RK4 step is driven by the current
field $H^n$.

**Two-way coupling.** The optical magnetic field enters the LLG equation as
the driving field H, and the magnetization enters Faraday's law through
$\mathbf{B} = \mu_0(\mathbf{H} + \mathbf{M})$, so a change of M during a step feeds back into H. This
back-action produces the magneto-optical observables studied here: the
difference between a simulation with the back-action enabled ("closed") and
disabled ("open") isolates the effect of the magnetization on the light.

**Magnitude of the effect.** For the film thicknesses and pulse energies
considered, the open-closed field difference is of order 10⁻⁹ of the driving
amplitude. This sets how much numerical noise a run may accumulate over 10⁷
steps, and therefore which arithmetic precision is adequate for which
observable. Section 8.8 describes how precision is selected, and Section 9.5
compares the two choices.

**Polarization eigenmodes.** In our presets the magnetization lies in the
film plane, along x, while the light propagates along z. M responds only to
the component of H perpendicular to it, and in one dimension $B_z$ is
constant, so to first order the medium acts on the $(E_x, H_y)$ polarization
and leaves $(E_y, H_x)$ unchanged. The propagation eigenmodes are therefore
the two linear polarizations along and across M, and the circularly polarized
pulse of our presets, an equal superposition of the two, is not an
eigenmode. Its back-action appears as a small change of the field and of the
reflected and entering energy (Section 9.5), not as a Faraday rotation, which
requires M along the propagation direction (Chapter 10).
