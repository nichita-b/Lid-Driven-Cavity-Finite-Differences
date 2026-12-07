# Simulating flow in a lid-driven cavity
How much can a flow change if a sensor near the center gives almost the same final reading? In three simulations of a square cavity with a moving lid, fluid near the center settled at about **one-fifth of the lid speed** in the opposite direction.

A lid-driven cavity is a square box of fluid whose top wall slides to one side. As the lid moves right, it drags the fluid beneath it along. The fluid turns downward at the right wall and returns to the left through the interior, forming a clockwise loop.

What changes across the three simulations is the **Reynolds number**, which compares the fluid’s tendency to keep moving (inertia) with the friction between neighboring layers (viscosity). With the cavity size and lid speed held fixed, a higher Reynolds number means less viscous resistance. At Re = 200, the flow took **12.5 times as long to settle near the sensor** as it did at Re = 10, and the center of the main vortex shifted deeper into the cavity.

<p align="center">
  <img src="figures/lid-driven-cavity-re10.gif" width="680" alt="At Re = 10, a rightward-moving lid sets the fluid into clockwise circulation. White tracers follow the flow.">
</p>

The three maps below compare the final flow patterns. Each curve follows the flow direction, and the gold dot marks the center of the main vortex.

![Streamlines for Reynolds numbers 10, 100, and 200. The main vortex rotates clockwise in each case, and its center moves deeper into the cavity.](figures/cavity-flow.png)

## Data and approach

I built a finite-difference solver in Python and simulated **nine configurations** on a $41\times41$ grid. I varied the Reynolds number (10, 100, and 200) and the motion of the bottom wall (fixed, moving with the lid, or moving against it). Each run started from rest and produced **20,000 snapshots** at a dimensionless time step of 0.001. The Reynolds number measures the relative importance of inertia and viscosity. With the cavity size and lid speed fixed, increasing it means viscosity spreads momentum through the fluid more slowly.

I used NumPy to store the evolving flow fields, Numba to compile the solver loops, and Matplotlib to compare velocity, vorticity, streamfunction, and reconstructed pressure. The notebook tracks velocity over time and plotts the flow for each wall configuration. 

## How long did the flow take to settle?

With only the lid moving, I tracked horizontal velocity at $(x/L,y/L)=(0.475,0.475)$, at the central discretized location. A negative reading means fluid is moving left. One unit of time is the time the lid takes to travel one cavity width. The settling time is the first point after which every remaining reading stays within 1% of the final value.

| Reynolds number | Final horizontal velocity (fraction of lid speed) | Local settling time (lid-travel times) | Main vortex center $(x/L,y/L)$ |
| :--- | :--- | :--- | :--- |
| 10 | −0.19836 | 0.607 | (0.525, 0.775) |
| 100 | −0.19793 | 7.161 | (0.625, 0.750) |
| 200 | −0.20730 | 7.595 | (0.600, 0.675) |

![Near-center horizontal velocity over time. Markers show when each reading first stays within 1% of its final value.](figures/velocity-history.png)

**The closest final readings came from two very different evolutions.** At Re = 10 and 100, the final velocities differ by less than 0.0005 times the lid speed, yet the Re = 100 probe takes almost 12 times as long to settle. The maps reveal a difference the final readings miss. Between those two cases, the vortex center moves to the right by a tenth of the cavity width.

## Where does the fluid spin most strongly?

Imagine placing a tiny paddle wheel in the flow. Its direction and rate of spin tell you about the local **vorticity**. A streamline, in turn, shows the direction the fluid is moving. Overlaying the two reveals where strong local rotation occurs within the larger circulation.

![Vorticity and streamlines on a shared scale. Clockwise rotation appears in blue beneath the lid, and counterclockwise rotation appears in rust along the sidewalls.](figures/cavity-vorticity.png)

**The large clockwise loop contains regions of opposite vorticity.** Just beneath the lid, the rightward velocity changes sharply with depth, producing the blue band of clockwise rotation. Near the upper right wall, descending fluid slows to the wall’s zero velocity, producing the rust-colored band of counterclockwise rotation. All three panels use the same scale.

## What changes when the bottom wall moves?

At Re = 100, I kept the lid moving right and changed only the floor velocity. This comparison isolates the effect of the second moving wall.

![At Re = 100, a fixed floor produces one dominant clockwise cell. Moving the floor right produces two stacked cells, while moving it left reinforces a single large clockwise circulation.](figures/moving-walls.png)

**Moving both walls to the right produces two large vortices.** Fluid travels right along the lid and floor, then returns left between the two cells. The upper cell rotates clockwise and the lower one counterclockwise. **Moving the floor to the left** instead reinforces the return flow along the bottom, producing one dominant vortex centered in the cavity.

| Both walls move right | Lid moves right, floor moves left |
| :---: | :---: |
| ![Two counter-rotating vortices](figures/cavity-same-direction-panel.gif) | ![One dominant clockwise vortex](figures/cavity-opposite-directions-panel.gif) |

*Animation showing the formation of the two vortices or the one dominant vortex in the cases of the moving floor. The left figure represents the right-moving floor while the other represents the left-moving case.*

## Governing equations and numerical interpretation

I solve the two-dimensional incompressible Navier–Stokes equations. Steady Stokes flow is the limiting case in which inertia is negligible, where viscosity dominates and inertia can be neglected. My solver retains inertia and follows the fluid from rest. For an incompressible fluid, the dimensionless Navier–Stokes equations are

$$
\partial_t\mathbf{u}+(\mathbf{u}\cdot\nabla)\mathbf{u}
=-\nabla p+\frac{1}{\mathrm{Re}}\nabla^2\mathbf{u},
\qquad \nabla\cdot\mathbf{u}=0,
\qquad \mathrm{Re}=\frac{UL}{\nu}.
$$

Here $U$ is the lid speed, $L$ the cavity width, $\nu$ the kinematic viscosity, and $p$ the pressure scaled by the fluid density times $U^2$. In two dimensions, a streamfunction $\psi$ gives the horizontal and vertical velocities through $u=\partial_y\psi$ and $v=-\partial_x\psi$. This satisfies incompressibility and gives the pair of equations used in the code,

$$
\nabla^2\psi=-\omega,
\qquad
\partial_t\omega+u\,\partial_x\omega+v\,
\qquad
\partial_y\omega
=\frac{1}{\mathrm{Re}}\nabla^2\omega,
\qquad
\omega=\partial_x v-\partial_y u.
$$

The first equation recovers the streamfunction from vorticity. The second describes how the flow carries vorticity and viscosity spreads it. In the steady Stokes limit, it reduces to $\nabla^2\omega=0$, giving $\nabla^4\psi=0$.

On the uniform $41\times41$ grid, I approximate spatial derivatives at each interior point $C=(i,j)$ using the four points one grid spacing $h=L/40$ to its east, west, north, and south. To recover velocity from the streamfunction, I take the north–south difference for $u$ and the negative east–west difference for $v$, dividing each by $2h$ because the two samples lie two grid spacings apart. Adding the centered second differences in $x$ and $y$ gives the **five-point Laplacian** below. I apply it to $f=\psi$ in the streamfunction equation and to $f=\omega$ in the viscous diffusion term. Both the centered first derivatives and the five-point Laplacian are second-order accurate in space at smooth interior points.

$$
(\nabla_h^2 f)_C
= \frac{f_E+f_W+f_N+f_S-4f_C}{h^2}.
$$

![Five-point stencil with curved links from the center to its four axial neighbors. The center has Laplacian weight −4 and each neighbor has weight +1.](figures/five-point-stencil.svg)

I solved the streamfunction equation by successive over-relaxation and advanced vorticity with forward Euler in time and centered differences in space. A constant streamfunction around the walls keeps fluid inside the cavity. The wall-vorticity update imposes each wall’s tangential speed.

The inner solver uses a $10^{-6}$ tolerance on the relative change between successive streamfunction estimates. The 1% threshold in the table measures how one velocity reading settles over physical time. The vortex centers are grid-point estimates, with points spaced $0.025L$ apart. The study used one grid and time step, so the results do not establish the discretization error.

## Disclaimer

I completed the original project at the University of Groningen in 2024 without the use of generative AI.
