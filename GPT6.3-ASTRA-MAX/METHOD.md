# Numerical method

This is an independent steady finite-volume implementation for the four
[supplied decks](../cases/README.md). The C++ code never opens a reference
field, a restart or the experimental data. Section references in square
brackets point to the bibliography below. The shock limiter, case-specific
refresh schedules, memory layout and combination of solver options describe
this implementation. We make no priority claim for the underlying methods.

## Problem and scaling

All calculations are two-dimensional, per metre of span, without body forces
or chemical reactions. The gas is calorically perfect air with
$\gamma=1.4$ and $R=287.058$ J/(kg K). Input coordinates are in metres,
temperatures in K, pressures in Pa and velocities in m/s. Internally divide
length by 1 m, density by $\rho_\infty$, velocity by $a_0=\sqrt{RT_\infty}$,
temperature by $T_\infty$, pressure by $p_\infty=\rho_\infty a_0^2$, and
dynamic viscosity by $\rho_\infty a_0(1\,\mathrm m)$. In these variables

$$
w=(\rho,u,v,p),\quad \mathbf u=(u,v),\quad T=p/\rho,\quad
a=\sqrt{\gamma T},\quad c_p=3.5,\quad
E=\frac{T}{\gamma-1}+\frac{|\mathbf u|^2}{2},\quad H=E+T.
$$

The velocity scale is smaller than the freestream sound speed by $\sqrt{\gamma}$.
At **every** node, including boundaries, start from
$w=(1,V\cos\alpha,V\sin\alpha,1)$, $V=M_\infty\sqrt{\gamma}$.
Only RAE 2822 has a turbulence variable. It starts at three freestream
kinematic viscosities everywhere. The first implicit update enforces the
strong wall constraints. No mesh motion, coarsening, restart, potential-flow
initialization or lower-Mach startup is used.

| Case | Equations | Mach | Incidence | Freestream temperature | Pressure or Reynolds input | Reference area |
|---|---|---:|---:|---:|---|---:|
| Wedge | Euler | 2 | 0° | 300 | 100000 Pa | 1 |
| NACA 0012 | Euler | 0.8 | 1.25° | 288.15 | 101325 Pa | 1 |
| Flat plate | Laminar Navier–Stokes | 0.2 | 0° | 297.62 | 1301233.166 over 0.3048 m | 0.3048 |
| RAE 2822 | Favre-averaged Navier–Stokes, SA-noft2 | 0.729 | 2.31° | 288.15 | 6500000 over 1 m | 1 |

For a Reynolds input use nondimensional $\mu_0=V L_{Re}/Re$ and
$p_{\infty,\mathrm{SI}}=\mu_{\infty,\mathrm{SI}}a_0/\mu_0$, with lengths
numerically in metres. For both viscous cases Sutherland's law [1] gives

$$
\mu_{\mathrm{SI}}(T_d)=1.716\,10^{-5}
(T_d/273.15)^{3/2}\frac{273.15+110.4}{T_d+110.4}.
$$

Here $T_d$ is dimensional. The solver uses the equivalent ratio
$\mu=\mu_0 T^{3/2}(1+C)/(T+C)$ with $C=110.4/T_\infty$.

## Control volumes and discrete balance

[mesh.py](mesh.py) reads the geometry and a limited subset of physical
settings. It checks the model, marker sets, vertex coverage, element
orientation, incidence of boundary and interior edges, dual closure and positive
dual volumes. The mesh remains the original SU2 triangles and quadrilaterals.
The median dual construction follows the edge-based approach used in SU2 [2].

For each directed CCW cell edge from node $i$ to $j$ let $m$ be its midpoint
and $c$ the mean of the cell vertices. Rotate $c-m$ clockwise 90° to obtain
an area vector directed from $i$ to $j$. Add one quarter of its dot product
with $d=x_j-x_i$ to **each** endpoint volume. Combine the two contributions
on shared edges in a common orientation. Denote the resulting vector by
$Ln$, where $n$ is a unit normal. Each exterior segment contributes half
its outward area vector to each endpoint. At a node these vectors are summed
separately per marker. Thus a kink has a lumped normal and a junction can
have two different boundary conditions. The largest relative dual closure
error on these four inputs is below $4\,10^{-14}$.

The conservative variables, inviscid flux and viscous flux are

$$
Q=(\rho,\rho\mathbf u,\rho E),\qquad
F(w,n)=(m,m\mathbf u+pn,mH),\qquad m=\rho\mathbf u\cdot n,
$$

$$
F_v=(0,\tau n,\mathbf u\cdot\tau n+k\nabla T\cdot n),\qquad
\tau=(\mu+\mu_t)\left[\nabla\mathbf u+(\nabla\mathbf u)^T
-\tfrac23(\nabla\cdot\mathbf u)I\right],\qquad
k=c_p(\mu/0.72+\mu_t/0.9).
$$

The governing equation is $\partial_t Q+\nabla\cdot(F-F_v)=0$
with the displayed fluxes interpreted as normal projections. Euler sets
$F_v=0$. The plate sets $\mu_t=0$. The RANS stress uses the Boussinesq
approximation with no explicit turbulent kinetic energy contribution.

Seek zero integrated residual $R_i$. For each edge add
$L(\widehat F-F_v)$ to $R_i$ and its exact negative to $R_j$, then add
the boundary fluxes. The array `dw` initially holds $-R$.
Local pseudo-time relaxation need not conserve the global transient state.
The shared flux is conservative and the final balances are measured explicitly.

## Reconstruction and convective flux

For a scalar $\phi$, solve the weighted least-squares problem [3]

$$
G_i=\sum_j dd^T/|d|^2,\qquad
g_i=G_i^{-1}\sum_j d(\phi_j-\phi_i)/|d|^2 .
$$

The code caches the geometric coefficients. For the two upwind cases,
use MUSCL-type [4] states $w_L=w_i+\ell D_i/2$ and
$w_R=w_j-\ell D_j/2$ with $D_k=\nabla w_k\cdot d$.
Revert both endpoints to first order if either reconstructed density
or pressure is nonpositive. Count such fallbacks in the history.

**Wedge.** Set
$\ell=[1+((D_{i,p}-D_{j,p})/(0.08(p_i+p_j)))^2+
((p_j-p_i)/(0.20(p_i+p_j)))^2]^{-1}$.
This attenuates all slopes using pressure curvature and jump.
Use HLLC [5] with Davis speed estimates [6]. Write $q_k=\mathbf u_k\cdot n$,
$S_L=\min(q_L-a_L,q_R-a_R)$, $S_R=\max(q_L+a_L,q_R+a_R)$,
$f_k=\rho_k(S_k-q_k)$, and

$$
S_*=\frac{p_R-p_L+f_L q_L-f_R q_R}{f_L-f_R}.
$$

Use $F_L$ if $S_L\ge0$, $F_R$ if $S_R\le0$. Otherwise select
$k=L$ if $S_*>0$ and $k=R$ elsewhere. With $\delta=S_*-q_k$, use

$$
Q_*=\frac{f_k}{S_k-S_*}
(1,\mathbf u_k+\delta n,E_k+\delta(S_*+p_k/f_k)),\qquad
\widehat F=F_k+S_k(Q_*-Q_k).
$$

**Flat plate.** Use $\ell=1$ and Roe's flux [7].
A tilde denotes the square-root-density-weighted mean of velocity or $H$,
$\tilde\rho=\sqrt{\rho_L\rho_R}$ and
$\tilde a^2=(\gamma-1)(\tilde H-|\tilde{\mathbf u}|^2/2)$.
Set $z=|\tilde q|$. For the two acoustic eigenvalues use the Harten-type
regularization [8] $h(x)=|x|$ for $|x|\ge t$, otherwise
$h(x)=(x^2/t+t)/2$, $t=0.05\tilde a$. With
$h_\pm=h(\tilde q\pm\tilde a)$, $b=(h_++h_-)/2-z$,
$c=(h_+-h_-)/2$ and right-minus-left jumps,

$$
d_r=b\Delta p/\tilde a^2+c\tilde\rho\Delta q/\tilde a,\quad
d_m=b\tilde\rho\Delta q+c\Delta p/\tilde a,
$$

$$
\widehat F=\tfrac12[F_L+F_R-z\Delta Q
-d_r(1,\tilde{\mathbf u},\tilde H)-d_m(0,n,\tilde q)].
$$

**Both airfoils.** Use a centered JST variant [9,10] on nodal states.
Take $F((w_i+w_j)/2,n)$ and replace its energy flux by its mass flux
times $(H_i+H_j)/2$. Define $Y=(\rho,\rho\mathbf u,\rho H)$ and the
undivided graph Laplacian $D_i Y=\sum_j(Y_j-Y_i)$. In $D$ omit interior
neighbors of a boundary node. Retain the full vertex degree $N_i$.
The switch, stretch and dissipation are

$$
s_i=\frac{|D_i p|}{2N_i p_i+D_i p},\quad
b=3(1/N_i+1/N_j),\quad
\epsilon_2=b(s_i+s_j)/4,\qquad
\epsilon_4=b^2\max(0,0.02-\epsilon_2)/4,
$$

$$
\lambda=|(q_i+q_j)/2|+(a_i+a_j)/2,\qquad
A=\frac{4(4L)^{-0.3}\lambda^{0.7}}{\Lambda_i^{-0.3}+\Lambda_j^{-0.3}}.
$$

Here $\Lambda_i=\sum_j L\lambda$ includes $L(|q_i|+a_i)$
on exterior faces. Add
$A[\epsilon_2(Y_i-Y_j)-\epsilon_4(D_iY-D_jY)]$ to the centered flux.
This uses the pressure switch in place of a slope limiter.

## Transport and SA closure

Average nodal viscosities and velocities at a face. For each velocity
component, $T$ and the SA scalar, take $\bar g=(g_i+g_j)/2$ and use
$g_f=\bar g+d(\phi_j-\phi_i-\bar g\cdot d)/|d|^2$.
This keeps the mean transverse gradient and enforces the edge secant
in the viscous flux [2,11].

For RAE 2822 use fully turbulent Spalart–Allmaras without the trip or
$f_{t2}$ terms [12,13]. The stored scalar is $s=\tilde\nu/\mu_0$
in the nondimensional system where $\rho_\infty=1$. Let
$\nu=\mu/\rho$, $\chi=\tilde\nu/\nu$ and

$$
f_{v1}=\chi^3/(\chi^3+7.1^3),\quad
f_{v2}=1-\chi/(1+\chi f_{v1}),\quad
\mu_t=\rho\tilde\nu f_{v1}.
$$

With $d_w$ the shortest distance to a wall segment,
$\Omega=|\partial_x v-\partial_y u|$ and $\kappa=0.41$,

$$
\tilde S=\max(0.3\Omega,\Omega+\tilde\nu f_{v2}/(\kappa d_w)^2),\quad
r=\min(10,\tilde\nu/[(\kappa d_w)^2\max(\tilde S,10^{-20})]),
$$

$$
g=r+0.3(r^6-r),\quad f_w=g[65/(g^6+64)]^{1/6},\quad
\sigma=2/3,\quad c_{b1}=0.1355,\quad c_{b2}=0.622,\quad
c_{w1}=c_{b1}/\kappa^2+(1+c_{b2})/\sigma .
$$

The transport equation solved is

$$
\partial_t s+\mathbf u\cdot\nabla s=
\frac1\sigma\nabla\cdot[(\nu+\tilde\nu)\nabla s]
+\frac{c_{b2}\mu_0}{\sigma}|\nabla s|^2
+(c_{b1}\tilde S-c_{w1}f_w\tilde\nu/d_w^2)s .
$$

Evaluate the last two terms at nodes times dual volume. Use the corrected
face gradient and mean diffusivity for the divergence. For mass flux
$M_{ij}=L\widehat F_\rho$, the advective residual at $i$ is
$M_{ij}(s_{\rm up}-s_i)/\rho_i$ with first-order upwind $s_{\rm up}$.
Use the opposite mass flux and local density at $j$. This is the
nonconservative material derivative formed with a mass-balance correction.
It vanishes for a constant scalar even before continuity converges.

## Boundary fluxes and forces

Exterior faces use nodal states. No exterior diffusive flux is added on
the open boundaries or symmetry plane. At impermeable walls both mass and
energy flux are exactly zero. All normals point out of the fluid.

* For the wedge both walls use the HLLC flux against a reflected state.
  Reversing normal velocity makes $S_*=0$ and
  $p_w=p+\rho q[a+2\max(q,0)]$ with $q=\mathbf u\cdot n$.
  The momentum flux is $p_w n$. The inlet takes the specified static
  temperature 300 K, pressure 100000 Pa and velocity (695.4290761824674, 0) m/s.
  The initial and reference Mach number remains 2. The pressure outlet
  uses 10000 Pa only if locally subsonic.
* NACA 0012 has a weak slip wall with momentum flux $pn$. The plate's
  upstream symmetry marker uses the same flux. RAE 2822 and the plate have
  stationary no-slip, adiabatic walls. Constrain both velocities at those
  nodes and set $s=0$ there for RANS. The momentum equations on the wall
  are replaced by those constraints. Heat and viscous work through the wall
  vanish. At shared nodes the strong constraints take precedence.
* Open boundaries use one-dimensional normal characteristic relations [14].
  For $q\ge a$ extrapolate the complete interior Euler flux. Otherwise let
  $J_+=q+2a/(\gamma-1)$. For a pressure outlet take
  $\rho_b=\rho(p_b/p)^{1/\gamma}$, $q_b=J_+-2a_b/(\gamma-1)$, with
  unchanged tangential velocity. The plate has **two** such boundaries at
  97250 Pa, named `farfield` and `outlet`.
* At the plate's left inlet take the prescribed total conditions 300 K and
  100000 Pa, scaled like static values. For positive-x velocity $U_b$ solve
  $n_x U_b+2\sqrt{\gamma(T_t-U_b^2/(2c_p))}/(\gamma-1)=J_+$.
  Use the larger root of the squared quadratic, clipping negative
  discriminant or speed to zero. Then $T_b=T_t-U_b^2/(2c_p)$,
  $p_b=p_t(T_b/T_t)^{3.5}$.
* Airfoil farfields take the full freestream for supersonic inflow. Otherwise,
  for subsonic normal flow take $J_-=q_\infty-2a_\infty/(\gamma-1)$,
  $q_b=(J_++J_-)/2$, $a_b=(\gamma-1)(J_+-J_-)/4$.
  Carry entropy $p/\rho^\gamma$ and tangential velocity from the interior
  for $q_b>0$, from freestream otherwise. Use the resulting Euler flux.
  For incoming SA mass flux the upwind value is 3.

Use $q_\infty^{dyn}=V^2/2$ in the following force definitions.
The output `Cp` uses nodal pressure, `CpFlux` uses the pressure from
the boundary flux. For viscous faces use the tangential projection of
$-\tau n/q_\infty^{dyn}$ at the wall, using the nodal least-squares gradient
and molecular viscosity. The force coefficient vector is

$$
(C_x,C_y)=\frac1{A_{ref}}\sum_{\rm monitored} L
\left[\frac{p_w-1}{q_\infty^{dyn}} n+\mathbf C_f\right].
$$

Set $p_w=p$ except at wedge walls. Sum both wedge walls, the airfoil
surface or the plate wall only. Rotate into drag
$C_D=C_x\cos\alpha+C_y\sin\alpha$ and lift
$C_L=-C_x\sin\alpha+C_y\cos\alpha$. Plate comparisons use drag only.

## Implicit steady iteration and acceleration

At state $x^k=(w^k,s^k)$ always evaluate the full nonlinear residual.
For each block, approximate one backward-Euler pseudo-time step with **one**
incomplete-LU forward/back substitution [15]. No inner Krylov iteration
is hidden in the step count. This is an inexact, preconditioned steady
iteration. The approximate Jacobian and triangular factors are reused
between refreshes. No flux or residual is reused.

At a refresh form $B_i=\partial Q_i/\partial w_i$ and add
$(\lambda_i^{dt}/\mathrm{CFL})B_i$ to the diagonal, equivalent to
$\Delta t_i=\mathrm{CFL}\,\mathcal V_i/\lambda_i^{dt}$.
Here $\mathcal V_i$ is dual volume and

$$
\lambda_i^{dt}=\Lambda_i+
\sum_j\frac{L[(\mu+\mu_t)_i+(\mu+\mu_t)_j]}{\rho_i|d|}.
$$

The second term is zero for Euler. Add the following sparse derivative
of $R$ to the time diagonal.

1. For an interior edge start from $F'_i/2+D$ and $F'_j/2-D$ with
   primitive-variable derivatives of the nodal Euler flux. Use the same
   signed scatter and lengths as for the residual. For the two upwind cases
   $D$ is half the Roe dissipation matrix at **unreconstructed** states.
   In the Roe formula above freeze the averages and replace jumps by
   increments, using $\delta Q=B(\tilde w)\delta w$ in the $z$ term.
2. For JST use
   $D=\xi A[\epsilon_2+\epsilon_4((N_i+N_j)/2+1)]Y'(\bar w)$,
   $\bar w=(w_i+w_j)/2$, with $\xi=1.25$ on NACA 0012 and 1.5 on RAE 2822.
   Ignore switch, reconstruction, and further-neighbor derivatives.
3. For viscosity differentiate only the edge secant part of each corrected
   gradient, with derivative $\pm d/|d|^2$. Freeze averaged transport
   properties, averaged work velocity and nodal gradients. Use
   $\delta T=(\delta p-T\,\delta\rho)/\rho$. Differentiate exterior
   pressure-only fluxes analytically, use zero derivative for the fixed
   supersonic inlet and forward differences of size $10^{-7}$ for the
   other exterior fluxes.
4. Solve SA separately at the same old state, freezing all flow coefficients.
   Add $\lambda_i^{dt}/\mathrm{CFL}$ to its diagonal. For each neighbor use
   $\max(-M_{ij},0)/\rho_i+\overline{(\nu+\tilde\nu)} L(n\cdot d)/(\sigma|d|^2)$
   on the diagonal and its negative off diagonal. Include the inflow
   coefficient on the boundary diagonal. For the volume-integrated source
   $S_i$ add $\max(0,(S_i(s)-S_i(s+h))/h)$ with $h=10^{-6}(1+s)$,
   holding gradients fixed.
5. Replace each constrained equation by a unit row with the prescribed
   increment. For ILU($k$), original entries have level 0. For elimination
   through row $j$, assign a fill entry $i,l$ the minimum of its current
   level and $1+\mathrm{level}(i,j)+\mathrm{level}(j,l)$. Retain levels up
   to $k$. Invert each flow diagonal by pivoted 4×4 Gauss–Jordan elimination.
   The SA blocks have size 1. The negative residual is the right hand side.

### Cost reduction

* The equation permutation is internal to the preconditioner. NACA 0012
  uses reverse Cuthill–McKee [16] on the symmetric adjacency. RAE 2822 uses
  increasing unweighted graph distance from the wall, breaking ties by
  polar angle around midchord. Both structured cases retain file order.
  On the airfoils cache locality also benefits from visiting edges in
  stable order by the two sorted original node IDs divided by 64 with
  integer truncation. This has no effect on mesh coordinates, connectivity
  or initial conditions.
* [linear.hpp](linear.hpp) computes the sparse row-intersection schedule
  once. Factorization uses double precision. For the paired triangular
  solves only, cast the factors to float, transpose the small dense blocks,
  and pack lower blocks in forward row order followed by upper blocks in
  reverse row order with the inverse diagonal last for each row. Both
  sweeps then stream forward in memory. Products accumulate in double,
  as do residuals, gradients, states, mixing and convergence tests.
  This use of a lower-precision correction operator follows the mixed
  precision principle of [17].
* The compiler specializes the assembly loop by equation set and whether
  the preconditioner needs a refresh. The `--rebuild` control varies
  only numerical factor reuse. It reassembles and refactors at every step
  with the same scheduled CFL as the default.
* The following fixed settings were chosen empirically on these exact
  four inputs. They are solver tuning parameters, with no target force or
  experimental measurement entering the algorithm.

| Case | ILU level | Relaxation $\omega$ | Anderson depth | Initial CFL | Growth | Maximum CFL | Refresh indices in addition to 0, 1, 3 and multiples of the period | Period |
|---|---:|---:|---:|---:|---:|---:|---|---:|
| Wedge | 2 | 1.05 | 3 | 25 | 2 | 500 | 6, 9 | 100 |
| Flat plate | 3 | 1.05 | 5 | 10000 | 2 | 50000 | none | 100 |
| NACA 0012 | 3 | 1.05 | 0 | 8 | 2 | 1000 | 4, 6, 8, 9, 13, 17, 21, 25, 40 | 100 |
| RAE 2822 | 2 | 0.85 | 4 | 8 | 1.7 | 1500 | 4, 6, 8, 9, 10, then 12 through 56 by 4 | 80 |

At scheduled refresh $k$, use
$\min(\mathrm{CFL}_{max},\mathrm{CFL}_0\,g^{\min(k,25)})$
where $g$ is the growth factor. Hold this value until the next scheduled
refresh. In particular the large plate CFL does not change the inlet Mach
number or initial field.

### Mixing and safeguards

Let $z=\omega M^{-1}(-R)$ be the relaxed ILU correction.
[mix.hpp](mix.hpp) implements difference-form Anderson mixing [18,19].
Start collecting history at step 10. With positive depth and at least
one difference, stack consecutive differences into columns $D=\Delta z$
and $G=\Delta(x+z)$, dropping the oldest once the depth is full. Scale
both $s$ and its increment by $10^{-4}$ for this calculation. With
$A=D^TD$, solve

$$
(A+\mathrm{diag}(10^{-8}A_{jj}+10^{-40}))c=D^Tz,\qquad
\delta x=z-Gc.
$$

Maintain the Gram matrix incrementally and solve the small dense system
by elimination. If any $|c_j|\ge50$ or is nonfinite use $z$ alone.
Undo SA scaling. At each node scale the entire **flow** increment down
if needed so that neither density nor pressure changes by more than 25%
of its old value. Project negative updated $s$ to zero, count projections,
and enforce no slip and zero SA on the viscous wall. Reject invalid
thermodynamic states, nonpositive wall flux pressure or divergent residuals.
The safeguards are empirical. They do not prove positivity of the scheme.

## Stopping rule

Let $\tau=10^{r}/S$ with $r$ equal to the deck's `CONV_RESIDUAL_MINVAL`,
$S=\rho_{\infty,\mathrm{SI}}a_0$ for dimensional SU2 decks and $S=1$
for the NACA pressure-one deck. Residual RMS means the square root of
the sum of squares divided by the number of vertices, with no volume
division. For the combined RMS sum over all four equations first.
Exclude constrained momentum and SA rows from the PDE residuals.
A state is accepted only after at least 10 updates with all of the following.

* Density RMS below $\tau$, combined flow RMS below $10\tau$ and scaled
  scalar equation RMS (variable $s$) below $1000\tau$ where applicable.
* For both mass and total energy, absolute value of
  $2\sum_b F_b/\sum_b |F_b|$ below $10^{-8}$ using integrated exterior fluxes.
* Absolute change in **each** of lift and drag relative to **each** of the
  preceding ten states below $10^{-6}$.

The initial state is index zero. The solver exits with code 2 upon
exhausting its update limit without satisfying the requested stop and
extension, and code 1 on an input or numerical error. The `--extra 30` check
continues from the first qualifying state for 30 further updates and
requires the final state to qualify again.

## Sources and attribution

1. W. Sutherland (1893), “The viscosity of gases and molecular force,” *Philosophical Magazine*, series 5, 36, 507–531. [DOI](https://doi.org/10.1080/14786449308620508).
2. T. D. Economon, F. Palacios, S. R. Copeland, T. W. Lukaczyk and J. J. Alonso (2016), “SU2: An Open-Source Suite for Multiphysics Simulation and Design,” *AIAA Journal* 54, 828–846. [DOI](https://doi.org/10.2514/1.J053813). See also the [case provenance](../cases/README.md).
3. D. J. Mavriplis (2003), “Revisiting the Least-Squares Procedure for Gradient Reconstruction on Unstructured Meshes,” AIAA 2003-3986. [DOI](https://doi.org/10.2514/6.2003-3986).
4. B. van Leer (1979), “Towards the ultimate conservative difference scheme. V. A second-order sequel to Godunov’s method,” *J. Comput. Phys.* 32, 101–136. [DOI](https://doi.org/10.1016/0021-9991%2879%2990145-1).
5. E. F. Toro, M. Spruce and W. Speares (1994), “Restoration of the contact surface in the HLL-Riemann solver,” *Shock Waves* 4, 25–34. [DOI](https://doi.org/10.1007/BF01414629).
6. S. F. Davis (1988), “Simplified Second-Order Godunov-Type Methods,” *SIAM J. Sci. Stat. Comput.* 9, 445–473. [DOI](https://doi.org/10.1137/0909030).
7. P. L. Roe (1981), “Approximate Riemann solvers, parameter vectors, and difference schemes,” *J. Comput. Phys.* 43, 357–372. [DOI](https://doi.org/10.1016/0021-9991%2881%2990128-5).
8. A. Harten (1983), “High resolution schemes for hyperbolic conservation laws,” *J. Comput. Phys.* 49, 357–393. [DOI](https://doi.org/10.1016/0021-9991%2883%2990136-5).
9. A. Jameson, W. Schmidt and E. Turkel (1981), “Numerical solutions of the Euler equations by finite volume methods using Runge Kutta time stepping schemes,” AIAA 81-1259. [DOI](https://doi.org/10.2514/6.1981-1259). This work uses the spatial dissipation idea with an implicit update.
10. R. C. Swanson and E. Turkel (1992), “On central-difference and upwind schemes,” *J. Comput. Phys.* 101, 292–306. [DOI](https://doi.org/10.1016/0021-9991%2892%2990010-L).
11. F. Moukalled, L. Mangani and M. Darwish (2016), *The Finite Volume Method in Computational Fluid Dynamics*, Springer, chapters on gradients and diffusion. [DOI](https://doi.org/10.1007/978-3-319-16874-6).
12. P. R. Spalart and S. R. Allmaras (1992), “A One-Equation Turbulence Model for Aerodynamic Flows,” AIAA 92-0439. [DOI](https://doi.org/10.2514/6.1992-439).
13. S. R. Allmaras, F. T. Johnson and P. R. Spalart (2012), “Modifications and Clarifications for the Implementation of the Spalart-Allmaras Turbulence Model,” ICCFD7-1902. See also the [NASA model definitions](https://turbmodels.larc.nasa.gov/spalart.html) for the noft2 variant.
14. K. W. Thompson (1987), “Time dependent boundary conditions for hyperbolic systems,” *J. Comput. Phys.* 68, 1–24. [DOI](https://doi.org/10.1016/0021-9991%2887%2990041-6). The formulas above use a local one-dimensional invariant approximation.
15. Y. Saad (2003), *Iterative Methods for Sparse Linear Systems*, 2nd ed., SIAM, chapter 10, incomplete factorizations. [DOI](https://doi.org/10.1137/1.9780898718003).
16. E. Cuthill and J. McKee (1969), “Reducing the bandwidth of sparse symmetric matrices,” *Proceedings of the 24th National Conference of the ACM*, 157–172. [DOI](https://doi.org/10.1145/800195.805928). For reversal see A. George (1971), *Computer Implementation of the Finite Element Method*, Stanford report STAN-CS-71-208.
17. E. Carson and N. J. Higham (2018), “Accelerating the Solution of Linear Systems by Iterative Refinement in Three Precisions,” *SIAM J. Sci. Comput.* 40, A817–A847. [DOI](https://doi.org/10.1137/17M1140819). Here the outer residual is nonlinear and only storage of preconditioner blocks uses lower precision.
18. D. G. Anderson (1965), “Iterative Procedures for Nonlinear Integral Equations,” *J. ACM* 12, 547–560. [DOI](https://doi.org/10.1145/321296.321305).
19. H. F. Walker and P. Ni (2011), “Anderson Acceleration for Fixed-Point Iterations,” *SIAM J. Numer. Anal.* 49, 1715–1735. [DOI](https://doi.org/10.1137/10078356X).

The independent checks use the oblique shock relations in Ames Research
Staff (1953), *Equations, Tables, and Charts for Compressible Flow*, NACA
Report 1135, H. Blasius (1908), “Grenzschichten in Flüssigkeiten mit kleiner
Reibung,” *Zeitschrift für Mathematik und Physik* 56, 1–37, and the
[Cook, McDonald and Firmin pressure measurements](data/README.md).
