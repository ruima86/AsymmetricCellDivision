# AsymmetricCellDivision

MATLAB code accompanying the paper

> **Cell size and confinement drive asymmetric cell division through a cortical instability**
> Da Gao, Guoye Guan, Chao Tang, Rui Ma

The code implements the axisymmetric active-surface model of the cell cortex described in
the paper. The cortex is treated as a closed, viscous surface with Helfrich bending
elasticity and a curvature-dependent active stress, confined inside a prolate-spheroidal
shell. The shape equations are solved as a two-point boundary-value problem in the
normalized arclength coordinate `u` in [0,1], using MATLAB's `bvp5c`. Time evolution uses a
fully implicit (backward-Euler) scheme in which **each time step is itself a boundary-value
solve**.

## Requirements

* **MATLAB** — base installation only. No add-on toolboxes are required.

  The solver is `bvp5c`, which ships with base MATLAB. Other external calls are `bvpinit`,
  `bvpset`, `deval`, `spline`, `rng` and `rand`, all of which are also base MATLAB.
  In particular, neither the Optimization Toolbox nor the Curve Fitting Toolbox is needed.

* No compilation, installation or configuration step. Clone the repository and run.

## Repository layout

```
Dynamics_Figure1c/            Time-dependent division of an unpolarized cell   -> Fig. 1C
ShapeSpaceAnalysis_Figure2c/  Steady-state solution branches vs. activity       -> Fig. 2C, 2E
Dynamics_Figure4a/            Polarity-regulated division of the P0 zygote      -> Fig. 4A
```

Each folder is self-contained and carries its own copy of the solver routines, because the
right-hand sides differ between the uniform-rigidity and polarity-regulated variants. The
folders are **not** interchangeable: run each one with MATLAB's working directory set to
that folder.

Within a folder:

| File | Role |
| --- | --- |
| `Generate_InitialState_*.m` | **Entry point, stage 1.** Computes a passive (activity-free) steady shape by numerical continuation, and saves it to `data/`. |
| `Generate_Dynamics.m` / `Generate_SolutionBranch.m` | **Entry point, stage 2.** Loads the stage-1 shape, switches on the active stress, and either marches the shape forward in time or traces a steady-state branch in activity. |
| `shapef_s.m`, `twobcf_s.m`, `guessf_s.m` | Steady-state ODE right-hand side, boundary conditions, and analytic initial guess. Used by stage 1. |
| `shapef.m`, `twobcf.m`, `jac.m` | Dynamic ODE right-hand side, boundary conditions, and analytic Jacobian. Used by stage 2. |
| `data/` | `.mat` files: stage-1 output, consumed by stage 2. |

## Quick start

**Set MATLAB's current folder to the subfolder you want to run.** All scripts address
`data/` through paths relative to the working directory (`./data/` and `[pwd,'/data/']`),
so running them from anywhere else will fail.

### Figure 1C — division of an unpolarized cell

The stage-1 shape is already included in `data/`, so stage 2 can be run directly:

```matlab
cd Dynamics_Figure1c
Generate_Dynamics
```

To regenerate the stage-1 shape from scratch instead, run `Generate_InitialState_ChangeShell`
first. This is optional and only reproduces a file that is already provided.

### Figure 2C, 2E — steady-state solution branches

The stage-1 shapes are already included in `data/`, so stage 2 can be run directly:

```matlab
cd ShapeSpaceAnalysis_Figure2c
Generate_SolutionBranch
```

As shipped, this traces the branch at dimensionless cell size `R0_tilde = 2.00`
(the red curve of Fig. 2E). `Generate_InitialState_ChangeRadius` regenerates the stage-1
continuation in cell radius and is optional.

### Figure 4A — P0 zygote division with a polarity cue

This folder ships **without** stage-1 data, so both stages must be run, in order.
Create the output directory first, since `save` will not create it:

```matlab
cd Dynamics_Figure4a
mkdir data
Generate_InitialState_ChangeShell    % stage 1 - writes data/Shape_SteadyState_...mat
Generate_Dynamics                    % stage 2 - reads it back
```

### A note on cost

The dynamics scripts use `T = 50` and `dt = 0.001`, i.e. 5x10^4 implicit time steps, each of
which is a full `bvp5c` solve on a 501-point mesh with an analytic Jacobian. A complete run
is therefore expensive and is intended to be left running rather than executed
interactively. Intermediate results are written to `data/` as the run proceeds, so a run can
be inspected before it finishes.

## Correspondence between code variables and the symbols in the paper

The code runs in its own internal units, **not** in the dimensionless units of the paper.
Reading the code's numbers as if they were the paper's dimensionless values gives the wrong
answer, so the conversion below matters.

The code fixes the bulk viscosity `etab = 1`, the tangential friction `Ga2 = 4`, and the
bending rigidity `ka = 0.2`. Together with the paper's definitions
`L_h = sqrt(eta_b/Gamma)` and `tau_eta = eta_b*L_h^2/kappa_0`, this gives

```
L_h     = sqrt(1/4) = 0.5   code length units
kappa_0 = ka        = 0.2   code energy units
tau_eta = 1*0.5^2/0.2 = 1.25 code time units
```

so that

| Code | Paper | Conversion | Example |
| --- | --- | --- | --- |
| `R0` | `R0_tilde` | `2 * R0` | `2.7` -> `5.4` (the P0 zygote) |
| `xi1` | `xi_s_tilde` | `2.5 * xi1` | `10` -> `25` |
| `xi2` | `xi_b_tilde` | `2.5 * xi2` | `-1` -> `-2.5` |
| `t` | `t / tau_eta` | `t / 1.25` | `T = 50` -> `40 tau_eta` |
| `ka`, `kappa0` | `kappa_0` | energy unit | `0.2` |
| `kappa1/kappa0` | `Delta_kappa` | ratio | `0.02/0.2` -> `0.1` |
| `1/sqrt(ksp)` | `omega` | width of the rigidity bump | `1/sqrt(300)` -> `0.0577` |
| `u0` | `u_0` | position of the polarity cue | `0.465` |
| `etab`, `etas` | `eta_b`, `eta_s` | bulk and shear viscosity | `mu`, `mub` are the combinations passed to the solver |
| `Ga1`, `Ga2` | normal and tangential friction | `Ga1 = 0` throughout | `Ga2 = Gamma = 4` |
| `a0`, `b0` | shell semi-axes | `Aspect = a0/b0 = 1.5` | |
| `Vratio` | cell volume / shell volume | confinement measure | |

Each conversion above can be checked against Supplementary Table S3 of the paper: with
`R0 = 2.7`, `xi1 = 10`, `xi2 = -1`, `kappa1 = 0.02`, `ksp = 300` and `u0 = 0.465`, the
`Dynamics_Figure4a` parameters map onto the published values
`R0_tilde = 5.4`, `xi_s_tilde = 25`, `xi_b_tilde = -2.5`, `Delta_kappa = 0.1`,
`omega = 0.0577`, `u0 = 0.465`.

### A note on the factor of two

In `shapef.m` and `jac.m`, both `xi1` and `xi2` are multiplied by the saturation factor
`sigma^m/(sigma^m + Sig0^m)`. In the production runs this factor is a constant: the driver
scripts set `m = 0` and `Sig0 = 1`, so it is exactly `1/2`. The coefficient that multiplies
the curvature terms in the solved equations is therefore `xi1/2` and `xi2/2`, while `xi1`
and `xi2` themselves are the active couplings of the constitutive law in the paper. The
conversion in the table above is stated in terms of `xi1` and `xi2` as they appear in the
driver scripts, and reproduces the values listed in Supplementary Table S3.

## Output format

Both stages save a single variable `sol_all`, a cell array with one row per saved step.

* Stage 1 (`Generate_InitialState_*`): columns are `{semi-axis a, semi-axis b, R0, bvp5c
  solution struct, volume ratio}`.
* Stage 2, dynamics (`Generate_Dynamics`): columns are `{time, bvp5c solution struct, normal
  velocity}`.
* Stage 2, branch (`Generate_SolutionBranch`): the solution struct together with the
  activity at which it was obtained.

The `bvp5c` solution struct carries the 12-component state vector on the mesh `sol.x`:

```
y1  psi     tangent angle             y7   vu     tangential velocity
y2  dpsi    its u-derivative          y8   dvu    its u-derivative
y3  r       radial coordinate         y9   sigma  motor concentration
y4  z       axial coordinate          y10  dsigma its u-derivative
y5  alpha   stress multiplier         y11  vol    enclosed volume
y6  beta    stress multiplier         y12  h      total arclength
```

The cell contour is `(r, z) = (sol.y(3,:), sol.y(4,:))`, which is what the figures plot.

## Symmetry breaking

In the dynamics scripts, the mirror-symmetric state is an exact solution of the discretized
equations, so a perturbation is applied at the first time step to probe whether it is
dynamically stable. The perturbation is a sum of cosine modes
`sum_{n=1..10} c_n cos(n*pi*u)` added to the motor concentration field `sigma` (state
components `y9` and `y10`), which modulates the active stress through the saturation factor
`sigma^m/(sigma^m + Sig0^m)`. The odd modes break the mirror symmetry about the equator.
From the second time step onward the perturbation is removed. See
`Generate_Dynamics.m`, lines 68-84. The random seed is fixed (`rng(se)` with `se = 1`) so
that a run is reproducible; varying `se` gives the independent realizations from which the
error bars in the paper are computed.

## License

Released under the GNU General Public License v3.0. See `LICENSE`.

## Citation

If you use this code, please cite the paper. (Reference to be updated on publication.)
