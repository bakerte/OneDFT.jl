# OneDFT.jl
Density functional theory calculations in one dimension. This library accompanies the results of [arxiv:2610.26012](https://arxiv.org/abs/2610.26012).

This library is a collection of methods to compute exact quantities from density functional theory in one dimension. We use the density matrix renormalization group (DMRG) to provide nearly machine-precision densities and then have a host of functions to approximate or solve for the exact Kohn-Sham potential.

For example, to find the Kohn-Sham potential from a known density would be:
```julia
vKS,nKS = findvKS(ndmrg, #exact density
          Delta, #grid spacing
          Ne_up, #number of up fermions
          Ne_dn, #number of down fermions
          vKS=copy(vext)) #assumes you have an external potential to use for a starting guess
```

The map between the external potential and the density holds for a given interaction. The basic interaction in the library is an exponential interaction, but any can be added.

## Installation

`OneDFT.jl` is not registered in the General registry, so install it from GitHub. It requires Julia 1.12 or later (`Project.toml` declares `julia = "1.12.0"`).

```julia
using Pkg
Pkg.add(url="https://github.com/bakerte/OneDFT.jl")
```

or, to work from a local clone:

```bash
git clone https://github.com/bakerte/OneDFT.jl
cd OneDFT.jl
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

All dependencies, including [`DMRJtensor.jl`](https://github.com/bakerte/DMRJtensor.jl), [`TensorPACK.jl`](https://github.com/bakerte/TensorPACK.jl) and [`StrassOPen.jl`](https://github.com/bakerte/StrassOPen.jl), are in the General registry, so no extra steps are needed. `Pkg.instantiate()` writes a `Manifest.toml`, which is ignored by git.

The package exports `findvKS`, `solveKS`, `convolve` and `vexp`. Other functions used below, such as the external potential `v` and `calculate_density`, are available as `OneDFT.v` and `OneDFT.calculate_density`.

## Minimal runnable example

This example runs a self-consistent LDA calculation with `solveKS`, using the same physical setup as `examples/explda.jl` (one atom with `Z = 4` and `Ne = 4` electrons in an exponential interaction). Save it as `lda_example.jl` in the cloned repository and run `julia --project=. lda_example.jl`:

```julia
using OneDFT

# Parameters (same physical setup as examples/explda.jl)
const Z = 4            # atomic number
const Na = 1           # number of atoms
const Ne = 4           # number of electrons
const R = 0.0          # interatomic distance
const edgedist = 20.0  # distance from the outermost atom to the box edge
const Delta = 1.0 * 0.5^5   # grid spacing
Nup = div(Ne + 1, 2)
Ndn = Ne - Nup

L = 2 * edgedist + Delta + (Na - 1) * R
ndim = round(Int, L / Delta)

# Trial density, normalized to Ne electrons
dens = Float64[exp(-(Delta * i - L / 2)^2 / (2 * 0.5)) for i = 1:ndim]
dens ./= sum(dens) * Delta / Ne

# External potential (OneDFT.v is not exported, so qualify it)
vext = [OneDFT.v(i * Delta, Z, Na, Delta, edgedist, R) for i = 1:ndim]

En, vKS, newdens, orbup, orbdn = solveKS(vext, dens, Delta, Nup, Ndn; maxiter=100, mix=0.4)

println("returned energy: ", En)
println("grid points: ", ndim, "   integrated density: ", sum(newdens) * Delta)
```

`solveKS` prints the energy and its components at every iteration. On Julia 1.12.7 it converged after 74 iterations, ending with

```
Iteration: 74
Energy: -6.784777424588655
...
Energy difference: -7.993605777301127e-15
returned energy: -6.784777424588647
grid points: 1281   integrated density: 3.9999999999999996
```

The whole script took about 4 seconds, including loading and compiling the package.

### Inverting a density with `findvKS`

`findvKS` expects the density as an occupation per grid point, so that `sum(ndmrg)` equals the number of electrons (see the notes below). The script below builds a non-interacting density for a known potential and recovers that potential, up to the usual additive constant, from the density alone:

```julia
using OneDFT
using LinearAlgebra

# Grid and electron numbers
Delta = 0.05
Ns = 401
Ne_up = 1
Ne_dn = 1

# External potential: two exponential wells
c = cld(Ns, 2)
vext = [-exp(-Delta * abs(i - 1.05c) / 2) - exp(-Delta * abs(i - c) / 2) for i = 1:Ns]

# Non-interacting ground-state density of vext, as a stand-in for an "exact" density.
# calculate_density is not exported, so it is called as OneDFT.calculate_density.
H0 = SymTridiagonal(fill(1 / Delta^2, Ns), fill(-1 / (2Delta^2), Ns - 1))
ndmrg = OneDFT.calculate_density(vext, H0, Delta, Ne_up, Ne_dn)

# Invert the density to recover the Kohn-Sham potential
vKS, nKS = findvKS(ndmrg, #exact density
          Delta, #grid spacing
          Ne_up, #number of up fermions
          Ne_dn, #number of down fermions
          vKS=copy(vext)) #assumes you have an external potential to use for a starting guess

println("sum of density: ", sum(ndmrg))
println("max |nKS - ndmrg|: ", maximum(abs.(nKS .- ndmrg)))
```

Output on Julia 1.12.7 (the first line is printed by `findvKS` itself):

```
1 NaN
sum of density: 1.9999999999999998
max |nKS - ndmrg|: 0.0
```

## Examples

The `examples/` directory contains three scripts. They were run from the repository root with `julia --project=. examples/<script>.jl` on Julia 1.12.7:

| Script | Result |
| --- | --- |
| `examples/explda.jl` | Stops at line 70 with `UndefVarError: oneDFT not defined`. The module is named `OneDFT`, so the call should be `OneDFT.v(...)`. With that change the LDA iterations converge, and the script then stops at `using Plots` because `Plots` is not a dependency of the package. |
| `examples/revised_juliaDFT_v3.jl` | Stops at line 100 with `SystemError: opening file ".../examples/exchangecorrelation.jl": No such file or directory`. That file was removed from `examples/`, and the exchange-correlation functions now live in `lib/lda/exchangecorrelation.jl`. |
| `examples/findvKS.jl` | Spends a long time building the interacting MPO on line 61 (`mpo = makeHubbard(...)`). It was still there after 10 minutes on a machine with 8 CPU threads and was stopped, so it did not reach the DMRG sweeps or the `findvKS` call. It also ends with `using Plots`. |

## Tests

`test/` currently contains only an empty placeholder, `test/del.jl`. `Pkg.test()` therefore fails with

```
ERROR: Package OneDFT did not provide a `test/runtests.jl` file
```

This matches the "improved unit testing" item under *Coming soon*.

## Notes and troubleshooting

- **Density normalization.** `solveKS` returns a density per unit length: `sum(newdens) * Delta` equals the number of electrons. `findvKS` and `calculate_density` use the occupation per grid point: `sum(ndmrg)` equals the number of electrons. To invert a density returned by `solveKS`, pass `newdens .* Delta`. In a test with the LDA example above, `findvKS(newdens .* Delta, Delta, Nup, Ndn; vKS=copy(vext))` reached its convergence goal after 4501 iterations (about 7 seconds), while passing `newdens` directly had not converged after 90 seconds.
- **`findvKS` has no iteration limit.** It loops until the mean absolute density difference drops below `goal` (default `1E-6`), so a density that the iteration cannot match will keep it running. Running it with a timeout, or watching the printed residual, helps catch this. The residual printed on the first line is `NaN`, because it is computed from an uninitialized array before the first density is evaluated.
- **Starting guess.** The default initial `vKS` is `-(ndmrg)/(Ne_up+Ne_dn)`. With the default guess, the inversion example above needed 21118 iterations (about 9 seconds) and stopped with a density error of about `2e-5`, while `vKS=copy(vext)` finished in one iteration. A starting guess close to the expected potential helps.
- **Loading time.** The first `using OneDFT` in a fresh Julia installation also precompiles the dependencies (about 30 seconds here). Later loads took about 2 to 4 seconds.

## Documentation

A `Documenter.jl` skeleton is in `docs/`. To build it locally:

```bash
julia --project=docs -e 'using Pkg; Pkg.instantiate()'
julia --project=docs docs/make.jl
```

The HTML output is written to `docs/build/`, which is ignored by git.

## Coming soon
 + improved unit testing
 + Documentation from Documenter.jl
 + expanded functionality and integration with [DMRJtensor.jl](https://github.com/bakerte/DMRJtensor.jl)
