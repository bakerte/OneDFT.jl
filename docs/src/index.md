```@meta
CurrentModule = OneDFT
```

# OneDFT.jl

Density functional theory calculations in one dimension. This library accompanies the results of [arxiv:2610.26012](https://arxiv.org/abs/2610.26012).

This library is a collection of methods to compute exact quantities from density functional theory in one dimension. We use the density matrix renormalization group (DMRG) to provide nearly machine-precision densities and then have a host of functions to approximate or solve for the exact Kohn-Sham potential.

The map between the external potential and the density holds for a given interaction. The basic interaction in the library is an exponential interaction, but any can be added.

## Installation

`OneDFT.jl` is not registered in the General registry, so install it from GitHub. It requires Julia 1.12 or later.

```julia
using Pkg
Pkg.add(url="https://github.com/bakerte/OneDFT.jl")
```

## Example

```julia
vKS,nKS = findvKS(ndmrg, #exact density
          Delta, #grid spacing
          Ne_up, #number of up fermions
          Ne_dn, #number of down fermions
          vKS=copy(vext)) #assumes you have an external potential to use for a starting guess
```

See the [README](https://github.com/bakerte/OneDFT.jl#readme) for a minimal runnable example and notes on the example scripts.
