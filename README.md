# OneDFT.jl
Density functional theory calculations in one dimension. This library accompanies the results of [arxiv:2610.26012](https://arxiv.org/abs/2610.26012).

This library is a collection of methods to compute exact quantities from density functional theory in one dimension. We use the density matrix renormalization group (DMRG) to provide nearly machine-precision densities and then have a host of functions to approximate or solve for the exact Kohn-Sham potential.

For example, to find the Kohn-Sham potential from a known density would be:
```julia
vKS,nKS = findvKS(ndmrg, #exact density
          Delta, #grid spacing
          Ne_up, #number of up fermions
          Ne_dn, #number of down fermions
          vKS=copy(vext) #assumes you have an external potential to use for a starting guess)
```

The map between the external potential and the density holds for a given interaction. The basic interaction in the library is an exponential interaction, but any can be added.

Coming soon:
 + improved unit testing
 + Documentation from Documenter.jl
 + expanded functionality and integration with [DMRJtensor.jl](https://github.com/bakerte/DMRJtensor.jl)

