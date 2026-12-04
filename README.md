# kEpsilonZitaF_PANS

[![DOI](https://zenodo.org/badge/github/1481062919.svg)](https://doi.org/10.5281/zenodo.24775611)

A Partially-Averaged Navier–Stokes (PANS) k–ε–ζ–f turbulence model for **OpenFOAM v2512**. It was developed for the MSc thesis

> A. Kamaleldin, *Implementation and Validation of a PANS Turbulence Model in OpenFOAM: an application to Solar-Car Aerodynamics*, MSc thesis, University of Bologna, 2026. Supervisor: Prof. Guglielmo Minelli.

## The model

- PANS form of the four-equation k–ε–ζ–f model of Hanjalić et al. (2004), following Basara et al. (2011), for incompressible flow.
- Transport equations for the unresolved kinetic energy $k_u$, its dissipation $\varepsilon_u$, the velocity-scale ratio $\zeta_u$ and the elliptic-relaxation function $f_u$.
- A transport equation for the scale-supplying variable $k_{\mathrm{SSV}}$ (Basara et al., 2018). It models the resolved kinetic energy, so the resolution parameter is updated at every time step and in every cell without time averaging:
  $f_k = (\Delta \varepsilon / k^{3/2})^{2/3}$, with $k = k_u + k_{\mathrm{SSV}}$ and $\Delta = V^{1/3}$, limited to $0.1 \le f_k \le 1$; $f_\varepsilon = 1$.
- At $f_k = 1$ the model reduces to the RANS k–ε–ζ–f model, so the same class runs RANS, URANS and PANS.
- `fUWallFunction` is the wall boundary condition for $f_u$. When the first cell lies in the viscous sublayer it imposes $f_u = -2\nu\zeta_u/y^2$; otherwise it takes the first-cell value.

## Repository layout

```
kEpsilonZitaF_PANS/            model class (.H, .C)
derivedFvPatchFields/
  fUWallFunction/              wall boundary condition for f_u
turbulenceModels/
  myTurbulenceModel.C          registers the model in the incompressible run-time tables
  Make/files, Make/options     build files
tutorials/
  cubeMediumPANS/              surface-mounted cube, medium mesh, PANS (0/, constant/, system/, Allrun)
```

## Build

Source OpenFOAM v2512 (ESI), then:

```bash
cd turbulenceModels
wmake libso
```

This builds `$FOAM_USER_LIBBIN/libmyIncompressibleTurbulenceModels.so`. The OpenFOAM installation itself is not modified.

## Use in a case

In `system/controlDict`:

```
libs ("libmyIncompressibleTurbulenceModels.so");
```

In `constant/turbulenceProperties`, select the model with `simulationType RAS;` and `model kEpsilonZitaF_PANS;` inside the `RAS` dictionary. The fields `kU`, `epsilonU`, `zitaU`, `fU` and `kSSV` are required in `0/`, and `fU` uses the `fUWallFunction` condition on the walls. `tutorials/cubeMediumPANS` contains a complete example of the dictionaries and boundary conditions used in the thesis.

## Tutorial

`tutorials/cubeMediumPANS` is the surface-mounted cube at $Re = 4\times10^4$ (Martinuzzi and Tropea, 1993) on the medium mesh of the thesis (1,341,708 cells, generated with ANSA). The mesh is included in `constant/polyMesh`; the large files are gzip-compressed (`.gz`), which OpenFOAM reads directly. The case documents the boundary conditions, inlet profiles (`constant/profileData`), numerical schemes, solver settings and field averaging used in the thesis.

## Citation

If you use this code, please cite the thesis above and the repository:

```bibtex
@misc{kamaleldin_pans_repo,
  author       = {Kamaleldin, Abdelrahman},
  title        = {{kEpsilonZitaF\_PANS}: a {PANS} $k$--$\varepsilon$--$\zeta$--$f$ turbulence model for {OpenFOAM} v2512},
  howpublished = {GitHub repository, \url{https://github.com/akamaleldin/kEpsilonZitaF_PANS}},
  note         = {Version v1.0.1},
  doi          = {10.5281/zenodo.24775612},
  year         = {2026}
}
```

## References

- Girimaji, S. and Abdol-Hamid, K. (2005). Partially-averaged Navier–Stokes model for turbulence: implementation and validation. AIAA 2005-502.
- Hanjalić, K., Popovac, M. and Hadžiabdić, M. (2004). A robust near-wall elliptic-relaxation eddy-viscosity turbulence model for CFD. Int. J. Heat Fluid Flow 25, 1047–1051.
- Basara, B., Krajnović, S., Girimaji, S. and Pavlović, Z. (2011). Near-wall formulation of the partially averaged Navier–Stokes turbulence model. AIAA J. 49, 2627–2636.
- Basara, B., Pavlović, Z. and Girimaji, S. (2018). A new approach for the calculation of the cut-off resolution parameter in bridging methods for turbulent flow simulation. Int. J. Heat Fluid Flow 74, 76–88.
- Minelli, G. (2014). PANS turbulence model implementation. Course report, CFD with OpenSource Software (ed. H. Nilsson), Chalmers University of Technology. Implementation for OpenFOAM-2.3.x.

## License

GNU General Public License v3.0, the same license as OpenFOAM. See `LICENSE`.
