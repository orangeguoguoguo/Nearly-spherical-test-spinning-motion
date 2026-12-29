# Nearly Spherical Orbits in Kerr Spacetime

This repository accompanies the manuscript *Analytical Solutions for Nearly Spherical Orbits of Aligned Spinning Particle in Kerr
Spacetime* by Guo, Jiayu and Zhang, Jiandong (in preparation). This Mathematica package computes analytic corrections to spherical Kerr geodesics to linear order in the secondary's parallel spin. It provides trajectories in Mino time, frequency shifts, and two choices of reference geodesic at the innermost stable spherical orbit (ISSO).

## Package

- [SphericalOrbits.wl](Package/SphericalOrbits.wl) computes stable orbits in the Drummond–Hughes (DH) gauge and ISSO solutions in the DH and ISSO-aligned gauges.
- [Examples.nb](Package/Examples.nb) demonstrates how to initialize orbits and evaluate their trajectories and spin corrections.
- [testspherical.nb](Package/testspherical.nb) contains the symbolic derivations of the radial and polar motion and the frequency corrections.

Install [KerrGeodesics](https://bhptoolkit.org/modules/KerrGeodesics/) from the [Black Hole Perturbation Toolkit](https://bhptoolkit.org/) and open [Examples.nb](Package/Examples.nb) in Mathematica. The derivation notebook loads [xAct](https://www.xact.es/) (xTensor, xPert, and xCoba).

## Validation

- [CheckDHRegression.wl](Validation/CheckDHRegression.wl) checks the DH solution against [reference values](Validation/Data/PriorValidation/DHRegressionFixture.wl).
- [CheckISSOAligned.wl](Validation/CheckISSOAligned.wl) compares the DH and ISSO-aligned descriptions of the same spinning orbit.
- [ValidateDHSpherical.wl](Validation/DHFrequencyDomainValidation/ValidateDHSpherical.wl) checks the orbital and frequency corrections against an independent frequency-domain solver. The [convergence table](Validation/DHFrequencyDomainValidation/Results/Convergence.csv) summarizes the comparison.
- [ComputeTrajectories.wl](Validation/ComputeTrajectories.wl) samples spinning and geodesic trajectories over a common coordinate-time interval.
- [PlotFigures.wl](Validation/PlotFigures.wl) plots the trajectories and ISSO corrections. Run `CheckISSOAligned.wl` and `ComputeTrajectories.wl` first, then load `PlotFigures.wl` with `Get` in Mathematica Desktop.
- [PriorValidation](Validation/Data/PriorValidation/) contains the DH regression fixture, a [Fourier comparison](Validation/Data/PriorValidation/ordinary_reference_case1.csv), and a [scan of the mean ISSO radius shift](Validation/Data/PriorValidation/mean_isso_shift_scan.csv).

## Software and references

- We used [KerrGeodesics](https://doi.org/10.5281/zenodo.8108265) for the reference geodesics and [xAct](https://www.xact.es/) for symbolic calculations. The numerical validation scripts were tested with KerrGeodesics 0.9.0.
- The Fourier data in Fig. 1 were computed with [SpinSphericalOrbitsHamiltonJacobi.wl](https://github.com/gabriel-andres-piovano/spherical_inspiral_spinning_particle) from [Skoupý, Piovano, and Witzany (2025)](https://arxiv.org/abs/2506.20726).
- The independent frequency-domain check uses [SpinningTrajectory.wl](Validation/DHFrequencyDomainValidation/Reference/SpinningTrajectory.wl) from [KerrSpinningFluxes](https://github.com/vskoupy/KerrSpinningFluxes) ([software](https://doi.org/10.5281/zenodo.21920899), [Skoupý 2026](https://arxiv.org/abs/2603.13482)). The bundled file retains its [MIT license](Validation/DHFrequencyDomainValidation/Reference/LICENSE).
