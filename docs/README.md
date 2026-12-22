# Documentation

The top [README](../README.md) says how to use the repository. The physics and the details are here.

| document | content |
|---|---|
| [method.md](method.md) | interaction, model space, and the steps from the NN potential to the density file |
| [fc-srg/fc-srg.pdf](fc-srg/fc-srg.pdf) | guide to the frequency-converted SRG (FC-SRG): how to use it, how to check a result, why it works, open points (LaTeX source in the same folder) |
| [results.md](results.md) | energies and comparisons with the downloaded densities for ³H, ³He, ⁴He and ⁶Li |
| [compton-6Li.md](compton-6Li.md) | ⁶Li Compton scattering against experiment |
| [timings.md](timings.md) | wall time, memory and disk space of every step |
| [by-hand.md](by-hand.md) | running the programs without `generateDens.py`; files for the three-nucleon kernels of DensityScattering |
| [settings.md](settings.md) | settings of `local.env`, output files, tests |
| [filing.md](filing.md) | filing generated densities and results; from a density file to a filed result |
| [references.md](references.md) | reference list; the numbers in brackets in method.md refer to it |
| [direct-phi/directphi.pdf](direct-phi/directphi.pdf) | note on the method: the ground state solved for the amplitude Φ₃ (LaTeX source in the same folder) |
| [figures/](figures/) | figures of these documents with their data and plot scripts |

The comparisons with the downloaded ³He and ³H densities are in [`VALIDATION.md`](../VALIDATION.md), the
conventions and file formats in [`SPEC.md`](../SPEC.md). Every code folder has its own README;
[`directphi/README.md`](../directphi/README.md) has the checks of the oscillator solver.
