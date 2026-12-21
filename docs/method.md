# Method

How the ground state and the densities are calculated. The derivation is in the note
[`docs/direct-phi/directphi.pdf`](direct-phi/directphi.pdf); the frequency-converted SRG of ⁶Li is in
[fc-srg.md](fc-srg.md). Numbers in brackets refer to [references.md](references.md).

## Interaction and model space

What `generateDens.py` uses for ⁴He and ⁶Li when no option is given:

- State: the ground state, J = 0⁺, T = 0 for ⁴He and J = 1⁺, T = 0 for ⁶Li.
- NN potential: SMS N⁴LO⁺ with Λ = 450 MeV [1]. The np, pp and nn potentials are averaged with weights 1/3, and the
  Coulomb force acts in the pairs with isospin 1 with the weight 1/3. `--potential FILE` takes another potential.
- Three-nucleon force: N²LO with Λ = 450 MeV, c₁ = −1.23, c₃ = −4.65, c₄ = 3.28 GeV⁻¹, c_D = 0.8918 and
  c_E = −0.38595 [2–4]. It cannot be changed from the command line.
- SRG: λ = 1.88 fm⁻¹, also fixed. The NN force is evolved in the two-nucleon space, and the NN and three-nucleon
  forces together in the three-nucleon space. Induced three-nucleon forces are therefore kept, and induced forces
  of four and more nucleons are neglected.
- Basis: Jacobi oscillator states (`--omega`). ⁶Li: ħω = 16 MeV with the three-nucleon SRG evolved at 32 MeV and
  converted, FC-SRG 32→16. ⁴He: ħω = 24 MeV with the three-nucleon SRG evolved at 24 MeV.
- Density file: the SRG transformation is undone with clusters of up to three nucleons. The momentum mesh and the
  partial waves are those of the downloaded file of the same energy and angle.

³H and ³He are solved with the bare forces, with their charge dependence (table below).

## From Φ₃ to the densities

One method serves ³H, ³He, ⁴He and ⁶Li. Φ_n is the state of the nucleus written with n active nucleons and A − n
spectators, and ρ_n is its square summed over the spectators. We solve for Φ₃; Φ₂ and Φ₁ follow from it with one
transposed step each (Φ₂ = SᵀΦ₃, Φ₁ = SᵀΦ₂), and every ρ_n(q) from its Φ_n.

Φ₃ is the lowest eigenvector of H = C(A,3) P (h₃ ⊗ 1) P
([`docs/direct-phi/directphi.pdf`](direct-phi/directphi.pdf)). h₃ = 3/(A(A−2)) T₃ + V_NN/(A−2) + V_3N is the
Hamiltonian of the three active nucleons with the weights that make its sum over all triples the Hamiltonian of the
nucleus, and P projects onto the amplitudes of states that are antisymmetric in all nucleons. It is a polynomial in
Q = SᵀS, whose eigenvalues are known. The basis and the Hamiltonian of the A nucleons are not constructed; what is
needed are the antisymmetric states of up to four nucleons and of the spectators. For A = 3 there is no spectator:
P = 1, H = h₃ is the Hamiltonian, and Φ₃ is the wave function.

How Φ₃ is obtained, and with it whether the forces are evolved with the SRG, depends only on A. `generateDens.py`
takes both from one table of nuclei (`NUCLEI`); within the limits of `directphi/` (T = 0, A ≤ 6) a further nucleus
is a further line of it.

| | ³H, ³He | ⁴He, ⁶Li |
|---|---|---|
| Φ₃ | wave function of the Faddeev equation in momentum space, pair angular momentum j12 ≤ 5 (`faddeev/`) | lowest eigenvector of H in the Jacobi oscillator basis, Lanczos iteration (`directphi/phi3_solve`) |
| forces | bare, with their charge dependence and the point Coulomb force | evolved with the SRG to λ = 1.88 fm⁻¹, averaged over the charge states (exact for T = 0) |
| Φ₂, Φ₁, densities | at each momentum transfer (`construct/`) | once, as moments that hold all momentum transfers (`directphi/phi3_dens`) |
| density file | `construct/write_densfiles.py` | `directphi/run_rho2.sh`, with the SRG transformation undone |

The SRG is used where the basis needs it. The oscillator basis does not converge with the bare forces in the model
spaces that fit into memory, so for A ≥ 4 the NN force is evolved in the two-nucleon space and the NN and
three-nucleon forces together in the three-nucleon space. Induced three-nucleon forces are therefore kept, and
induced forces of four and more nucleons are neglected. In the density file the transformation is undone with
clusters of up to three nucleons ("SRG-and-back", Ref. [7]). For ⁶Li and heavier nuclei the three-nucleon SRG is
evolved at ħω = 32 MeV and converted to the ħω of the calculation ([FC-SRG](fc-srg.md)). In momentum space three
nucleons are solved with the bare forces and nothing has to be undone. The oscillator solver accepts 3 ≤ A ≤ 7, and
for A = 3 it diagonalises h₃ (`tests/` has this case with a force for which the result is known). ³H and ³He stay
with the Faddeev equation, which needs no SRG and keeps the charge dependence of the forces and the admixture of
isospin 3/2.

The steps, in the order in which `generateDens.py` runs them:

1. **NN potential.** `nn/` tabulates the SMS N⁴LO⁺ potential for np, pp and nn on a momentum mesh. We did not find
   a complete public implementation. The np part is the Python port that comes with the BUQEYE emulators [9]
   (unmodified copy in `nn/port/`). The pp and nn ¹S₀ contact terms are printed only to three decimals in Ref. [1],
   which is too coarse, so we refitted them. The pp and nn potentials are therefore close to the original but not
   identical. For A ≥ 4 the potential is tabulated on a fine mesh, `hobasis/vnn_avg` averages it over the charge
   states, and `srg/srg_nn` evolves it with the similarity renormalisation group [8].
2. **Three-nucleon force.** `tnf/` has the partial-wave matrix elements of the N²LO three-nucleon force, Eq. (1) of
   Ref. [2], with the low-energy constants of Refs. [3, 4]. For A ≥ 4, `directphi/run_srg_om.sh` calculates them in
   the Jacobi oscillator basis (`hobasis/a3_tnf`) and evolves the three-nucleon Hamiltonian in it (`a3_srg_t`),
   channel by channel. With FC-SRG the script is run at ħω = 32 MeV and `directphi/run_freqconv.sh` converts the
   files to the ħω of the calculation.
3. **Φ₃.** A = 3: `faddeev/` solves the Faddeev equation with the set-up of the reference calculation [2, 3, 10]:
   j12 ≤ 5, total isospin 1/2 and 3/2, point Coulomb force cut off at 20 fm. It was benchmarked against
   Malfliet–Tjon and Reid results from the literature, among them Ref. [11]. `phi/phi_io.py` writes the wave
   function as a Φ₃ file. A ≥ 4: `directphi/phi3_solve` builds the tables of antisymmetric states and finds the
   lowest eigenvector.
4. **Φ₂, Φ₁ and the densities.** A = 3: `construct/` turns Φ₃ into Φ₂ = Φ₁ and into the densities ρ₁ and ρ₂ as
   defined in Ref. [5] (routines `constructPhi` and `constructRho`). A ≥ 4: `directphi/phi3_dens` makes Φ₂, Φ₁ and
   the moments of ρ₁(q), ρ₂(q) and ρ₃(q).
5. **Density file.** A = 3: `construct/write_densfiles.py`. A ≥ 4: `directphi/run_rho2.sh` writes the two-nucleon
   density file for one energy and angle with the SRG transformation undone. It also exports the natural states of
   ρ₃ for the three-nucleon kernels.
