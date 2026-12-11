# Quantum confinement in graphene quantum dots, and how they sense iron

![Python](https://img.shields.io/badge/python-3.10%2B-blue) ![GFN2-xTB](https://img.shields.io/badge/method-GFN2--xTB-orange) ![License: MIT](https://img.shields.io/badge/license-MIT-green)

A first-principles computational study of **graphene quantum dots (GQDs)**. I build dots of increasing size, show from quantum mechanics why their band gap opens and how it scales, then dope them with nitrogen and test which sites bind **Fe³⁺**. That binding is the basis of carbon-dot fluorescent sensors for iron, for example as a corrosion indicator on steel.

Every number in this repository is computed here; no external dataset is used. All structures, results and figures can be regenerated from the notebook.

![Gap vs size](figures/02_gap_vs_size.png)

## Key results

| | Finding |
|---|---|
| **Confinement** | The HOMO–LUMO gap falls from 4.9 eV (benzene) to 0.63 eV (C₂₁₆H₃₆, 2.7 nm). |
| **Scaling law** | A free fit gives **E_g ∝ L^−1.00 ± 0.05**. The 1/L law of massless Dirac electrons fits about 7× better (RMSE 0.13 eV) than the 1/L² particle-in-a-box law of ordinary quantum dots (RMSE 0.90 eV). |
| **Independent check** | A parameter-free Hückel (tight-binding) model gives the same exponent (−1.05) and gaps within 0.5 eV of GFN2-xTB. |
| **Orbitals** | Frontier orbitals spread over more atoms as dots grow (14 → 44 atoms), but concentrate on the zigzag edges (60 % → 20 % of carbons). |
| **N doping** | Pyridinic N lowers the LUMO and adds an edge lone pair; graphitic N raises the HOMO by 1.1–2.4 eV and collapses the gap (n-type doping). |
| **Fe³⁺ binding** | Pyridinic N is the only site that **coordinates** Fe³⁺ (Fe–N ≈ 2.5 Å, −6 to −15 kcal/mol). Graphitic-N dots interact most strongly (−27 to −48 kcal/mol) through **electron transfer** without direct contact. Binding strength tracks the dot's HOMO energy (Spearman ρ = −0.94). |

## The physics in one paragraph

Graphene's electrons near the Fermi level behave like massless particles with E = ±ħv_F|k|. Confining such a particle to a region of size L quantises k ≈ π/L, so the gap scales as **1/L**. A conventional semiconductor dot has massive electrons with E = ħ²k²/2m*, so its gap scales as **1/L²**. Fitting the computed gaps distinguishes the two clearly: even 1–3 nm graphene flakes follow the Dirac law. That is why GQD emission colour is so sensitive to size.

## Method

| Step | What | Tools |
|---|---|---|
| 1 | Hexagonal flakes C₆ₙ²H₆ₙ (n = 1–6) generated on the graphene honeycomb, edge carbons capped with H, validated by RDKit bond perception | NumPy, RDKit |
| 2 | Geometry optimisation (L-BFGS, f_max = 0.03 eV/Å) and HOMO–LUMO gaps | GFN2-xTB (`tblite`), ASE |
| 3 | Power-law fits against particle-in-a-box (1/L²) and Dirac (1/L) models, plus Hückel model (t = 2.7 eV) | SciPy |
| 4 | π-orbital maps from p_z coefficients; participation number as a delocalisation measure | tblite, Matplotlib |
| 5 | Pyridinic-N and graphitic-2N doping of C₂₄ and C₅₄, with a singlet/triplet check | GFN2-xTB |
| 6 | Fe³⁺ binding as water-ligand exchange, GQD + [Fe(H₂O)₆]³⁺ → [GQD–Fe(H₂O)₅]³⁺ + H₂O, in implicit water (ALPB), high-spin Fe(III); rigid scans for every site, then full relaxation with collapse checks | GFN2-xTB, ASE (FIRE) |

<p align="center">
  <img src="figures/03_orbitals_small_vs_large.png" width="48%">
  <img src="figures/06_fe_binding_scans.png" width="48%">
</p>

## Repository layout

```
graphene-quantum-dots-quantum-confinement/
├── notebooks/
│   └── gqd_quantum_confinement.ipynb   # the full study, executed, with all outputs
├── gqd/                                # small reusable Python package
│   ├── build.py      # lattice-based GQD builder, RDKit conversion, N doping
│   ├── huckel.py     # tight-binding (Hückel) model
│   ├── xtb.py        # GFN2-xTB optimisation, gaps, orbital coefficients
│   ├── iron.py       # [Fe(H2O)6]3+ models, binding sites, rigid scans
│   └── plotting.py   # figure style and orbital drawing
├── data/
│   ├── structures/   # optimised geometries (.xyz), gas phase and water/
│   └── results/      # CSV tables of every result + Fe complex geometries
├── figures/          # all figures (PNG)
├── environment.yml
└── requirements.txt
```

## Reproduce it

**Option A: conda (recommended, works on Windows, macOS and Linux)**

```bash
git clone https://github.com/NickOmek/graphene-quantum-dots-quantum-confinement.git
cd graphene-quantum-dots-quantum-confinement
conda env create -f environment.yml
conda activate gqd
jupyter lab notebooks/gqd_quantum_confinement.ipynb
```

**Option B: pip (Linux/macOS, or Google Colab)**

```bash
pip install -r requirements.txt
```

The cached structures in `data/structures/` make a rerun take a few minutes. To recompute everything from scratch, delete that folder first (about 30 minutes on a laptop; the 252-atom C₂₁₆H₃₆ optimisation takes the longest).

## Limitations

- **GFN2-xTB is semi-empirical.** HOMO–LUMO gaps are not optical gaps, and excitons are not included. The *trend* with size is robust (Hückel agrees); absolute values for comparison with fluorescence spectra would need TD-DFT or GW/BSE.
- **Idealised dots.** Real carbon dots are larger, oxidised (–OH, –COOH, epoxide) and irregular.
- **Fe(III) energetics are approximate.** Fixed high spin, implicit solvent only, no free-energy corrections, Fe–O slightly too long (2.21 vs ≈ 2.0 Å). Semi-empirical methods tend to over-delocalise charge, so dot → Fe electron transfer is probably overestimated. Charged open-shell Fe complexes can also fall into unphysical SCF solutions during optimisation; this is why every site is first treated by a rigid scan and each relaxed structure is checked before it is reported. Binding energies are best read as a ranking of sites.
- **One dopant position per motif.** A full study would sample positions and concentrations.

## Next steps

- Add carboxyl and hydroxyl edge groups and compare them with pyridinic N as Fe³⁺ sites.
- Validate key structures with DFT (e.g. ωB97X-D) and compute excited states with TD-DFT to test the quenching mechanism directly.
- Model dots adsorbed on iron oxide or steel surfaces to link iron sensing with corrosion protection.

## Context

## Motivation

Steel corrosion releases iron long before damage becomes visible. Carbon nanodots are attractive as corrosion inhibitors because they adsorb strongly on metal surfaces, and they are also fluorescent, with emission that is quenched by Fe³⁺. A single nanomaterial could therefore protect a surface and signal when it starts to fail. This project builds the quantum-mechanical foundation for that idea: how dot size sets the electronic structure, and which nitrogen sites capture iron.

## References

- Bannwarth, C.; Ehlert, S.; Grimme, S. GFN2-xTB: an accurate and broadly parametrized self-consistent tight-binding quantum chemical method. *J. Chem. Theory Comput.* **2019**, 15, 1652–1671.
- Castro Neto, A. H.; Guinea, F.; Peres, N. M. R.; Novoselov, K. S.; Geim, A. K. The electronic properties of graphene. *Rev. Mod. Phys.* **2009**, 81, 109–162.
- Ehlert, S.; Stahn, M.; Spicher, S.; Grimme, S. Robust and efficient implicit solvation model for fast semiempirical methods (ALPB). *J. Chem. Theory Comput.* **2021**, 17, 4250–4261.
- Larsen, A. H. et al. The atomic simulation environment: a Python library for working with atoms. *J. Phys.: Condens. Matter* **2017**, 29, 273002.

## Author

**Nicodemus Chidera Omekawum**, B.Eng. Chemical Engineering, Federal University of Technology Owerri
[LinkedIn](https://www.linkedin.com/in/nicodemus-omekawum)

Licensed under the MIT License.
