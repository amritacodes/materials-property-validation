# Materials Property Validation Pipeline

Compute basic material properties with Python tools, then check them against
experiment. Judge each result: converged? physical? why does it differ?

> Status: **work in progress** (phases 1.0 to 1.4 of 1.7 done). Results below fill in as each phase is done.

## What this project does

1. Equation of state (E vs V) for fcc metals -> lattice constant a0, bulk modulus B0, B0'.
2. Crystal structures and symmetry with pymatgen.
3. Elastic constants C11, C12, C44 from strain-energy curves; Born stability check.
4. DFT (Quantum ESPRESSO) for Si: convergence, EOS, band gap.
5. Broken-then-fixed cases: show a bad run, the symptom, the diagnosis, the fix.
6. Validation report: results vs reference values, errors, assumptions, limits.

## Repo layout

```
materials-property-validation/
├── README.md
├── requirements.txt
├── src/             # scripts (cu_eos_bm.py, eos_metals.py, structures.py, elastic.py)
├── results/         # CSV tables and PNG plots written by the scripts
├── structures/      # CIF, POSCAR and QE input files (phase 1.2)
├── qe_si/           # Quantum ESPRESSO inputs and convergence data (phase 1.4)
└── failure_cases/   # broken-then-fixed validation cases (phase 1.5)
```

## Setup

```bash
python3 -m venv ~/matsci
source ~/matsci/bin/activate
pip install -r requirements.txt
```

Tested on: Ubuntu 24.04 (WSL2), Python 3.12.3

## Run

```bash
cd results
python ../src/cu_eos_bm.py     # phase 1.0
python ../src/eos_metals.py    # phase 1.1
python ../src/elastic.py       # phase 1.3
cd ..
python src/structures.py       # phase 1.2, writes into structures/
```

## Results

### Phase 1.0: Cu equation of state (Birch-Murnaghan fit, fixed EMT data)

7 energy-volume points for fcc Cu from the ASE EMT potential (hard-coded table;
phase 1.1 replaces it with data generated in code).

| Property | This work (EMT) | Experiment | Difference |
|---|---|---|---|
| a0 (Å) | 3.590 | 3.615 | -0.7 % |
| B0 (GPa) | 134 | ~140 | -4 % |
| B0' | 4.09 | - | - |
| Max fit residual | 0.056 meV | - | - |

![Cu EOS](results/cu_eos.png)

### Phase 1.1: EOS for Cu, Al, Ni (ASE + EMT, data made in code)

`src/eos_metals.py` builds the fcc primitive cell (1 atom) with ASE, scans the
lattice constant from -4 % to +4 % (9 points), gets energies from ASE's EMT
calculator, and fits third-order Birch-Murnaghan with `scipy.optimize.curve_fit`.
ASE's own `EquationOfState` fit is run as a cross-check.

| Metal | a0 (Å) | a0 exp. (Å) | a0 diff. | B0 (GPa) | B0 exp. (GPa) | B0 diff. | B0' | Max fit residual (meV) |
|---|---|---|---|---|---|---|---|---|
| Cu | 3.590 | 3.615 | -0.7 % | 134.1 | ~140 | -4 % | 4.13 | 0.029 |
| Al | 3.994 | 4.05 | -1.4 % | 38.7 | ~76 | **-49 %** | 2.22 | 0.096 |
| Ni | 3.487 | 3.52 | -0.9 % | 173.7 | ~186 | -7 % | 3.65 | 0.143 |

Full table: `results/eos_results.csv`. Raw E-V points: `results/eos_data.csv`.

![EOS for Cu, Al, Ni](results/eos_metals.png)

Checks done:
- Cu matches phase 1.0 (a0 3.590 Å, B0 134 GPa), so the hard-coded table was right.
- ASE's built-in fit gives the same B0 as ours for all three metals.
- Fit residuals are under 0.2 meV.

Judgement:
- a0 is 0.7 to 1.4 % small for all three. Expected: the calculation is at 0 K,
  experiment is at room temperature (thermal expansion), and EMT is an empirical model.
- Cu and Ni B0 are within 4 to 7 %.
- Al B0 is half of experiment. Not a fit-range problem: B0 stays near 39 GPa for
  scan ranges of ±1 %, ±2 % and ±4 %. Not the neighbour cutoff: ASE's
  `asap_cutoff=True` option gives 39.2 GPa. Likely cause is the EMT model itself
  for Al. **Not yet verified** against the EMT paper's published Al values
  (Jacobsen, Stoltze, Nørskov, Surf. Sci. 366, 394 (1996)).

### Phase 1.2: Structures (Si, MgO) with pymatgen

`src/structures.py` builds Si (diamond) and MgO (rock-salt) from space group +
Wyckoff site, finds the symmetry with `SpacegroupAnalyzer` (spglib, symprec 0.01 Å),
finds neighbours with `CrystalNN`, checks density, and writes input files.
Each CIF is read back and compared with `StructureMatcher`.

| Property | Si | MgO |
|---|---|---|
| Space group | Fd-3m (No. 227) | Fm-3m (No. 225) |
| Wyckoff sites | Si 8a | Mg 4a, O 4b |
| Atoms: conventional / primitive cell | 8 / 2 | 8 / 2 |
| Symmetry operations (conventional cell) | 192 | 192 |
| Coordination number | 4 (Si) | 6 (Mg-O and O-Mg) |
| Nearest-neighbour distance (Å) | 2.3517 (= a√3/4) | 2.1050 (= a/2) |
| Bond angle | 109.47° (tetrahedral) | 90.00° (octahedral) |
| Density (g/cm³): this work / reference | 2.329 / 2.329 (+0.00 %) | 3.588 / 3.58 (+0.21 %) |
| CIF round trip matches | True | True |

192 symmetry operations = 48 point operations (m-3m) × 4 fcc centring translations.
Input lattice constants are the reference values (Si 5.431 Å, MgO 4.21 Å), so this
phase checks structure building and analysis, not a computed a0.

Files in `structures/`:
- `Si_conventional.cif`, `Si_primitive.cif`, `MgO_conventional.cif`, `MgO_primitive.cif`
- `Si_POSCAR`, `MgO_POSCAR` (VASP format, primitive cell)
- `Si.pwi`, `MgO.pwi` (Quantum ESPRESSO `pw.x` input, primitive cell)

**The `.pwi` files are templates, not ready to run.**
- `ecutwfc = 30` Ry and the 6×6×6 k-mesh are placeholders, not converged.
  Phase 1.4 converges them for Si.
- Pseudopotential file names are placeholders. The Si name is not yet checked
  against the SSSP table. The Mg and O names are made up to fill the slot;
  MgO is not planned to run in Quantum ESPRESSO.
- ASE writes empty `&FCP` and `&RISM` blocks. Older `pw.x` versions may reject them.
- The MgO density reference (3.58 g/cm³) has no cited source yet (phase 1.6).

### Phase 1.3: Elastic constants of Cu (ASE + EMT)

`src/elastic.py` first finds the EMT equilibrium lattice constant of the 4-atom
cubic cell (a0 = 3.5898 Å, residual pressure 0.0000 GPa), so strain starts from
zero stress. It then applies three strain modes (uniaxial, tetragonal, shear),
±1 %, 11 points each.
- Method 1: curvature of energy vs strain (cubic polynomial fit, δ² term kept).
- Method 2: slope of stress vs strain (Hooke's law), as a cross-check.

| Constant | Energy method (GPa) | Stress method (GPa) | Experiment (GPa) | Difference |
|---|---|---|---|---|
| C11 | 172.6 | 172.6 | 168.4 | +2.5 % |
| C12 | 115.4 | 115.5 | 121.4 | -4.9 % |
| C44 | 89.9 | 89.9 | 75.4 | **+19.2 %** |

Full data: `results/elastic_data.csv`, `results/elastic_results.csv`.

![Cu elastic energy-strain curves](results/elastic_cu.png)

Checks done:
- Born stability (cubic), all True: C11 - C12 = 57.2 GPa > 0, C11 + 2C12 = 403.4 GPa > 0,
  C44 = 89.9 GPa > 0. Cu is mechanically stable in this model.
- B = (C11 + 2C12)/3 = 134.5 GPa vs 134.1 GPa from the phase 1.1 EOS (+0.3 %).
  Two different methods agree.
- Energy and stress methods agree to 0.1 GPa.
- Zener anisotropy A = 2C44/(C11 - C12) = 3.15 (experiment-based value 3.21).

Judgement:
- C11 and C12 are within 5 %.
- C44 is 19 % too stiff. Not a strain-range problem: C44 = 89.9, 89.9 and 90.1 GPa
  for ±0.5 %, ±1 % and ±2 % shear. **Guess, not verified:** this is a limit of the
  EMT model for shear. Part of the gap is also temperature (0 K calculation vs
  room-temperature experiment); that size is not checked.
- **Experimental values not yet checked against the source.** The C11, C12, C44
  values are meant to be from Overton & Gaffney, Phys. Rev. 98, 969 (1955), but
  they have not been checked against the paper yet (phase 1.6).

### Phase 1.4: DFT for Si (Quantum ESPRESSO 7.6, PBE)

`qe_si/si_dft.py` writes the `pw.x` inputs, runs Quantum ESPRESSO, and reads the results.
- Code: Quantum ESPRESSO 7.6 `pw.x`, built from source (the Ubuntu 24.04 package,
  QE 6.7, crashed with `buffer overflow detected` while reading the pseudopotential).
- Functional: PBE. Pseudopotential: `Si.pbe-n-rrkjus_psl.1.0.0.UPF` (pslibrary 1.0.0,
  ultrasoft), from the QE pseudopotential site. `ecutrho = 8 × ecutwfc`.
- Convergence rule: total energy within 1 meV/atom of the most accurate setting tried.

Steps:
1. Cutoff test: ecutwfc 20 to 60 Ry at k = 6×6×6 → **40 Ry**.
2. k-point test: n×n×n, n = 2 to 12, at 40 Ry → **10×10×10**.
3. Equation of state: 7 lattice constants, 5.30 to 5.60 Å, Birch-Murnaghan fit.
4. Bands along L-Γ-X (71 k-points, 8 bands) at the PBE a0 → band gap.

| Property | PBE (this work) | Experiment | Difference |
|---|---|---|---|
| a0 (Å) | 5.470 | 5.431 | +0.7 % |
| B0 (GPa) | 88.7 | ~98 | -10 % |
| B0' | 4.28 | - | - |
| Band gap (eV), indirect | 0.61 | 1.12 | -46 % |
| Direct gap at Γ (eV) | 2.55 | - | - |
| Max EOS fit residual | 0.02 meV | - | - |

Data: `qe_si/si_convergence.csv`, `qe_si/si_eos.csv`, `qe_si/si_results.csv`.
Every `pw.x` input and output: `qe_si/runs/`.

![Si DFT: convergence and bands](qe_si/si_dft.png)

Judgement:
- Converged: the energy error falls below 1 meV/atom at 40 Ry and at 10×10×10.
- a0 too large and B0 too small: the usual PBE behaviour (under-binding).
- Band gap 0.61 eV vs 1.12 eV: the known band-gap underestimate of LDA/GGA
  functionals such as PBE, not a convergence error.
- The gap is indirect: valence-band top at Γ, conduction-band bottom at 85 % of the
  way from Γ to X (k-point 34 of 40), as expected for Si.

Limits:
- Convergence was checked on total energy only, not on pressure or on the band gap.
- The cutoff test was done at k = 6×6×6, before the k-mesh was converged.
- Not verified: whether this `.UPF` file is the SSSP "efficiency" choice for Si.
- Experiment values (a0, B0, gap) have no cited source yet (phase 1.6).
- 0 K calculation, no zero-point motion; experiment at room temperature.

The `.UPF` file is not stored in this repo. Get it with:
```bash
mkdir -p qe_si/pseudo && cd qe_si/pseudo
wget https://pseudopotentials.quantum-espresso.org/upf_files/Si.pbe-n-rrkjus_psl.1.0.0.UPF
```
Then run (about 3 minutes on 4 cores; needs `pw.x` on PATH):
```bash
cd qe_si
python si_dft.py
```

### Phase 1.5: Failure cases
Planned: broken-then-fixed runs: too-low cutoff, too few k-points,
overlapping atoms, bad fit guess. Each shows the symptom, the diagnosis and the fix.
Output: `failure_cases/`.

## Reference values

| Property | Value |
|---|---|
| Cu a0 / B0 | 3.615 Å / ~140 GPa |
| Cu C11 / C12 / C44 | ~168 / ~121 / ~75 GPa |
| Al a0 / B0 | 4.05 Å / ~76 GPa |
| Ni a0 / B0 | 3.52 Å / ~186 GPa |
| Si a0 / B0 / band gap | 5.431 Å / ~98 GPa / 1.12 eV |
| MgO a0 | 4.21 Å |

<!-- TODO: add a citation/source for each reference value -->

## Assumptions and limits

- EMT is a fast empirical potential, not DFT. Good for trends, not exact numbers.
- All calculations are at 0 K, no zero-point motion. Experiments are at room temperature.
- TODO: expand in phase 1.6.

## Tools

Python, NumPy, SciPy, pandas, Matplotlib, ASE, pymatgen, Quantum ESPRESSO (phase 1.4).

## License

TODO
