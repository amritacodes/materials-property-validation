# Materials Property Validation Pipeline

Compute basic material properties with Python tools, then check them against
experiment. Judge each result: converged? physical? why does it differ?

> Status: **work in progress** (phase 1.0 of 1.7). Results below fill in as each phase is done.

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
├── structures/      # CIF files (phase 1.2)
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
python ../src/cu_eos_bm.py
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

### Phase 1.1: EOS for Cu, Al, Ni
Planned: generate E-V data in code with ASE + EMT (replaces the hard-coded
table above), fit Birch-Murnaghan, compare a0 and B0 with experiment.
Output: `src/eos_metals.py`, table, plots.

### Phase 1.2: Structures (Si, MgO)
Planned: build Si (diamond) and MgO (rock-salt) with pymatgen; space-group
and neighbour analysis; write solver-ready input files.
Output: `src/structures.py`, CIF files in `structures/`.

### Phase 1.3: Elastic constants of Cu
Planned: C11, C12, C44 from strain-energy curves; check the Born stability criteria.
Output: `src/elastic.py`, table.

### Phase 1.4: DFT for Si (Quantum ESPRESSO)
Planned: SSSP pseudopotential; convergence of `ecutwfc` and k-points;
equation of state; band gap.
Output: inputs and convergence plots in `qe_si/`.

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
