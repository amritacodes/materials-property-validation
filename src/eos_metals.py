"""
eos_metals.py  -  Phase 1.1 of materials-property-validation
Equation of state (E vs V) for fcc Cu, Al, Ni with ASE + EMT.
Fit Birch-Murnaghan, get a0 and B0, compare with experiment.
"""
import numpy as np
import pandas as pd
from scipy.optimize import curve_fit
from ase.build import bulk
from ase.calculators.emt import EMT
from ase.eos import EquationOfState
from ase.units import GPa
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

EV_A3_TO_GPA = 160.2177          # 1 eV/A^3 = 160.2177 GPa

# Reference values (experiment, room temperature) from the handover, section 6
METALS = {
    "Cu": {"a_ref": 3.615, "B_ref": 140},
    "Al": {"a_ref": 4.05,  "B_ref": 76},
    "Ni": {"a_ref": 3.52,  "B_ref": 186},
}

STRAINS = np.linspace(-0.04, 0.04, 9)   # lattice strain range: -4 % to +4 % in a


def birch_murnaghan(V, E0, V0, B0, B0p):
    """3rd-order Birch-Murnaghan E(V). B0 in eV/A^3."""
    eta = (V0 / V) ** (2 / 3)
    return E0 + 9 * V0 * B0 / 16 * ((eta - 1) ** 3 * B0p + (eta - 1) ** 2 * (6 - 4 * eta))


def eos_data(symbol, a_start):
    """Energy per atom vs volume per atom, fcc primitive cell (1 atom)."""
    rows = []
    for s in STRAINS:
        a = a_start * (1 + s)
        atoms = bulk(symbol, "fcc", a=a)     # primitive cell, 1 atom
        atoms.calc = EMT()
        rows.append({"metal": symbol, "a_A": a,
                     "V_A3": atoms.get_volume(),
                     "E_eV": atoms.get_potential_energy()})
    return pd.DataFrame(rows)


all_data, results = [], []
fig, axes = plt.subplots(1, 3, figsize=(13, 4))

for ax, (sym, ref) in zip(axes, METALS.items()):
    df = eos_data(sym, ref["a_ref"])
    all_data.append(df)

    # Fit 1: our own Birch-Murnaghan with curve_fit (same as Module 2)
    guess = [df.E_eV.min(), df.V_A3[df.E_eV.idxmin()], 0.8, 4.0]
    p, cov = curve_fit(birch_murnaghan, df.V_A3, df.E_eV, p0=guess)
    E0, V0, B0, B0p = p
    err = np.sqrt(np.diag(cov))
    resid_meV = 1000 * np.max(np.abs(df.E_eV - birch_murnaghan(df.V_A3, *p)))

    # Fit 2: ASE's built-in fit, as a cross-check
    eos = EquationOfState(df.V_A3.values, df.E_eV.values, eos="birchmurnaghan")
    V0_ase, _, B_ase = eos.fit()

    a0 = (4 * V0) ** (1 / 3)                 # primitive V = a^3 / 4
    B0_GPa = B0 * EV_A3_TO_GPA
    results.append({
        "metal": sym,
        "a0_A": round(a0, 3), "a_ref_A": ref["a_ref"],
        "a_err_%": round(100 * (a0 - ref["a_ref"]) / ref["a_ref"], 2),
        "B0_GPa": round(B0_GPa, 1), "B0_sd_GPa": round(err[2] * EV_A3_TO_GPA, 2),
        "B_ref_GPa": ref["B_ref"],
        "B_err_%": round(100 * (B0_GPa - ref["B_ref"]) / ref["B_ref"], 1),
        "B0p": round(B0p, 2),
        "B0_ase_GPa": round(B_ase / GPa, 1),
        "max_resid_meV": round(resid_meV, 3),
    })

    Vf = np.linspace(df.V_A3.min(), df.V_A3.max(), 200)
    ax.plot(df.V_A3, df.E_eV - E0, "o", label="EMT")
    ax.plot(Vf, birch_murnaghan(Vf, *p) - E0, "-", label="BM fit")
    ax.axvline(ref["a_ref"] ** 3 / 4, ls="--", c="gray", label="exp. V0")
    ax.set_title(f"{sym}: a0={a0:.3f} A, B0={B0_GPa:.0f} GPa")
    ax.set_xlabel("Volume per atom (A^3)")
    ax.set_ylabel("E - E0 (eV/atom)")
    ax.legend()

fig.tight_layout()
fig.savefig("eos_metals.png", dpi=150)

pd.concat(all_data).to_csv("eos_data.csv", index=False)
res = pd.DataFrame(results)
res.to_csv("eos_results.csv", index=False)

pd.set_option("display.width", 200)
print(res.to_string(index=False))
print("Saved eos_data.csv, eos_results.csv, eos_metals.png")
