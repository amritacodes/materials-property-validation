"""
si_dft.py  -  Phase 1.4 of materials-property-validation
DFT for bulk Si with Quantum ESPRESSO (pw.x), PBE, ultrasoft pseudopotential.
  1. Converge ecutwfc (plane-wave cutoff).
  2. Converge k-point mesh.
  3. Equation of state -> a0, B0 (compare with experiment).
  4. Band structure along L-Gamma-X -> band gap (compare with experiment).
Run from qe_si/:  python si_dft.py
Needs: pw.x on PATH, pseudo/Si.pbe-n-rrkjus_psl.1.0.0.UPF
"""
import os
import subprocess
import xml.etree.ElementTree as ET
import numpy as np
import pandas as pd
from scipy.optimize import curve_fit
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

RY_EV = 13.605693              # 1 Ry = 13.605693 eV
HA_EV = 27.211386              # 1 Ha = 27.211386 eV
BOHR_A = 0.529177              # 1 bohr = 0.529177 A
EV_A3_TO_GPA = 160.2177        # 1 eV/A^3 = 160.2177 GPa
PSEUDO = "Si.pbe-n-rrkjus_psl.1.0.0.UPF"
A_EXP, B_EXP, GAP_EXP = 5.431, 98, 1.12   # A, GPa, eV (handover section 6)
A_START = 5.431                # convergence tests at the experimental a
TOL_MEV = 1.0                  # converged: energy change < 1 meV/atom
N_ATOMS = 2
os.makedirs("runs", exist_ok=True)


def pw_input(name, a, ecut, k, calc="scf", path=None):
    """pw.x input for diamond Si. ibrav=2 = fcc lattice, 2-atom basis."""
    if path is None:
        kblock = f"K_POINTS automatic\n{k} {k} {k} 0 0 0\n"
    else:
        kblock = "K_POINTS crystal_b\n" + f"{len(path)}\n" + \
                 "".join(f"{x} {y} {z} {n}\n" for x, y, z, n in path)
    nbnd = "  nbnd = 8\n" if calc == "bands" else ""
    return f"""&CONTROL
  calculation = '{calc}'
  prefix = '{name}'
  outdir = './tmp'
  pseudo_dir = './pseudo'
/
&SYSTEM
  ibrav = 2
  celldm(1) = {a / BOHR_A:.6f}
  nat = 2
  ntyp = 1
  ecutwfc = {ecut}
  ecutrho = {8 * ecut}
{nbnd}/
&ELECTRONS
  conv_thr = 1.0d-10
/
ATOMIC_SPECIES
Si 28.0855 {PSEUDO}
ATOMIC_POSITIONS crystal
Si 0.00 0.00 0.00
Si 0.25 0.25 0.25
{kblock}"""


def run_pw(name, text):
    """Write input, run pw.x, return total energy in eV (scf) or None."""
    inp, out = f"runs/{name}.in", f"runs/{name}.out"
    with open(inp, "w") as f:
        f.write(text)
    with open(inp) as fi, open(out, "w") as fo:
        subprocess.run(["pw.x"], stdin=fi, stdout=fo, check=True)
    for line in open(out):
        if line.startswith("!"):                 # "!    total energy = ... Ry"
            return float(line.split("=")[1].split()[0]) * RY_EV
    return None


# ---- 1. ecutwfc convergence (k = 6x6x6) ----
cut_rows = []
for ecut in range(20, 65, 5):
    E = run_pw(f"ecut{ecut}", pw_input("si", A_START, ecut, 6))
    cut_rows.append({"ecutwfc_Ry": ecut, "E_eV": E})
cut = pd.DataFrame(cut_rows)
cut["dE_meV_per_atom"] = 1000 * (cut.E_eV - cut.E_eV.iloc[-1]) / N_ATOMS
ECUT = int(cut[cut.dE_meV_per_atom.abs() < TOL_MEV].ecutwfc_Ry.iloc[0])
print(cut.to_string(index=False, float_format="%.4f"))
print(f"-> ecutwfc = {ECUT} Ry (first value within {TOL_MEV} meV/atom of 60 Ry)\n")

# ---- 2. k-point convergence (at ECUT) ----
k_rows = []
for k in [2, 4, 6, 8, 10, 12]:
    E = run_pw(f"k{k}", pw_input("si", A_START, ECUT, k))
    k_rows.append({"k": k, "E_eV": E})
kp = pd.DataFrame(k_rows)
kp["dE_meV_per_atom"] = 1000 * (kp.E_eV - kp.E_eV.iloc[-1]) / N_ATOMS
KMESH = int(kp[kp.dE_meV_per_atom.abs() < TOL_MEV].k.iloc[0])
print(kp.to_string(index=False, float_format="%.4f"))
print(f"-> k-mesh = {KMESH}x{KMESH}x{KMESH} (first within {TOL_MEV} meV/atom of 12x12x12)\n")
pd.concat([cut.assign(test="ecutwfc"), kp.assign(test="kpoints")]).to_csv(
    "si_convergence.csv", index=False)

# ---- 3. Equation of state ----
def birch_murnaghan(V, E0, V0, B0, B0p):
    eta = (V0 / V) ** (2 / 3)
    return E0 + 9 * V0 * B0 / 16 * ((eta - 1) ** 3 * B0p + (eta - 1) ** 2 * (6 - 4 * eta))

eos_rows = []
for a in np.linspace(5.30, 5.60, 7):
    E = run_pw(f"eos{a:.3f}", pw_input("si", a, ECUT, KMESH))
    eos_rows.append({"a_A": round(a, 3), "V_A3": a ** 3 / 4, "E_eV": E})
eos = pd.DataFrame(eos_rows)
eos.to_csv("si_eos.csv", index=False)
guess = [eos.E_eV.min(), eos.V_A3[eos.E_eV.idxmin()], 0.6, 4.0]
p, _ = curve_fit(birch_murnaghan, eos.V_A3, eos.E_eV, p0=guess)
E0, V0, B0, B0p = p
a0 = (4 * V0) ** (1 / 3)
B0_GPa = B0 * EV_A3_TO_GPA
resid = 1000 * np.max(np.abs(eos.E_eV - birch_murnaghan(eos.V_A3, *p)))
print(f"PBE a0 = {a0:.3f} A  (exp {A_EXP}, {100 * (a0 - A_EXP) / A_EXP:+.1f} %)")
print(f"PBE B0 = {B0_GPa:.1f} GPa  (exp ~{B_EXP}, {100 * (B0_GPa - B_EXP) / B_EXP:+.0f} %), "
      f"B0' = {B0p:.2f}, max residual = {resid:.2f} meV\n")

# ---- 4. Band structure at a0: scf, then bands along L-Gamma-X ----
run_pw("gap_scf", pw_input("si_gap", a0, ECUT, KMESH))
path = [(0.5, 0.5, 0.5, 30),   # L
        (0.0, 0.0, 0.0, 40),   # Gamma
        (0.0, 0.5, 0.5, 1)]    # X  (crystal coords of fcc reciprocal lattice)
run_pw("gap_bands", pw_input("si_gap", a0, ECUT, KMESH, calc="bands", path=path))
root = ET.parse("tmp/si_gap.save/data-file-schema.xml").getroot()
eig = np.array([[float(x) * HA_EV for x in ks.find("eigenvalues").text.split()]
                for ks in root.iter("ks_energies")])       # shape (nk, nbnd), eV
nocc = 4                                                   # 8 valence electrons / 2
vbm, cbm = eig[:, nocc - 1].max(), eig[:, nocc].min()
ik_v, ik_c = eig[:, nocc - 1].argmax(), eig[:, nocc].argmin()
gap = cbm - vbm
print(f"VBM at k-index {ik_v} (Gamma = 30), CBM at k-index {ik_c} (X = 70)")
print(f"PBE band gap = {gap:.2f} eV (indirect)  (exp {GAP_EXP} eV)")
print(f"Direct gap at Gamma = {eig[30, nocc] - eig[30, nocc - 1]:.2f} eV")

# ---- Plots ----
fig, ax = plt.subplots(1, 3, figsize=(14, 4))
ax[0].plot(cut.ecutwfc_Ry, cut.dE_meV_per_atom, "o-")
ax[0].axhline(TOL_MEV, ls="--", c="gray"); ax[0].axhline(-TOL_MEV, ls="--", c="gray")
ax[0].set_xlabel("ecutwfc (Ry)"); ax[0].set_ylabel("E - E(60 Ry) (meV/atom)")
ax[0].set_yscale("symlog", linthresh=1); ax[0].set_title("Cutoff convergence")
ax[1].plot(kp.k, kp.dE_meV_per_atom, "o-")
ax[1].axhline(TOL_MEV, ls="--", c="gray"); ax[1].axhline(-TOL_MEV, ls="--", c="gray")
ax[1].set_xlabel("k-mesh n (n x n x n)"); ax[1].set_ylabel("E - E(12) (meV/atom)")
ax[1].set_yscale("symlog", linthresh=1); ax[1].set_title("k-point convergence")
ax[2].plot(eig - vbm, c="C0")
ax[2].axhline(0, ls="--", c="gray")
ax[2].set_xticks([0, 30, 70]); ax[2].set_xticklabels(["L", "Γ", "X"])
ax[2].set_ylabel("E - VBM (eV)"); ax[2].set_title(f"Si PBE bands, gap = {gap:.2f} eV")
fig.tight_layout()
fig.savefig("si_dft.png", dpi=150)

pd.DataFrame([{"ecutwfc_Ry": ECUT, "kmesh": KMESH, "a0_A": round(a0, 3),
               "a_exp_A": A_EXP, "B0_GPa": round(B0_GPa, 1), "B_exp_GPa": B_EXP,
               "B0p": round(B0p, 2), "gap_eV": round(gap, 2), "gap_exp_eV": GAP_EXP}]
             ).to_csv("si_results.csv", index=False)
print("Saved si_convergence.csv, si_eos.csv, si_results.csv, si_dft.png")
