"""
elastic.py  -  Phase 1.3 of materials-property-validation
Cubic elastic constants C11, C12, C44 for fcc Cu with ASE + EMT.
Method 1: energy-strain curves (E = E0 + V/2 * C * d^2).
Method 2: stress-strain slopes (cross-check).
Then: Born stability, B = (C11 + 2 C12)/3 vs phase 1.1 EOS, experiment.
"""
import numpy as np
import pandas as pd
from ase.build import bulk
from ase.calculators.emt import EMT
from ase.eos import EquationOfState
from ase.units import GPa
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DELTAS = np.linspace(-0.01, 0.01, 11)    # strain -1 % to +1 %

# Experiment, Cu, room temperature (handover section 6; source in README)
REF = {"C11": 168.4, "C12": 121.4, "C44": 75.4}
B_EOS_PHASE11 = 134.1                    # GPa, eos_results.csv (phase 1.1)


def cu_cell(a):
    """Conventional cubic fcc Cu, 4 atoms, axes along x, y, z."""
    atoms = bulk("Cu", "fcc", a=a, cubic=True)
    atoms.calc = EMT()
    return atoms


# 1. Equilibrium lattice constant of THIS model (EMT), not experiment.
#    Strain must start from zero stress, or the fit picks up a pressure term.
a_scan = np.linspace(3.55, 3.63, 9)
vols, ens = [], []
for a in a_scan:
    at = cu_cell(a)
    vols.append(at.get_volume())
    ens.append(at.get_potential_energy())
V0, E0, B_fit = EquationOfState(vols, ens, eos="birchmurnaghan").fit()
a0 = V0 ** (1 / 3)
print(f"EMT a0 = {a0:.4f} A, B (EOS, 4-atom cell) = {B_fit / GPa:.1f} GPa")
p_res = -cu_cell(a0).get_stress()[:3].mean() / GPa
print(f"Residual pressure at a0 = {abs(p_res):.4f} GPa (want ~0)\n")


def strain_matrix(mode, d):
    """Symmetric strain tensor for each deformation mode."""
    e = np.zeros((3, 3))
    if mode == "uniaxial":          # e_xx = d             -> dE/V = 1/2 C11 d^2
        e[0, 0] = d
    elif mode == "tetragonal":      # e_xx = d, e_yy = -d  -> dE/V = (C11 - C12) d^2
        e[0, 0], e[1, 1] = d, -d
    elif mode == "shear":           # e_yz = e_zy = d/2 (engineering shear d)
        e[1, 2] = e[2, 1] = d / 2   #                      -> dE/V = 1/2 C44 d^2
    return e


def strained(mode, d):
    at = cu_cell(a0)
    cell = at.get_cell()
    at.set_cell(cell @ (np.eye(3) + strain_matrix(mode, d)), scale_atoms=True)
    return at


# 2. Energy-strain curves
rows = []
for mode in ["uniaxial", "tetragonal", "shear"]:
    for d in DELTAS:
        at = strained(mode, d)
        s = at.get_stress(voigt=True)   # xx yy zz yz xz xy, eV/A^3
        rows.append({"mode": mode, "strain": d,
                     "dE_per_V_GPa": (at.get_potential_energy() - E0) / V0 / GPa,
                     "s_xx": s[0] / GPa, "s_yy": s[1] / GPa, "s_yz": s[3] / GPa})
df = pd.DataFrame(rows)
df.to_csv("elastic_data.csv", index=False)

curv = {}                                   # d2(E/V)/d(d)^2 in GPa
for mode, g in df.groupby("mode"):
    c = np.polyfit(g.strain, g.dE_per_V_GPa, 3)   # cubic: catches anharmonic part
    curv[mode] = 2 * c[1]
C11_E = curv["uniaxial"]                    # 1/2 C11 d^2  -> curvature = C11
C12_E = C11_E - curv["tetragonal"] / 2      # (C11-C12) d^2 -> curvature = 2(C11-C12)
C44_E = curv["shear"]                       # 1/2 C44 d^2  -> curvature = C44

# 3. Cross-check: stress-strain slopes (Hooke's law, sigma = C eps)
def slope(mode, col):
    g = df[df["mode"] == mode]
    return np.polyfit(g.strain, g[col], 1)[0]

C11_S = slope("uniaxial", "s_xx")           # s_xx = C11 e_xx
C12_S = slope("uniaxial", "s_yy")           # s_yy = C12 e_xx
C44_S = slope("shear", "s_yz")              # s_yz = C44 * (2 e_yz)

# 4. Table
res = pd.DataFrame({
    "const": ["C11", "C12", "C44"],
    "E_fit_GPa": [C11_E, C12_E, C44_E],
    "stress_GPa": [C11_S, C12_S, C44_S],
    "exp_GPa": [REF["C11"], REF["C12"], REF["C44"]],
}).round(1)
res["err_%"] = (100 * (res.E_fit_GPa - res.exp_GPa) / res.exp_GPa).round(1)
res.to_csv("elastic_results.csv", index=False)
print(res.to_string(index=False))

# 5. Checks
C11, C12, C44 = C11_E, C12_E, C44_E
B = (C11 + 2 * C12) / 3
print(f"\nBorn stability (cubic):")
print(f"  C11 - C12 = {C11 - C12:6.1f} GPa > 0 : {C11 - C12 > 0}")
print(f"  C11 + 2C12 = {C11 + 2 * C12:6.1f} GPa > 0 : {C11 + 2 * C12 > 0}")
print(f"  C44       = {C44:6.1f} GPa > 0 : {C44 > 0}")
print(f"B = (C11 + 2 C12)/3 = {B:.1f} GPa  vs  EOS phase 1.1 = {B_EOS_PHASE11} GPa "
      f"({100 * (B - B_EOS_PHASE11) / B_EOS_PHASE11:+.1f} %)")
A = 2 * C44 / (C11 - C12)
A_exp = 2 * REF["C44"] / (REF["C11"] - REF["C12"])
print(f"Zener anisotropy A = 2 C44/(C11 - C12) = {A:.2f}  (exp {A_exp:.2f}; 1 = isotropic)")

# 6. Plot
fig, ax = plt.subplots(figsize=(6, 4))
for mode, g in df.groupby("mode"):
    ax.plot(100 * g.strain, 1000 * g.dE_per_V_GPa, "o-", label=mode)
ax.set_xlabel("Strain (%)")
ax.set_ylabel("(E - E0)/V0  (MPa = 1e-3 GPa)")
ax.set_title(f"Cu EMT: C11={C11:.0f}, C12={C12:.0f}, C44={C44:.0f} GPa")
ax.legend()
fig.tight_layout()
fig.savefig("elastic_cu.png", dpi=150)
print("Saved elastic_data.csv, elastic_results.csv, elastic_cu.png")
