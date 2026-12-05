"""Module 2: Birch-Murnaghan equation of state for fcc Cu (ASE EMT data)."""
import numpy as np
import pandas as pd
from scipy.optimize import curve_fit
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

EV_A3_TO_GPA = 160.2177  # 1 eV/A^3 = 160.2177 GPa

# --- 1. Data: fcc Cu, primitive cell (1 atom), V = a^3/4, energies from ASE EMT
df = pd.DataFrame({
    "a_A":  [3.450, 3.500, 3.550, 3.600, 3.650, 3.700, 3.750],
    "V_A3": [10.2659, 10.7188, 11.1847, 11.6640, 12.1568, 12.6633, 13.1836],
    "E_eV": [0.06774, 0.02258, -0.00146, -0.00669, 0.00460, 0.03030, 0.06864],
})
print(df.to_string(index=False))

# --- 2. Model: third-order Birch-Murnaghan E(V)
def birch_murnaghan(V, E0, V0, B0, B0p):
    eta = (V0 / V) ** (2/3)
    return E0 + 9*V0*B0/16 * ((eta - 1)**3 * B0p + (eta - 1)**2 * (6 - 4*eta))

# --- 3. Fit (initial guess: lowest point, B0 = 0.8 eV/A^3, B0' = 4)
guess = [df.E_eV.min(), df.V_A3[df.E_eV.idxmin()], 0.8, 4.0]
params, cov = curve_fit(birch_murnaghan, df.V_A3, df.E_eV, p0=guess)
E0, V0, B0, B0p = params
sE0, sV0, sB0, sB0p = np.sqrt(np.diag(cov))   # standard errors

a0 = (4*V0) ** (1/3)
print(f"\nE0  = {E0:.5f} eV")
print(f"V0  = {V0:.4f} +/- {sV0:.4f} A^3")
print(f"a0 = {a0:.3f} A, B0 = {B0*EV_A3_TO_GPA:.0f} GPa, B0' = {B0p:.2f}")
print(f"B0 std error = {sB0*EV_A3_TO_GPA:.2f} GPa, B0' std error = {sB0p:.3f}")
print(f"vs experiment: a0 3.615 A ({(a0-3.615)/3.615*100:+.1f}%), "
      f"B0 ~140 GPa ({(B0*EV_A3_TO_GPA-140)/140*100:+.0f}%)")

# --- 4. Residuals: trust check
df["E_fit_eV"] = birch_murnaghan(df.V_A3, *params)
df["resid_meV"] = (df.E_eV - df.E_fit_eV) * 1000
print(f"max |residual| = {df.resid_meV.abs().max():.3f} meV")

# --- 5. Outputs
df.to_csv("cu_eos.csv", index=False)
print("Saved cu_eos.csv")

V = np.linspace(df.V_A3.min(), df.V_A3.max(), 200)
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(6, 7), sharex=True,
                               gridspec_kw={"height_ratios": [3, 1]})
ax1.plot(df.V_A3, df.E_eV, "o", label="ASE EMT data")
ax1.plot(V, birch_murnaghan(V, *params), "-", label="Birch-Murnaghan fit")
ax1.axvline(V0, ls="--", c="grey", label=f"V0 = {V0:.3f} A^3")
ax1.set_ylabel("Energy (eV/atom)")
ax1.set_title(f"Cu fcc EOS: a0 = {a0:.3f} A, B0 = {B0*EV_A3_TO_GPA:.0f} GPa")
ax1.legend()
ax2.axhline(0, c="grey")
ax2.plot(df.V_A3, df.resid_meV, "s")
ax2.set_xlabel("Volume (A^3/atom)")
ax2.set_ylabel("Residual (meV)")
fig.tight_layout()
fig.savefig("cu_eos.png", dpi=150)
print("Saved cu_eos.png")
