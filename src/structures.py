"""
structures.py  -  Phase 1.2 of materials-property-validation
Build Si (diamond) and MgO (rock-salt) with pymatgen.
Check symmetry, neighbours, density. Write CIF, POSCAR and a
Quantum ESPRESSO input template. Read CIF back and check it matches.
"""
import os
import warnings
import numpy as np
from pymatgen.core import Lattice, Structure
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
from pymatgen.analysis.local_env import CrystalNN
from pymatgen.analysis.structure_matcher import StructureMatcher
from pymatgen.io.ase import AseAtomsAdaptor
from ase.io import write as ase_write

warnings.filterwarnings("ignore", message=".*oxidation states.*")
warnings.filterwarnings("ignore", message=".*appropriate radius.*")
OUT = "structures"
os.makedirs(OUT, exist_ok=True)

# Reference values: handover section 6 (a0); density = textbook room-temp value
CRYSTALS = {
    "Si": {"sg": "Fd-3m", "a": 5.431, "species": ["Si"],
           "coords": [[0, 0, 0]], "rho_ref": 2.329},
    "MgO": {"sg": "Fm-3m", "a": 4.21, "species": ["Mg", "O"],
            "coords": [[0, 0, 0], [0.5, 0.5, 0.5]], "rho_ref": 3.58},
}

# QE pseudopotential file names: placeholders, checked in phase 1.4
PSEUDO = {"Si": "Si.pbe-n-rrkjus_psl.1.0.0.UPF",
          "Mg": "Mg.pbe-n-kjpaw_psl.0.3.0.UPF",  # placeholder only
          "O": "O.pbe-n-kjpaw_psl.0.1.UPF"}       # placeholder only

matcher = StructureMatcher()
cnn = CrystalNN()

for name, c in CRYSTALS.items():
    print(f"===== {name} =====")
    # 1. Build conventional cubic cell from space group + Wyckoff sites
    conv = Structure.from_spacegroup(c["sg"], Lattice.cubic(c["a"]),
                                     c["species"], c["coords"])
    print(f"Formula: {conv.composition.reduced_formula}, "
          f"conventional cell atoms = {len(conv)}")

    # 2. Symmetry
    sga = SpacegroupAnalyzer(conv, symprec=0.01)
    prim = sga.get_primitive_standard_structure()
    print(f"Space group: {sga.get_space_group_symbol()} "
          f"(No. {sga.get_space_group_number()}), "
          f"crystal system: {sga.get_crystal_system()}, "
          f"point group: {sga.get_point_group_symbol()}")
    sym = sga.get_symmetrized_structure()
    for sites, wyck in zip(sym.equivalent_sites, sym.wyckoff_symbols):
        print(f"  Wyckoff {wyck}: {sites[0].species_string} x {len(sites)}")
    print(f"Symmetry operations: {len(sga.get_symmetry_operations())}")
    print(f"Primitive cell atoms = {len(prim)}, "
          f"V_prim = {prim.volume:.3f} A^3, "
          f"V_conv/V_prim = {conv.volume / prim.volume:.2f}")

    # 3. Density check
    rho = conv.density
    print(f"Density = {rho:.3f} g/cm^3 (ref {c['rho_ref']}, "
          f"err {100 * (rho - c['rho_ref']) / c['rho_ref']:+.2f} %)")

    # 4. Neighbours: shortest distance, coordination number, bond angle
    dmat = conv.distance_matrix
    d_min = dmat[dmat > 0].min()
    print(f"Shortest bond = {d_min:.4f} A")
    for i in sym.equivalent_indices:
        site = i[0]
        cn = cnn.get_cn(conv, site)
        nbrs = conv.get_neighbors(conv[site], d_min + 0.1)
        nb_species = sorted({n.species_string for n in nbrs})
        print(f"  {conv[site].species_string}: CN = {cn}, "
              f"neighbours = {len(nbrs)} x {'/'.join(nb_species)} "
              f"at {nbrs[0].nn_distance:.4f} A")
        v = [n.coords - conv[site].coords for n in nbrs[:2]]
        ang = np.degrees(np.arccos(np.dot(v[0], v[1]) /
                                   (np.linalg.norm(v[0]) * np.linalg.norm(v[1]))))
        print(f"    bond angle (first two neighbours) = {ang:.2f} deg")

    # 5. Sanity check: no overlapping atoms
    assert d_min > 1.0, f"{name}: atoms closer than 1.0 A, structure broken"

    # 6. Write solver-ready files
    conv.to(filename=f"{OUT}/{name}_conventional.cif")
    prim.to(filename=f"{OUT}/{name}_primitive.cif")
    prim.to(filename=f"{OUT}/{name}_POSCAR", fmt="poscar")
    atoms = AseAtomsAdaptor.get_atoms(prim)
    ase_write(f"{OUT}/{name}.pwi", atoms, format="espresso-in",
              pseudopotentials={el: PSEUDO[el] for el in set(atoms.get_chemical_symbols())},
              input_data={"control": {"calculation": "scf", "prefix": name,
                                      "pseudo_dir": "./pseudo"},
                          "system": {"ecutwfc": 30}},  # placeholder: converge in 1.4
              kpts=(6, 6, 6))

    # 7. Round trip: read CIF back, must match what we built
    back = Structure.from_file(f"{OUT}/{name}_conventional.cif")
    print(f"CIF round trip matches: {matcher.fit(conv, back)}; "
          f"primitive == conventional: {matcher.fit(conv, prim)}")
    print()

print("Saved files in structures/:")
for f in sorted(os.listdir(OUT)):
    print("  " + f)
