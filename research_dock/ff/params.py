"""Per-element van der Waals parameters.

The *Research* energy function is a pairwise vdW (Lennard-Jones 12-6) + Coulomb
field (Hart & Read 1992; Hart, Ness & Read 1997). We use a compact element-keyed
vdW table rather than a full atom-typed force field — adequate for Phase 1 and
easy to refine later.

Each element maps to:
    r_min : the vdW radius (Å). The LJ minimum for a pair (i, j) sits at
            r0_ij = r_min[i] + r_min[j]  ("optimal van der Waals distance").
    eps   : the well depth (kcal/mol).

Values are AMBER/CHARMM-style approximations (radii ~ R_min/2 per atom).
"""
from __future__ import annotations

# element -> (vdW radius Å, well depth kcal/mol)
_VDW: dict[str, tuple[float, float]] = {
    "H": (1.20, 0.016),
    "C": (1.90, 0.086),
    "N": (1.75, 0.170),
    "O": (1.66, 0.210),
    "S": (2.00, 0.250),
    "P": (2.10, 0.200),
    "F": (1.55, 0.061),
    "Cl": (1.95, 0.265),
    "Br": (2.10, 0.320),
    "I": (2.25, 0.400),
    "B": (1.80, 0.095),
    "Si": (2.10, 0.200),
    "Se": (2.10, 0.290),
    # common metals seen as crystallographic ligands / cofactors
    "Na": (1.36, 0.030),
    "K": (1.76, 0.035),
    "Mg": (1.18, 0.060),
    "Ca": (1.37, 0.060),
    "Zn": (1.10, 0.013),
    "Mn": (1.30, 0.013),
    "Fe": (1.30, 0.013),
    "Cu": (1.10, 0.013),
}

# fallback for unknown elements (carbon-like)
_DEFAULT = (1.90, 0.086)


def vdw_radius(element: str) -> float:
    """vdW radius (Å) for an element symbol (case-insensitive on 2nd char)."""
    return _VDW.get(_norm(element), _DEFAULT)[0]


def vdw_eps(element: str) -> float:
    """LJ well depth (kcal/mol) for an element symbol."""
    return _VDW.get(_norm(element), _DEFAULT)[1]


def _norm(element: str) -> str:
    """Normalize an element symbol, e.g. 'CL'/'cl' -> 'Cl', 'c' -> 'C'."""
    e = element.strip()
    if not e:
        return "C"
    return e[0].upper() + e[1:].lower()


# Coulomb constant in kcal·Å / (mol·e²); dielectric is 1.0 in Research.
COULOMB_K = 332.0636

# A clash is two atoms (1-4 or further) closer than this fraction of their
# optimal vdW distance (Hart, Ness & Read 1997, "Floating Algorithm" section).
CLASH_FRACTION = 0.75
