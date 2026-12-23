"""Receptor preparation: parse a rigid-protein PDB into a docking-ready model.

The protein is rigid (Research docks into a fixed receptor), so prep is one-shot:
    1. Parse ATOM records (a light column parser — no Biopython element guessing).
    2. Keep only atoms within a cutoff sphere of the binding-site center, so the
       Monte-Carlo energy loop touches a few hundred atoms, not the whole protein.
    3. Assign element vdW params + a compact heavy-atom partial-charge model with
       the paper's *neutral charge groups* (charged groups neutralized by
       subtracting their mean per-atom charge).

Phase-1 limitation (documented in the plan): the crystal PDB has no hydrogens, so
charges are folded onto heavy atoms and polar-H placement is deferred to the
Outrank/H-bond phase. Coulomb is toggleable so the energy can run vdW-only.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from ..ff import params

# --- H-bond donor/acceptor classification (by PDB atom name) ---------------
# Shared with the Outrank rescorer. Backbone amide N donates; carbonyl O accepts.
BB_DONOR = {"N"}
BB_ACCEPTOR = {"O", "OXT"}
# side-chain (resname, atom) -> (is_donor, is_acceptor)
SIDECHAIN_HB: dict[tuple[str, str], tuple[bool, bool]] = {
    ("SER", "OG"): (True, True), ("THR", "OG1"): (True, True),
    ("TYR", "OH"): (True, True),
    ("ASP", "OD1"): (False, True), ("ASP", "OD2"): (False, True),
    ("GLU", "OE1"): (False, True), ("GLU", "OE2"): (False, True),
    ("ASN", "OD1"): (False, True), ("ASN", "ND2"): (True, False),
    ("GLN", "OE1"): (False, True), ("GLN", "NE2"): (True, False),
    ("LYS", "NZ"): (True, False),
    ("ARG", "NE"): (True, False), ("ARG", "NH1"): (True, False),
    ("ARG", "NH2"): (True, False),
    ("HIS", "ND1"): (True, True), ("HIS", "NE2"): (True, True),
    ("TRP", "NE1"): (True, False),
    ("CYS", "SG"): (True, True), ("MET", "SD"): (False, True),
}


def hbond_role(name: str, resname: str, element: str) -> tuple[bool, bool]:
    """(is_donor, is_acceptor) for a receptor atom from its PDB name/residue."""
    if name in BB_DONOR:
        return (True, False)
    if name in BB_ACCEPTOR:
        return (False, True)
    hit = SIDECHAIN_HB.get((resname, name))
    if hit is not None:
        return hit
    if element == "N":   # generic fallback: unlisted N donates, O accepts
        return (True, False)
    if element == "O":
        return (False, True)
    return (False, False)

# --- compact heavy-atom partial-charge model -------------------------------
# Charges with polar H folded into the heavy atom it bonds, so neutral groups
# sum ~0 without explicit hydrogens. Keyed by atom name; backbone applies to all
# residues. Anything not listed is treated as nonpolar (q = 0).
_BACKBONE = {
    "N": -0.144, "CA": 0.116, "C": 0.597, "O": -0.568, "OXT": -0.568,
}

# side-chain polar/charged atoms -> (charge, group-label). Atoms sharing a
# (residue-instance, group-label) form one charge group for neutralization.
_SIDECHAIN: dict[tuple[str, str], tuple[float, str]] = {
    # carboxylates (formal -1, neutralized)
    ("ASP", "CG"): (0.30, "coo"), ("ASP", "OD1"): (-0.65, "coo"),
    ("ASP", "OD2"): (-0.65, "coo"),
    ("GLU", "CD"): (0.30, "coo"), ("GLU", "OE1"): (-0.65, "coo"),
    ("GLU", "OE2"): (-0.65, "coo"),
    # lysine ammonium (formal +1, neutralized -> ~0; see limitation note)
    ("LYS", "NZ"): (1.00, "nh3"),
    # arginine guanidinium (formal +1, multi-atom keeps internal dipole)
    ("ARG", "CZ"): (0.64, "guan"), ("ARG", "NE"): (-0.10, "guan"),
    ("ARG", "NH1"): (0.23, "guan"), ("ARG", "NH2"): (0.23, "guan"),
    # histidine imidazole (neutral, donor/acceptor)
    ("HIS", "ND1"): (-0.35, "imid"), ("HIS", "NE2"): (-0.35, "imid"),
    ("HIS", "CE1"): (0.30, "imid"), ("HIS", "CG"): (0.10, "imid"),
    # hydroxyls / thiols (neutral polar)
    ("SER", "OG"): (-0.40, "oh"),
    ("THR", "OG1"): (-0.40, "oh"),
    ("TYR", "OH"): (-0.40, "oh"),
    ("CYS", "SG"): (-0.30, "sh"),
    ("MET", "SD"): (-0.20, "s"),
    # amides (neutral polar; carbonyl C balances carbonyl O, amide N ~0 w/o H)
    ("ASN", "CG"): (0.55, "amide"), ("ASN", "OD1"): (-0.55, "amide"),
    ("ASN", "ND2"): (0.0, "amide"),
    ("GLN", "CD"): (0.55, "amide"), ("GLN", "OE1"): (-0.55, "amide"),
    ("GLN", "NE2"): (0.0, "amide"),
    # tryptophan indole NH (donor)
    ("TRP", "NE1"): (-0.35, "indole"), ("TRP", "CD1"): (0.35, "indole"),
}

# groups whose formal net charge is nonzero -> neutralize by mean subtraction
_CHARGED_GROUPS = {"coo", "nh3", "guan"}


@dataclass
class ReceptorModel:
    coords: np.ndarray      # (M,3)
    elements: list[str]     # length M
    charges: np.ndarray     # (M,) partial charges, neutral groups applied
    vdw_r: np.ndarray       # (M,)
    vdw_eps: np.ndarray     # (M,)
    # H-bond chemistry (Phase 5 — explicit H-bonds in the energy).
    acceptor_idx: np.ndarray = field(            # acceptor heavy-atom indices
        default_factory=lambda: np.empty(0, dtype=int))
    donor_h_xyz: np.ndarray = field(             # placed donor-H coords (K,3)
        default_factory=lambda: np.empty((0, 3), dtype=float))
    donor_h_parent_xyz: np.ndarray = field(      # parent donor-heavy coords (K,3)
        default_factory=lambda: np.empty((0, 3), dtype=float))
    donor_noh_idx: np.ndarray = field(           # donor heavies with no placed H
        default_factory=lambda: np.empty(0, dtype=int))

    @property
    def n_atoms(self) -> int:
        return len(self.elements)


def prepare_receptor(pdb_path: str,
                     center: np.ndarray,
                     cutoff: float = 12.0,
                     include_hetatm: bool = False) -> ReceptorModel:
    """Parse `pdb_path`, keep atoms within `cutoff` Å of `center`, assign params.

    `cutoff` should be >= constraint radius + ligand extent + LJ cutoff so that
    every atom the ligand can reach is retained.
    """
    center = np.asarray(center, dtype=float)
    atoms = _parse_pdb(pdb_path, include_hetatm=include_hetatm)
    if not atoms:
        raise ValueError(f"no atoms parsed from {pdb_path}")

    # place backbone amide H on the FULL set (needs neighbours), then filter
    bb_h = _place_backbone_h(atoms)
    coords_all = np.array([a["xyz"] for a in atoms], dtype=float)
    keep = np.where(np.linalg.norm(coords_all - center, axis=1) <= cutoff)[0]
    if keep.size == 0:
        raise ValueError(
            f"no receptor atoms within {cutoff} Å of {center.tolist()}")
    atoms = [atoms[i] for i in keep]
    coords = coords_all[keep]

    elements = [a["element"] for a in atoms]
    vdw_r = np.array([params.vdw_radius(e) for e in elements], dtype=float)
    vdw_eps = np.array([params.vdw_eps(e) for e in elements], dtype=float)
    charges = _assign_charges(atoms)

    # H-bond donor/acceptor groups in the kept (local) index space
    acc, dh_xyz, dh_parent, d_noh = [], [], [], []
    for li, (g, a) in enumerate(zip(keep, atoms)):
        is_d, is_a = hbond_role(a["name"], a["resname"], a["element"])
        if is_a:
            acc.append(li)
        if is_d:
            if g in bb_h:
                dh_xyz.append(bb_h[g])
                dh_parent.append(coords[li])
            else:
                d_noh.append(li)

    return ReceptorModel(
        coords=coords, elements=elements, charges=charges,
        vdw_r=vdw_r, vdw_eps=vdw_eps,
        acceptor_idx=np.array(acc, dtype=int),
        donor_h_xyz=(np.array(dh_xyz, dtype=float)
                     if dh_xyz else np.empty((0, 3))),
        donor_h_parent_xyz=(np.array(dh_parent, dtype=float)
                            if dh_parent else np.empty((0, 3))),
        donor_noh_idx=np.array(d_noh, dtype=int),
    )


def _unit(v: np.ndarray) -> np.ndarray:
    n = np.linalg.norm(v)
    return v / n if n else v


def _place_backbone_h(atoms: list[dict]) -> dict[int, np.ndarray]:
    """Geometrically place the backbone amide H on each non-Pro residue.

    H sits ~1.01 Å from N, anti to the bisector of N-CA and N-C(prev) (trigonal-
    planar amide). Returns {global_atom_index_of_N: H_xyz}. The backbone amide is
    the dominant, geometrically-unambiguous protein H-bond donor; rotatable
    side-chain donors are left to the distance-only branch of the H-bond term.
    """
    by_res: dict[tuple, dict[str, int]] = {}
    for i, a in enumerate(atoms):
        by_res.setdefault((a["chain"], a["resseq"]), {})[a["name"]] = i
    out: dict[int, np.ndarray] = {}
    for i, a in enumerate(atoms):
        if a["name"] != "N" or a["resname"] == "PRO":
            continue
        try:
            prev = (a["chain"], str(int(a["resseq"]) - 1))
        except ValueError:
            continue
        ca = by_res.get((a["chain"], a["resseq"]), {}).get("CA")
        cprev = by_res.get(prev, {}).get("C")
        if ca is None or cprev is None:
            continue
        N = np.asarray(a["xyz"], dtype=float)
        d1 = _unit(np.asarray(atoms[ca]["xyz"], dtype=float) - N)
        d2 = _unit(np.asarray(atoms[cprev]["xyz"], dtype=float) - N)
        hdir = -_unit(d1 + d2)
        out[i] = N + 1.01 * hdir
    return out


def _parse_pdb(pdb_path: str, include_hetatm: bool) -> list[dict]:
    out: list[dict] = []
    rec_types = ("ATOM  ",) + (("HETATM",) if include_hetatm else ())
    with open(pdb_path) as f:
        for line in f:
            if not line.startswith(rec_types):
                continue
            altloc = line[16]
            if altloc not in (" ", "A"):  # take only the first altloc
                continue
            try:
                xyz = (float(line[30:38]), float(line[38:46]),
                       float(line[46:54]))
            except ValueError:
                continue
            name = line[12:16].strip()
            element = _element_of(line, name)
            if element == "H":          # skip any hydrogens present
                continue
            out.append({
                "name": name,
                "resname": line[17:20].strip(),
                "chain": line[21],
                "resseq": line[22:26].strip(),
                "element": element,
                "xyz": xyz,
            })
    return out


def _element_of(line: str, name: str) -> str:
    col = line[76:78].strip()
    if col:
        return col[0].upper() + col[1:].lower()
    # infer from atom name: strip leading digits, two-letter metals/halogens
    s = "".join(c for c in name if c.isalpha())
    if not s:
        return "C"
    two = s[:2].upper()
    if two in ("CL", "BR", "ZN", "MG", "FE", "MN", "NA", "CU", "SE"):
        return two[0] + two[1].lower()
    return s[0].upper()


def _assign_charges(atoms: list[dict]) -> np.ndarray:
    """Raw charge per atom, then neutralize charged groups (mean subtraction)."""
    n = len(atoms)
    q = np.zeros(n, dtype=float)
    # group key -> list of atom indices, for charged-group neutralization
    groups: dict[tuple, list[int]] = {}

    for idx, a in enumerate(atoms):
        nm, res = a["name"], a["resname"]
        if nm in _BACKBONE:
            q[idx] = _BACKBONE[nm]
            continue
        hit = _SIDECHAIN.get((res, nm))
        if hit is None:
            continue
        charge, label = hit
        q[idx] = charge
        key = (a["chain"], a["resseq"], label)
        groups.setdefault(key, []).append(idx)

    # Neutral charge groups: subtract the mean per-atom charge so charged groups
    # (carboxylate, ammonium, guanidinium) net to zero — kills long-range
    # electrostatics while preserving short-range H-bond character (the paper).
    for (chain, resseq, label), idxs in groups.items():
        if label in _CHARGED_GROUPS and idxs:
            q[idxs] -= q[idxs].mean()
    return q
