"""research_dock — a clean-room re-implementation of the *Research* molecular
docking program described in:

    Hart, T.N., Ness, S.R., Read, R.J. (1997). "Critical Evaluation of the
    Research Docking Program for the CASP2 Challenge."
    Proteins: Structure, Function, and Genetics, Suppl. 1:205-209.

The engine docks a flexible ligand into a rigid protein using multiple-start
Monte-Carlo simulated annealing over the ligand's translational, rotational and
torsional degrees of freedom, scored with a pairwise van der Waals + Coulomb
energy using neutralized charge groups.

Phase 1 (current) implements the core search + energy + clustering pipeline.
Later phases add the floating algorithm, conformer sets, and the Outrank rescorer.
"""

__version__ = "0.1.0"

from .dock import dock, DockResult  # noqa: E402,F401
