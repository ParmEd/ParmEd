"""
A module for efficiently building a pairlist with memory and CPU cost O(N)
"""
from collections import defaultdict
import numpy as np

def find_atom_pairs(struct, dist, subset=None):
    """ Finds all pairs of atoms in a structure within a requested distance

    Parameters
    ----------
    struct : :class:`parmed.structure.Structure`
        The structure for which to find all atom pairs
    dist : float
        The maximum distance between identified pairs. No pairs separated by
        less than dist will be omitted, although some pairs greater than dist
        will be identified.
    subset : set of Atom, optional
        If specified, the pairlist will be built *only* considering these atoms

    Returns
    -------
    pairs : list of set of Atom
        The list of set of atoms that may be pairs

    Raises
    ------
    ValueError if ``struct`` does not have any coordinates.

    Notes
    -----
    This function does not do anything with periodic boundary conditions.
    """
    coords = struct.coordinates
    if coords is None:
        raise ValueError('Cannot find pairlist without coordinates')
    if subset is None:
        subset = set(struct.atoms)
    queries = enumerate(struct.atoms)
    return [partners for _, partners in _iter_atom_pairs(coords, dist, queries, subset)]


def _iter_atom_pairs(coords, dist, queries, candidates):
    """Yield partners for each (coordinate row, atom) query."""
    # Find voxel assignments for each atom -- need to move enclosing box so
    # origin is at lower left
    voxels = np.array((coords - coords.min(axis=0)) / dist, dtype=int)
    atom_voxel_map = defaultdict(set)
    for a in candidates:
        atom_voxel_map[tuple(voxels[a.idx])].add(a)
    for i, atom in queries:
        x, y, z = voxels[i]
        partners = set()
        for ii in range(-1, 2):
            for jj in range(-1, 2):
                for kk in range(-1, 2):
                    tup = (x + ii, y + jj, z + kk)
                    if tup in atom_voxel_map:
                        partners |= atom_voxel_map[tup]
        partners.discard(atom)
        yield atom, partners
