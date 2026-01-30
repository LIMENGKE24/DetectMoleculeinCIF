import numpy as np
import networkx as nx
from collections import Counter

from pymatgen.core import Structure
from pymatgen.analysis.graphs import StructureGraph
from pymatgen.analysis.local_env import CrystalNN
from pymatgen.util.coord import pbc_shortest_vectors


def angle(v1, v2):
    # Flatten inputs to 1D arrays
    v1 = np.asarray(v1).reshape(3)
    v2 = np.asarray(v2).reshape(3)
    # Calculate cosine of the angle using dot product and magnitudes
    cosang = np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2))
    # Clip values to handle numerical errors to stay within valid arccos domain [-1, 1]
    cosang = np.clip(cosang, -1.0, 1.0)
    # Convert arc cosine result from radians to degrees
    return np.degrees(np.arccos(cosang))



def unwrap_molecule(structure, indices):
    """
    Unwrap the atomic coordinates of a molecule crossing PBC to the same reference frame
    Returns dict: index -> cartesian coord
    """
    lattice = structure.lattice
    # Pick the first atom as the reference point
    ref = indices[0]

    # Store the reference atom's coordinates
    coords = {ref: structure[ref].coords}

    # Iterate through the rest of the atoms in the molecule
    for i in indices[1:]:
        # Calculate the shortest vector from reference to current atom considering PBC
        vec, _ = pbc_shortest_vectors(
            lattice,
            structure[ref].frac_coords,
            structure[i].frac_coords,
            return_d2=True
        )
        # Reconstruct the current atom's position relative to the reference
        # This effectively "unwraps" the molecule so it appears connected in cartesian space
        coords[i] = coords[ref] + vec[0].reshape(3)

    return coords


def is_co2_cluster(structure, indices, angle_tol=10):
    """
    Determine if a set of atomic indices corresponds to CO2
    """
    # A CO2 molecule must have exactly 3 atoms
    if len(indices) != 3:
        return False

    # Get the chemical symbols for the atoms
    species = [structure[i].specie.symbol for i in indices]
    comp = Counter(species)

    # Composition criterion: Must have 1 Carbon and 2 Oxygens
    if comp != {"C": 1, "O": 2}:
        return False

    # Unwrap coordinates to handle PBC crossings for accurate geometric calculation
    coords = unwrap_molecule(structure, indices)

    # Find the indices for Carbon and Oxygen atoms
    c_idx = [i for i in indices if structure[i].specie.symbol == "C"][0]
    o_idx = [i for i in indices if structure[i].specie.symbol == "O"]

    # Calculate vectors from Carbon to each Oxygen
    v1 = coords[o_idx[0]] - coords[c_idx]
    v2 = coords[o_idx[1]] - coords[c_idx]

    # Calculate the angle formed by O-C-O
    ang = angle(v1, v2)

    # Geometric criterion: check if the angle is close to 180 degrees (linear)
    if abs(ang - 180) > angle_tol:
        return False

    return True


def find_co2_in_cif(cif_file):
    """
    Main function: Find all CO2 in CIF (supporting cross-PBC)
    """
    # Load the crystal structure from the CIF file
    structure = Structure.from_file(cif_file)

    # Build a bond graph including PBC using CrystalNN strategy to determine connectivity
    sg = StructureGraph.with_local_env_strategy(
        structure, CrystalNN()
    )

    # Convert to an undirected graph for component analysis
    G = sg.graph.to_undirected()

    co2_clusters = []

    # Iterate over connected components (individual molecules/clusters) in the graph
    for component in nx.connected_components(G):
        indices = list(component)

        # CO2 must be a finite, three-atom cluster
        if len(indices) != 3:
            continue

        # Check if this cluster satisfies CO2 criteria (composition and geometry)
        if is_co2_cluster(structure, indices):
            co2_clusters.append(indices)

    return co2_clusters


if __name__ == "__main__":
    # Define the input CIF file path
    cif_file = "AlHCOO3.cif"

    # Find CO2 molecules in the structure
    co2s = find_co2_in_cif(cif_file)

    print(f"Found {len(co2s)} CO2 molecule(s) (PBC-aware).")

    # Loop through found CO2 clusters and print their atom indices and symbols
    for i, inds in enumerate(co2s, 1):
        print(f"\nCO2 #{i}")
        for idx in inds:
            site = Structure.from_file(cif_file)[idx]
            print(f"  index {idx:4d}  {site.specie.symbol:2s}  {site.frac_coords}")