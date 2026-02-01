import numpy as np
import networkx as nx
import itertools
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


def check_angles(center_coord, neighbor_coords, target_angle, tol=15):
    """
    Helper to check if all angles between center and neighbors are within tolerance.
    """
    vectors = [n - center_coord for n in neighbor_coords]
    for v1, v2 in itertools.combinations(vectors, 2):
        ang = angle(v1, v2)
        if abs(ang - target_angle) > tol:
            return False
    return True


def identify_molecule(structure, indices, angle_tol=15):
    """
    Identify if a set of atomic indices corresponds to known molecules:
    CO2, H2, O2, NH3, CH4
    """
    species = [structure[i].specie.symbol for i in indices]
    comp = Counter(species)
    size = len(indices)

    # 1. H2 (Linear, 2 atoms)
    if size == 2 and comp == {"H": 2}:
        return "H2"

    # 2. O2 (Linear, 2 atoms)
    if size == 2 and comp == {"O": 2}:
        return "O2"

    # Unwrap coordinates for geometry checks on larger molecules
    coords = unwrap_molecule(structure, indices)

    # 3. CO2 (Linear, 3 atoms, C-O-C is not possible, it is O-C-O)
    if size == 3 and comp == {"C": 1, "O": 2}:
        c_idx = [i for i in indices if structure[i].specie.symbol == "C"][0]
        o_indices = [i for i in indices if structure[i].specie.symbol == "O"]
        
        # Check linearity O-C-O angle ~ 180
        if check_angles(coords[c_idx], [coords[i] for i in o_indices], 180, angle_tol):
            return "CO2"

    # 4. NH3 (Pyramidal, 4 atoms)
    if size == 4 and comp == {"N": 1, "H": 3}:
        n_idx = [i for i in indices if structure[i].specie.symbol == "N"][0]
        h_indices = [i for i in indices if structure[i].specie.symbol == "H"]
        
        # Check angles H-N-H ~ 107
        if check_angles(coords[n_idx], [coords[i] for i in h_indices], 107, angle_tol):
            return "NH3"

    # 5. CH4 (Tetrahedral, 5 atoms)
    if size == 5 and comp == {"C": 1, "H": 4}:
        c_idx = [i for i in indices if structure[i].specie.symbol == "C"][0]
        h_indices = [i for i in indices if structure[i].specie.symbol == "H"]
        
        # Check angles H-C-H ~ 109.5
        if check_angles(coords[c_idx], [coords[i] for i in h_indices], 109.5, angle_tol):
            return "CH4"

    return None


def find_molecules_in_cif(cif_file, angle_tol=15):
    """
    Main function: Find all known molecules in CIF (supporting cross-PBC)
    """
    # Load the crystal structure from the CIF file
    structure = Structure.from_file(cif_file)

    # Build a bond graph including PBC using CrystalNN strategy to determine connectivity
    sg = StructureGraph.with_local_env_strategy(
        structure, CrystalNN()
    )

    # Convert to an undirected graph for component analysis
    G = sg.graph.to_undirected()

    found_molecules = []

    # Iterate over connected components (individual molecules/clusters) in the graph
    for component in nx.connected_components(G):
        indices = list(component)
        
        mol_type = identify_molecule(structure, indices, angle_tol=angle_tol)
        
        if mol_type:
            found_molecules.append({
                "type": mol_type,
                "indices": indices
            })

    return found_molecules




if __name__ == "__main__":
    from pymatgen.core import Structure
    
    # Define an example CIF file path
    cif_file = "examples/CO2.cif"

    try:
        # Find molecules in the structure
        molecules = find_molecules_in_cif(cif_file)

        print(f"File: {cif_file}")
        print(f"Found {len(molecules)} molecule(s).")
        
        # Loop through found clusters and print details
        for i, mol in enumerate(molecules, 1):
            print(f"\nMolecule #{i} ({mol['type']})")
            for idx in mol['indices']:
                site = Structure.from_file(cif_file)[idx]
                print(f"  index {idx:4d}  {site.specie.symbol:2s}  {site.frac_coords}")
    except Exception as e:
        print(f"Could not run example: {e}")
        print("Please ensure 'examples/CO2.cif' exists.")
