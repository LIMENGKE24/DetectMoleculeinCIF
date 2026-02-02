# Small Molecule Detector for Crystal Structures

![Python](https://img.shields.io/badge/Python-3.8%2B-blue)
![Pymatgen](https://img.shields.io/badge/Pymatgen-Latest-green)
![NetworkX](https://img.shields.io/badge/NetworkX-Latest-red)

A robust computational tool designed to automatically identify and extract small molecules (CO₂, H₂, O₂, NH₃, CH₄) within complex crystal structures (CIF files). This tool leverages graph theory and periodic boundary condition (PBC) aware vector mathematics to ensure accurate detection even when molecules are split across simulation box boundaries.

## 🧠 How It Works

1.  **Graph Construction**: The crystal structure is converted into a graph where atoms are nodes and bonds are edges.
2.  **Component Separation**: The graph is split into connected components (isolated clusters).
3.  **Identification**: Each cluster is analyzed:
    *   **Size & Composition**: Checks if the atom counts match known formulas (e.g. 1 N, 3 H).
    *   **Unwrapping**: Coordinates are reconstructed to a continuous frame to handle PBCs.
    *   **Geometry Check**: Bond angles are calculated and compared against standard molecular geometries.

<div align="center">

### Supported Molecules & Geometry Rules

| Molecule | Formula | Geometry Checked |
| :--- | :--- | :--- |
| **Carbon Dioxide** | CO₂ | Linear (~180°) |
| **Hydrogen** | H₂ | Diatomic (N/A) |
| **Oxygen** | O₂ | Diatomic (N/A) |
| **Ammonia** | NH₃ | Pyramidal (~107°) |
| **Methane** | CH₄ | Tetrahedral (~109.5°) |

</div>

## ✨ Features

- **PBC-Aware Detection**: Correctly identifies molecules "wrapped" around the periodic boundary conditions.
- **Graph-Based Analysis**: Uses `pymatgen` and `networkx` to build atomic connectivity graphs.
- **Geometric Validation**: Verifies candidates based on bond angles and elemental composition.
- **Automated Processing**: Simply input a `.cif` file and get a detailed report of all found molecules.

## 🛠️ Requirements

Ensure you have the following Python libraries installed:

- `numpy`
- `networkx`
- `pymatgen`
- `tqdm`

You can install them via pip:

```bash
pip install numpy networkx pymatgen tqdm
```

## 🚀 Usage

You can use the screening script to process a directory of CIF files.

1.  **Configure Settings**: Open `run_screening.py` and modify the **USER SETTINGS** section at the top:
    ```python
    INPUT_DIR = "./examples"               # Directory containing CIF files
    TARGET_MOLECULES = ["CO2", "NH3"]      # Molecules to filter for
    OUTPUT_DIR = "found_molecules"         # Directory to save matching files
    ```

2.  **Run the Screening**:
    ```bash
    python run_screening.py
    ```

3.  **View Output**:
    *   **Console**: Shows a progress bar and a final summary table.
    *   **Log File**: Check `screening_results.log` for detailed per-file results.
    *   **Output Directory**: `found_molecules/` will contain copies of all CIFs that matched your criteria.

### Using as a Python Module
You can also import the detection logic into your own scripts:

```python
from molecule_detector import find_molecules_in_cif

molecules = find_molecules_in_cif("structure.cif", angle_tol=15)
print(molecules)
# Output: [{'type': 'CO2', 'indices': [0, 1, 2]}, ...]
```

## 📄 License

This project is open source. Feel free to use and modify.
