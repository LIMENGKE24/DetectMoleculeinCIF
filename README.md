# Small Molecule Detector for Crystal Structures

![Python](https://img.shields.io/badge/Python-3.8%2B-blue)
![Pymatgen](https://img.shields.io/badge/Pymatgen-Latest-green)
![NetworkX](https://img.shields.io/badge/NetworkX-Latest-red)

A robust computational tool designed to automatically identify and extract small molecules (CO₂, H₂, O₂, NH₃, CH₄) within complex crystal structures (CIF files). This tool leverages graph theory and periodic boundary condition (PBC) aware vector mathematics to ensure accurate detection even when molecules are split across simulation box boundaries.

## 🌟 Supported Molecules

| Molecule | Formula | Geometry Checked |
| :--- | :--- | :--- |
| **Carbon Dioxide** | CO₂ | Linear (~180°) |
| **Hydrogen** | H₂ | Diatomic (N/A) |
| **Oxygen** | O₂ | Diatomic (N/A) |
| **Ammonia** | NH₃ | Pyramidal (~107°) |
| **Methane** | CH₄ | Tetrahedral (~109.5°) |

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

You can install them via pip:

```bash
pip install numpy networkx pymatgen
```

## 🚀 Usage

1.  **Prepare your Structure**: Place your `.cif` file in the directory (e.g., `structure.cif`).
2.  **Run the Script**:

    ```bash
    python detect_molecules.py
    ```

3.  **View Results**:
    The script will output the number of found molecules by type and the specific atomic indices and coordinates for each.

    ```text
    Found 5 molecule(s) (PBC-aware).
    Summary:
      - CO2: 2
      - NH3: 3

    Molecule #1 (CO2)
      index   42  O   [0.12 0.45 0.78]
      index   15  C   [0.15 0.50 0.80]
      ...
    ```

## 🧠 How It Works

1.  **Graph Construction**: The crystal structure is converted into a graph where atoms are nodes and bonds are edges.
2.  **Component Separation**: The graph is split into connected components (isolated clusters).
3.  **Identification**: Each cluster is analyzed:
    *   **Size & Composition**: Checks if the atom counts match known formulas (e.g. 1 N, 3 H).
    *   **Unwrapping**: Coordinates are reconstructed to a continuous frame to handle PBCs.
    *   **Geometry Check**: Bond angles are calculated and compared against standard molecular geometries (e.g. ~109.5° for CH₄).

## 📄 License

This project is open source. Feel free to use and modify.
