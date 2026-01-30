# CO2 Detector for Crystal Structures by Graph

![Python](https://img.shields.io/badge/Python-3.8%2B-blue)
![Pymatgen](https://img.shields.io/badge/Pymatgen-Latest-green)
![NetworkX](https://img.shields.io/badge/NetworkX-Latest-red)

A robust computational tool designed to automatically identify and extract Carbon Dioxide (CO₂) molecules within complex crystal structures (CIF files). This tool leverages graph theory and periodic boundary condition (PBC) aware vector mathematics to ensure accurate detection even when molecules are split across simulation box boundaries.

## 🌟 Features

- **PBC-Aware Detection**: Correctly identifies molecules "wrapped" around the periodic boundary conditions.
- **Graph-Based Analysis**: Uses `pymatgen` and `networkx` to build atomic connectivity graphs.
- **Geometric Validation**: Verifies candidates based on bond angles (~180° for linear CO₂) and composition (1 C, 2 O).
- **Automated Processing**: Simply input a `.cif` file and get a report of all found CO₂ clusters.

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

1.  **Prepare your Structure**: Place your `.cif` file in the directory (e.g., `AlHCOO3.cif`).
2.  **Run the Script**:

    ```bash
    python detect_CO2.py
    ```

3.  **View Results**:
    The script will output the number of found molecules and the specific atomic indices and coordinates for each.

    ```text
    Found 2 CO2 molecule(s) (PBC-aware).

    CO2 #1
      index   42  O   [0.12 0.45 0.78]
      index   15  C   [0.15 0.50 0.80]
      ...
    ```

## 🧠 How It Works

1.  **Graph Construction**: The crystal structure is converted into a graph where atoms are nodes and bonds are edges using `CrystalNN`.
2.  **Component Separation**: The graph is split into connected components (isolated clusters).
3.  **Filtering**: Each cluster is evaluated:
    *   **Size Check**: Must contain exactly 3 atoms.
    *   **Composition Check**: Must contain 1 Carbon and 2 Oxygens.
    *   **Unwrapping**: Coordinates are reconstructed to a continuous frame to handle PBCs.
    *   **Geometry Check**: The O-C-O bond angle is calculated; candidates deviating significantly from 180° are rejected.

## 📄 License

This project is open source. Feel free to use and modify.
