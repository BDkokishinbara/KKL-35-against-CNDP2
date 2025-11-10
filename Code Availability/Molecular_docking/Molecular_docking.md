# Molecular Docking

This document describes the procedure for performing molecular docking using smina.

## Prerequisites

- smina (executable)
- Receptor structure file (PDB format)
- Ligand structure files (SDF format, prepared using `Compounds_preparation.md`)
- Configuration file (`config.txt`)

## Step 1: Create Output Directory

Create a directory to store docking results.

```bash
mkdir -p docking_results
```

## Step 2: Run Docking

Execute smina docking for all SDF files in the current directory.

```bash
for i in *.sdf; do
    echo "Docking $i..."
    smina -r protein.pdb -l "$i" --config config.txt -o "docking_results/${i%.sdf}_docked.sdf" --log "docking_results/${i%.sdf}_log.txt" --scoring vina
done
```

### Command Parameters

- `-r protein.pdb`: Receptor structure file (PDB format)
- `-l "$i"`: Ligand structure file (SDF format)
- `--config config.txt`: Configuration file containing docking parameters
- `-o "docking_results/${i%.sdf}_docked.sdf"`: Output file for docked poses
- `--log "docking_results/${i%.sdf}_log.txt"`: Log file containing docking scores
- `--scoring vina`: Use Vina scoring function

## Configuration File (config.txt)

The configuration file should contain the following parameters:

```
center_x = 18.82
center_y = 108.45
center_z = 39.05

size_x = 15
size_y = 15
size_z = 15

exhaustiveness = 8
num_modes = 9
energy_range = 3
```

### Parameter Descriptions

- `center_x, center_y, center_z`: Center coordinates of the binding site (Å)
- `size_x, size_y, size_z`: Size of the search space (Å)
- `exhaustiveness`: Search exhaustiveness (higher values = more thorough search, but slower)
- `num_modes`: Number of binding modes to generate
- `energy_range`: Maximum energy difference between the best and worst binding modes (kcal/mol)

## Output Files

After docking, the following files will be generated in the `docking_results/` directory:

- `*_docked.sdf`: Docked poses for each compound
- `*_log.txt`: Docking scores and detailed information for each compound

## Notes

- Ensure that the receptor file (`2i78_no_lig.pdb`) is in the same directory or provide the correct path
- The configuration file (`config.txt`) should be in the current working directory
- Docking results can be analyzed using `sorting_docking_result.ipynb` to rank compounds by binding energy
