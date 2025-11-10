# Molecular Dynamics Simulation Workflow
# Please refer to my topol.top if you want.

## 1. Ligand Preparation
# Sort bonds in ligand MOL2 file
perl sort_mol2_bonds.pl ligand.mol2 ligand_fix.mol2

# Generate GROMACS topology files for ligand
acpype -i ligand_fix.mol2

## 2. Protein Preparation
# Convert PDB to GROMACS format
gmx pdb2gmx -f protein.pdb -o protein_processed.gro -ignh

## 3. System Setup
# Create simulation box
gmx editconf -f complex.gro -o boxed.gro -c -d 1.2 -bt cubic

# Add water molecules
gmx solvate -cp boxed.gro -cs spc216.gro -o solvated.gro -p topol.top

# Prepare for ion addition
gmx grompp -f ions.mdp -c solvated.gro -p topol.top -o ions.tpr

# Add ions to neutralize the system
gmx genion -s ions.tpr -o solvated_ions.gro -p topol.top -pname NA -nname CL -neutral

## 4. Energy Minimization
# Prepare energy minimization run
gmx grompp -f em.mdp -c solvated_ions.gro -p topol.top -o em.tpr
# Run energy minimization
gmx mdrun -v -deffnm em

## 5. Ligand Position Restraints
# Create index group for ligand heavy atoms
gmx make_ndx -f ligand_fix.acpype/ligand_fix_GMX.gro -o index_ligand_fix_GMX.ndx

# Generate position restraint file for ligand
gmx genrestr -f ligand_fix.acpype/ligand_fix_GMX.gro -n index_ligand_fix_GMX.ndx -o posre_ligand_fix_GMX.itp -fc 1000 1000 1000

## 6. Index File Creation
# Create index file for protein, ligand, and Mn
gmx make_ndx -f em.gro -o index.ndx

## 7. Equilibration
# NVT equilibration (constant volume, constant temperature)
gmx grompp -f nvt.mdp -c em.gro -r em.gro -p topol.top -n index.ndx -o nvt.tpr
gmx mdrun -deffnm nvt -v

# NPT equilibration (constant pressure, constant temperature)
gmx grompp -f npt.mdp -c nvt.gro -t nvt.cpt -r nvt.gro -p topol.top -n index.ndx -o npt.tpr
gmx mdrun -deffnm npt -v

## 8. Production MD Run
# Run production molecular dynamics simulation
gmx grompp -f md.mdp -c npt.gro -t npt.cpt -p topol.top -n index.ndx -o md_0_10.tpr
gmx mdrun -deffnm md_0_10 -v

## 9. Trajectory Conversion and Analysis
# Create index group for protein-ligand-Mn complex
gmx make_ndx -f md_0_10.gro -n index.ndx

# Convert trajectory: make molecules whole across periodic boundaries
gmx trjconv -s md_0_10.tpr -f md_0_10.xtc -o md_0_10_whole.xtc -n index.ndx -pbc whole

# Convert trajectory: cluster molecules to avoid jumps
gmx trjconv -s md_0_10.tpr -f md_0_10_whole.xtc -o md_0_10_whole_cluster.xtc -n index.ndx -pbc cluster

# Convert trajectory: center and make compact unit cell
gmx trjconv -s md_0_10.tpr -f md_0_10_whole_cluster.xtc -o md_0_10_whole_cluster_center.xtc -n index.ndx -pbc mol -ur compact -center

# Convert trajectory: final processing with centering and fitting
gmx trjconv -s md_0_10.tpr -f md_0_10_whole_cluster_center.xtc -o md_0_10_complete.xtc -n index.ndx -center -fit rot+trans
