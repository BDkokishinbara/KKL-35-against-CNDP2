# RMSD, RMSF, Radius of Gyration, and Hydrogen Bond Analysis

## 1. Index File Creation
# Create index group for ligand's heavy atoms
gmx make_ndx -f md_0_10.gro -n index.ndx

## 2. RMSD Analysis
# Calculate root mean square deviation (select C-alpha and ligand's heavy atoms)
gmx rms -s md_0_10.tpr -f md_0_10_center.xtc -n index.ndx -tu ns -o rmsd.xvg

## 3. RMSF Analysis
# Calculate root mean square fluctuation (select C-alpha atoms)
gmx rmsf -s md_0_10.tpr -f md_0_10_center.xtc -o rmsf.xvg -res

## 4. Radius of Gyration Analysis
# Calculate radius of gyration (select protein)
gmx gyrate -s md_0_10.tpr -f md_0_10_center.xtc -o gyrate.xvg

## 5. Hydrogen Bond Analysis
# Calculate hydrogen bonds (select protein and ligand)
gmx hbond-legacy -s md_0_10.tpr -f md_0_10_center.xtc -num hydrogen-bonds.xvg -tu ns


# Use python scripts in the same folder for plotting