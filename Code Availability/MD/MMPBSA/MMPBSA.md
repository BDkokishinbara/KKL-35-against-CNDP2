# MMPBSA Analysis

## 1. Input File Creation
# Create input file for MM-PBSA decomposition analysis
gmx_MMPBSA --create_input pb decomp

## 2. MM-PBSA Calculation
# Run MM-PBSA decomposition analysis
gmx_MMPBSA -O -i mmpbsa.in -cs md_0_10.tpr -ct md_0_10_complete.xtc -ci index.ndx -cg 1 13 -cp topol.top -o MMPBSA_decomp.dat -eo MMPBSA_decomp.csv

## 3. Plotting
# Use Python scripts in the same folder for plotting
