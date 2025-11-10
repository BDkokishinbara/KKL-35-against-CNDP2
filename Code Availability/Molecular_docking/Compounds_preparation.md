# Compound Preparation

This document describes the steps for preparing compound structures for molecular docking using Open Babel and obminimize.

## Prerequisites

- Open Babel (obabel)
- obminimize
- GNU parallel (for parallel processing)

## Step 1: Add Hydrogens

Add hydrogens to all SDF files in the current directory.

```bash
for i in *.sdf; do obabel $i -O $i -h; done
```

## Step 2: Assign Partial Charges (Gasteiger Charges)

Assign Gasteiger partial charges to all compounds.

```bash
for i in *.sdf; do obabel "$i" -O "$i" --partialcharge gasteiger; done
```

## Step 3: Generate 3D Coordinates

### Simple Approach (for small datasets)

Generate 3D coordinates for all SDF files.

```bash
for i in *.sdf; do obabel $i -O $i --gen3d; done
```

### Parallel Processing with Timeout (Recommended for large datasets)

The simple approach above may take too long for some compounds. Use the following parallel processing approach with timeout handling:

```bash
ls *.sdf | parallel -j $(nproc) '
    file="{}"
    echo "Processing $file ..."

    # Step 1: Standard 3D conversion (max 10 minutes)
    timeout 600 obabel "$file" -O "$file" --gen3d
    if [ $? -eq 0 ]; then
        echo "Standard --gen3d completed for $file"
        exit 0
    fi

    echo "Timeout! Switching to --gen3d=fast for $file"

    # Step 2: Fast 3D conversion (max 10 minutes)
    timeout 600 obabel "$file" -O "$file" --gen3d=fast
    if [ $? -eq 0 ]; then
        echo "--gen3d=fast completed for $file"
        exit 0
    fi

    echo "Timeout! Switching to 2D-to-3D approach for $file"

    # Step 3: 2D to 3D conversion (max 10 minutes)
    obabel "$file" -O "2d_$file" --gen2d
    timeout 600 obabel "2d_$file" -O "$file" --gen3d=fast
    if [ $? -eq 0 ]; then
        echo "2D to 3D conversion completed for $file"
        exit 0
    fi

    echo "Timeout! Skipping stereochemistry processing for $file"

    # Step 4: Skip stereochemistry information
    obabel "$file" -O "$file" --gen3d=fast --ignore-stereo
    echo "Final fallback used for $file"
'
```

**Note:** This parallel approach processes files with multiple fallback strategies:
1. Standard 3D generation (10 min timeout)
2. Fast 3D generation (10 min timeout)
3. 2D to 3D conversion (10 min timeout)
4. Fast 3D generation with stereochemistry skipped (final fallback)

## Step 4: Energy Minimization

Perform energy minimization using MMFF94 force field with up to 1000 iterations.

```bash
for i in *.sdf; do obminimize -ff MMFF94 -n 1000 $i; done
```

## Notes

- The parallel processing approach is recommended for large compound libraries to handle timeouts gracefully
- Each compound will be processed with up to 4 different strategies if the previous one times out
- Energy minimization helps optimize the 3D structure for docking calculations
