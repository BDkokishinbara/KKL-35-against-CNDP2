#!/usr/bin/env python3
"""
Protein-ligand interaction analysis tool using PLIP
Extracts frames from GROMACS trajectory, analyzes interactions with PLIP, and lists amino acid residues

Usage:
python plip_interaction_analyzer.py -t md_0_10.tpr -x md_0_10_complete.xtc -s 0 -e 100 -i 10

Arguments:
-t, --tpr: Path to TPR file (default: md_0_10.tpr)
-x, --xtc: Path to XTC file (default: md_0_10_complete.xtc)
-s, --start: Start frame (default: 0)
-e, --end: End frame (default: 100)
-i, --interval: Frame interval (default: 10)
-o, --output: Output directory (default: plip_analysis)
"""

import os
import sys
import subprocess
import argparse
import pandas as pd
import numpy as np
from collections import defaultdict, Counter
import xml.etree.ElementTree as ET
import json
import tempfile
import shutil

class PLIPInteractionAnalyzer:
    def __init__(self, tpr_file, xtc_file, start_frame=0, end_frame=100, interval=10, output_dir="plip_analysis"):
        """
        Initialize the analyzer
        
        Args:
            tpr_file: Path to TPR file
            xtc_file: Path to XTC file
            start_frame: Start frame
            end_frame: End frame
            interval: Frame interval
            output_dir: Output directory
        """
        # Store input files, analysis range, output destination, etc. as instance variables
        self.tpr_file = tpr_file
        self.xtc_file = xtc_file
        self.start_frame = start_frame
        self.end_frame = end_frame
        self.interval = interval
        self.output_dir = output_dir
        self.frame_dir = os.path.join(output_dir, "extracted_frames")
        self.plip_dir = os.path.join(output_dir, "plip_results")
        # Additional: Directory and flag for PyMOL session output
        self.pse_dir = os.path.join(output_dir, "pse_sessions")
        self.export_pse = True
        # Additional: Target ligand/metal specification and extraction mode
        self.target_ligand_hetids = {"UNK", "MN"}
        self.target_ligand_longnames = set()
        self.metal_only = False
        
    def check_dependencies(self):
        """Check required dependencies"""
        print("Checking dependencies...")
        
        # Check GROMACS
        try:
            result = subprocess.run(['gmx_mpi', '--version'], 
                                  capture_output=True, text=True, check=True)
            print("✓ GROMACS found")
        except (subprocess.CalledProcessError, FileNotFoundError):
            print("✗ GROMACS (gmx_mpi) not found")
            return False
        
        # Check PLIP
        try:
            result = subprocess.run(['plip', '--version'], 
                                  capture_output=True, text=True, check=True)
            print("✓ PLIP found")
        except (subprocess.CalledProcessError, FileNotFoundError):
            # PLIP returns error code 2 with --version, but it works
            try:
                result = subprocess.run(['plip', '--help'], 
                                      capture_output=True, text=True, check=False)
                if result.returncode in [0, 2]:  # If help is displayed, it works
                    print("✓ PLIP found")
                else:
                    print("✗ PLIP not found")
                    return False
            except FileNotFoundError:
                print("✗ PLIP not found")
                return False
        
        # Check PyMOL (only if .pse output is desired)
        if getattr(self, 'export_pse', False):
            if shutil.which('pymol') is None:
                print("! Warning: PyMOL not found. PyMOL session (.pse) output will be disabled.")
                self.export_pse = False
            else:
                print("✓ PyMOL found (enabling .pse output)")

        # Check existence of input files used in the analysis
        # File existence check
        if not os.path.exists(self.tpr_file):
            print(f"✗ TPR file not found: {self.tpr_file}")
            return False
        
        if not os.path.exists(self.xtc_file):
            print(f"✗ XTC file not found: {self.xtc_file}")
            return False
        
        print("✓ All dependencies are satisfied")
        return True
    
    def extract_frames(self):
        """Extract frames from the specified range and convert to PDB files"""
        print(f"\nStarting frame extraction...")
        print(f"TPR file: {self.tpr_file}")
        print(f"XTC file: {self.xtc_file}")
        print(f"Frame range: {self.start_frame} - {self.end_frame} (interval: {self.interval})")
        
        # Example: start=0, end=100, interval=10 → [0, 10, 20, ... , 100]
        # Generate list of frame numbers
        frame_numbers = list(range(self.start_frame, self.end_frame + 1, self.interval))
        
        print(f"Frames to extract: {frame_numbers}")
        print(f"Total number of frames: {len(frame_numbers)}")
        
        # Create output directory
        os.makedirs(self.frame_dir, exist_ok=True)
        
        success_count = 0
        for i, frame_num in enumerate(frame_numbers):
            print(f"Processing frame {frame_num}... ({i+1}/{len(frame_numbers)})")
            
            # Use gmx_mpi trjconv to write coordinates at specified time in PDB format
            # -dump specifies time in ps (picoseconds) (in this system, frame number = time step)
            # Execute GROMACS trjconv command
            cmd = [
                "gmx_mpi", "trjconv",
                "-s", self.tpr_file,
                "-f", self.xtc_file,
                "-dump", str(frame_num),
                "-o", f"{self.frame_dir}/frame_{frame_num:05d}.pdb"
            ]
            
            try:
                result = subprocess.run(
                    cmd,
                    input="0\n",  # Group selection via stdin. "0" = entire system (System)
                    text=True,
                    capture_output=True,
                    check=True
                )
                print(f"  ✓ Frame {frame_num} extraction completed")
                success_count += 1
            except subprocess.CalledProcessError as e:
                print(f"  ✗ Error: Failed to extract frame {frame_num}")
                print(f"    Error message: {e.stderr}")
                continue
        
        print(f"\nFrame extraction completed! Success: {success_count}/{len(frame_numbers)}")
        return success_count > 0
    
    def run_plip_analysis(self):
        """Run interaction analysis with PLIP"""
        print(f"\nStarting PLIP analysis...")
        
        if not os.path.exists(self.frame_dir):
            print(f"Error: Frame directory not found: {self.frame_dir}")
            return False
        
        # Create PLIP output directory
        os.makedirs(self.plip_dir, exist_ok=True)
        # Additional: Directory for storing .pse files
        if self.export_pse:
            os.makedirs(self.pse_dir, exist_ok=True)
        
        # Get frame files
        frame_files = sorted([f for f in os.listdir(self.frame_dir) if f.endswith('.pdb')])
        
        print(f"Total number of frames: {len(frame_files)}")
        print("=" * 50)
        
        success_count = 0
        for i, frame_file in enumerate(frame_files):
            frame_path = os.path.join(self.frame_dir, frame_file)
            frame_num = int(frame_file.split('_')[1].split('.')[0])
            
            print(f"PLIP analysis: {frame_file} ({i+1}/{len(frame_files)})")
            
            # -x enables XML output. --name specifies output filename prefix
            # Execute PLIP command
            output_name = f"frame_{frame_num:05d}"
            cmd = [
                "plip",
                "-f", frame_path,
                "-o", self.plip_dir,
                "--name", output_name,
                "-x",
                "-v"
            ]
            # Additional: Enable PyMOL session (.pse) generation
            if self.export_pse:
                cmd.append("--pymol")
            
            try:
                result = subprocess.run(
                    cmd,
                    capture_output=True,
                    text=True,
                    check=True
                )
                print(f"  ✓ PLIP analysis for frame {frame_num} completed")
                success_count += 1
                # Additional: Move generated .pse to designated directory
                if self.export_pse:
                    try:
                        for f in os.listdir(self.plip_dir):
                            if f.startswith(output_name) and f.endswith('.pse'):
                                src = os.path.join(self.plip_dir, f)
                                dst = os.path.join(self.pse_dir, f)
                                os.replace(src, dst)
                                print(f"    → PyMOL session saved: {dst}")
                    except Exception as move_err:
                        print(f"    Warning: Problem occurred while moving .pse: {move_err}")
            except subprocess.CalledProcessError as e:
                # If --pymol error due to PyMOL not installed, retry without --pymol
                if self.export_pse and "PyMOL is required for the --pics and --pymol option" in (e.stderr or ""):
                    print("    Warning: PyMOL not detected, disabling .pse output and retrying...")
                    self.export_pse = False
                    retry_cmd = [c for c in cmd if c != "--pymol"]
                    try:
                        result = subprocess.run(
                            retry_cmd,
                            capture_output=True,
                            text=True,
                            check=True
                        )
                        print(f"  ✓ PLIP analysis for frame {frame_num} completed (without .pse)")
                        success_count += 1
                    except subprocess.CalledProcessError as e2:
                        print(f"  ✗ Error: PLIP analysis for frame {frame_num} failed (retry also failed)")
                        print(f"    Error message: {e2.stderr}")
                        continue
                else:
                    print(f"  ✗ Error: PLIP analysis for frame {frame_num} failed")
                    print(f"    Error message: {e.stderr}")
                    continue
        
        print(f"\nPLIP analysis completed! Success: {success_count}/{len(frame_files)}")
        return success_count > 0
    
    def parse_plip_xml(self, xml_file):
        """Parse PLIP XML file and extract interaction information"""
        interactions = []
        
        try:
            tree = ET.parse(xml_file)
            root = tree.getroot()
            
            # Traverse each binding site in XML
            # Only process those with has_interactions="True"
            bindingsites = root.findall('bindingsite')
            print(f"    Debug: Found {len(bindingsites)} bindingsites")
            
            for i, bindingsite in enumerate(bindingsites):
                has_interactions = bindingsite.get('has_interactions')
                print(f"    Debug: Bindingsite {i+1}, has_interactions={has_interactions}")
                
                if has_interactions != 'True':
                    # Skip sites with no interactions
                    print(f"    Debug: Skipping bindingsite {i+1} (no interactions)")
                    continue
                
                # Filter by target ligand/metal
                identifiers = bindingsite.find('identifiers')
                hetid = identifiers.find('hetid').text if identifiers is not None and identifiers.find('hetid') is not None else ''
                longname = identifiers.find('longname').text if identifiers is not None and identifiers.find('longname') is not None else ''

                if self.target_ligand_hetids and hetid not in self.target_ligand_hetids and (not self.target_ligand_longnames or longname not in self.target_ligand_longnames):
                    print(f"    Debug: Skipping bindingsite {i+1} (not in target ligands, hetid={hetid}, longname={longname})")
                    continue

                print(f"    Debug: Processing bindingsite {i+1}")
                
                # Parse each interaction type
                interaction_types = [
                    'hydrophobic_interactions',
                    'hydrogen_bonds',
                    'pi_stacks',
                    'pi_cation_interactions',
                    'salt_bridges',
                    'water_bridges',
                    'metal_complexes',
                    'halogen_bonds'
                ]
                
                for interaction_type in interaction_types:
                    # Skip non-metal interactions when in metal-only extraction mode
                    if self.metal_only and interaction_type != 'metal_complexes':
                        continue
                    interactions_section = bindingsite.find(interaction_type)
                    print(f"    Debug: {interaction_type} - section found: {interactions_section is not None}, length: {len(interactions_section) if interactions_section is not None else 'N/A'}")
                    if interactions_section is not None and len(interactions_section) > 0:
                        print(f"    Debug: Processing {interaction_type} with {len(interactions_section)} children")
                        # Get interaction element name
                        if interaction_type == 'pi_stacks':
                            element_name = 'pi_stack'
                        elif interaction_type == 'pi_cation_interactions':
                            element_name = 'pi_cation_interaction'
                        elif interaction_type == 'salt_bridges':
                            element_name = 'salt_bridge'
                        elif interaction_type == 'water_bridges':
                            element_name = 'water_bridge'
                        elif interaction_type == 'metal_complexes':
                            element_name = 'metal_complex'
                        elif interaction_type == 'halogen_bonds':
                            element_name = 'halogen_bond'
                        else:
                            element_name = interaction_type[:-1]  # Remove trailing 's'
                        
                        interactions_found = interactions_section.findall(element_name)
                        print(f"    Debug: {interaction_type} -> {element_name}, found {len(interactions_found)} interactions")
                        
                        for interaction in interactions_found:
                            interaction_data = self.extract_interaction_data(interaction, interaction_type)
                            if interaction_data:
                                interactions.append(interaction_data)
                                print(f"    Debug: Successfully extracted {interaction_type} data")
                            else:
                                print(f"    Debug: Failed to extract {interaction_type} data from {interaction.tag}")
                    else:
                        if interactions_section is not None:
                            print(f"    Debug: {interaction_type} section found but empty")
                        else:
                            print(f"    Debug: No {interaction_type} section found")
        
        except ET.ParseError as e:
            print(f"XML parsing error: {e}")
        except Exception as e:
            print(f"File reading error: {e}")
        
        return interactions
    
    def extract_interaction_data(self, interaction, interaction_type):
        """Extract individual interaction data"""
        try:
            # Extract data according to PLIP XML structure
            # Typical element names:
            #   resnr, restype, reschain  → Protein side residue information
            #   resnr_lig, restype_lig, reschain_lig → Ligand side information
            protein_resid = interaction.find('resnr')
            protein_resname = interaction.find('restype')
            protein_chain = interaction.find('reschain')
            
            ligand_resid = interaction.find('resnr_lig')
            ligand_resname = interaction.find('restype_lig')
            ligand_chain = interaction.find('reschain_lig')
            
            if protein_resid is None or protein_resname is None:
                return None
            
            # Detailed interaction information (including chain information)
            ligand_chain_txt = ligand_chain.text if ligand_chain is not None else ''
            ligand_resid_txt = ligand_resid.text if ligand_resid is not None else ''
            ligand_resname_txt = ligand_resname.text if ligand_resname is not None else ''
            protein_chain_txt = protein_chain.text if protein_chain is not None else ''
            protein_resid_txt = protein_resid.text if protein_resid is not None else ''
            protein_resname_txt = protein_resname.text if protein_resname is not None else ''

            interaction_data = {
                'interaction_type': interaction_type,
                'ligand_chain': ligand_chain_txt,
                'ligand_resid': ligand_resid_txt,
                'ligand_resname': ligand_resname_txt,
                'ligand_label': f"{ligand_resname_txt} {ligand_resid_txt} ({ligand_chain_txt})".strip(),
                'protein_chain': protein_chain_txt,
                'protein_resid': protein_resid_txt,
                'protein_resname': protein_resname_txt,
                'protein_residue': f"{protein_resname_txt}{protein_resid_txt}",
                'protein_residue_chain': f"{protein_resname_txt}{protein_resid_txt} ({protein_chain_txt})".strip(),
                'distance': self.get_distance(interaction),
                'angle': self.get_angle(interaction),
                'energy': self.get_energy(interaction)
            }
            
            return interaction_data
        
        except Exception as e:
            print(f"Interaction data extraction error: {e}")
            return None
    
    def get_distance(self, interaction):
        """Get distance information"""
        # In PLIP XML, distance element names may differ depending on interaction type
        distance_elem = interaction.find('dist') or interaction.find('distance') or interaction.find('dist_h-a') or interaction.find('dist_d-a')
        if distance_elem is not None:
            try:
                return float(distance_elem.text)
            except (ValueError, TypeError):
                return None
        return None
    
    def get_angle(self, interaction):
        """Get angle information"""
        angle_elem = interaction.find('angle') or interaction.find('ang')
        if angle_elem is not None:
            try:
                return float(angle_elem.text)
            except (ValueError, TypeError):
                return None
        return None
    
    def get_energy(self, interaction):
        """Get energy information"""
        energy_elem = interaction.find('energy') or interaction.find('en')
        if energy_elem is not None:
            try:
                return float(energy_elem.text)
            except (ValueError, TypeError):
                return None
        return None
    
    def analyze_all_plip_results(self):
        """Analyze all PLIP results"""
        print(f"\nStarting PLIP result analysis...")
        
        if not os.path.exists(self.plip_dir):
            print(f"Error: PLIP results directory not found: {self.plip_dir}")
            return None
        
        all_interactions = []
        # Collect target XML files (PLIP output for each frame)
        xml_files = [f for f in os.listdir(self.plip_dir) if f.endswith('.xml')]
        
        print(f"Number of XML files: {len(xml_files)}")
        print("=" * 50)
        
        for i, xml_file in enumerate(xml_files):
            xml_path = os.path.join(self.plip_dir, xml_file)
            frame_num = int(xml_file.split('_')[1].split('.')[0])
            
            print(f"Analyzing: {xml_file} ({i+1}/{len(xml_files)})")
            
            interactions = self.parse_plip_xml(xml_path)
            
            # Add frame number
            for interaction in interactions:
                interaction['frame'] = frame_num
                interaction['frame_file'] = xml_file
            
            all_interactions.extend(interactions)
            print(f"  Number of interactions detected: {len(interactions)}")
        
        return all_interactions
    
    def generate_report(self, all_interactions):
        """Generate report of analysis results"""
        if not all_interactions:
            print("No interactions found.")
            return
        
        # Convert results to DataFrame
        df = pd.DataFrame(all_interactions)
        
        # Save results to CSV file
        csv_file = os.path.join(self.output_dir, "plip_interaction_analysis.csv")
        df.to_csv(csv_file, index=False)
        print(f"Detailed results saved: {csv_file}")
        
        # Generate summary report
        self.create_summary_report(df)
        
        # Additionally generate CSV for metal coordination only (if requested)
        try:
            metal_df = df[df['interaction_type'] == 'metal_complexes'] if 'interaction_type' in df.columns else pd.DataFrame()
            if not metal_df.empty:
                metal_out = os.path.join(self.output_dir, 'metal_only_interactions.csv')
                cols = [c for c in ['frame','ligand_label','protein_residue_chain','distance','angle','energy'] if c in metal_df.columns]
                metal_df.to_csv(metal_out, index=False, columns=cols if cols else None)
                print(f"Metal coordination only results saved: {metal_out}")
        except Exception as e:
            print(f"Warning in metal coordination CSV creation: {e}")
        
        # Display statistics
        self.print_statistics(df)

        # Additional: Excel output (save all interactions and summaries in one file)
        try:
            excel_file = os.path.join(self.output_dir, "plip_interaction_analysis.xlsx")
            residue_col = 'protein_residue_chain' if 'protein_residue_chain' in df.columns else 'protein_residue'
            with pd.ExcelWriter(excel_file, engine='xlsxwriter') as writer:
                # All interactions
                df.to_excel(writer, sheet_name='interactions', index=False)

                # Residue counts (by type)
                if residue_col in df.columns and 'interaction_type' in df.columns:
                    counts = (df.groupby(['interaction_type', residue_col])
                                .size()
                                .reset_index(name='count')
                                .sort_values(['interaction_type', 'count'], ascending=[True, False]))
                    counts.to_excel(writer, sheet_name='residue_counts', index=False)

                # Unique residue list
                if residue_col in df.columns:
                    unique_res = pd.DataFrame(sorted(df[residue_col].dropna().unique()), columns=[residue_col])
                    unique_res.to_excel(writer, sheet_name='unique_residues', index=False)
            print(f"Excel report saved: {excel_file}")
        except Exception as e:
            print(f"Warning in Excel output: {e}")
    
    def create_summary_report(self, df):
        """Create summary report"""
        report_file = os.path.join(self.output_dir, "plip_interaction_summary.txt")
        
        with open(report_file, 'w', encoding='utf-8') as f:
            f.write("=== PLIP Protein-Ligand Interaction Analysis Report ===\n\n")
            
            f.write(f"Number of analyzed frames: {df['frame'].nunique()}\n")
            f.write(f"Total number of interactions: {len(df)}\n\n")
            
            # Statistics by interaction type
            f.write("=== Statistics by Interaction Type ===\n")
            type_counts = df['interaction_type'].value_counts()
            for interaction_type, count in type_counts.items():
                f.write(f"{interaction_type}: {count} ({count/len(df)*100:.1f}%)\n")
            f.write("\n")
            
            # Most frequently interacting amino acid residues (prioritize chain information if available)
            residue_col = 'protein_residue_chain' if 'protein_residue_chain' in df.columns else 'protein_residue'
            if residue_col in df.columns:
                residue_counts = df[residue_col].value_counts()
                f.write("=== Most Frequently Interacting Amino Acid Residues ===\n")
                for i, (residue, count) in enumerate(residue_counts.head(20).items(), 1):
                    f.write(f"{i:2d}. {residue:10s}: {count:4d} times\n")
                f.write("\n")
            
            # List of unique interacting residues
            residue_col = 'protein_residue_chain' if 'protein_residue_chain' in df.columns else 'protein_residue'
            if residue_col in df.columns:
                unique_residues = df[residue_col].dropna().unique()
                f.write(f"=== Complete List of Interacting Amino Acid Residues ===\n")
                f.write(f"Total: {len(unique_residues)} residues\n\n")
                
                # Sort with chain information (e.g., TYR197 (A))
                def sort_key(x: str):
                    base = x.split(' ')[0]  # Example: TYR197
                    name = base[:3]
                    num = base[3:]
                    try:
                        num_i = int(num)
                    except Exception:
                        num_i = 0
                    return (name, num_i, x)
                sorted_residues = sorted(unique_residues, key=sort_key)
                
                for i, residue in enumerate(sorted_residues, 1):
                    count = df[df[residue_col] == residue][residue_col].count()
                    f.write(f"{i:3d}. {residue:10s} ({count:4d} times)\n")
        
        print(f"Summary report saved: {report_file}")
    
    def print_statistics(self, df):
        """Display statistics"""
        print("\n=== PLIP Interaction Analysis Results Summary ===")
        print(f"Total number of interactions: {len(df)}")
        print(f"Number of analyzed frames: {df['frame'].nunique()}")
        print()
        
        # Statistics by interaction type
        print("=== Statistics by Interaction Type ===")
        type_col = 'interaction_type' if 'interaction_type' in df.columns else 'type'
        type_counts = df[type_col].value_counts()
        for interaction_type, count in type_counts.items():
            print(f"{interaction_type}: {count} ({count/len(df)*100:.1f}%)")
        print()
        
        # Most frequently interacting amino acid residues (prioritize chain information if available)
        residue_col = 'protein_residue_chain' if 'protein_residue_chain' in df.columns else 'protein_residue'
        if residue_col in df.columns:
            residue_counts = df[residue_col].value_counts()
            print("=== Most Frequently Interacting Amino Acid Residues (Top 20) ===")
            print("-" * 50)
            for i, (residue, count) in enumerate(residue_counts.head(20).items(), 1):
                print(f"{i:2d}. {residue:10s}: {count:4d} times")
        
        # Number of interactions by frame
        print(f"\n=== Number of Interactions by Frame ===")
        frame_counts = df['frame'].value_counts().sort_index()
        print("Frame Number | Number of Interactions")
        print("-" * 25)
        for frame, count in frame_counts.items():
            print(f"    {frame:3d}    |    {count:4d}")
    
    def run_analysis(self):
        """Execute complete analysis"""
        print("=" * 60)
        print("PLIP Protein-Ligand Interaction Analysis Tool")
        print("=" * 60)
        
        # Check dependencies
        if not self.check_dependencies():
            print("Dependency check failed.")
            return False
        
        # Create output directory
        os.makedirs(self.output_dir, exist_ok=True)
        
        # Extract frames
        if not self.extract_frames():
            print("Frame extraction failed.")
            return False
        
        # PLIP analysis
        if not self.run_plip_analysis():
            print("PLIP analysis failed.")
            return False
        
        # Analyze PLIP results
        all_interactions = self.analyze_all_plip_results()
        if all_interactions is None:
            print("PLIP result analysis failed.")
            return False
        
        # Generate report
        self.generate_report(all_interactions)
        
        print("\n" + "=" * 60)
        print("PLIP analysis completed!")
        print(f"Results saved in {self.output_dir} directory.")
        print("=" * 60)
        
        return True

def main():
    """Main function"""
    # Define command line arguments (-t/-x/-s/-e/-i/-o, etc.)
    parser = argparse.ArgumentParser(
        description="PLIP Protein-Ligand Interaction Analysis Tool",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  python plip_interaction_analyzer.py
  python plip_interaction_analyzer.py -t md_0_10.tpr -x md_0_10_complete.xtc
  python plip_interaction_analyzer.py -s 0 -e 200 -i 20
  python plip_interaction_analyzer.py -o my_plip_analysis
  
  # Can also be specified as positional arguments (easier to understand)
  python plip_interaction_analyzer.py md_0_10.tpr md_0_10_complete.xtc -s 0 -e 100 -i 10 -o out
		"""
    )
    
    # For clarity, allow TPR/XTC to be specified as positional arguments
    parser.add_argument('tpr_pos', nargs='?', help='TPR file (positional argument)')
    parser.add_argument('xtc_pos', nargs='?', help='XTC file (positional argument)')
    
    parser.add_argument('-t', '--tpr', 
                       default='md_0_10.tpr',
                       help='Path to TPR file (default: md_0_10.tpr)')
    
    parser.add_argument('-x', '--xtc', 
                       default='md_0_10_complete.xtc',
                       help='Path to XTC file (default: md_0_10_complete.xtc)')
    
    parser.add_argument('-s', '--start', 
                       type=int, default=0,
                       help='Start frame (default: 0)')
    
    parser.add_argument('-e', '--end', 
                       type=int, default=100,
                       help='End frame (default: 100)')
    
    parser.add_argument('-i', '--interval', 
                       type=int, default=10,
                       help='Frame interval (default: 10)')
    
    parser.add_argument('-o', '--output', 
                       default='plip_analysis',
                       help='Output directory (default: plip_analysis)')
    
    # Additional: Whether to generate PyMOL session (.pse)
    parser.add_argument('--no-pse', action='store_true', help='Do not generate PyMOL .pse')
    
    # Additional: Target ligand/metal specification and extraction mode
    parser.add_argument('--target-hetids', default='UNK,MN', help='Target HETIDs (comma-separated). Example: UNK,MN')
    parser.add_argument('--target-longnames', default='', help='Target ligand LongNames (comma-separated). Optional')
    parser.add_argument('--metal-only', action='store_true', help='Extract only metal coordination interactions')
    
    args = parser.parse_args()
    
    # If positional arguments are given, prioritize them over options
    tpr_path = args.tpr_pos if args.tpr_pos else args.tpr
    xtc_path = args.xtc_pos if args.xtc_pos else args.xtc
    
    # Create and run analyzer
    analyzer = PLIPInteractionAnalyzer(
        tpr_file=tpr_path,
        xtc_file=xtc_path,
        start_frame=args.start,
        end_frame=args.end,
        interval=args.interval,
        output_dir=args.output
    )
    # Allow disabling .pse generation via CLI
    analyzer.export_pse = not args.no_pse
    # Reflect target specification
    analyzer.target_ligand_hetids = {x.strip() for x in args.target_hetids.split(',') if x.strip()}
    analyzer.target_ligand_longnames = {x.strip() for x in args.target_longnames.split(',') if x.strip()}
    analyzer.metal_only = bool(args.metal_only)
    
    # Check dependencies
    if not analyzer.check_dependencies():
        print("Error occurred during PLIP analysis.")
        return
    
    # Create output directory
    os.makedirs(analyzer.output_dir, exist_ok=True)
    
    # Extract frames
    if not analyzer.extract_frames():
        print("Frame extraction failed.")
        return
    
    # PLIP analysis
    if not analyzer.run_plip_analysis():
        print("PLIP analysis failed.")
        return
    
    # Analyze PLIP results
    all_interactions = analyzer.analyze_all_plip_results()
    if all_interactions is None:
        print("PLIP result analysis failed.")
        return
    
    # Generate report
    analyzer.generate_report(all_interactions)
    
    print("\n" + "=" * 60)
    print("PLIP analysis completed!")
    print(f"Results saved in {analyzer.output_dir} directory.")
    print("=" * 60)

if __name__ == "__main__":
    main()
