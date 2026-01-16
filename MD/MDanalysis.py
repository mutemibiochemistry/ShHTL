#!/usr/bin/env python3

import os
import sys
import subprocess

# Define paths
path = "/home/musyokaworkmaster1/Desktop/maveruno/mdruns/"
ligplotpath = f"{path}ligplot"
resultpath = f"{path}results"
pbsapath = f"{path}pbsa"


# Generate list.txt with all subdirectories ls -d */ | cut -f1 -d'/' > list.txt
protein_list_file = "/home/musyokaworkmaster1/Desktop/maveruno/mdruns/list.txt"

# Read protein directory list
with open(protein_list_file, "r") as file:
    protein_directory_list = file.read().splitlines()

for protein in protein_directory_list:
    currentprotein = protein.strip()
    protein_path = os.path.join(path, currentprotein)

    if not os.path.isdir(protein_path):
        print(f"⏭️ Skipping: Directory '{currentprotein}' does not exist.")
        continue

    try:
        print(f"🔹 Processing directory: {currentprotein}")
        os.chdir(protein_path)

        # Ensure necessary directories exist
        for folder in [pbsapath, resultpath, ligplotpath]:
            os.makedirs(f"{folder}/{currentprotein}", exist_ok=True)

        # Step 1: Remove PBC and Center Protein
        subprocess.run('echo "1 0" | gmx_mpi trjconv -s md.tpr -f md.xtc -center -pbc mol -o md_center.xtc', shell=True, check=True)

        # Step 2: Align to Backbone for RMSD & RMSF
        subprocess.run('echo "4 0" | gmx_mpi trjconv -s md.tpr -f md_center.xtc -fit rot+trans -o md_fit.xtc', shell=True, check=True)
        os.remove("md_center.xtc")  # Remove intermediate file

        # Step 3: Generate Index Files
        index_commands = {
            "index.ndx": 'printf "1 | 13\\nname 24 complex\\nq\\n" | gmx_mpi make_ndx -f md.tpr -o index.ndx',  # Protein + Ligand + NAP
            "ligand.ndx": 'printf "keep 13\\nname 13 LIG\\nq\\n" | gmx_mpi make_ndx -f md.tpr -o ligand.ndx',
            "Protein.ndx": 'printf "keep 1\\nname 1 Protein\\nq\\n" | gmx_mpi make_ndx -f md.tpr -o Protein.ndx'
        }

        for filename, command in index_commands.items():
            print(f"🛠️ Creating {filename}...")
            subprocess.run(command, shell=True, check=True)
            print(f"✅ Successfully created {filename}")

        # Step 4: Extract Dry Complex Trajectory
        subprocess.run('echo "24" | gmx_mpi trjconv -s md.tpr -f md_fit.xtc -n index.ndx -o md_dry.xtc', shell=True, check=True)

        # Step 5: Extract Last 10ns for MM-PBSA Analysis
        subprocess.run('echo "4 24" | gmx_mpi trjconv -fit rot+trans -n index.ndx -b 10000 -s md.tpr -f md_dry.xtc -o control_last10ns.xtc', shell=True, check=True)

        # Step 6: Extract Last Frame for MM-PBSA (Topology Generation)
        subprocess.run('echo "24" | gmx_mpi trjconv -dump 10000 -s md.tpr -n index.ndx -f control_last10ns.xtc -o control_topology.pdb', shell=True, check=True)

        # Step 7: Compute RMSD for Protein-Ligand Complex
        subprocess.run('printf "Backbone\\nBackbone\\n" | gmx_mpi rms -s md.tpr -f md_fit.xtc -n index.ndx -o complex_rmsd.xvg -fit rot+trans -tu ns', shell=True, check=True)

        # Step 8: Compute RMSD for Ligand
        subprocess.run('printf "LIG\\nLIG\\n" | gmx_mpi rms -s md.tpr -f md_fit.xtc -n ligand.ndx -o ligand_rmsd.xvg -fit rot+trans -tu ns', shell=True, check=True)
        subprocess.run('printf "Protein\\nProtein\\n" | gmx_mpi rms -s md.tpr -f md_fit.xtc -n Protein.ndx -o Protein_rmsd.xvg -fit rot+trans -tu ns', shell=True, check=True)

        # Step 9: Compute RMSF for Protein
        subprocess.run('echo "Protein" | gmx_mpi rmsf -f md_dry.xtc -s control_topology.pdb -fit -res -o rmsf.xvg', shell=True, check=True)

        # Step 10: Compute Hydrogen Bonds Between Protein & Ligand
        subprocess.run('printf "1 13" | gmx_mpi hbond -s md.tpr -f md_fit.xtc -n index.ndx -num hbond.xvg', shell=True, check=True)

        print(f"✅ Completed analysis in: {currentprotein}")

    except subprocess.CalledProcessError as e:
        print(f"❌ Error processing {currentprotein}: {e}")

print("🎉 All directories processed successfully!")

