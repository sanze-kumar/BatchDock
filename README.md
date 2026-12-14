# BatchDock
A complete Python script for DockBatch.py, designed to automate batch molecular docking using AutoDock Vina and AutoDock4 (AD4). It is suitable for virtual screening workflows involving multiple ligands against a common protein target.

**Key features**
- Batch docking of multiple ligands.
- Supports AutoDock Vina and AutoDock4.
- Parallel docking using multiple CPU cores.
- Automatic output-directory organization.
- Saves docking poses, log files and binding affinity scores.
- Generates a consolidated CSV report.
- Handles failed docking jobs without stopping the entire batch.
- Provides a command-line interface.

-** Prepare your input files as follows:**

BatchDock_Project/
 receptor/
 protein.pdbqt
 ligands/
 ligand_001.pdbqt
 ligand_002.pdbqt
 ligand_003.pdbqt
 ligand_004.pdbqt
.
.
 dpf/
Required for AutoDock4 only
 ligand_001.dpf
 ligand_002.dpf
 BatchDock.py

 **How to run**
 A. AutoDock Vina
 python DockBatch.py \
    --engine vina \
    --receptor receptor/protein.pdbqt \
    --ligand_dir ligands/ \
    --output_dir Vina_Results \
    --center_x 10 \
    --center_y 20 \
    --center_z 15 \
    --size_x 25 \
    --size_y 25 \
    --size_z 25 \
    --jobs 4 \
    --cpu_per_job 2 \
    --exhaustiveness 16

B. AutoDock4
python DockBatch.py \
    --engine ad4 \
    --executable autodock4 \
    --receptor receptor/protein.pdbqt \
    --ligand_dir ligands/ \
    --dpf_dir dpf/ \
    --output_dir AD4_Results \
    --jobs 4
    
