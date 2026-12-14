
#!/usr/bin/env python3
"""
BatchDock.py
------------
Batch molecular docking using AutoDock Vina and AutoDock4.

Features:
    - Batch docking of multiple ligands
    - Vina and AutoDock4 support
    - Parallel execution
    - Organized output directories
    - Consolidated CSV results
    - Error handling and execution logs

Requirements:
    pip install pandas

External dependencies:
    - AutoDock Vina
    - AutoDock4
    - Prepared receptor and ligand PDBQT files

Author: EKLAB.AI
"""

import argparse
import csv
import logging
import subprocess
import shutil
import sys
import time

from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed


# ---------------------------------------------------------
# Logging configuration
# ---------------------------------------------------------

def setup_logging(output_dir):

    output_dir.mkdir(parents=True, exist_ok=True)

    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s | %(levelname)s | %(message)s",
        handlers=[
            logging.FileHandler(output_dir / "DockBatch.log"),
            logging.StreamHandler(sys.stdout)
        ]
    )


# ---------------------------------------------------------
# Check external software
# ---------------------------------------------------------

def check_executable(executable):

    if shutil.which(executable) is None:
        raise RuntimeError(
            f"Executable not found: {executable}. "
            "Please install it or provide its full path."
        )


# ---------------------------------------------------------
# Vina docking
# ---------------------------------------------------------

def run_vina(ligand, receptor, output_dir, args):

    name = ligand.stem

    ligand_output = output_dir / name
    ligand_output.mkdir(parents=True, exist_ok=True)

    pose_file = ligand_output / f"{name}_out.pdbqt"
    log_file = ligand_output / f"{name}_log.txt"

    command = [
        args.executable,
        "--receptor", str(receptor),
        "--ligand", str(ligand),
        "--out", str(pose_file),
        "--center_x", str(args.center_x),
        "--center_y", str(args.center_y),
        "--center_z", str(args.center_z),
        "--size_x", str(args.size_x),
        "--size_y", str(args.size_y),
        "--size_z", str(args.size_z),
        "--cpu", str(args.cpu_per_job),
        "--exhaustiveness", str(args.exhaustiveness),
        "--num_modes", str(args.num_modes)
    ]

    if args.seed is not None:
        command.extend(["--seed", str(args.seed)])

    start = time.time()

    try:

        result = subprocess.run(
            command,
            capture_output=True,
            text=True,
            timeout=args.timeout,
            check=True
        )

        log_file.write_text(
            result.stdout + "\n" + result.stderr
        )

        affinity = extract_vina_affinity(result.stdout)

        elapsed = round(time.time() - start, 2)

        logging.info(
            f"{name}: Completed | Affinity: {affinity} kcal/mol"
        )

        return {
            "Ligand": name,
            "Engine": "Vina",
            "Affinity_kcal_mol": affinity,
            "Status": "Success",
            "Time_seconds": elapsed,
            "Output": str(pose_file),
            "Log": str(log_file)
        }

    except Exception as error:

        elapsed = round(time.time() - start, 2)

        logging.error(f"{name}: {error}")

        return {
            "Ligand": name,
            "Engine": "Vina",
            "Affinity_kcal_mol": None,
            "Status": f"Failed: {error}",
            "Time_seconds": elapsed,
            "Output": "",
            "Log": str(log_file)
        }


def extract_vina_affinity(output):

    for line in output.splitlines():

        parts = line.split()

        if len(parts) >= 2:

            try:
                mode = int(parts[0])
                affinity = float(parts[1])

                if mode == 1:
                    return affinity

            except ValueError:
                continue

    return None


# ---------------------------------------------------------
# AutoDock4 docking
# ---------------------------------------------------------

def run_autodock4(ligand, receptor, output_dir, args):

    name = ligand.stem

    ligand_output = output_dir / name
    ligand_output.mkdir(parents=True, exist_ok=True)

    # Each ligand must have a corresponding prepared DPF file.
    dpf_file = args.dpf_dir / f"{name}.dpf"

    dlg_file = ligand_output / f"{name}.dlg"

    if not dpf_file.exists():

        return {
            "Ligand": name,
            "Engine": "AutoDock4",
            "Affinity_kcal_mol": None,
            "Status": f"Failed: DPF not found: {dpf_file}",
            "Time_seconds": 0,
            "Output": "",
            "Log": ""
        }

    command = [
        args.executable,
        "-p", str(dpf_file.resolve()),
        "-l", str(dlg_file.resolve())
    ]

    start = time.time()

    try:

        subprocess.run(
            command,
            capture_output=True,
            text=True,
            timeout=args.timeout,
            check=True
        )

        affinity = extract_ad4_affinity(dlg_file)

        elapsed = round(time.time() - start, 2)

        logging.info(
            f"{name}: Completed | Affinity: {affinity} kcal/mol"
        )

        return {
            "Ligand": name,
            "Engine": "AutoDock4",
            "Affinity_kcal_mol": affinity,
            "Status": "Success",
            "Time_seconds": elapsed,
            "Output": str(dlg_file),
            "Log": str(dlg_file)
        }

    except Exception as error:

        elapsed = round(time.time() - start, 2)

        logging.error(f"{name}: {error}")

        return {
            "Ligand": name,
            "Engine": "AutoDock4",
            "Affinity_kcal_mol": None,
            "Status": f"Failed: {error}",
            "Time_seconds": elapsed,
            "Output": "",
            "Log": str(dlg_file)
        }


def extract_ad4_affinity(dlg_file):

    if not dlg_file.exists():
        return None

    affinity = None

    with dlg_file.open(errors="replace") as file:

        for line in file:

            if "Estimated Free Energy of Binding" in line:

                try:
                    affinity = float(line.split("=")[-1].split()[0])

                except (ValueError, IndexError):
                    continue

    return affinity


# ---------------------------------------------------------
# Batch execution
# ---------------------------------------------------------

def run_batch(args):

    ligand_files = sorted(args.ligand_dir.glob("*.pdbqt"))

    if not ligand_files:

        logging.error("No PDBQT ligand files found.")
        return

    logging.info(f"Total ligands: {len(ligand_files)}")

    logging.info(f"Docking engine: {args.engine}")

    if args.engine == "vina":

        check_executable(args.executable)
        docking_function = run_vina

    elif args.engine == "ad4":

        check_executable(args.executable)

        if args.dpf_dir is None:
            raise ValueError(
                "AutoDock4 requires --dpf_dir containing "
                "a prepared DPF file for each ligand."
            )

        docking_function = run_autodock4

    else:

        raise ValueError("Unsupported docking engine.")

    results = []

    start = time.time()

    with ThreadPoolExecutor(
        max_workers=args.jobs
    ) as executor:

        futures = {

            executor.submit(
                docking_function,
                ligand,
                args.receptor,
                args.output_dir,
                args
            ): ligand

            for ligand in ligand_files
        }

        for future in as_completed(futures):

            ligand = futures[future]

            try:
                results.append(future.result())

            except Exception as error:

                logging.exception(
                    f"Unexpected error for {ligand}: {error}"
                )

    # -----------------------------------------------------
    # Save results
    # -----------------------------------------------------

    csv_file = args.output_dir / "DockBatch_Results.csv"

    fields = [
        "Ligand",
        "Engine",
        "Affinity_kcal_mol",
        "Status",
        "Time_seconds",
        "Output",
        "Log"
    ]

    results.sort(
        key=lambda x: (
            x["Affinity_kcal_mol"] is None,
            x["Affinity_kcal_mol"]
            if x["Affinity_kcal_mol"] is not None else 0
        )
    )

    with csv_file.open("w", newline="") as file:

        writer = csv.DictWriter(
            file,
            fieldnames=fields
        )

        writer.writeheader()
        writer.writerows(results)

    total_time = round(time.time() - start, 2)

    successful = sum(
        r["Status"] == "Success" for r in results
    )

    logging.info("-----------------------------------")
    logging.info("DOCKING SUMMARY")
    logging.info(f"Total ligands: {len(ligand_files)}")
    logging.info(f"Successful: {successful}")
    logging.info(f"Failed: {len(ligand_files) - successful}")
    logging.info(f"Total time: {total_time} seconds")
    logging.info(f"Results: {csv_file}")
    logging.info("-----------------------------------")


# ---------------------------------------------------------
# Command-line interface
# ---------------------------------------------------------

def main():

    parser = argparse.ArgumentParser(
        description="Batch Molecular Docking using AutoDock and Vina"
    )

    parser.add_argument(
        "--engine",
        choices=["vina", "ad4"],
        default="vina"
    )

    parser.add_argument(
        "--receptor",
        type=Path,
        required=True
    )

    parser.add_argument(
        "--ligand_dir",
        type=Path,
        required=True
    )

    parser.add_argument(
        "--output_dir",
        type=Path,
        default=Path("DockBatch_Results")
    )

    parser.add_argument(
        "--executable",
        default="vina"
    )

    parser.add_argument(
        "--dpf_dir",
        type=Path
    )

    parser.add_argument(
        "--center_x", type=float, default=0
    )

    parser.add_argument(
        "--center_y", type=float, default=0
    )

    parser.add_argument(
        "--center_z", type=float, default=0
    )

    parser.add_argument(
        "--size_x", type=float, default=20
    )

    parser.add_argument(
        "--size_y", type=float, default=20
    )

    parser.add_argument(
        "--size_z", type=float, default=20
    )

    parser.add_argument(
        "--jobs", type=int, default=4
    )

    parser.add_argument(
        "--cpu_per_job", type=int, default=1
    )

    parser.add_argument(
        "--exhaustiveness", type=int, default=8
    )

    parser.add_argument(
        "--num_modes", type=int, default=9
    )

    parser.add_argument(
        "--seed", type=int, default=None
    )

    parser.add_argument(
        "--timeout", type=int, default=3600
    )

    args = parser.parse_args()

    if not args.receptor.exists():
        parser.error("Receptor file does not exist.")

    if not args.ligand_dir.is_dir():
        parser.error("Ligand directory does not exist.")

    if args.jobs < 1 or args.cpu_per_job < 1:
        parser.error("CPU settings must be positive integers.")

    if args.timeout < 1:
        parser.error("Timeout must be positive.")

    if args.engine == "vina":

        if min(args.size_x, args.size_y, args.size_z) <= 0:
            parser.error("Docking box dimensions must be positive.")

    setup_logging(args.output_dir)

    run_batch(args)


if __name__ == "__main__":

    main()
