import os
import glob
import sys
from pathlib import Path
import zipfile
from typing import Union
import tempfile
import argparse

import pandas as pd

import MDAnalysis as mda
from pathlib import Path
from typing import Union
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

STRUCTURE_DATASET_SIZE = 400

######################################## CHECKING THE FILES AND DEPROTONATING ########################################

def check_structures(complexes_dir: str) -> None:
    for i in range(1, STRUCTURE_DATASET_SIZE+1):
        files = sorted(glob.glob(f"{complexes_dir}/*{i:03d}*"))
        if len(files) != 1:
            raise ValueError(f"Error occured when checking that the complex file for {i:03d} exists. Only found: {files}")

def deprotonate_complexes(complexes_dir: str, submission_files_dir: str = "submission") -> None:
    os.makedirs(submission_files_dir, exist_ok=True)
    for i in range(1, STRUCTURE_DATASET_SIZE+1):
        files = sorted(glob.glob(f"{complexes_dir}/*{i:03d}*"))
        file = files[0]
        pdb = Chem.MolFromPDBFile(file, removeHs=True)
        Chem.MolToPDBFile(pdb, f"{submission_files_dir}/blind_challenge_{i:03d}.pdb")

######################################## SUBMISSION VALIDATION CHECKER ########################################

def validate_structure_submission(
    structure_predictions_file: Union[str, Path],
    expected_ids: set[str] | None = None,
    expected_ligand_smiles: dict[str, str] | None = None,
    require_lig_resname: bool = True,
) -> tuple[bool, list[str]]:

    errors: list[str] = []
    path = Path(structure_predictions_file)

    if not path.exists():
        return False, [f"File does not exist: {path}"]

    if path.suffix.lower() != ".zip":
        return False, ["Structure predictions file must be a .zip file."]

    try:
        with zipfile.ZipFile(path, "r") as zip_file:
            pdb_files = [name for name in zip_file.namelist() if name.lower().endswith(".pdb")]

            if not pdb_files:
                return False, ["Zip file contains no PDB files."]

            # --- ID Consistency Checks ---
            submitted_ids = {Path(name).stem for name in pdb_files}
            if expected_ids is not None:
                expected_ids = {str(x) for x in expected_ids}
                missing = sorted(expected_ids - submitted_ids)
                if missing:
                    errors.append(f"Missing {len(missing)} expected structure(s): {missing[:20]}")
            elif len(pdb_files) != STRUCTURE_DATASET_SIZE:
                errors.append(
                    f"Zip file contains {len(pdb_files)} .pdb files, expected {STRUCTURE_DATASET_SIZE}."
                )

            # --- MDAnalysis Structural Checks ---
            if require_lig_resname:
                with tempfile.TemporaryDirectory() as tmpdir:
                    for name in pdb_files:
                        # Extract to temp file so MDAnalysis can read it
                        tmp_path = zip_file.extract(name, path=tmpdir)
                        
                        try:
                            # Suppress warnings for missing chain IDs/elements if necessary
                            u = mda.Universe(tmp_path)
                            
                            # 1. Check for residue name 'LIG'
                            ligands = u.select_atoms("resname LIG")
                            if len(ligands) == 0:
                                errors.append(f"{name}: Missing residue 'LIG'")
                                continue

                            # 2. Ensure only ONE residue named LIG exists
                            if len(ligands.residues) > 1:
                                errors.append(f"{name}: Found {len(ligands.residues)} 'LIG' residues, expected 1")

                            # 3. Ensure max three chain exists in the entire PDB
                            if len(u.segments) > 3:
                                errors.append(f"{name}: Found {len(u.segments)} chains, expected 3 or fewer")

                            # 4. Check ligand graph matches expected SMILES connectivity
                            if expected_ligand_smiles is not None:
                                pdb_id = Path(name).stem
                                expected_smi = expected_ligand_smiles.get(pdb_id)
                                if expected_smi is not None:
                                    ref_mol = Chem.MolFromSmiles(expected_smi)
                                    if ref_mol is None:
                                        errors.append(
                                            f"{name}: Could not parse expected SMILES for '{pdb_id}'"
                                        )
                                    else:
                                        lig_pdb_path = Path(tmpdir) / f"{pdb_id}_lig.pdb"
                                        ligands.write(str(lig_pdb_path))
                                        lig_mol = Chem.MolFromPDBFile(
                                            str(lig_pdb_path), removeHs=True, sanitize=False
                                        )
                                        if lig_mol is None:
                                            errors.append(
                                                f"{name}: RDKit could not parse LIG residue"
                                            )
                                        else:
                                            try:
                                                RDLogger.DisableLog("rdApp.*")
                                                AllChem.AssignBondOrdersFromTemplate(ref_mol, lig_mol)
                                                RDLogger.EnableLog("rdApp.*")
                                            except ValueError:
                                                RDLogger.EnableLog("rdApp.*")
                                                errors.append(
                                                    f"{name}: Ligand connectivity does not match "
                                                    f"expected SMILES '{expected_smi}'"
                                                )

                        except Exception as e:
                            errors.append(f"{name}: MDAnalysis failed to parse file: {e}")


    except zipfile.BadZipFile:
        return False, ["File is not a valid zip archive."]
    except Exception as exc:
        return False, [f"Unexpected error during validation: {exc}"]

    return len(errors) == 0, errors

def compress_and_validate_submission(submission_files_dir: str = "submission") -> None:
    test_structure = pd.read_csv(
        "hf://datasets/openadmet/openbind-blind-challenge-1/openbind-blind-challenge-1-TEST-BLINDED.csv"
    )
    required_cols = ["Molecule_Name", "SMILES"]
    missing_cols = [col for col in required_cols if col not in test_structure.columns]
    if missing_cols:
        raise ValueError(f"Missing required columns in test_structure: {missing_cols}")

    structure_df = test_structure[required_cols].copy().rename(columns={"Molecule_Name": "id", "SMILES": "SMILES"})

    project_root = Path("..").resolve()
    if str(project_root) not in sys.path:
        sys.path.append(str(project_root))

    # from validation.structure_validation import validate_structure_submission

    # The example PDBs ship only as a zip (the folder is gitignored), so unpack them on first run
    example_dir = Path(str(submission_files_dir))
    if not example_dir.exists():
        with zipfile.ZipFile("submission.zip") as zf:
            zf.extractall(example_dir)

    # Point this to your directory of 400 PDB files
    submission_dir = example_dir
    zip_path = Path("submission.zip")

    pdb_files = sorted(submission_dir.glob("*.pdb"))
    if not pdb_files:
        raise FileNotFoundError(f"No PDB files found in {submission_dir}")
    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for pdb in pdb_files:
            zf.write(pdb, arcname=pdb.name)

    print(f"Created zip archive: {zip_path} ({len(pdb_files)} files)")

    expected_smiles_dict = dict(zip(structure_df["id"], structure_df["SMILES"]))

    is_valid, validation_errors = validate_structure_submission(
        zip_path,
        expected_ids=set(structure_df["id"]),
        expected_ligand_smiles=expected_smiles_dict,
        require_lig_resname=True,
    )

    if is_valid:
        print("✅ Submission is valid — ready to upload.")
    else:
        print("❌ Submission is invalid:")
        for msg in validation_errors:
            print(f"  - {msg}")

def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--chosen_dir", type=str, help="The directory of chosen complex files.", required=True)
    parser.add_argument("--submission_dir", type=str, default="submission")

    args = parser.parse_args()
    chosen_complexes_dir = args.chosen_dir
    submision_dir = args.submission_dir

    check_structures(chosen_complexes_dir)
    deprotonate_complexes(chosen_complexes_dir, submision_dir)
    compress_and_validate_submission(submision_dir)


if __name__ == "__main__":
    main()
