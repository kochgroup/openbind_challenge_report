import os
import glob
import tempfile
import shutil
import argparse
from concurrent.futures import ProcessPoolExecutor

from rdkit import Chem

from ccdc.docking import Docker
from ccdc.io import MoleculeReader, MoleculeWriter


def redock_compounds(
        redocking_name: str,
        ligands_file: str, 
        ligand_idx: int, 
        ligand_smiles: str, 
        protein_file: str, 
        native_ligand_file: str, 
        water_files: list[str], 
        use_waters: bool,
        flip_corners: bool,
        use_hbond_constraints: bool,
        hbond_asp83: bool,
        hbond_asp129: bool
) -> None:
    ligands_file = os.path.abspath(ligands_file)
    protein_file = os.path.abspath(protein_file)
    native_ligand_file = os.path.abspath(native_ligand_file)
    
    # get the current directory, change to the prepared ligand file's directory in order to only work there and not litter other directories with files (only if the temporary directory for the prepared ligand file was not specifically given!)
    original_dir = os.getcwd()
    if use_waters and not flip_corners:
        temp_dir = f"with_waters/ligand_{ligand_idx:03d}"
    elif not use_waters and not flip_corners:
        temp_dir = f"no_waters/ligand_{ligand_idx:03d}"
    elif use_waters and flip_corners:
        temp_dir = f"with_waters_flip_corners/ligand_{ligand_idx:03d}"
    elif not use_waters and flip_corners:
        raise NotImplementedError("Not used.")

    if use_hbond_constraints:
        if hbond_asp83:
            temp_dir = "hbond_asp83_" + temp_dir
        elif hbond_asp129:
            temp_dir = "hbond_asp129_" + temp_dir
    temp_dir = redocking_name + "_" + temp_dir
    os.makedirs(temp_dir, exist_ok=True)
    os.chdir(os.path.abspath(temp_dir))

    docker = Docker()
    docker_settings = docker.settings

    docker_settings.add_protein_file(protein_file)
    protein = docker_settings.proteins[0]

    # define the binding site from the native ligand
    native_ligand = MoleculeReader(native_ligand_file)[0]
    docker_settings.binding_site = docker_settings.BindingSiteFromLigand(protein, native_ligand, 8.0)

    # add the ligand to be docked
    docker_settings.add_ligand_file(ligands_file, 100)

    docker_settings.fitness_function = "plp"
    docker_settings.rescore_function = "goldscore"

    # define the autoscale percentage
    docker_settings.autoscale = 200

    docker_settings.early_termination = False
    docker_settings.diverse_solutions = False

    # create a temporary directory for the docking run
    batch_tempdir = tempfile.mkdtemp()  # this creates a tmp directory in the root
    docker_settings.output_directory = batch_tempdir
    # docker_settings.output_file = "docked_ligands.mol2"  # may not be needed
    docker_settings.save_lone_pairs = False

    if use_waters:
        # add the waters
        for water_file in water_files:
            docker_settings.add_water_file(water_file, toggle_state="toggle", spin_state="trans_spin", movable_distance=1.5)

    if flip_corners:
        docker_settings.flip_free_corners = True
        docker_settings.match_template_conformations = True

    if use_hbond_constraints:
        if hbond_asp83:
            od1 = [a for a in protein["A:ASP83"].atoms if a.label == "OD1"]
            od2 = [a for a in protein["A:ASP83"].atoms if a.label == "OD2"]
            constraint_atoms = od1 + od2
            docker_settings.add_constraint(docker_settings.ProteinHBondConstraint(constraint_atoms))
        
        elif hbond_asp129:
            od1 = [a for a in protein["B:ASP129"].atoms if a.label == "OD1"]
            od2 = [a for a in protein["B:ASP129"].atoms if a.label == "OD2"]
            constraint_atoms = od1 + od2
            docker_settings.add_constraint(docker_settings.ProteinHBondConstraint(constraint_atoms))

    # dock
    results = docker.dock()
    if results.return_code != 0:
        raise ValueError("Error with the docking.")


    docked_ligands = Docker.Results(docker_settings).ligands

    ligand = Chem.MolFromSmiles(ligand_smiles)

    docked_ligands = sorted([lig for lig in docked_ligands], key=lambda x: x.fitness("plp"), reverse=True)
    
    primary_scores = [lig.fitness("plp") / ligand.GetNumHeavyAtoms() for lig in docked_ligands]
    rescoring_scores = [lig.fitness("goldscore") / ligand.GetNumHeavyAtoms() for lig in docked_ligands]

    # keep the top 20
    for i in range(20):
        if use_waters:
            complex = Docker.Results(docker_settings).make_complex(docked_ligands[i])
            complex.ligands[0].identifier = "LIG"
            for atom in complex.ligands[0].atoms:
                atom.residue_label = "LIG"

            with MoleculeWriter(f"complex_with_water_{ligand_idx:03d}_{i+1:02d}.pdb") as w:
                w.write(complex)

        complex = Docker.Results(docker_settings).make_complex(docked_ligands[i])
        complex.remove_all_waters()
        complex.ligands[0].identifier = "LIG"
        for atom in complex.ligands[0].atoms:
            atom.residue_label = "LIG"

        with MoleculeWriter(f"complex_{ligand_idx:03d}_{i+1:02d}.pdb") as w:
            w.write(complex)

        with MoleculeWriter(f"pose_{ligand_idx:03d}_{i+1}.mol2") as w:
            w.write_molecule(docked_ligands[i].molecule)

    # change the directory back to the original one
    os.chdir(original_dir)
    # delete the temporary files
    shutil.rmtree(batch_tempdir)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--redocking_name", type=str, default="redock_sulphonamides")
    parser.add_argument("--ligands_dir", type=str, default="docking/ligands_sulphonamides_modif")
    parser.add_argument("--water_dir", type=str, default="docking")
    parser.add_argument("--use_waters", dest="use_waters", action="store_true")
    parser.add_argument("--flip_corners", dest="flip_corners", action="store_true")
    parser.add_argument("--use_hbond_constraint", dest="use_hbond_constraint", action="store_true")
    parser.add_argument("--hbond_asp83", dest="hbond_asp83", action="store_true")
    parser.add_argument("--hbond_asp129", dest="hbond_asp129", action="store_true")
    parser.set_defaults(use_waters=False)
    parser.set_defaults(flip_corners=False)
    parser.set_defaults(use_hbond_constraint=False)
    parser.set_defaults(hbond_asp83=False)
    parser.set_defaults(hbond_asp129=False)

    args = parser.parse_args()
    redocking_name = args.redocking_name
    ligands_dir = args.ligands_dir
    water_dir = args.water_dir
    use_waters = args.use_waters
    flip_corners = args.flip_corners
    use_hbond_constraint = args.use_hbond_constraint
    hbond_asp83 = args.hbond_asp83
    hbond_asp129 = args.hbond_asp129

    if use_hbond_constraint and (hbond_asp83 and hbond_asp129):
        raise ValueError("You are only allowed to apply HBond constraints to either Asp83 or Asp129.")

    if use_hbond_constraint and (not hbond_asp83 and not hbond_asp129):
        raise ValueError("You wanted to apply HBond constraints, but havent specified Asp83 or Asp129.")


    ligands = sorted(glob.glob(f"{ligands_dir}/mol_*.sdf"))
    smiles = []
    for lig in ligands:
        with Chem.SDMolSupplier(lig) as suppl:
            for m in suppl:
                smiles.append(Chem.MolToSmiles(m))

    indices = [int(f.split(os.sep)[-1].replace(".sdf", "").replace("mol_", "")) for f in ligands]

    waters = sorted(glob.glob(f"{water_dir}/water_*.mol2"))
    waters = [os.path.abspath(f) for f in waters]

    with ProcessPoolExecutor(os.cpu_count() - 2) as executor:
        _ = executor.map(
            redock_compounds,
            [redocking_name for _ in range(len(smiles))],
            ligands, 
            indices, 
            smiles, 
            ["docking/prot.mol2" for _ in range(len(smiles))], 
            ["docking/lig.mol2" for _ in range(len(smiles))], 
            [waters for _ in range(len(smiles))],
            [use_waters for _ in range(len(smiles))],
            [flip_corners for _ in range(len(smiles))],
            [use_hbond_constraint for _ in range(len(smiles))],
            [hbond_asp83 for _ in range(len(smiles))],
            [hbond_asp129 for _ in range(len(smiles))]
        )


if __name__ == "__main__":
    main()
