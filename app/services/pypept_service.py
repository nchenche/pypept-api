from pypeptdb.core.sequence import Sequence, correct_pdb_atoms
from pypeptdb.core.molecule import Molecule
from pypeptdb.core.converter import Converter
from pypeptdb.core.conformer import Conformer, ConformerConstants
from pypeptdb.core.conformer import SecStructPredictor


# RDKit modules
from rdkit import Chem
from rdkit.Chem import MolToPDBBlock
from rdkit.Chem.rdchem import Mol
from rdkit.Chem.Draw import rdMolDraw2D, MolsToGridImage

from pymongo.errors import PyMongoError

from app.services.utils import modify_svg

from pypeptdb.log import get_logger
logger = get_logger(__name__)


def get_pdb_from_mol(mol: Mol):
    pdb_string, error = None, None
    try:
        pdb_string = MolToPDBBlock(mol)
    except Exception as e:
        error = e
        logger.error("Error in converting molecule to PDB string...")
        logger.error("Error description: {}".format(e))
    return pdb_string, error


def format_to(sequence: str, format_dest: str):
    result, error = None, None

    if format_dest == "biln":
        try:
            result = Converter(helm=sequence).get_biln()
        except Exception as error:
            logger.error("Error in converting helm to biln...")
            logger.error("Error description: {}".format(error))
    elif format_dest == "helm":
        try:
            result = Converter(biln=sequence).get_helm()
        except Exception as error:
            logger.error("Error in converting biln to helm...")
            logger.error("Error description: {}".format(error))
    elif format_dest == "smiles":
        try:
            seq = Sequence(sequence)            
            seq = correct_pdb_atoms(seq)  # Correct atom names in the sequence object

            # Generate the RDKit object
            mol = Molecule(seq)
            romol = mol.get_molecule(fmt='ROMol')

            result = Chem.MolToSmiles(romol)
        except Exception as error:
            logger.error("Error in converting biln to SMILES...")
            logger.error("Error description: {}".format(error))

    return result, error


def get_pdb(biln_sequence: str):
    # Instantiate Sequence object and correct atom names
    seq = Sequence(biln_sequence)
    seq = correct_pdb_atoms(seq)

    # Generate the RDKit object
    mol = Molecule(seq)
    romol = mol.get_molecule(fmt='ROMol')

    # get pdb string from rdkit.Chem Mol instance
    pdb_string, error = get_pdb_from_mol(romol)

    return pdb_string, error


def predict_secondary_structure(sequence: str, type: str=""):
    # get sequence in fasta format (non-natural amino-acids are converted into Alanine)
    fasta = Conformer.get_peptide(sequence)

    # predict secondary structure
    secondary_structure, error = None, None
    try:
        secondary_structure = SecStructPredictor.predict_active_ss(fasta)
    except Exception as error:
        logger.error("Error in predicting the secondary structure...")
        logger.error("Error description: {}".format(error))

    return secondary_structure, error


def generate_secondary_structure(sequence, sec_struct: str):
    
    sequence = Sequence(sequence)
    sequence = correct_pdb_atoms(sequence)

    # Generate the RDKit object
    molecule = Molecule(sequence)
    romol = molecule.get_molecule(fmt='ROMol')

    # Generate the conformer
    mol, error = None, None
    try:
        mol = Conformer.generate_conformer(romol, ss_value=sec_struct, generate_pdb=False)
    except Exception as error:
        logger.error("Error in predicting the secondary structure...")
        logger.error("Error description: {}".format(error))

    # get pdb string from rdkit.Chem Mol instance
    pdb_string, _ = get_pdb_from_mol(mol)

    return pdb_string, _


def generate_2d_depiction(
        sequence: str,
        mode: str="local",
        width: int=400,
        height: int=400,
        svg_structure: str="modified",
        is_atom_indices: bool=False
    ):
    try:
        # Generate the RDKit object
        sequence = Sequence(sequence)
        sequence = correct_pdb_atoms(sequence)

        molecule = Molecule(sequence=sequence, depiction=mode)
        romol = molecule.get_molecule(fmt='ROMol')
        

        # Mapping of atom indices to residue names
        residue_from_atom = {}
        for atom in romol.GetAtoms():
            idx = atom.GetIdx()
            if atom.HasProp("resname"):
                res = atom.GetProp("resname")
                residue_from_atom[idx] = res

        import json
        # print(json.dumps(residue_from_atom, indent=2))
        # print(json.dumps(molecule.bonds, indent=2))

        # Map of original attachment point atom indices to their new indices 
        # 2 is added to the offset for the second attachment point (R2 -> Cter) 
        # because its index refers to C (from COOH) and we want to point to the O (from OH) instead
        all_attachment_atom_indices = {
            monomer['m_attachmentPointIdx'][i] + monomer['offset'] + (2 if i == 1 else 0):i
            for monomer in molecule.monomers
            for i, rgroup in enumerate(monomer['m_Rgroups'])
            if rgroup is not None
        }

        all_attachment_atom_indices = {
            monomer['attachGroupIdx'][i] + monomer['offset'] - (1 if i == 1 or (i==2 and monomer['m_Rgroups'][i] == 'OH') else 0):i
            for monomer in molecule.monomers
            for i, rgroup in enumerate(monomer['m_Rgroups'])
            if rgroup is not None
        }

        for monomer in molecule.monomers:
            print("m_RgroupIdx", monomer["m_RgroupIdx"])
            print("m_attachmentPointIdx", monomer['m_attachmentPointIdx'])
            print("m_Rgroups", monomer['m_Rgroups'])
            print("offset", monomer['offset'])
            print("attachGroupIdx", monomer['attachGroupIdx'])

        print("Attachment point atom indices:")
        print(json.dumps(all_attachment_atom_indices, indent=2))

        print("Residue from atom mapping:")
        print(json.dumps(residue_from_atom, indent=2))


        # Draw molecule in svg format using rdkit rdMolDraw2D
        drawer = rdMolDraw2D.MolDraw2DSVG(width, height)
        drawer_options = drawer.drawOptions()
        drawer_options.addAtomIndices = is_atom_indices
        drawer_options.addBondIndices = False
        drawer_options.comicMode = False

        # Generate the SVG image
        svg = MolsToGridImage(
            [romol],
            useSVG=True,
            molsPerRow=1,
            subImgSize=(width, height),
            drawOptions=drawer_options
        )

        if svg_structure == "modified":
            svg = modify_svg(
                svg_content=svg,
                residue_from_atom=residue_from_atom,
                all_attachment_atom_indices=all_attachment_atom_indices,
                bounds_data=molecule.bonds
            )

        # Remove Objects in molecule monomers
        for monomer in molecule.monomers:
            monomer.pop('m_romol', None)
        
        return svg, molecule
    except PyMongoError as ce:
        logger.error(f"ConnectionError: {ce}")
        raise ce
    except ValueError as ve:
        logger.error(f"ValueError: {ve}")
        raise ve
    except Exception as e:
        logger.error(f"Unexpected error: {e}")
        raise e


def generate_pdb(biln_sequence: str, without_ss: bool = True, secstruct: str = None, outname: str = None):
    """
    Generates a 3D structure for the given sequence and optionally saves it to a PDB file.

    :param biln_sequence: Peptide sequence in BILN format
    :param without_ss: If True, skips secondary structure prediction
    :param secstruct: Optional user-provided secondary structure
    :param outname: Base path (without extension) for output PDB file
    :return: RDKit ROMol object
    """
    if not biln_sequence:
        raise ValueError("Empty BILN sequence received")

    logger.info("Initializing sequence object and correcting atom names")
    seq = Sequence(biln_sequence)
    seq = correct_pdb_atoms(seq)

    logger.info("Generating RDKit ROMol")
    molecule = Molecule(seq, depiction='local')
    romol = molecule.get_molecule(fmt='ROMol')

    # Get the SMILES string from the RDKit ROMol object
    smiles = Chem.MolToSmiles(romol, canonical=True, isomericSmiles=True)

    ss_input = None
    if not without_ss:
        logger.info("Secondary structure prediction enabled")
        fasta = Conformer.get_peptide(biln_sequence)

        if secstruct:
            logger.info("Validating user-provided secondary structure")
            invalid = [v for v in secstruct if v not in ConformerConstants.expected_ss_symbols]
            if invalid:
                raise ValueError(
                    f"Invalid secondary structure symbols: {', '.join(invalid)}. "
                    f"Expected: {', '.join(ConformerConstants.expected_ss_symbols)}"
                )
            if len(secstruct) != len(fasta):
                raise ValueError(
                    f"Secondary structure length ({len(secstruct)}) does not match peptide length ({len(fasta)})."
                )
            ss_input = secstruct
        else:
            logger.info("Predicting secondary structure from sequence")
            ss_input = SecStructPredictor.predict_active_ss(fasta)
    else:
        logger.info("Skipping secondary structure prediction")

    # Generate the conformer; this will also generate a PDB file named with `output_name`
    romol = Conformer.generate_conformer(
        romol, ss_value=ss_input, generate_pdb=True, output_name=outname
    )

    pdb_string = MolToPDBBlock(romol)

    romol_no_hydrogens = Chem.RemoveHs(romol)
    # smiles = Chem.MolToSmiles(romol_no_hydrogens, canonical=True, isomericSmiles=True)
    sdf_string = Chem.MolToMolBlock(romol_no_hydrogens, includeStereo=True)

    # Write SMILES string
    with open(f"{outname}.smi", "w") as smi_out:
        smi_out.write(smiles.strip() + '\n')

    # Write SDF string
    with open(f"{outname}.sdf", "w") as sdf_out:
        sdf_out.write(sdf_string.strip() + '\n')

    return pdb_string, smiles, sdf_string



if __name__ == "__main__":

    # Start the Sequence object
    biln = "ac-C(1,3)-A-A-A-C(1,3)"
    biln = "N-Iva-F-D-I-meT-N-A-L-W-Y-Aib-K"

    biln = "C(1,3)-A-A-A-C(1,3)"
    helm = "PEPTIDE1{C.A.A.A.C}$PEPTIDE1,PEPTIDE1,1:R3-5:R3$$$V2.0"
    fasta = "CAAAC"

    # Converter
    helm = Converter(biln=biln)
    helm.get_helm()

    seq = Sequence(biln)
    # Correct atom names in the sequence object
    seq = correct_pdb_atoms(seq)

    # # Loop wit the included monomers
    mm_list = seq.s_monomers
    for i, monomer in enumerate(mm_list):
        mon = monomer['m_romol']


    # Generate the RDKit object
    mol = Molecule(seq)
    romol = mol.get_molecule(fmt='ROMol')
    # print("The SMILES of the peptide is: {}".format(Chem.MolToSmiles(romol)))
    # Draw.MolToFile(romol, 'peptide.png', size=(1200, 1200))

    Chem.MolToSmiles(romol)
    # Chem.MolToHELM(romol)
    # Chem.MolToJSON(romol)
    # Chem.MolToSmarts(romol)
    # pdb_string = Chem.MolToPDBBlock(romol)
    # with open("test.pdb","w") as pdb_out:
    #     pdb_out.write(pdb_string)


    # # Create the peptide conformer with corrected atom names and secondary structure
    # # Obtain peptide main chain to predict the secondary structure
    # fasta = Conformer.get_peptide(biln)
    # secstruct = SecStructPredictor.predict_active_ss(fasta)
    # # Generate the conformer
    # romol = Conformer.generate_conformer(romol, secstruct, generate_pdb=False)


