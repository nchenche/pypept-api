import json
from typing import Callable, Dict, Optional, Tuple

from pypeptdb.core.sequence import Sequence, correct_pdb_atoms
from pypeptdb.core.molecule import Molecule
from pypeptdb.core.converter import Converter
from pypeptdb.core.conformer import Conformer, ConformerConstants
from pypeptdb.core.conformer import SecStructPredictor

# dimorphite module
from dimorphite_dl import protonate_smiles

# RDKit modules
from rdkit import Chem
from rdkit.Chem import AllChem, MolToPDBBlock, rdDepictor
from rdkit.Chem.rdchem import Mol
from rdkit.Chem.Draw import rdMolDraw2D, MolsToGridImage

from pymongo.errors import PyMongoError

from app.services.utils import modify_svg
from app.lib.molecules import handle_protonation, protonate_romol_for_ph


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


_CONVERTERS: Dict[str, Callable[[str], str]] = {
    "biln": lambda seq: Converter(helm=seq).get_biln(),
    "helm": lambda seq: Converter(biln=seq).get_helm(),
    "smiles": lambda seq: Chem.MolToSmiles(
        Molecule(correct_pdb_atoms(Sequence(seq))).get_molecule(fmt="ROMol"),
        canonical=True,
        isomericSmiles=True,
    ),
}

def format_to(sequence: str, format_dest: str) -> Tuple[Optional[str], Optional[str]]:
    """
    Convert sequences between HELM, BILN, and SMILES.

    Returns (result, error_message). `result` is None on failure.
    """
    if not sequence:
        return None, "Empty sequence provided."

    target = (format_dest or "").strip().lower()
    if target not in _CONVERTERS:
        return None, f"Unsupported target format '{format_dest}'."

    converter = _CONVERTERS[target]
    try:
        return converter(sequence), None
    except Exception as exc:
        logger.exception("Failed converting sequence to %s", target)
        return None, f"Conversion to {target} failed: {exc}"


def get_pdb(biln_sequence: str):
    # Instantiate Sequence object and correct atom names
    seq = Sequence(biln_sequence)
    seq = correct_pdb_atoms(seq)

    # Generate the RDKit object
    mol = Molecule(seq)
    romol = mol.get_molecule(fmt="ROMol")

    # get pdb string from rdkit.Chem Mol instance
    pdb_string, error = get_pdb_from_mol(romol)

    return pdb_string, error


def predict_secondary_structure(sequence: str, type: str = ""):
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
    romol = molecule.get_molecule(fmt="ROMol")

    # Generate the conformer
    mol, error = None, None
    try:
        mol = Conformer.generate_conformer(
            romol, ss_value=sec_struct, generate_pdb=False
        )
    except Exception as error:
        logger.error("Error in predicting the secondary structure...")
        logger.error("Error description: {}".format(error))

    # get pdb string from rdkit.Chem Mol instance
    pdb_string, _ = get_pdb_from_mol(mol)

    return pdb_string, _


def generate_2d_depiction(
    sequence: str,
    mode: str = "local",
    width: int = 800,
    height: int = 800,
    svg_structure: str = "modified",
    is_atom_indices: bool = False,
    is_protonated: bool = False,
    ph_value: float = 7.4,
) -> Tuple[str, Molecule, str, str]:
    """
    Generate a 2D depiction of the molecule from the given sequence.

    Args:
        sequence (str): Peptide sequence in BILN format.
        mode (str, optional): Mode for computing 2D coordinates. Defaults to 'local'.
        width (int, optional): Width of the SVG image. Defaults to 800.
        height (int, optional): Height of the SVG image. Defaults to 800.
        svg_structure (str, optional): Type of SVG structure ('modified' or 'original'). Defaults to 'modified'.
        is_atom_indices (bool, optional): Whether to show atom indices. Defaults to False.
        is_protonated (bool, optional): Whether to protonate the molecule. Defaults to False.
        ph_value (float, optional): pH value for protonation. Defaults to 7.4.

    Returns:
        Tuple[str, Molecule, str, str]: SVG image string, Molecule object, SMILES string, HELM string.
    """
    logger.info("Generating 2D depiction for sequence")

    try:
        # Generate HELM format
        helm = Converter(biln=sequence).get_helm()

        logger.info("pH value for protonation: {}".format(ph_value))

        # Generate the RDKit object
        sequence = Sequence(sequence)
        sequence = correct_pdb_atoms(sequence)

        molecule = Molecule(sequence=sequence, depiction=mode)
        romol = molecule.get_molecule(fmt="ROMol")

        smiles = Chem.MolToSmiles(romol, canonical=True, isomericSmiles=True)

        # Mapping of atom indices to residue names
        residue_from_atom = {}
        for atom in romol.GetAtoms():
            idx = atom.GetIdx()
            if atom.HasProp("resname"):
                res = atom.GetProp("resname")
                residue_from_atom[idx] = res

        attachment_idx = molecule.attachment_idx

        if is_protonated:
            protonated_smiles, protonated_romol, residue_from_atom, attachment_idx = handle_protonation(
                romol=romol,
                smiles=smiles,
                residue_from_atom=residue_from_atom,
                molecule=molecule,
                mode=mode,
                ph_value=ph_value,
            )
            smiles = protonated_smiles
            logger.info("Protonation step completed from generate_2d_depiction")
            logger.info(f"Protonated SMILES: {smiles}")

        # Draw molecule in svg format using rdkit rdMolDraw2D
        drawer = rdMolDraw2D.MolDraw2DSVG(width, height)
        drawer_options = drawer.drawOptions()
        drawer_options.addAtomIndices = is_atom_indices
        drawer_options.addBondIndices = False
        drawer_options.comicMode = False

        # Generate the SVG image
        svg = MolsToGridImage(
            [protonated_romol if is_protonated else romol],
            useSVG=True,
            molsPerRow=1,
            subImgSize=(width, height),
            drawOptions=drawer_options,
        )

        if svg_structure == "modified":
            svg = modify_svg(
                svg_content=svg,
                residue_from_atom=residue_from_atom,
                all_attachment_atom_indices=attachment_idx,
                bounds_data=molecule.bonds,
            )

        # Get non-peptide bond list ; list of lists
        # Each sublist contains the indices of the two residues that are connected by a non-peptide bond
        non_peptide_bondlist = []
        for bond in molecule.bonds:
            if bond["bound_type"] != "peptide":
                non_peptide_bondlist.append(bond["residues"])

        # Remove unwanted keys from monomers and initialize bond_idx
        keys_to_remove = [
            "m_romol",
            "m_Rgroups",
            "m_attachmentPointIdx",
            "combine_offset",
            "offset",
        ]
        for monomer in molecule.monomers:
            monomer["bond_idx"] = []  # Initialize bond_idx as an empty list
            _ = [
                monomer.pop(key, None) for key in keys_to_remove
            ]  # Remove unwanted keys

            for idx, bond in enumerate(non_peptide_bondlist):
                if monomer["res-idx"] not in bond:
                    continue
                monomer["bond_idx"].append(idx)

        return svg, molecule, smiles, helm
    except PyMongoError as ce:
        logger.error(f"ConnectionError: {ce}")
        raise ce
    except ValueError as ve:
        logger.error(f"ValueError: {ve}")
        raise ve
    except Exception as e:
        logger.error(f"Unexpected error: {e}")
        raise e


def generate_pdb(
    biln_sequence: str,
    without_ss: bool = True,
    secstruct: str = None,
    outname: str = None,
    no_hydrogens: bool = False,
    is_protonated: bool = False,
    ph_value: float = 7.4,
):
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
    molecule = Molecule(seq, depiction="local")
    romol = molecule.get_molecule(fmt="ROMol")

    # Get the SMILES string from the RDKit ROMol object
    smiles = Chem.MolToSmiles(romol, canonical=True, isomericSmiles=True)

    if is_protonated:
        # --- Protonate before conformer generation ---
        logger.info("Protonating ROMol according to pH before conformer generation")
        try:
            romol_protonated, protonated_smiles = protonate_romol_for_ph(
                romol, ph_value=ph_value
            )
            romol = romol_protonated
            smiles = protonated_smiles
        except Exception as e:
            logger.warning(
                f"Protonation before conformer generation failed ({e}); "
                "falling back to non-protonated ROMol."
            )
        logger.info("Protonation step completed from generate_pdb")
        logger.info(f"Protonated SMILES: {smiles}")

    ss_input = None
    if not without_ss:
        logger.info("Secondary structure prediction enabled")
        try:
            fasta = Conformer.get_peptide(biln_sequence)
        except Exception as e:
            raise ValueError(f"Error in extracting peptide sequence: {e}")
        sequence_length = seq.length()

        if secstruct:
            logger.info("Validating user-provided secondary structure")
            invalid = [
                v for v in secstruct if v not in ConformerConstants.expected_ss_symbols
            ]
            if invalid:
                raise ValueError(
                    f"Invalid secondary structure symbols: {', '.join(invalid)}. "
                    f"Expected: {', '.join(ConformerConstants.expected_ss_symbols)}"
                )
            if len(secstruct) != sequence_length:
                raise ValueError(
                    f"Secondary structure length ({len(secstruct)}) does not match peptide length ({sequence_length})."
                )
            ss_input = secstruct
        else:
            logger.info("Predicting secondary structure from sequence")
            ss_input = SecStructPredictor.predict_active_ss(fasta)
    else:
        logger.info("Skipping secondary structure prediction")

    # Generate the conformer; this will also generate a PDB file named with `output_name`
    romol = Conformer.generate_conformer(
        romol,
        ss_value=ss_input,
        output_name=outname,
        isRandomCoordsWithSS=True,
        generate_pdb=True,
    )

    if no_hydrogens:
        logger.info("Removing hydrogens from the molecule")
        romol = Chem.RemoveHs(romol)
    pdb_string = MolToPDBBlock(romol)  # romol

    # smiles = Chem.MolToSmiles(romol_no_hydrogens, canonical=True, isomericSmiles=True)
    sdf_string = Chem.MolToMolBlock(romol, includeStereo=True)

    # Write SMILES string
    # with open(f"{outname}.smi", "w") as smi_out:
    #     smi_out.write(smiles.strip() + "\n")

    # # Write SDF string
    # with open(f"{outname}.sdf", "w") as sdf_out:
    #     sdf_out.write(sdf_string.strip() + "\n")
    return pdb_string, smiles, sdf_string


# from app.lib.conformer_v2 import ScaffoldMapping
# def generate_pdb_from_template(
#     biln: str,
#     is_dssp: bool = True,
#     scaffold_mapping: ScaffoldMapping = None,
#     outname: str = None,
#     no_hydrogens: bool = False,
#     is_protonated: bool = False,
#     ph_value: float = 7.4,
# ):
#     pass


if __name__ == "__main__":

    # Start the Sequence object
    biln = "N-Iva-F-D-I-meT-N-A-L-W-Y-Aib-K"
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
        mon = monomer["m_romol"]

    # Generate the RDKit object
    mol = Molecule(seq)
    romol = mol.get_molecule(fmt="ROMol")

    Chem.MolToSmiles(romol)
