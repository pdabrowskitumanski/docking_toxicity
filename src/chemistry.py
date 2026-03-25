import logging
import tempfile
from pathlib import Path
import openbabel.pybel as pybel
from rdkit import Chem
from rdkit.Chem import AllChem

LOGGER = logging.getLogger(__name__)


def generate_conformations(
    smiles: str,
    output_path: str | Path,
    num_conformers: int = 10,
) -> Path:
    """Build 3D conformers from SMILES and write them as separate records to an SDF file.

    Embeds multiple conformers with ETKDG, then energy-minimizes with MMFF if parameters
    exist, otherwise UFF per conformer.
    """
    if num_conformers < 1:
        raise ValueError("num_conformers must be at least 1")

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid SMILES: {smiles!r}")

    mol = Chem.AddHs(mol)
    params = getattr(AllChem, "ETKDGv3", AllChem.ETKDG)()
    cids = AllChem.EmbedMultipleConfs(mol, numConfs=num_conformers, params=params)
    if not cids:
        raise RuntimeError("RDKit failed to embed any conformers for this structure")

    if AllChem.MMFFHasAllMoleculeParams(mol):
        AllChem.MMFFOptimizeMoleculeConfs(mol)
    else:
        for cid in range(mol.GetNumConformers()):
            AllChem.UFFOptimizeMolecule(mol, confId=cid)

    out = Path(output_path)
    out.parent.mkdir(parents=True, exist_ok=True)

    writer = Chem.SDWriter(str(out))
    try:
        for cid in range(mol.GetNumConformers()):
            writer.write(mol, confId=cid)
    finally:
        writer.close()

    return out


def read_molecule_from_sdf(sdf_path: str | Path, record_index: int = 0) -> pybel.Molecule:
    """Load a single molecule record from a multi-record SDF file."""
    if record_index < 0:
        raise ValueError("record_index must be non-negative")

    for i, mol in enumerate(pybel.readfile("sdf", str(sdf_path))):
        if i == record_index:
            return mol

    raise ValueError(f"No SDF record at index {record_index} in {sdf_path!r}")


def standardize_protonation(mol: pybel.Molecule, *, ph: float = 7.4) -> None:
    """Adjust protonation state for physiological pH using Open Babel, then add hydrogens."""
    if not mol.OBMol.CorrectForPH(ph):
        LOGGER.warning("Open Babel CorrectForPH returned false for pH=%s", ph)
    mol.addh()


def minimize_conformation(
    mol: pybel.Molecule,
    *,
    forcefield: str = "mmff94",
    steps: int = 500,
) -> None:
    """Energy-minimize the current 3D structure (MMFF94 by default, UFF fallback)."""
    try:
        mol.localopt(forcefield=forcefield, steps=steps)
    except Exception:
        LOGGER.debug("MMFF/localopt failed; retrying with UFF", exc_info=True)
        mol.localopt(forcefield="uff", steps=steps)


def save_ligand_pdbqt(
    mol: pybel.Molecule,
    output_path: str | Path,
    *,
    overwrite: bool = True,
) -> Path:
    """Write a single-molecule AutoDock/Vina-style PDBQT file."""
    out = Path(output_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    mol.write("pdbqt", filename=str(out), overwrite=overwrite)
    return out


def smiles_to_pdbqt_conformers(
    smiles: str,
    output_dir: str | Path,
    *,
    base_name: str = "ligand",
    num_conformers: int = 10,
    physiological_ph: float = 7.4,
    minimize_steps: int = 500,
    forcefield: str = "mmff94",
) -> list[Path]:
    """SMILES → RDKit multi-conformer SDF → pH-correct → minimize → one PDBQT per conformer."""
    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    with tempfile.TemporaryDirectory() as tmp:
        sdf_path = Path(tmp) / "conformers.sdf"
        generate_conformations(smiles, sdf_path, num_conformers=num_conformers)

        written: list[Path] = []
        for i, mol in enumerate(pybel.readfile("sdf", str(sdf_path))):
            standardize_protonation(mol, ph=physiological_ph)
            minimize_conformation(mol, forcefield=forcefield, steps=minimize_steps)
            path = out_dir / f"{base_name}_{i + 1:03d}.pdbqt"
            written.append(save_ligand_pdbqt(mol, path))

        if not written:
            raise RuntimeError("No conformers were produced from the intermediate SDF")

    return written
