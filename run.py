from pathlib import Path

import click

from src.proteins import dock


@click.group()
def cli() -> None:
    """Docking and ligand preparation CLI."""


@cli.group("protein")
def protein_group() -> None:
    """Receptor–ligand docking."""


@protein_group.command("dock")
@click.argument(
    "protein",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
)
@click.argument(
    "ligand",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
)
@click.argument(
    "output",
    type=click.Path(path_type=Path),
)
def protein_dock(protein: Path, ligand: Path, output: Path) -> None:
    """Dock LIGAND to PROTEIN (PDBQT); write poses to OUTPUT."""
    try:
        dock(protein, ligand, output)
    except ValueError as exc:
        raise click.ClickException(str(exc)) from exc
    except RuntimeError as exc:
        raise click.ClickException(str(exc)) from exc


@cli.group("ligand")
def ligand_group() -> None:
    """Ligand building and export."""


@ligand_group.command("conformers")
@click.option(
    "-s",
    "--smiles",
    required=True,
    help="SMILES string for the ligand.",
)
@click.option(
    "-n",
    "--num-conformers",
    default=10,
    show_default=True,
    type=click.IntRange(min=1),
    help="Number of 3D conformations to generate.",
)
@click.argument(
    "output",
    type=click.Path(path_type=Path),
)
def ligand_conformers(smiles: str, num_conformers: int, output: Path) -> None:
    """Generate 3D conformers from SMILES and write an SDF file."""
    from src.chemistry import generate_conformations

    try:
        generate_conformations(smiles, output, num_conformers=num_conformers)
    except (ValueError, RuntimeError) as exc:
        raise click.ClickException(str(exc)) from exc


@cli.group("molecules")
def molecules_group() -> None:
    """End-to-end small-molecule preparation pipelines."""


@molecules_group.command("prepare")
@click.option(
    "-s",
    "--smiles",
    required=True,
    help="Input SMILES.",
)
@click.option(
    "-n",
    "--num-conformers",
    default=10,
    show_default=True,
    type=click.IntRange(min=1),
    help="Number of conformers to generate before pH correction and minimization.",
)
@click.option(
    "--base-name",
    default="ligand",
    show_default=True,
    help="Output file stem: <base-name>_001.pdbqt, ...",
)
@click.option(
    "--ph",
    default=7.4,
    show_default=True,
    type=float,
    help="Target pH for Open Babel protonation correction.",
)
@click.option(
    "--minimize-steps",
    default=500,
    show_default=True,
    type=click.IntRange(min=1),
    help="Force-field minimization steps per conformer.",
)
@click.option(
    "--forcefield",
    default="mmff94",
    show_default=True,
    type=str,
    help="Primary Open Babel force field (UFF used as fallback).",
)
@click.argument(
    "output_dir",
    type=click.Path(path_type=Path, file_okay=False),
)
def molecules_prepare(
    smiles: str,
    num_conformers: int,
    base_name: str,
    ph: float,
    minimize_steps: int,
    forcefield: str,
    output_dir: Path,
) -> None:
    """SMILES → conformers → physiological pH → minimize → multiple PDBQT files in OUTPUT_DIR."""
    from src.chemistry import smiles_to_pdbqt_conformers

    try:
        paths = smiles_to_pdbqt_conformers(
            smiles,
            output_dir,
            base_name=base_name,
            num_conformers=num_conformers,
            physiological_ph=ph,
            minimize_steps=minimize_steps,
            forcefield=forcefield,
        )
    except (ValueError, RuntimeError) as exc:
        raise click.ClickException(str(exc)) from exc

    click.echo(f"Wrote {len(paths)} PDBQT file(s) to {output_dir}:")
    for p in paths:
        click.echo(f"  {p}")


if __name__ == "__main__":
    cli()
