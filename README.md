# docking

Small toolkit for preparing ligands (SMILES → PDBQT) and running **AutoDock Vina** from the command line, managed with **[uv](https://github.com/astral-sh/uv)**.

## Requirements

- **[uv](https://docs.astral.sh/uv/)** (installs the correct Python version and dependencies)
- **Python 3.11** (the project is pinned to `>=3.11,<3.12` for compatible **RDKit** wheels)
- **AutoDock Vina** executable on your machine (only for docking)

## Installation

From the repository root:

```bash
uv sync
```

This creates `.venv` and installs all dependencies from `pyproject.toml` / `uv.lock`.

### Vina path (docking only)

Docking reads the Vina binary path from a **`.env`** file in the project root (same directory as `pyproject.toml`). Create `.env` with:

```env
VINA_PATH=/full/path/to/vina
```

On macOS, if Vina is on your `PATH`, you can use something like:

```env
VINA_PATH=/opt/homebrew/bin/vina
```

Adjust the path for your system (Windows: path to `vina.exe` or equivalent).

## PDBQT generation (SMILES → multiple ligand PDBQT files)

The **`molecules prepare`** command builds several 3D conformers with **RDKit**, adjusts protonation near physiological pH with **Open Babel**, minimizes each conformer, and writes one **PDBQT** per pose into an output directory:

```bash
uv run python run.py molecules prepare \
  --smiles "CCO" \
  --num-conformers 5 \
  --base-name ethanol \
  ./out_pdbqt
```

This produces `./out_pdbqt/ethanol_001.pdbqt`, `ethanol_002.pdbqt`, and so on.

Useful options (see `--help` for the full list):

- `--ph` — target pH for protonation (default `7.4`)
- `--minimize-steps` — minimization steps per conformer (default `500`)
- `--forcefield` — Open Babel force field (default `mmff94`; UFF is used as a fallback in code)

To generate **SDF conformers only** (no PDBQT pipeline), use:

```bash
uv run python run.py ligand conformers --smiles "CCO" --num-conformers 10 conformers.sdf
```

## Docking (receptor + ligand PDBQT → poses)

Receptor and ligand must be in **PDBQT** format suitable for Vina. Run:

```bash
uv run python run.py protein dock RECEPTOR.pdbqt LIGAND.pdbqt OUTPUT.pdbqt
```

Example with local files:

```bash
uv run python run.py protein dock \
  ./data/receptor.pdbqt \
  ./data/ligand.pdbqt \
  ./results/docked_poses.pdbqt
```

Docking uses default search-box parameters from `src/proteins.py` (center `0,0,0`, size `20×20×20` Å) unless you change that code. Status messages use **Rich** logging on stderr.

## CLI overview

```bash
uv run python run.py --help
uv run python run.py molecules prepare --help
uv run python run.py protein dock --help
```

Commands are grouped as **`molecules`**, **`ligand`**, and **`protein`**.
