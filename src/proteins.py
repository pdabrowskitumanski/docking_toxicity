import logging
import os
import subprocess
from pathlib import Path

from dotenv import load_dotenv
from rich.logging import RichHandler

LOGGER = logging.getLogger(__name__)
if not LOGGER.handlers:
    LOGGER.setLevel(logging.INFO)
    LOGGER.addHandler(RichHandler(rich_tracebacks=True))
    LOGGER.propagate = False

load_dotenv(Path(__file__).resolve().parent.parent / ".env")


def dock(
    protein: str | Path,
    ligand: str | Path,
    output_file: str | Path,
    center_x: float = 0,
    center_y: float = 0,
    center_z: float = 0,
    size_x: float = 20,
    size_y: float = 20,
    size_z: float = 20,
) -> subprocess.CompletedProcess[str]:
    """Run AutoDock Vina docking with default box center and size."""
    vina_path = os.getenv("VINA_PATH")
    if not vina_path:
        raise ValueError("VINA_PATH is not set in .env")

    cmd = [
        vina_path,
        "--receptor",
        str(protein),
        "--ligand",
        str(ligand),
        "--center_x",
        str(center_x),
        "--center_y",
        str(center_y),
        "--center_z",
        str(center_z),
        "--size_x",
        str(size_x),
        "--size_y",
        str(size_y),
        "--size_z",
        str(size_z),
        "--out",
        str(output_file),
    ]

    LOGGER.info("Starting docking: protein=%s ligand=%s", protein, ligand)
    result = subprocess.run(cmd, capture_output=True, text=True)

    if result.returncode == 0:
        LOGGER.info("Docking finished successfully. Output: %s", output_file)
    else:
        LOGGER.error("Docking failed with code %s", result.returncode)
        if result.stderr:
            LOGGER.error(result.stderr.strip())
        raise RuntimeError("AutoDock Vina docking failed")

    return result
