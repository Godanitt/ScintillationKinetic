"""Repository locations."""

from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
LEVELS = DATA / "levels"
MODELS = ROOT / "models"
OUTPUT = ROOT / "output"
PREDICTIONS = OUTPUT / "predictions"
FIGURES = OUTPUT / "figures"
# Repository where the parameters were fitted (only needed by the cross-check test).
FIT_REPOSITORY = ROOT.parent / "ScintillationModel_RareGasMixtures"
