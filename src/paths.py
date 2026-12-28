from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results"
DATA_DIR = ROOT / "data"
OUT.mkdir(exist_ok=True)
