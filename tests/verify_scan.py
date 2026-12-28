from rdkit import Chem
from rdkit.Chem import rdMolTransforms as T
from torsion_scan import atoms, wrap, MAX_ERROR
import csv
from paths import OUT as root


def read(name):
    with (root / name).open() as f:
        return list(csv.DictReader(f))


rows = read("scan.csv")
trials = read("all_starts.csv")


def key(r):
    return r["state"], r["isomer"], int(r["target"])


assert len(rows) == len(set(map(key, rows))) == 216
mols = list(Chem.SDMolSupplier(str(root / "scan_structures.sdf"), removeHs=False))
assert len(mols) == len(rows)
for r, m in zip(rows, mols):
    tor, attack, hb = atoms(m)
    q = m.GetConformer()
    assert abs(wrap(T.GetDihedralDeg(q, *tor) - int(r["target"]))) < MAX_ERROR + 0.03
    assert abs(T.GetAngleDeg(q, *attack) - float(r["angle"])) < 0.03
    assert abs(T.GetBondLength(q, *hb[1:]) - float(r["HA"])) < 0.001
    assert float(r["energy"]) == min(
        float(x["energy"]) for x in trials if key(x) == key(r)
    )
print(
    "Verified", len(rows), "selected geometries from", len(trials), "converged starts"
)
