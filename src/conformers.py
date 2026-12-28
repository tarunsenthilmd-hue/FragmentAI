"""Conformer sampling and clustering."""

import csv, json, math
import numpy as np
from rdkit import Chem, rdBase
from rdkit.Chem import AllChem, rdMolTransforms as geom, rdMolAlign

from paths import OUT, DATA_DIR

N, SEED = 100, 2027
TARGET, BAND, CUTOFF, RMS = 107.5, 15.0, 3.2, 0.35
RINGS = {"ortho": "c1ccccc1O", "meta": "c1cccc(O)c1", "para": "c1ccc(O)cc1"}
STATES = {"O-protonated": "CC(=[OH+])N", "neutral": "CC(=O)N"}


def measure(conf, indices):
    a, b, c = indices
    distance = geom.GetBondLength(conf, a, b)  # Euclidean, even for a nonbonded pair
    angle = geom.GetAngleDeg(conf, a, b, c)
    # independent dot product checks that C is at the vertex
    xyz = conf.GetPositions()
    u, v = xyz[a] - xyz[b], xyz[c] - xyz[b]
    cosine = u @ v / (np.linalg.norm(u) * np.linalg.norm(v))
    assert abs(angle - math.degrees(math.acos(np.clip(cosine, -1, 1)))) < 1e-5
    assert abs(distance - np.linalg.norm(u)) < 1e-6
    return distance, angle


def sample(state, name, writer):
    smi = STATES[state] + RINGS[name]
    m = Chem.AddHs(Chem.MolFromSmiles(smi))
    ((a, _),) = m.GetSubstructMatches(Chem.MolFromSmarts("[OH;+0]-c"))
    ((b, c, _),) = m.GetSubstructMatches(Chem.MolFromSmarts("[C](=[O])-[N]"))
    idx = (a, b, c)
    assert Chem.GetFormalCharge(m) == int(state == "O-protonated")
    params = AllChem.ETKDGv3()
    params.randomSeed, params.numThreads, params.pruneRmsThresh = SEED, 1, -1
    ids = list(AllChem.EmbedMultipleConfs(m, N, params))
    if not ids or not AllChem.MMFFHasAllMoleculeParams(m):
        raise RuntimeError("Embedding or MMFF setup failed for " + smi)
    opt = AllChem.MMFFOptimizeMoleculeConfs(
        m, mmffVariant="MMFF94s", maxIters=1500, numThreads=1
    )
    good = sorted(
        (e, i) for i, (status, e) in zip(ids, opt) if status == 0 and math.isfinite(e)
    )
    if not good:
        raise RuntimeError("No converged structures for " + smi)
    # Greedy minimum-energy-first clustering. Keep O-H and N-H, ignore carbon H.
    amap = [
        (x.GetIdx(), x.GetIdx())
        for x in m.GetAtoms()
        if x.GetAtomicNum() != 1 or x.GetNeighbors()[0].GetAtomicNum() != 6
    ]
    reps, rows, coords = [], [], {}
    for energy, i in good:
        rep = next(
            (
                j
                for j in reps
                if rdMolAlign.GetAlignmentTransform(
                    m, m, prbCid=i, refCid=j, atomMap=amap
                )[0]
                < RMS
            ),
            i,
        )
        d, angle = measure(m.GetConformer(i), idx)
        delta = energy - good[0][0]
        hit = d <= CUTOFF and abs(angle - TARGET) <= BAND
        row = dict(
            state=state,
            isomer=name,
            id=i,
            representative=rep,
            distance_A=d,
            angle_deg=angle,
            relative_kcal_mol=delta,
            in_window=hit,
        )
        rows.append(row)
        if rep == i:
            reps.append(i)
            coords[i] = m.GetConformer(i).GetPositions().round(5).tolist()
            for key, value in row.items():
                m.SetProp(key, str(value))
            m.SetProp("_Name", f"{state} {name} #{i}")
            writer.write(m, confId=i)
    return dict(
        name=name,
        state=state,
        smiles=smi,
        embedded=len(ids),
        rows=rows,
        idx=idx,
        coords=coords,
        atoms=[x.GetSymbol() for x in m.GetAtoms()],
        bonds=[(x.GetBeginAtomIdx(), x.GetEndAtomIdx()) for x in m.GetBonds()],
    )


def main():
    with Chem.SDWriter(str(OUT / "representatives.sdf")) as writer:
        groups = [sample(st, n, writer) for st in STATES for n in RINGS]
    with (OUT / "conformers.csv").open("w", newline="") as out:
        w = csv.DictWriter(out, fieldnames=groups[0]["rows"][0].keys())
        w.writeheader()
        for g in groups:
            rows = g["rows"]
            w.writerows(rows)
            reps = [r for r in rows if r["id"] == r["representative"]]
            print(
                g["state"],
                g["name"],
                len(rows),
                "converged,",
                len(reps),
                "representatives,",
                sum(r["in_window"] for r in rows),
                "raw hits,",
                sum(r["in_window"] for r in reps),
                "rep hits",
            )
            for r in reps:
                print(
                    "  %.3f A  %.1f deg  %.2f kcal/mol"
                    % (r["distance_A"], r["angle_deg"], r["relative_kcal_mol"])
                )
    data = dict(
        groups=groups,
        N=N,
        seed=SEED,
        target=TARGET,
        band=BAND,
        cutoff=CUTOFF,
        rms=RMS,
        version=rdBase.rdkitVersion,
    )
    (OUT / "geometry_report.html").write_text(
        PAGE.replace("__DATA__", json.dumps(data, allow_nan=False)), encoding="utf-8"
    )
    print("Open", OUT / "geometry_report.html")


PAGE = (DATA_DIR / "geometry.template").read_text(encoding="utf8")
