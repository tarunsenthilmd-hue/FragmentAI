"""Relaxed aryl-N scans.
Uses explicit H, all cluster representatives from the conformer stage.
"""

import csv, json, math
from collections import defaultdict
from rdkit import Chem, rdBase
from rdkit.Chem import AllChem, rdMolTransforms as T

from paths import OUT as HERE, DATA_DIR

ANGLES = range(0, 360, 10)
FF = "MMFF94s"
MAX_ERROR = 0.05


def atoms(m):
    # Pick the ring neighbor on the short path to OH. For para, break the tie by index.
    ((phenol, phc),) = m.GetSubstructMatches(Chem.MolFromSmarts("[OH]-c"))
    ((carbon, oxygen, n, ipso),) = m.GetSubstructMatches(
        Chem.MolFromSmarts("C(=O)-N-c")
    )
    ring = [
        a.GetIdx() for a in m.GetAtomWithIdx(ipso).GetNeighbors() if a.GetIsAromatic()
    ]

    def proximity(i):
        return (0 if i == phc else len(Chem.GetShortestPath(m, i, phc)), i)

    torsion = (min(ring, key=proximity), ipso, n, carbon)
    donor, acceptor = (oxygen, phenol) if Chem.GetFormalCharge(m) else (phenol, oxygen)
    (h,) = [
        x.GetIdx()
        for x in m.GetAtomWithIdx(donor).GetNeighbors()
        if x.GetAtomicNum() == 1
    ]
    return torsion, (phenol, carbon, oxygen), (donor, h, acceptor)


def wrap(x):
    return (x + 180) % 360 - 180


def trial(seed, goal, idx):
    m = Chem.Mol(seed)
    p = AllChem.MMFFGetMoleculeProperties(m, mmffVariant=FF)
    if p is None:
        raise ValueError("Missing MMFF parameters")
    q = m.GetConformer()
    tor, attack, hb = idx
    T.SetDihedralDeg(q, *tor, wrap(goal))
    for k in (10.0, 100.0):
        f = AllChem.MMFFGetMoleculeForceField(m, p)
        f.MMFFAddTorsionConstraint(*tor, False, wrap(goal), wrap(goal), k)
        f.Initialize()
        status = f.Minimize(maxIts=1500)
        actual = T.GetDihedralDeg(q, *tor)
        if status == 0 and abs(wrap(actual - goal)) <= MAX_ERROR:
            break
    else:
        return None
    # Fresh field: score this geometry without the artificial restraint energy.
    e = AllChem.MMFFGetMoleculeForceField(m, p).CalcEnergy()
    if not math.isfinite(e):
        return None
    dist = lambda a, b: T.GetBondLength(q, a, b)
    gap = dist(*attack[:2])
    ang = T.GetAngleDeg(q, *attack)
    r = dict(
        state=m.GetProp("state"),
        isomer=m.GetProp("isomer"),
        target=goal,
        actual=goal + wrap(actual - goal),
        start=int(seed.GetProp("id")),
        energy=e,
        gap=gap,
        angle=ang,
        HA=dist(*hb[1:]),
        OO=dist(hb[0], hb[2]),
        DHA=T.GetAngleDeg(q, *hb),
        window=gap <= 3.2 and abs(ang - 107.5) <= 15,
    )
    return r, m


def save(name, rows):
    with (HERE / name).open("w", newline="") as stream:
        w = csv.DictWriter(stream, fieldnames=rows[0].keys())
        w.writeheader()
        w.writerows(rows)


def run():
    groups = defaultdict(list)
    for mol in Chem.SDMolSupplier(str(HERE / "representatives.sdf"), removeHs=False):
        if mol is None:
            raise ValueError("Unreadable seed")
        groups[(mol.GetProp("state"), mol.GetProp("isomer"))].append(mol)
    scans = []
    best = []
    trials = []
    failures = []
    with Chem.SDWriter(str(HERE / "scan_structures.sdf")) as writer:
        for (state, iso), seeds in groups.items():
            m = seeds[0]
            idx = atoms(m)
            assert all(atoms(s) == idx for s in seeds)
            bins = defaultdict(list)
            for goal in ANGLES:
                results = []
                for seed in seeds:
                    ans = trial(seed, goal, idx)
                    if ans:
                        ans[0]["route"] = "seed"
                        results.append(ans)
                    else:
                        failures.append((state, iso, goal, seed.GetProp("id")))
                if not results:
                    raise RuntimeError(f"No convergence {state} {iso} {goal}")
                bins[goal] = results
            # Warm-start independent clockwise and counterclockwise sweeps.
            for direction in (1, -1):
                previous = min(bins[0], key=lambda x: x[0]["energy"])[1]
                for step in range(10, 361, 10):
                    goal = (direction * step) % 360
                    ans = trial(previous, goal, idx)
                    if ans:
                        ans[0]["route"] = "forward" if direction == 1 else "reverse"
                        ans[0]["start"] = ""
                        bins[goal].append(ans)
                        previous = ans[1]
                    else:
                        failures.append((state, iso, goal, direction))
                        previous = min(bins[goal], key=lambda x: x[0]["energy"])[1]
            winners = [min(bins[g], key=lambda x: x[0]["energy"]) for g in ANGLES]
            trials.extend(row for pairs in bins.values() for row, _ in pairs)
            ref = min(r["energy"] for r, _ in winners)
            for r in trials:
                if (r["state"], r["isomer"]) == (state, iso):
                    r["delta"] = r["energy"] - ref
            frames = []
            for row, model in winners:
                best.append(row)
                for key in list(model.GetPropNames()):
                    model.ClearProp(key)
                model.SetProp("_Name", f"{state} {iso} {row['target']} deg")
                for key, value in row.items():
                    model.SetProp(key, str(value))
                writer.write(model)
                frames.append(
                    dict(
                        **row,
                        xyz=model.GetConformer().GetPositions().round(5).tolist(),
                        options=[
                            dict(
                                **r,
                                xyz=alt.GetConformer().GetPositions().round(5).tolist(),
                            )
                            for r, alt in sorted(
                                bins[row["target"]], key=lambda x: x[0]["energy"]
                            )
                        ],
                    )
                )
            scans.append(
                dict(
                    state=state,
                    iso=iso,
                    frames=frames,
                    indices=idx,
                    n=len(seeds),
                    symbols=[a.GetSymbol() for a in m.GetAtoms()],
                    bonds=[
                        (b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in m.GetBonds()
                    ],
                )
            )
            low = min(frames, key=lambda f: f["delta"])
            print(
                state,
                iso,
                "minimum at",
                low["target"],
                "range",
                round(max(f["delta"] for f in frames), 3),
                "hits",
                sum(f["window"] for f in frames),
                flush=True,
            )
    save("scan.csv", best)
    save("all_starts.csv", trials)
    data = json.dumps(
        dict(groups=scans, version=rdBase.rdkitVersion, failed=failures),
        allow_nan=False,
    )
    (HERE / "scan_report.html").write_text(
        (DATA_DIR / "viewer.template")
        .read_text(encoding="utf8")
        .replace("__DATA__", data),
        encoding="utf8",
    )
    print(
        len(best),
        "selected geometries,",
        len(trials),
        "accepted starts, failures:",
        failures,
    )
    print("Open", HERE / "scan_report.html")


if __name__ == "__main__":
    run()
