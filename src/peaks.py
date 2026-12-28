"""Offline acetaminophen mass check.
Peak lists transcribed from MassBank (CC BY). Credits and links below.
Calculated mass matches do not determine isomer, protonation site or mechanism.
"""

import csv
import networkx as nx
from rdkit import Chem
from chemistry import build, ISOMERS
from paths import OUT, DATA_DIR

PPM = 5.0
DATA = {}
with (DATA_DIR / "massbank.csv").open() as f:
    for r in csv.DictReader(f):
        DATA.setdefault(r["accession"], (r["authors"], r["collision_label"], []))[
            2
        ].append((float(r["mz"]), float(r["intensity"])))


def position(smiles):
    """For one benzene ring with one amide N and one phenolic OH."""
    mol = Chem.MolFromSmiles(smiles)
    ring = nx.Graph(
        (b.GetBeginAtomIdx(), b.GetEndAtomIdx())
        for b in mol.GetBonds()
        if b.GetIsAromatic()
    )

    def anchor(pattern):
        (match,) = mol.GetSubstructMatches(Chem.MolFromSmarts(pattern))
        return match[0]

    d = nx.shortest_path_length(ring, anchor("c-[NH]-C=O"), anchor("c-[OH]"))
    return d, {1: "ortho", 2: "meta", 3: "para"}[d]


def predict(smiles):
    g = build({"input": smiles})
    (root,) = [k for k in g if g.in_degree(k) == 0]
    # Isomeric candidates at the same mass share one peak. Preserve all structures.
    by_mass = {}
    for k in sorted(nx.descendants(g, root)):
        by_mass.setdefault(round(g.nodes[k]["mz"], 10), []).append(k)
    products = sorted(
        (g.nodes[keys[0]]["mz"], " | ".join(keys)) for keys in by_mass.values()
    )
    return (g.nodes[root]["mz"], root), products


def compare(peaks, parent, products, tol=PPM):
    # Candidate windows are disjoint for this demo. Refuse to double-count overlaps.
    rows, seen = [], set()
    for obs, intensity in sorted(peaks):
        hits = []
        for calc, key in [parent] + products:
            error = 1e6 * (obs - calc) / calc
            if abs(error) <= tol:
                hits.append((calc, key, error))
        if len(hits) > 1 or (hits and hits[0][1] in seen):
            raise ValueError(
                "Ambiguous peak assignment. Inspect tolerance and isobars."
            )
        if hits:
            calc, key, error = hits[0]
            seen.add(key)
            status = "precursor" if key == parent[1] else "matched"
            rows.append((status, obs, intensity, calc, error, key))
        else:
            rows.append(("unmatched", obs, intensity, None, None, ""))
    for calc, key in products:
        if key not in seen:
            rows.append(("unobserved", None, None, calc, None, key))
    return rows


def metrics(rows):
    fragments = [r for r in rows if r[0] in ("matched", "unmatched")]
    hits = [r for r in fragments if r[0] == "matched"]
    total = sum(r[2] for r in fragments)
    return (
        len(hits),
        len(fragments),
        100 * sum(r[2] for r in hits) / total if total else 0,
    )


def chart(rows):
    # Observed sticks use square-root scaling to keep small peaks visible.
    # Predicted ticks below the axis have no intensity.
    colors = dict(matched="#007969", unmatched="#8996a8", precursor="#7853ba")
    peak = max(r[2] for r in rows if r[2])
    x = lambda m: 58 + (m - 60) * 9.3
    svg = [
        '<svg viewBox="0 0 1020 260" role="img" aria-label="Observed peaks and predicted fragment positions">'
    ]
    for tick in range(60, 161, 10):
        a = x(tick)
        svg.append(
            f'<path d="M{a} 18V190" stroke="#dde4ec"/><text x="{a}" y="249">{tick}</text>'
        )
    svg.append('<path d="M58 190H988" stroke="#53667a"/>')
    for status, obs, I, calc, ppm, key in rows:
        if obs:
            a = x(obs)
            y = 190 - 147 * (I / peak) ** 0.5
            svg.append(
                f'<path d="M{a} 190V{y}" stroke="{colors[status]}" stroke-width="4"><title>{obs:.4f} | {I:.2f} | {status}</title></path>'
            )
            if status in ("matched", "precursor"):
                svg.append(f'<text x="{a}" y="{y - 10}">{obs:.4f}</text>')
        if calc and status != "precursor":
            a = x(calc)
            svg.append(
                f'<path d="M{a} 196v19" stroke="#d86a23" stroke-width="5"><title>Calculated {calc:.5f}</title></path>'
            )
    return "".join(svg) + "</svg>"


def main():
    parent, products = predict(ISOMERS["para"])
    html = """<!doctype html><meta charset="utf-8"><meta name="viewport" content="width=device-width">
<title>FragmentAI | Acetaminophen</title><style>
body{max-width:1000px;margin:auto;padding:4%;font:16px/1.5 system-ui;color:#20364d;background:#f3f6f9}
section{background:white;border-radius:15px;padding:3%;margin:24px 0;overflow:auto}
h1,h2{line-height:1.2;margin:8px 0}b,a,.matched{color:#007969}
svg{width:100%;min-width:600px}text{text-anchor:middle;fill:#314861;font:14px system-ui}
table{width:100%;font-variant-numeric:tabular-nums;border-collapse:collapse}
td,th{text-align:right;padding:7px;border-bottom:1px solid #dde4ec}td:first-child,th:first-child{text-align:left}
.unobserved{color:#aa4613}.precursor{color:#7853ba}small{color:#516478}</style>
<b>FragmentAI &nbsp; / &nbsp; MS²</b><h1>Acetaminophen peak matching</h1>"""
    html += f"""<p>±{PPM:g} ppm against displayed MassBank values. The precursor is excluded from both fragment metrics.
These spectra informed the rules, so this is a retrospective check. The records differ in experimental conditions.</p>
<b>Green</b> matched &nbsp; · &nbsp; Gray unmatched &nbsp; · &nbsp; <span class="precursor">Purple precursor</span>
&nbsp; · &nbsp; <span class="unobserved">Orange predicted m/z</span><br>
<small>Horizontal axis in m/z. Heights show square roots of observed intensities relative to each spectrum’s maximum.
Hover over a stick for details. Prediction ticks carry no intensity information.</small>"""
    with (OUT / "peak_matches.csv").open("w", newline="") as out:
        writer = csv.writer(out)
        writer.writerow(
            [
                "accession",
                "status",
                "observed_mz",
                "raw_intensity",
                "calculated_mz",
                "error_ppm",
                "candidate_smiles",
            ]
        )
        for accession, (authors, ce, peaks) in DATA.items():
            rows = compare(peaks, parent, products)
            hits, n, fraction = metrics(rows)
            summary = f"{hits}/{len(products)} predictions matched · {hits}/{n} product peaks matched · {fraction:.1f}% of listed product intensity"
            print(accession, summary)
            html += (
                f"<section><h2>{accession.split('-')[-1]} &nbsp; · &nbsp; {ce}</h2><b>{summary}</b>"
                + chart(rows)
            )
            html += "<details open><summary>Peak assignments</summary><table><tr><th>Status</th><th>Observed</th><th>Intensity</th><th>Calculated</th><th>Error (ppm)</th></tr>"
            for row in rows:
                writer.writerow([accession, *row])
                status, *values = row[:-1]
                cells = [
                    format(v, fmt) if v is not None else "—"
                    for v, fmt in zip(values, [".4f", ",.2f", ".5f", "+.2f"])
                ]
                html += (
                    f'<tr class="{status}"><td>{status}</td>'
                    + "".join(f"<td>{v}</td>" for v in cells)
                    + "</tr>"
                )
            html += f'</table></details><p><small>Peak data adapted from <a href="https://massbank.eu/MassBank/RecordDisplay?id={accession}">MassBank {accession}</a> · {authors} · CC BY</small></p></section>'
    html += "<section><h2>Can mass distinguish these isomers?</h2><table><tr><th>Position</th><th>Ring distance</th><th>Calculated fragment m/z</th></tr>"
    for smi in ISOMERS.values():
        d, name = position(smi)
        mz = ", ".join(f"{m:.5f}" for m, _ in predict(smi)[1])
        print(name, d, mz)
        html += f"<tr><td>{name}</td><td>{d}</td><td>{mz}</td></tr>"
    html += "</table><p>Only para is acetaminophen. The other two are computational controls. The ortho rule adds a second candidate at 134.06004, counted once. Equal masses can represent different structures. Neither the oxygen lost nor the sequence is established by these matches.</p></section>"
    (OUT / "peak_report.html").write_text(html, encoding="utf-8")
    print("Open", OUT / "peak_report.html")


if __name__ == "__main__":
    main()
