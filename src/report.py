"""Build one offline HTML file with embedded plots, diagrams and 3D viewers."""

import base64, csv
from paths import OUT, ROOT, DATA_DIR
from peaks import metrics, compare, predict, DATA, ISOMERS


def generate():
    def encode(name):
        return base64.b64encode((OUT / name).read_bytes()).decode()

    page = (DATA_DIR / "overview.template").read_text(encoding="utf8")
    for tag, name in [
        ("TOPO", "topology.png"),
        ("PATH", "acetaminophen_branches.png"),
        ("SPEC", "peak_report.html"),
        ("CONF", "geometry_report.html"),
        ("SCAN", "scan_report.html"),
    ]:
        page = page.replace("__" + tag + "__", encode(name))
    parent, ions = predict(ISOMERS["para"])
    table = ""
    for key, (author, ce, p) in DATA.items():
        a, n, f = metrics(compare(p, parent, ions))
        table += f'<tr><td><a href="https://massbank.eu/MassBank/RecordDisplay?id={key}">{key.split("-")[-1]}</a></td><td>{a} / {n}</td><td>{f:.1f}%</td></tr>'
    with (OUT / "scan.csv").open() as f:
        scan = list(csv.DictReader(f))
    (ROOT / "FragmentAI.html").write_text(
        page.replace("__ROWS__", table).replace("__COUNT__", str(len(scan))),
        encoding="utf8",
    )
