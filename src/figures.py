"""Draw the para branch and compare topology across isomers."""

from PIL import Image, ImageDraw, ImageFont
from rdkit.Chem import Draw
from rdkit import Chem
import csv
import networkx as nx
from paths import OUT as HERE
from chemistry import (
    build,
    ISOMERS,
    inspect,
    dehydration,
    cyclodehydration,
    mass,
    EXAMPLES,
)


def show_example(g, path):
    """Draw the acetaminophen subgraph. GraphML retains every molecule."""
    root = next(k for k, d in g.nodes(data=True) if d.get("name") == "Acetaminophen")

    def product(k, rule):
        return next(v for v in g[k] if g[k][v]["rule"] == rule)

    left = product(root, "ketene_loss")
    right = product(root, "dehydration")
    last = product(left, "ammonia_loss")
    img = Image.new("RGB", (1120, 1060), "#edf3f6")
    d = ImageDraw.Draw(img)
    ink, teal, rust = "#16344d", "#006962", "#9b441e"

    def label(x, y, s, size, color=ink):
        for file in ("DejaVuSans.ttf", "/System/Library/Fonts/Supplemental/Arial.ttf"):
            try:
                font = ImageFont.truetype(file, size)
                break
            except OSError:
                pass
        else:
            font = ImageFont.load_default(size=size)
        d.text((x, y), s, font=font, anchor="mm", fill=color)

    def card(k, x, y, title, color):
        d.rounded_rectangle((x - 224, y, x + 224, y + 213), 20, fill="white")
        label(x, y + 24, title, 21)
        img.paste(
            Draw.MolToImage(Chem.MolFromSmiles(k), size=(385, 123)), (x - 192, y + 42)
        )
        label(x, y + 186, f"m/z {g.nodes[k]['mz']:.5f}", 23, color)

    def arrow(a, b, x, y, color):
        e = g[a][b]
        d.line([(x, y), (x, y + 81)], color, width=4)
        d.polygon([(x - 8, y + 77), (x + 8, y + 77), (x, y + 90)], fill=color)
        label(x + 121, y + 43, f"- {e['loss']}   {e['da']:.5f} Da", 17, color)

    label(560, 42, "FragmentAI   /   Acetaminophen", 34)
    label(560, 86, "Two candidate pathways from the same protonated precursor", 22)
    card(root, 560, 122, "N-protonated model", ink)
    for x, node, col in [(290, left, teal), (830, right, rust)]:
        d.line([(560, 335), (560, 363), (x, 363)], col, width=4)
        arrow(root, node, x, 363, col)
    card(left, 290, 455, "Protonated 4-aminophenol", teal)
    card(right, 830, 455, "Nitrilium candidate", rust)
    arrow(left, last, 290, 668, teal)
    card(last, 290, 761, "Hydroxyphenyl cation candidate", teal)
    label(830, 807, "NEW RULE   /   DEHYDRATION", 21, rust)
    label(830, 856, "The carbonyl oxygen leaves in water.", 20)
    label(830, 895, "The phenolic OH stays on the ring.", 20)
    label(830, 934, "The amide C-N becomes a triple bond.", 20)
    label(
        560,
        1018,
        "Calculated masses alone cannot identify the structure or the oxygen lost.",
        20,
    )
    img.save(path)


def main():
    graph = build(ISOMERS)
    show_example(
        build({"Acetaminophen": ISOMERS["para"]}), HERE / "acetaminophen_branches.png"
    )
    nx.write_graphml(build(EXAMPLES), HERE / "amide_examples.graphml")
    pictures = []
    labels = []
    records = []
    for name, smi in ISOMERS.items():
        shape, paths, cycles, _ = inspect(smi)
        parent, water, linear = dehydration(smi)
        closed = cyclodehydration(smi)
        if closed:
            assert graph.has_edge(Chem.MolToSmiles(parent), Chem.MolToSmiles(closed[2]))
            assert abs(mass(linear) - mass(closed[2])) < 1e-6
            assert Chem.MolToSmiles(linear) != Chem.MolToSmiles(closed[2])
        print(
            f"{name}: {shape}, shortest cycle {cycles[0]} | nitrilium {mass(linear):.5f} | "
            + (
                f"fused candidate {mass(closed[2]):.5f}"
                if closed
                else "bridged candidate skipped"
            )
        )
        pictures += [parent, linear, closed[2] if closed else None]
        labels += [
            name + "  /  formal precursor",
            f"Nitrilium   {mass(linear):.5f}",
            f"Fused candidate   {mass(closed[2]):.5f}"
            if closed
            else "Bridged closure outside rule",
        ]
        records.append(
            [
                name,
                shape,
                *paths,
                cycles[0],
                Chem.MolToSmiles(linear),
                Chem.MolToSmiles(closed[2]) if closed else "",
                mass(linear),
            ]
        )
    nx.write_graphml(graph, HERE / "topology.graphml")
    with (HERE / "topology.csv").open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(
            [
                "isomer",
                "closure_type",
                "short_ring_path_edges",
                "long_ring_path_edges",
                "shortest_new_cycle",
                "nitrilium_smiles",
                "fused_smiles",
                "water_loss_mz",
            ]
        )
        w.writerows(records)
    image = Draw.MolsToGridImage(
        pictures, legends=labels, molsPerRow=3, subImgSize=(375, 240)
    )
    draw = ImageDraw.Draw(image)
    try:
        font = ImageFont.truetype("DejaVuSans.ttf", 18)
    except OSError:
        font = ImageFont.load_default()
    for i, record in enumerate(records):
        if record[1] == "bridged":
            y = 240 * i + 110
            draw.rounded_rectangle((778, y - 50, 1097, y + 50), 12, fill="#eef3f7")
            for offset, label in [
                (-15, f"{record[4]}-membered bridged closure"),
                (15, "Excluded by this rule"),
            ]:
                box = draw.textbbox((0, 0), label, font=font)
                draw.text(
                    (938 - (box[2] - box[0]) / 2, y + offset - 11),
                    label,
                    font=font,
                    fill="#29475b",
                )
    image.save(str(HERE / "topology.png"))
    print("Saved topology.png, topology.csv and topology.graphml in", HERE)
