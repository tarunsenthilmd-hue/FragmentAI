from chemistry import build, ISOMERS, EXAMPLES, ketene_loss, dehydration
from peaks import predict, compare
from paths import OUT
import networkx as nx
from rdkit import Chem

graph = nx.read_graphml(OUT / "topology.graphml")
assert nx.is_directed_acyclic_graph(graph)
for name, smi in ISOMERS.items():
    p, products = predict(smi)
    assert len(nx.descendants(graph, p[1])) == 3 + (name == "ortho")
    rows = compare([(134.0600, 1)], p, products)
    hits = [r for r in rows if r[0] == "matched"]
    assert len(hits) == 1 and len(hits[0][-1].split(" | ")) == 1 + (name == "ortho")
for name, smi in EXAMPLES.items():
    assert bool(ketene_loss(smi)) == (name not in ["Benzamide", "Pivalanilide"])
    assert bool(dehydration(smi)) == (name != "Benzamide")
assert all(Chem.MolFromSmiles(k) is not None for k in graph)
print("Graph, isobar grouping and functional-group checks passed")

# Structural controls only. The booleans describe eligibility, not observed peaks.
controls = [
    ("4-fluoroacetanilide", "CC(=O)Nc1ccc(F)cc1", True, True),
    ("4-methylpropanilide", "CCC(=O)Nc1ccc(C)cc1", True, True),
    ("trifluoroacetanilide", "FC(F)(F)C(=O)Nc1ccccc1", False, True),
    ("N-methylacetanilide", "CC(=O)N(C)c1ccccc1", False, False),
]
for name, smi, ketene, water in controls:
    assert Chem.MolFromSmiles(smi) is not None, name
    assert bool(ketene_loss(smi)) == ketene, name
    assert bool(dehydration(smi)) == water, name
print("Four additional structural controls passed")
