"""Singly charged hydroxyacetanilide hypotheses. Net edits only."""

from collections import Counter
from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import (
    CalcExactMolWt as mass,
    CalcMolFormula as formula,
)
import networkx as nx

# Match order is alpha carbon, carbonyl carbon, oxygen, nitrogen, aryl carbon.
SITE = Chem.MolFromSmarts("[C;X4;!H0;+0]-[C;X3;+0](=[O;+0])-[NH;X3;+0]-[c]")
EXAMPLES = {
    "Acetaminophen": "CC(=O)Nc1ccc(O)cc1",
    "Acetanilide": "CC(=O)Nc1ccccc1",
    "Propanilide": "CCC(=O)Nc1ccccc1",
    "Isobutyranilide": "CC(C)C(=O)Nc1ccccc1",
    "Pivalanilide": "CC(C)(C)C(=O)Nc1ccccc1",
    "Benzamide": "NC(=O)c1ccccc1",
}


def ketene_loss(smiles):
    mol = Chem.MolFromSmiles(smiles)
    if (
        mol is None
        or len(Chem.GetMolFrags(mol)) != 1
        or any(a.GetFormalCharge() for a in mol.GetAtoms())
    ):
        raise ValueError("Use one neutral molecule without formal charges.")
    sites = mol.GetSubstructMatches(SITE)
    if not sites:
        return None
    if len(sites) != 1:
        raise ValueError("This example handles one matching site at a time.")
    alpha, carbonyl, oxygen, nitrogen, aryl = sites[0]

    # 1. Model proton transfer to N before cleavage. Neutral NH becomes NH2+.
    graph = Chem.RWMol(mol)
    n = graph.GetAtomWithIdx(nitrogen)
    n.SetNoImplicit(True)
    n.SetNumExplicitHs(2)
    n.SetFormalCharge(1)
    Chem.SanitizeMol(graph)
    parent = graph.GetMol()

    # 2. Transfer one alpha H to N, remove C-N, and form C=C.
    a = graph.GetAtomWithIdx(alpha)
    h = a.GetTotalNumHs()
    a.SetNoImplicit(True)
    a.SetNumExplicitHs(h - 1)
    a.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    n.SetNumExplicitHs(3)
    graph.RemoveBond(carbonyl, nitrogen)
    graph.GetBondBetweenAtoms(alpha, carbonyl).SetBondType(Chem.BondType.DOUBLE)
    Chem.SanitizeMol(graph)

    # 3. Separate products by charge. The ion is already protonated.
    parts = Chem.GetMolFrags(graph, asMols=True)
    if sorted(Chem.GetFormalCharge(p) for p in parts) != [0, 1]:
        raise ValueError("Expected one neutral and one +1 ion.")
    neutral, ion = sorted(parts, key=Chem.GetFormalCharge)
    if abs(mass(parent) - mass(neutral) - mass(ion)) > 1e-6:
        raise ValueError("Mass balance failed.")
    return parent, neutral, ion


ARYL_AMMONIUM = Chem.MolFromSmarts("[c;+0]-[NH3+]")
MAX_DEPTH = 2


def ammonia_loss(ion):
    """Candidate heterolysis of Ar-NH3+. No claim about the barrier or ion lifetime."""
    for carbon, nitrogen in ion.GetSubstructMatches(ARYL_AMMONIUM):
        edit = Chem.RWMol(ion)
        # Assign alternating bonds before creating the electron-deficient ring carbon.
        Chem.Kekulize(edit, clearAromaticFlags=True)
        edit.RemoveBond(carbon, nitrogen)
        edit.GetAtomWithIdx(nitrogen).SetFormalCharge(0)
        c = edit.GetAtomWithIdx(carbon)
        c.SetFormalCharge(1)
        c.SetNoImplicit(True)
        Chem.SanitizeMol(edit)
        neutral, child = sorted(
            Chem.GetMolFrags(edit, asMols=True), key=Chem.GetFormalCharge
        )
        yield neutral, child


def atoms(mol):
    return Counter(a.GetAtomicNum() for a in Chem.AddHs(mol).GetAtoms())


def connect(g, parent, loss, child, rule):
    if [Chem.GetFormalCharge(m) for m in (parent, loss, child)] != [1, 0, 1]:
        raise ValueError("Unexpected charge distribution")
    if (
        atoms(parent) != atoms(loss) + atoms(child)
        or abs(mass(parent) - mass(loss) - mass(child)) > 1e-6
    ):
        raise ValueError("Unbalanced reaction")
    for ion in (parent, child):
        g.add_node(Chem.MolToSmiles(ion), mz=mass(ion), formula=formula(ion))
    g.add_edge(
        Chem.MolToSmiles(parent),
        Chem.MolToSmiles(child),
        rule=rule,
        loss="NH3" if formula(loss) == "H3N" else formula(loss),
        loss_smiles=Chem.MolToSmiles(loss),
        da=mass(loss),
    )


def expand(g, ion, depth, limit):
    if depth >= limit:
        return
    # Future charged-fragment rules can go into this loop.
    for rule in (ammonia_loss,):
        for loss, child in rule(ion):
            connect(g, ion, loss, child, rule.__name__)
            expand(g, child, depth + 1, limit)


# No alpha-H requirement here. The original ketene rule tests that separately.
AMIDE = Chem.MolFromSmarts("[#6]-[C;X3;+0](=[O;+0])-[NH;X3;+0]-[c]")


def dehydration(smiles):
    """Generate R-C#N(+)-Ar and water from a formal N-protonated amide.
    The carbonyl oxygen takes both N hydrogens in this net balance. This
    representation allows proton migration, without specifying its mechanism.
    """
    mol = Chem.MolFromSmiles(smiles)
    if (
        mol is None
        or len(Chem.GetMolFrags(mol)) != 1
        or any(a.GetFormalCharge() for a in mol.GetAtoms())
    ):
        raise ValueError("Supply one neutral molecule without formal charges.")
    sites = mol.GetSubstructMatches(AMIDE)
    if not sites:
        return None
    if len(sites) > 1:
        raise ValueError("Only one secondary N-aryl amide site is supported.")
    _, carbon, oxygen, nitrogen, _ = sites[0]
    edit = Chem.RWMol(mol)
    n = edit.GetAtomWithIdx(nitrogen)
    n.SetNoImplicit(True)
    n.SetNumExplicitHs(2)
    n.SetFormalCharge(1)
    Chem.SanitizeMol(edit)
    parent = edit.GetMol()

    # Keep the phenolic OH untouched. Only the carbonyl O leaves.
    edit.RemoveBond(carbon, oxygen)
    o = edit.GetAtomWithIdx(oxygen)
    o.SetNoImplicit(True)
    o.SetNumExplicitHs(2)
    n.SetNumExplicitHs(0)
    edit.GetBondBetweenAtoms(carbon, nitrogen).SetBondType(Chem.BondType.TRIPLE)
    Chem.SanitizeMol(edit)
    water, ion = sorted(Chem.GetMolFrags(edit, asMols=True), key=Chem.GetFormalCharge)
    if Chem.MolToSmiles(water) != "O":
        raise ValueError("Expected water loss")
    return parent, water, ion


def build(examples=EXAMPLES, limit=2):
    g = nx.DiGraph()
    for name, smiles in examples.items():
        normalized = Chem.MolToSmiles(Chem.MolFromSmiles(smiles))
        rules = [ketene_loss, dehydration]
        if normalized in {
            Chem.MolToSmiles(Chem.MolFromSmiles(s)) for s in ISOMERS.values()
        }:
            rules.append(cyclodehydration)
        for rule in rules:
            result = rule(smiles)
            if result is None:
                continue
            parent, loss, ion = result
            root = Chem.MolToSmiles(parent)
            g.add_node(root, name=name, mz=mass(parent))
            if limit >= 1:
                # connect checks atom inventory, charge and exact mass.
                connect(g, parent, loss, ion, rule.__name__)
                expand(g, ion, 1, limit)
    return g


ISOMERS = {
    "ortho": "CC(=O)Nc1ccccc1O",
    "meta": "CC(=O)Nc1cccc(O)c1",
    "para": "CC(=O)Nc1ccc(O)cc1",
}
QUERY = Chem.MolFromSmarts("[CH3]-[C](=[O])-[NH]-[c]")
OH = Chem.MolFromSmarts("[OH]-[c]")


def inspect(smi):
    m = Chem.MolFromSmiles(smi)
    if m is None or Chem.GetFormalCharge(m) or m.GetNumAtoms() != 11:
        raise ValueError("Expected neutral hydroxyacetanilide")
    ((_, carbon, oxygen, n, anchor),) = m.GetSubstructMatches(QUERY)
    ((phenol, other),) = m.GetSubstructMatches(OH)
    ring = nx.Graph(
        (b.GetBeginAtomIdx(), b.GetEndAtomIdx())
        for b in m.GetBonds()
        if b.GetIsAromatic()
    )
    if len(ring) != 6 or not all(d == 2 for _, d in ring.degree()):
        raise ValueError("Expected one benzene ring")
    # Two paths around benzene. The third path would be C-N-C-O-C.
    paths = sorted(len(p) - 1 for p in nx.all_simple_paths(ring, anchor, other))
    external = [anchor, n, carbon, phenol, other]
    cycles = [d + len(external) - 1 for d in paths]
    return (
        ("fused" if paths[0] == 1 else "bridged"),
        paths,
        cycles,
        (carbon, oxygen, n, phenol),
    )


def cyclodehydration(smi):
    shape, paths, cycles, idx = inspect(smi)
    if shape != "fused" or cycles[0] != 5:
        return None  # No short bridged products in this rule.
    carbon, oxygen, n, phenol = idx
    parent, _, _ = dehydration(smi)  # same formal +1 precursor as the existing graph
    edit = Chem.RWMol(parent)
    edit.RemoveBond(carbon, oxygen)
    # Net transfer of one N-H and the phenolic H to the leaving oxygen.
    for atom, count in [(oxygen, 2), (n, 1), (phenol, 0)]:
        a = edit.GetAtomWithIdx(atom)
        a.SetNoImplicit(True)
        a.SetNumExplicitHs(count)
    edit.AddBond(carbon, phenol, Chem.BondType.SINGLE)
    edit.GetBondBetweenAtoms(carbon, n).SetBondType(Chem.BondType.DOUBLE)
    Chem.SanitizeMol(edit)
    water, ion = sorted(Chem.GetMolFrags(edit, asMols=True), key=Chem.GetFormalCharge)
    assert Chem.MolToSmiles(water) == "O"
    return parent, water, ion
