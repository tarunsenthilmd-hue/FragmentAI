from peaks import DATA, ISOMERS, predict, position, compare, metrics


def test_records():
    parent, products = predict(ISOMERS["para"])
    for record, expected in zip(DATA.values(), [(2, 3, 98.8), (3, 9, 92.5)]):
        rows = compare(record[2], parent, products)
        h, n, f = metrics(rows)
        assert (h, n, round(f, 1)) == expected
        assert sum(row[0] == "precursor" for row in rows) == 1
        assert sum(row[0] == "unobserved" for row in rows) == 3 - h
    assert metrics(compare(record[2], parent, products, 0.01))[0] == 0


def test_isomers():
    structures = set()
    for distance, (name, smi) in enumerate(ISOMERS.items(), 1):
        assert position(smi) == (distance, name)
        parent, products = predict(smi)
        assert [round(m, 5) for m, k in products] == [93.03349, 110.06004, 134.06004]
        structures.add(parent[1])
    assert len(structures) == 3


if __name__ == "__main__":
    test_records()
    test_isomers()
    print("Checks passed")
