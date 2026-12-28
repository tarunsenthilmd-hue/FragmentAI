from chemistry import ISOMERS, inspect, cyclodehydration, dehydration, mass, Chem

for i, s in enumerate(ISOMERS.values()):
    for variant in Chem.MolToRandomSmilesVect(
        Chem.MolFromSmiles(s), 20, randomSeed=2027
    ):
        shape, paths, cycles, _ = inspect(variant)
        assert cycles[0] == 5 + i and sum(paths) == 6
        result = cyclodehydration(variant)
        assert bool(result) == (i == 0)
        if result:
            assert Chem.MolToSmiles(result[2]) == Chem.MolToSmiles(
                Chem.MolFromSmiles("Cc1[nH+]c2ccccc2o1")
            )
        assert abs(mass(dehydration(variant)[2]) - 134.06004) < 0.000005
print("60 randomized inputs passed")
