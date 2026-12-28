# FragmentAI
Tarun Senthil · University of Maryland · December 2026

**Rule-based prediction of tandem mass spectrometry fragmentation pathways**

[Interactive Dashboard](https://tarunsenthilmd-hue.github.io/FragmentAI/FragmentAI.html) · [Research Brief](FragmentAI_Brief.pdf)

![Acetaminophen fragmentation pathways](results/acetaminophen_branches.png)

**Can an accurate fragment mass distinguish two proposed structures?** In the ortho isomer of acetaminophen, a proposed nitrilium ion and a fused ring product both have formula C8H8NO+ and calculated m/z 134.06004. The graph keeps both structures. The peak matcher counts a matching experimental peak only once.

## Positional Isomerism and Fragmentation

![Comparison of positional isomers](results/topology.png)

Two structurally distinct candidate ions share an identical
calculated m/z of 134.06004, illustrating the limitations of
accurate mass measurements in structural identification.

## Start here

Open **FragmentAI.html** locally in a browser with JavaScript enabled. It works offline without installing Python. Choose **Isomers** for the structural comparison, **Peaks** for individual matches and misses, or **Torsion scan** to compare the 90° and 100° geometries. **FragmentAI_Brief.pdf** is a one-page summary.

## Reproduce the analysis

Extract the entire archive. Open the folder containing run.py in PyCharm. Use a virtual environment with Python 3.12 and run these commands in that folder.

```sh
python -m pip install -r tested-versions.txt
python run.py --check
python run.py
```

The first run with --check tests the supplied results. Running run.py without arguments rebuilds the results and HTML and runs the checks. In PyCharm you can also right-click run.py and select Run. The PDF is a static snapshot. If exact package versions are unavailable, requirements.txt permits other versions. Conformer samples and optimization results can change across versions and platforms.

## Evidence and scope

- **Graph rules** in src/chemistry.py generate singly charged candidates for ketene loss, subsequent ammonia loss, amide dehydration and an alternative ortho cyclization. Formal N-protonation supports atom and charge bookkeeping. The rule for a fused five-membered ring excludes short bridges across the meta and para rings by design. It does not prove every other pathway impossible.
- **Experimental comparison** in src/peaks.py uses only acetaminophen (para). The two other positional isomers are computational controls. The calculated product masses are 110.06004, 93.03349 and 134.06004. The signed error is one million times (observed − calculated) / calculated. Matches fall within ±5 ppm. Both peak counts and summed intensity exclude the precursor.

| Record | Product peaks matched | Fraction of product intensity matched |
|---|---:|---:|
| UFZ UF409103 | 2/3 | 98.8% |
| Eawag EA024311 | 3/9 | 92.5% |

The dominant 110.0601 peak drives both percentages. Six Eawag peaks remain unexplained. The records use different collision settings and informed rule development. These results measure retrospective coverage. They cannot establish product identity, reaction order, branching ratios or performance on new spectra.

- **Geometry** in src/conformers.py and src/torsion_scan.py compares neutral and carbonyl O-protonated models separately. The 600 ETKDGv3 samples cover three isomers and two states. MMFF94s optimizations and clustering provide starting structures for a relaxed aryl–N scan. The scan retains the lowest sampled energy at each of 36 torsions per profile. Energies are relative within each profile. A fixed-connectivity force field cannot calculate the reaction barrier here.
- **Sensitivity** matters. None of the 216 selected structures passes both exploratory approach criteria (distance ≤3.2 Å and angle 107.5° ±15°). A higher-energy ortho O-protonated solution at 80° passes both. Compare results/all_starts.csv with results/scan.csv before drawing conclusions from the selected structures.
- **Checks** in tests/ cover graph connectivity, mass grouping, peak comparisons, randomized SMILES and scan consistency. Four additional substituted amides test rule eligibility only. No spectra were used for those controls.

## Data and next experiment

The results folder includes CSV tables, GraphML networks, SDF geometries, figures and separate HTML views. The data folder contains the report templates and massbank.csv. Peak lists were transcribed at displayed precision and reformatted from MassBank under CC BY. The calculated assignments are additions to those records.

- [Schulze T, Krauss M, UFZ · MSBNK-UFZ-UF409103](https://massbank.eu/MassBank/RecordDisplay?id=MSBNK-UFZ-UF409103)
- [Stravs M, Schymanski E, Singer H, Eawag · MSBNK-Eawag-EA024311](https://massbank.eu/MassBank/RecordDisplay?id=MSBNK-Eawag-EA024311)

A useful next experiment would compare all three positional isomers on one instrument at matched collision energies, then isolate and further fragment the m/z 134 ions. A separate benchmark would freeze the rules before testing previously unseen spectra.

This educational prototype and documentation were developed with AI coding assistance. The analysis uses deterministic chemical rules and molecular mechanics. No machine learning model was trained.
