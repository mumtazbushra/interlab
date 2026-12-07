# interlab

A small, dependency-free Python package with two tools for an **inter-laboratory study** of a measurement method, following ISO 5725-2:

1. **`precision`** computes the repeatability and reproducibility of the method from the results of several laboratories.
2. **`outliers`** applies Cochran's and Grubbs' tests to find laboratories whose results need investigation.

It was written for the transfer of a screening method for toxic elements (lead, cadmium, arsenic) in processed fruit products to other laboratories. Nothing in the code is specific to those analytes.

> **Status: software only.** interlab does arithmetic on results that you supply. It is not a validated analytical method, it has not been reviewed or endorsed by the U.S. Food and Drug Administration, AOAC INTERNATIONAL, ISO or any other body, and the example data in this repository are synthetic.

## Input

One row per replicate result (lines starting with `#` are ignored):

```
lab,material,value
L01,puree_Pb_10ppb,9.8
L01,puree_Pb_10ppb,10.4
L02,puree_Pb_10ppb,11.1
```

A *material* is one test material at one concentration level. Each material is analysed separately.

## Install

Python 3.9 or later. No other packages are required.

```
pip install .
```

Or run it without installing, from the repository folder:

```
set PYTHONPATH=src        (Windows)
export PYTHONPATH=src     (macOS, Linux)
python -m interlab --help
```

## Tool 1: precision

```
python -m interlab precision results.csv --unit ppb --out precision.md --json precision.json
```

For each material it reports:

- the general mean, the number of laboratories and results;
- **s_r**, the repeatability standard deviation, and **s_R**, the reproducibility standard deviation;
- the relative standard deviations RSD_r and RSD_R;
- the repeatability limit **r** and the reproducibility limit **R** (2.8 times the standard deviation);
- the RSD_R predicted by the Horwitz function with Thompson's modification, and the **HorRat** ratio of observed to predicted RSD_R.

Designs with unequal numbers of replicates are accepted; the general formulas of ISO 5725-2 are used and the report says so. `--unit` tells the tool the unit of the values (`ppb`, `ppm`, `percent` or `fraction`), which the Horwitz prediction needs.

## Tool 2: outliers

```
python -m interlab outliers results.csv --out outliers.md
```

For each material it reports:

- **Cochran's test** on the within-laboratory variances, naming the laboratory with the largest variance;
- **Grubbs' test** on the laboratory means, for the highest and for the lowest mean;
- the 5% and 1% critical values and a verdict: *accepted*, *straggler* (above the 5% value) or *outlier* (above the 1% value).

The critical values are computed from the F and t distributions, not read from a table, so any number of laboratories and replicates can be used. The tests in `tests/` check them against the printed tables of ISO 5725-2.

A flagged laboratory should be investigated. The tool does not remove any result.

## Example

`examples/synthetic_interlab_pb.csv` holds **synthetic** results for eight laboratories at three levels, made with `python -m interlab synth`. One laboratory was given a bias and one a poor repeatability, so both tests have something to find. `examples/example_precision.md` and `examples/example_outliers.md` are the reports produced from that file. They show the output format only.

## In Python

```python
from interlab import by_material, read_results, precision, outlier_tests

groups = by_material(read_results("results.csv"))
for material, cells in groups.items():
    p = precision(cells, material, unit="ppb")
    print(material, p.s_r, p.s_R, p.horrat)
    for t in outlier_tests(cells):
        print(t.test, t.lab, t.verdict)
```

## Formulas

See [docs/method.md](docs/method.md).

## Limits you should know about

- ISO 5725-1 recommends at least eight laboratories for a precision estimate. The tool notes when there are fewer.
- Cochran's test needs the same number of replicates in every laboratory.
- The tool runs each test once. ISO 5725-2 repeats the tests after an outlier is removed; do that by removing the laboratory from the file and running the tool again, and record that you did.
- A HorRat value is a rough guide. At very low concentrations the predicted value is the fixed 22% of Thompson's modification.

## Tests

```
python -m unittest discover -s tests
```

## Citing

See [CITATION.cff](CITATION.cff).

## Licence

MIT. See [LICENSE](LICENSE).

## Acknowledgement

The code was written with the help of an AI coding assistant. The author reviewed it and is responsible for its content.
