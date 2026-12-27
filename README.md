# Can reruns distinguish seed search from selective publication?

[Read the paper](replication/paper/neutral.pdf) · [TeX source](replication/paper/neutral.tex) · [Software citation](CITATION.cff) · [Terms and attribution](NOTICE.md)

How much can an audit learn from reruns when successful results are more likely to appear? The paper derives identification thresholds and compares fresh reruns with preserving first attempts. In the matching design, 14 new first records give a 95.1% chance of seeing a failure turn into a success. A harder design needs 170 records to reach 95%.

## Reproduce offline

From the repository root, use CPython 3.9 or later with assertions enabled.

~~~sh
python3 -IBS reproduce.py
~~~

The full run requires a POSIX environment with a C++17 compiler available as `c++`. Allow several minutes. For a Python-only check of the stored results and the sampling calculations, add `--quick`.

The runner verifies the [SHA-256 manifest](manifest.json) and works in a temporary directory. It leaves the checkout unchanged. A successful default run ends with `PASS. Offline replication and manuscript checks agree.`

| Option | Purpose |
|---|---|
| `--check` | Verify the file inventory and digests only. |
| `--quick` | Verify files and run the independent numerical checks. |
| `--paper` | Rebuild the PDF files from source and compare bytes using Tectonic 0.17.0 with a populated offline cache. |

## Read the evidence

| Evidence | What to check |
|---|---|
| [Simulation grid](replication/simulation.csv) | 39 designs with 1,600 replications each. See [the design guide](replication/README.md) for test definitions and seeds. |
| [Matching experiments](replication/matching.csv) | Three designs with 10,000 replications each and 999 calibration draws per comparison. |
| [Worked archives](replication/archives.txt) | Conditional probabilities, visibility ceilings and first-record calculations for the example archives. |
| [Mathematical checks](replication/checks.txt) | Exact constructions, small-table calculations and simulator checks. |

Row two of the matching experiments has 13,386 visible analyses and 66,930 fresh reruns per replication. The cross-product, trend and combined tests reject in 25.91%, 72.68% and 62.51% of simulations. These rates describe a simulated design. They do not estimate the prevalence of seed search.

In the fixed archive, 2,601 of 13,386 records show a conversion. Sampling 14 records without replacement reveals at least one with probability 0.951509. With 14 independent new records from the same population the probability is 0.950990. The 170-record requirement belongs to the separate geometric design. [checks.py](checks.py) checks these calculations and the links between results and manuscript tables.

## Run an exact small-table example

~~~sh
python3 -IBS replication/audit.py '[[3,1],[4,2],[5,3]]' --enumerate
~~~

Each pair gives the stratum size and the number with an archived failure. Supply every interior total in order. See [the guide](replication/README.md) for the common visibility assumption and the separate ceiling test.

The [full replay](replication/replay.py) compiles both C++ programs in a temporary directory, regenerates both CSVs and the numerical checks, then verifies the tables and figure coordinates. The reference run used CPython 3.9.6 and Apple clang 21.0.0 on arm64 macOS. Platform differences in floating-point functions may change bytes. A mismatch prints a short diff. The exact integer example uses only Python.

## Version

[Companion v1.0.0](RELEASE.md) accompanies the second working-paper edition. See the [software license](LICENSE) and [attribution and exceptions](NOTICE.md).
