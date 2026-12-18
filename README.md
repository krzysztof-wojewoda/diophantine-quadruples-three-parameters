# Diophantine quadruples with three distinct parameters

Code and computational records for Krzysztof Wojewoda's manuscript *Diophantine quadruples with three distinct parameters*. The search fixes a positive gap between two nonzero parameters, reconstructs quadruples supporting both, and checks them for further parameters. The quadruple below answers Problem 5.14. [Dujella's open problems list](https://web.math.pmf.unizg.hr/~duje/pdf/open2.pdf)

## Verify the example

Run from the repository root with Python 3.9 or later. The verifier uses only the standard library.

```sh
python3 verification/verify_problem_5_14_witness.py
```

On Windows, use `py -3` in place of `python3`. The script verifies all 18 square identities for the quadruple `(-29791, 77841, 100625, 216000)` and enumerates the full list of integer parameters. The expected list is `6448694400`, `9977486400`, and `33838347600`.

## Run the fixed-gap search

The production releases run with Python 3.9 or later and its standard library, including SQLite. Slurm is required for the ALICE arrays. Each release keeps its Python modules and Slurm scripts together.

For a local smoke test, run the following from the repository root. The gap of 720 recovers the published quadruple `(-1, 7, 64, 119)` with parameters 128 and 848.

```sh
python3 production/initial/dn_multishift.py search --gap-min 720 --gap-max 720 --output pilot-gap-720
python3 production/initial/dn_multishift.py merge pilot-gap-720
```

The merged directory contains `summary.json` and `two_parameter_parents.jsonl`. A successful merge reports `complete: true` in the summary.

The ALICE sweep reported in the manuscript covers the following inclusive ranges.

| Release | Gap range | Gap shards | ALICE instructions |
| --- | ---: | ---: | --- |
| Initial | 1 to 2,000,000,000 | 764 | [Initial sweep](production/initial/ALICE_MULTISHIFT.txt) |
| Extension | 2,000,000,001 to 9,250,000,000 | 780 | [Extension](production/extension/ALICE_MULTISHIFT_7DAY.txt) |

The initial array also ran 16 tasks for a published family, with separate outputs from the gap sweep. The [initial shard table](results/initial/gap2b/checkpoints.csv) and [extension shard table](results/extension/gap2b_to_9250m/checkpoints.csv) list each shard's assigned and checked gap counts, completion status, and final checkpoint time. Each sweep's results directory includes its `run.json` manifest, final `summary.json`, merged witness files, and `checkpoints.zip` containing the original ALICE checkpoint JSONs. Shard assignments use interleaved blocks defined by `run.json` and the production code.

The sweep returned one witness to Problem 5.14, found at gap 3,528,792,000. Permutations and simultaneous negations are identified, and scaled copies are counted separately.

## Reproduce the benchmarks

[`benchmarks/`](benchmarks/) contains the C++ comparison with the graph-first search. The reported builds used GCC 14.2 at `-O2`, GMP 6.3.0 and `ratpoints` 2.1.3. See the [benchmark instructions](benchmarks/README.md) for the build commands and timing outputs.

After building, run the following from `benchmarks/` to reproduce the shared-region sweeps. The first three arguments are the caps on absolute entries, absolute parameters and the positive gap. The fourth gives the total number of repeats for `quadruple_pilot` and the number of extra repeats for `quadruple_sweep`.

```sh
./quadruple_pilot 400 41000 24000 5
./quadruple_sweep 1517 84800 72000 0
./quadruple_sweep 1517 84800 72000 0 graph-first
```

The reported large-example recovery timings use the separate executable.

```sh
./quadruple_large_control large fixed 3
./quadruple_large_control large divisors 3
./quadruple_large_control large ratpoints 1
```

## Cite the code

Wojewoda, Krzysztof (2026). *Diophantine quadruples with three distinct parameters: code and computational records*. [Version 1.0.0, GitHub](https://github.com/krzysztof-wojewoda/diophantine-quadruples-three-parameters/releases/tag/v1.0.0).

```bibtex
@misc{wojewoda2026quadruplescode,
  author       = {Wojewoda, Krzysztof},
  title        = {Diophantine quadruples with three distinct parameters: code and computational records},
  year         = {2026},
  howpublished = {GitHub, version 1.0.0},
  url          = {https://github.com/krzysztof-wojewoda/diophantine-quadruples-three-parameters/releases/tag/v1.0.0}
}
```

## Licence

Copyright © 2026 Krzysztof Wojewoda. The original material in this repository is available under the [GNU General Public License, version 3 or later](LICENSE) (`GPL-3.0-or-later`). The benchmark dependencies `ratpoints` and GMP retain their own licences and are obtained separately.
