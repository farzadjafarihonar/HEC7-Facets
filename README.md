# Three facets of the seven-party holographic entropy cone

[OpenPhysics Bench · Problem 14](https://openrsi.foundation/openrsi-physics/tasks/hec-7party/) · 29 December 2026

The [inequalities R02, R03 and R04](submission/report.md) define three distinct genuine seven-party facets. Each has eleven positive and thirteen negative unit coefficients. No permutation of the seven parties and the purifier identifies two of the inequalities. Each has a trivial stabilizer and therefore 40,320 distinct images.

The official checker classified all three as `new_genuine` in a [local run](check_output.txt) against 85,005 reference classes, with milestone L4 and a score of 100/100. This result is relative to that reference set. The [literature comparison](comparison/README.md) found no equivalent among 75 distinct classes from the sources examined. Neither check establishes priority or a complete classification.

## Certificates

Each inequality has a map from 11-bit words to 13-bit words. Its values at the eight terminals satisfy the boundary conditions, and no input edge expands. The cut argument in the [proof](submission/report.md) then gives validity for every finite graph with nonnegative edge weights.

For each facet, the 126 supplied weighted stars attain equality. Their entropy vectors form a matrix with 126 rows and 127 columns. Deleting the indicated column gives the following exact nonzero determinants.

| Facet | Omitted column | Determinant | Residue modulo 1009 | Canonical identifier |
|---|---|---:|---:|---|
| R02 | S(E) | 405 × 2¹³⁸ | 964 | `3b85b9b7178f30eab567fc30` |
| R03 | S(G) | 729 × 2¹⁴¹ | 361 | `46d87518679356270eef9937` |
| R04 | S(A) | 19,683 × 2¹⁴⁰ | 333 | `5e2dbdfd52ac80bbb16fc7c2` |

Rows follow the graph files. Columns follow subset masks 1 through 127, with A the least significant bit. The signs above use this ordering. The ambient cone has dimension 127, so each equality face has codimension one.

## Verify the results

Run from the repository root with Python 3.10 or later. Both checks use only the standard library and work offline.

```sh
python3 -IB verify.py
python3 -IB comparison/compare.py
```

[verify.py](verify.py) checks all 11,264 input edges per map, the graph equalities, the integer determinants and the ambient dimension. It compares terminal distances to prove inequivalence. See [independent.txt](independent.txt).

[comparison/compare.py](comparison/compare.py) checks the target formulas against [facets.json](submission/facets.json) and the target identifiers against the recorded verdict. It compares full coefficient vectors under all 40,320 permutations and checks the [published comparison table](comparison/comparisons.csv). The 100 comparison entries include formulas generated from published families and auxiliary inequalities. The 20 entries from [#797](https://github.com/OpenRSI-Foundation/physics-commons/issues/797), [#1253](https://github.com/OpenRSI-Foundation/physics-commons/issues/1253) and [#7744](https://github.com/OpenRSI-Foundation/physics-commons/issues/7744) represent 15 distinct classes.

## Reproduce the search and certificates

The search used the 127 nonempty even unit stars on eight terminals as a basis. The linear programs imposed zero pair slacks, normalized nonnegative slacks for the remaining basis stars, and additional inequalities from weighted stars. Random objectives and restrictions on the positive coefficients produced candidate normals. The proofs use exact integer computations and do not depend on the numerical search.

```sh
python3 -B reproduce/discover.py
python3 -B reproduce/regenerate.py
```

The first command replays the three selected linear programs and compares their output to [seeds.txt](reproduce/seeds.txt). The second builds the C++17 map solver, reconstructs the certificates from the three normals in `seeds.txt`, and verifies the generated copy in `reproduce/regenerated/`. The [research log](log.md) records search parameters and reproduction details. The tested Linux environment used Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0 and g++ 14.2.0. Other solver versions may select different optima or maps.

## Official verification

The [OpenPhysics Bench dataset](https://huggingface.co/datasets/OpenPhysics-Bench/openphysics-bench) provides the checker and reference data for approved users. For task `hec-7party`, place `tests/check.py` and `environment/task/files/known_facets.txt` in a separate directory as `check.py` and `check_data/known_facets.txt`, respectively. Set `CHECK_DIR` to the absolute path of that directory. From the repository root in a POSIX shell, run

```sh
submission_dir="$PWD/submission"
(cd "${CHECK_DIR:?Set CHECK_DIR first}" && RSI_CHECK_WORKERS=1 python3 -IB check.py "$submission_dir")
```

The [recorded verdict](check_output.txt) contains the full standard output. Standard error was empty. The [input digests](log.md#external-input-digests) identify the checker and reference file used. Neither file is distributed here.

## Attribution

OpenAI Codex in ChatGPT performed the computational search, wrote and ran the verification code, compared published results and assisted with writing.

- Y. Chen et al., [OpenPhysics-Bench](https://arxiv.org/abs/2612.18501), 2026. [Physics Commons](https://github.com/OpenRSI-Foundation/physics-commons), [Problem 14](https://openrsi.foundation/openrsi-physics/tasks/hec-7party/).
- The [source table](comparison/README.md#sources) identifies the seven-party results used for comparison, including the work of Chen, Titov, Huang, Stapleton, Hippeläinen, DannyExperiments, Dayawansa and Petkov.
