# Research and verification log

29 December 2026. This retrospective log summarizes the retained numerical outputs, search scripts and verification runs. It is distinct from an original timestamped AI session transcript.

## Search

1. The linear programs used zero pair slacks in the star basis. Each trial allowed positive coefficients only on a random set of 18 to 44 regions of size 3, 4 or 5. Screening retained small primitive integer vectors that distinguish all terminals.
2. The next tests used primitive even-total stars with weights through 3 and 16,000 random stars. A preliminary rank test and a signature for likely duplicates reduced the pool. Filtering is heuristic and may discard other facets.
3. The retained batch contains 80 candidate rows. The preliminary contraction search attempted 71 rows with expanded left and right weights at most 12 and 16. Of these, 38 had a map and 33 failed domain propagation. This is a count of rows at this stage, without any claim that the 38 represent distinct or new facets.
4. The three selected cases each have eleven positive and thirteen negative unit coefficients. Replaying the original random stream identified their trial numbers. The trial counter starts at one, following the initial draw of random stars with NumPy RandomState seed 0.

| Name | LP trial | Candidate row | Successful map row |
|---|---:|---:|---:|
| R02 | 2495 | 61 | 27 |
| R03 | 3282 | 70 | 33 |
| R04 | 3483 | 76 | 36 |

## Certificate construction

For the submitted term order the C++ solver started with each endpoint image fixed and reduced the possible output words using adjacent input vertices. It then searched the remaining choices. Seed 0 succeeded for all three maps. For each normal, the generator enumerated weighted stars, retained zero-slack rows and used modular elimination to extract 126 independent rows. The largest arm weight used was 3.

## Checks repeated on the release

- `python3 -B reproduce/discover.py` reproduced the three normals using the selected trials. The replay advances the original random stream while skipping optimization for the other trials.
- `python3 -B reproduce/regenerate.py` regenerated the three maps, three graph lists and facets.json byte for byte. It copies the written report and reruns the independent proof verifier.
- `python3 -IB verify.py` gave ambient rank 127, three rank-126 sets, all boundary tests and 11,264 passing edge tests per map.
- `python3 -IB comparison/compare.py` found no match among the 100 public entries. The relabeling control, a purifier swap and scaling of R02, passed. All 103 canonical identifiers, including the three targets, also agreed with the official canonicalization routines.
- The [official verification command](README.md#official-verification) gave valid, L4, 100/100 and three new_genuine classifications against the reference list. See check_output.txt.

## External input digests

| File | SHA-256 |
|---|---|
| check.py | 50e8db07ea4ddffb5bbb1687fea929a305bca9150750254224cd6b0dda54fa76 |
| known_facets.txt | 3d8715bb1668fe8a7de39b4a1a8485e9a0dbdf799e79d22ccdf6dedd63d322ae |
