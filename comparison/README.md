# Comparison under relabeling

On 29 December 2026, the comparison covered 100 entries from the sources below. They reduce to 75 distinct classes under permutations of the seven parties and the purifier. None is equivalent to R02, R03 or R04.

This set includes examples generated from published formulas and auxiliary inequalities. Some entries are not facets. The comparison tests equivalence only. It does not establish historical priority. These classes can overlap the benchmark reference set, so the two counts cannot be added.

## Closest cases by term count

Three comparison classes also have eleven positive and thirteen negative terms. Each has a coefficient of magnitude two in its primitive form. R02, R03 and R04 have only unit nonzero coefficients.

| Representative | Positive weight | Absolute negative weight |
|---|---:|---:|
| Each of R02, R03 and R04 | 11 | 13 |
| Stapleton `NEW7_5` | 12 | 13 |
| Stapleton `NEW7_6` | 12 | 14 |
| Dayawansa K(2,4) and Petkov Q2 = Q3 at seven parties | 12 | 15 |

Both weight sums are invariant under relabeling after removal of common factors. They exclude the three closest cases even before the full comparison.

## Method

The [input table](inputs.csv) contains the three targets and the 100 comparison entries. Letters denote a region and an integer prefix gives the coefficient, so `2AB` denotes twice the entropy of AB.

The [script](compare.py) represents any region containing the purifier O by its complement in ABCDEFGO. It sums repeated terms, removes zeros and divides by the positive greatest common divisor without reversing the inequality. For each of the 40,320 permutations it reindexes the 127 coefficients in order of subset size and then lexicographic order. Two expressions match exactly when their lexicographically least coefficient tuples agree. The short hashes serve only as identifiers.

As a positive control the script recognizes R02 after swapping A with O and multiplying by three. It also reproduces the 32 reference identifiers supplied for the three targets, twenty Physics Commons entries and nine Stapleton entries. In a separate local check, the official canonicalization and hashing routines agreed for all 103 vectors.

Run `python3 -IB comparison/compare.py` from the repository root. The script checks the computed rows against [comparisons.csv](comparisons.csv) and prints the [summary](results.txt).

## Sources

| Source in inputs.csv | Entries | Origin |
|---|---:|---|
| #797, #1253, #7744 | 20 | The public checker outputs for [Chen](https://github.com/OpenRSI-Foundation/physics-commons/issues/797), [Titov](https://github.com/OpenRSI-Foundation/physics-commons/issues/1253) and [xiaohuang-6](https://github.com/OpenRSI-Foundation/physics-commons/issues/7744), with 8, 5 and 7 entries. All five Titov seeds repeat Chen classes, consistent with [review #1264](https://github.com/OpenRSI-Foundation/physics-commons/issues/1264). |
| Stapleton | 9 | M. Drake Stapleton, [Zenodo 24734549](https://doi.org/10.5281/zenodo.24734549), `NEW7_1` through `NEW7_9` in the original TeX manuscript. The entries use primitive integer normals. Reference identifiers from [the independent comparison](https://github.com/xiaohuang-6/opb-14-hec-7party/blob/main/verify.py). Three repeat Chen. |
| Hippelainen | 23 | A. Hippeläinen, [paper](https://hexagonmath.org/pdf/2611.00252v1) and [the seven-party rows of the coefficient list](https://github.com/ahippelainen/unscaled-contraction-public/blob/main/certificates/inequalities.txt). Cross-checked against the [defining formulas](https://github.com/ahippelainen/unscaled-contraction-public/blob/main/inequalities.py). |
| Survey | 43 | Hippeläinen’s [literature comparison](https://github.com/ahippelainen/unscaled-contraction-public/blob/main/compare_F7.py). Seven printed formulas plus 31 nonzero cyclic, four toric and one projective-plane entry. The CSV lists author names and equation numbers or the family parameters. |
| Dayawansa | 3 | K. Dayawansa, [paper](https://hexagonmath.org/pdf/2612.01909v1) and [data release v1.0.1](https://doi.org/10.5281/zenodo.25174335). F7 on p. 4, the K(2,3) construction in Eq. (12), and the K(2,4) ladder from the deposited vector. |
| Petkov | 1 | S. Petkov, [Eq. (1)](https://hexagonmath.org/pdf/2612.05294v1) at N = 7. Both families give the same expression at this size, agreeing with the deposited Dayawansa ladder. |
| DannyExperiments | 1 | [Zenodo 24765863](https://doi.org/10.5281/zenodo.24765863), the later facet manuscript. Its V7 prime expression agrees with Hippeläinen’s entry. |

Separately from the 100 vectors, Dayawansa’s Table 5 gives distinct term counts of 8 against 10 and 9 against 11 at N = 7 for the K(2,3) constructions with G3 and F4 caps. Those counts exclude a match even though the paper describes their coefficient data as unreleased.
