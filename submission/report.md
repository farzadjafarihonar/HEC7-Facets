# Seven-party holographic entropy cone

The seven parties are A through G. O denotes the purifier. S(X) denotes the entropy of the union of the parties listed in X. Each coefficient has magnitude one.

### R02

S(CFG) + S(ABCF) + S(ABEF) + S(BCEF) + S(BCEG) + S(BCFG) + S(BDEG) + S(BDFG) + S(CDEF) + S(CDEG) + S(DEFG) >= S(E) + S(BG) + S(CF) + S(CG) + S(DE) + S(ABF) + S(BCF) + S(DFG) + S(ABCEF) + S(BCDEG) + S(BCEFG) + S(BDEFG) + S(CDEFG)

### R03

S(BCF) + S(BCG) + S(CEG) + S(CFG) + S(ABDG) + S(ABEG) + S(ABFG) + S(ACEF) + S(AEFG) + S(BDEG) + S(ABCEF) >= S(G) + S(AF) + S(BC) + S(CE) + S(CF) + S(EG) + S(ABG) + S(BDG) + S(ABEF) + S(BCFG) + S(ABDEG) + S(ACEFG) + S(ABCEFG)

### R04

S(ACF) + S(ACG) + S(AEF) + S(BCD) + S(CDF) + S(CEF) + S(ABCF) + S(ABDE) + S(ABDF) + S(ABEF) + S(BCFG) >= S(A) + S(AF) + S(BD) + S(CD) + S(CF) + S(CG) + S(EF) + S(ABE) + S(BCF) + S(ACEF) + S(ABCDF) + S(ABCFG) + S(ABDEF)

## Validity

For each inequality the order of terms in facets.json defines the bit order, starting at the least significant bit. The map file gives 2,048 unsigned little-endian 16-bit integers. Each integer encodes 13 output bits. The image of each terminal's occurrence vector on the left equals its occurrence vector on the right, including O. Every one of the 11,264 undirected edges of the input cube maps to equal or adjacent outputs. The triangle inequality along shortest cube paths gives a contraction for every pair of inputs.

Choose one minimum cut for every term on the left of the inequality. The cut memberships assign an 11-bit word to every graph vertex. Apply the map and use its 13 output bits as cuts on the right. The boundary conditions make those cuts feasible. On each graph edge the number of cuts crossed cannot increase. Summing with nonnegative edge weights and then minimizing on the right gives the stated inequality.

## Facet dimension

For arm weights w on the eight terminals, the star entropy for a subset X is the smaller of the total weight on X and that on its complement, by the two possible placements of the center. Missing arms have weight zero. Each supplied graph satisfies equality. In each of the three cases, the resulting 126 rows on the 127 nonempty subsets of A through G have rank 126 modulo 1009. Thus a 126 by 126 minor is a nonzero integer, so these rows also have real rank 126. The cone has ambient dimension 127, witnessed by the independent unit stars indexed by the nonempty even subsets of the eight points. Each supporting hyperplane consequently defines a facet.

## Distinctness

For each normal, take the histogram of Hamming distances between the left occurrence words of all 28 pairs of terminals. Permutations of parties including the purifier, term reordering and complementing cuts preserve the histogram. All 8 occurrence words for each inequality are distinct, and the three histograms differ. The exact counts appear in independent.txt in the parent folder.

Verified with OpenPhysics Bench, Problem 14, hec-7party. See the accompanying README for provenance and scope.
