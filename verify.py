"""Exact verification of the three seven-party facet certificates (Python 3.10+)."""
import json
import struct
from collections import Counter
from itertools import combinations
from pathlib import Path

SUB = Path(__file__).resolve().parent / "submission"
POINTS = "ABCDEFGO"
PRIME = 1009


def require(test, message):
    if not test:
        raise ValueError(message)


def determinant(matrix):
    """Integer determinant by fraction-free Gaussian elimination (Bareiss)."""
    a = [list(row) for row in matrix]
    n = len(a)
    require(n > 0 and all(len(row) == n for row in a), "Non-square matrix")
    sign, previous = 1, 1
    for k in range(n - 1):
        pivot_row = next((r for r in range(k, n) if a[r][k]), None)
        if pivot_row is None:
            return 0
        if pivot_row != k:
            a[k], a[pivot_row] = a[pivot_row], a[k]
            sign = -sign
        pivot = a[k][k]
        for i in range(k + 1, n):
            factor = a[i][k]
            for j in range(k + 1, n):
                x = pivot * a[i][j] - factor * a[k][j]
                a[i][j], remainder = divmod(x, previous)
                require(remainder == 0, "Inexact division")
            a[i][k] = 0
        previous = pivot
    return sign * a[-1][-1]


def masks(side, count):
    require(len(side) == count, "Wrong number of terms")
    result = []
    for region, weight in side:
        require(type(weight) is int and weight == 1, "Nonunit coefficient")
        require(region and set(region) <= set(POINTS[:7]), "Invalid region")
        require(len(set(region)) == len(region), "Repeated party in region")
        result.append(sum(1 << POINTS.index(c) for c in region))
    require(len(set(result)) == count, "Repeated term")
    return result


def words(terms):
    return [sum(((mask >> i) & 1) << j for j, mask in enumerate(terms))
            for i in range(8)]


def star_row(graph):
    weights = [0] * 8
    for center, point, weight in graph:
        require(center == "s" and point in list(POINTS), "Invalid arm")
        require(type(weight) is int and weight > 0, "Invalid weight")
        i = POINTS.index(point)
        require(weights[i] == 0, "Duplicate arm")
        weights[i] = weight
    total = sum(weights)
    # Each region has two possible min-cut costs, one per placement of the center.
    side = [0] * 128
    for mask in range(1, 128):
        low = mask & -mask
        side[mask] = side[mask ^ low] + weights[low.bit_length() - 1]
    return [min(w, total - w) for w in side[1:]]


def check(facet):
    label = facet["name"]
    left, right = masks(facet["lhs"], 11), masks(facet["rhs"], 13)
    require(not set(left) & set(right), "Cancellation across sides")
    require(facet["map_file"] == label + ".map", "Unexpected map file")
    require(facet["graphs_file"] == label + "_graphs.json", "Unexpected graph file")
    table = struct.unpack("<2048H", (SUB / facet["map_file"]).read_bytes())
    require(max(table) < 8192, "Outside output cube")
    xs, ys = words(left), words(right)
    require(len(set(xs)) == 8, "Inseparable terminals")
    require(all(table[x] == y for x, y in zip(xs, ys)), "Boundary mismatch")
    edges = 0
    for x, y in enumerate(table):
        for bit in range(11):
            if (x >> bit) & 1:
                require((y ^ table[x ^ (1 << bit)]).bit_count() <= 1, "Edge expansion")
                edges += 1
    require(edges == 11264, "Incorrect edge count")
    graphs = json.loads((SUB / facet["graphs_file"]).read_bytes())["graphs"]
    require(len(graphs) == 126, "Incorrect graph count")
    rows = [star_row(graph) for graph in graphs]
    for row in rows:
        lhs = sum(row[mask - 1] for mask in left)
        rhs = sum(row[mask - 1] for mask in right)
        require(lhs == rhs, "Nonzero slack")

    # A nonzero integer minor proves real rank 126. A nonzero residue also
    # certifies the claim about rank over the finite field in the report.
    omitted = right[0]
    require(omitted.bit_count() == 1, "Expected a singleton")
    j = omitted - 1
    det = determinant([row[:j] + row[j + 1:] for row in rows])
    require(det % PRIME != 0, "Rank certificate failed")
    power = (det & -det).bit_length() - 1
    party = POINTS[omitted.bit_length() - 1]
    print(f"{label}  PASS   boundary 8/8   cube edges {edges}/11264   "
          f"tight stars 126/126   rank 126 mod {PRIME}")
    print(f"  Omit S({party}): det = {det >> power} * 2^{power}, residue {det % PRIME}")
    # Reordering cuts and complementing any cut preserve these distances.
    distances = sorted((x ^ y).bit_count() for x, y in combinations(xs, 2))
    print("  Pair-distance spectrum", dict(Counter(distances)))
    return tuple(distances)


def main():
    stars = [s for s in range(1, 256) if s.bit_count() % 2 == 0]
    ambient = [[min((s & t).bit_count(), (s & ~t).bit_count())
                for t in range(1, 128)] for s in stars]
    require(len(ambient) == 127 and determinant(ambient) % PRIME, "Ambient rank failed")
    print(f"Ambient rank 127 modulo {PRIME} using the 127 even unit stars.")
    facets = json.loads((SUB / "facets.json").read_bytes())["facets"]
    require([f["name"] for f in facets] == ["R02", "R03", "R04"], "Unexpected labels")
    signatures = {check(f) for f in facets}
    require(len(signatures) == 3, "Inconclusive pair-distance test")
    print("Three distinct genuine facet orbits. Literature comparisons are separate.")


if __name__ == "__main__":
    main()
