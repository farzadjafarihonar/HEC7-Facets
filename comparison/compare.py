"""Offline facet comparison for seven named parties and a purifier. Python 3.10+."""
import csv
import hashlib
import io
import json
import itertools as it
import math
import operator
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
POINTS = "ABCDEFGO"
ORDER = [sum(1 << x for x in group) for k in range(1,8)
         for group in it.combinations(range(7), k)]
POSITION = {mask: n for n, mask in enumerate(ORDER)}


def read_terms(expression):
    """Primitive integer vector of an oriented >= inequality."""
    left, right = expression.split(">=")
    v = [0] * 127
    for side, sign in ((left,1), (right,-1)):
        for t in side.split():
            m = re.fullmatch(r"([1-9][0-9]*)?([A-GO]+)", t)
            if not m or len(set(m[2])) != len(m[2]):
                raise ValueError(f"Bad term {t}")
            mask = sum(1 << POINTS.index(c) for c in m[2])
            mask = min(mask, 255-mask)
            if mask:
                v[POSITION[mask]] += sign * int(m[1] or "1")
    g = math.gcd(*v)
    if not g:
        raise ValueError("Zero normal")
    return tuple(c//g for c in v)


def all_images():
    """Each image is an exact reindexing. Inverses also run through the whole group."""
    # XOR disjoint singleton images. A cut and its complement are identical.
    indices = [POSITION.get(min(s,255-s),-1) for s in range(256)]
    for p in it.permutations(range(8)):
        images = [0]
        for x in p[:7]:
            bit = 1 << x
            images += [s ^ bit for s in images]
        yield operator.itemgetter(*(indices[images[s]] for s in ORDER))


def key(canonical):
    serial = "hec8:" + ",".join(str(x) for x in canonical)
    return hashlib.sha256(serial.encode("ascii")).hexdigest()[:24]


def verify():
    with (HERE/"inputs.csv").open(newline="", encoding="utf-8-sig") as f:
        rows = list(csv.DictReader(f))
    exact = {i:read_terms(x["terms"]) for i,x in enumerate(rows)}
    # Bind the CSV to the actual submission and the recorded checker verdict.
    root = HERE.parent
    submitted = json.loads((root / "submission/facets.json").read_bytes())["facets"]
    verdict = json.loads((root / "check_output.txt").read_bytes())["facets"]
    by_name = {r["entry"]:r for r in rows if r["source"] == "Target"}
    if len(rows) != 103 or len(by_name) != 3 or len(submitted) != 3:
        raise ValueError("Unexpected comparison set")
    for facet, result in zip(submitted, verdict, strict=True):
        name = facet["name"]
        sides = []
        for side in ("lhs", "rhs"):
            if any(w != 1 for region, w in facet[side]):
                raise ValueError("Expected unit weights")
            sides.append(" ".join(region for region, w in facet[side]))
        if by_name[name]["terms"] != " >= ".join(sides):
            raise ValueError(f"{name} differs from submission/facets.json")
        if result["name"] != name or by_name[name]["reference_hash"] != result["canonical_hash"]:
            raise ValueError(f"{name} differs from check_output.txt")
    # Positive control. Change the purifier by swapping A and O, then rescale.
    original = next(i for i,row in enumerate(rows) if row["entry"]=="R02" and row["source"]=="Target")
    swapped = rows[original]["terms"].translate(str.maketrans("AO","OA"))
    control = read_terms(re.sub(r"[A-GO]+",lambda m:"3"+m[0],swapped))
    if control==exact[original]:
        raise ValueError("The relabeling control did not change the input")
    control_best = control
    best = exact.copy()
    stabilizers = {i:0 for i,r in enumerate(rows) if r["source"]=="Target"}
    count = 0
    for image in all_images():
        count += 1
        control_best = min(control_best, image(control))
        for t in stabilizers:
            stabilizers[t] += (image(exact[t]) == exact[t])
        for i,v in exact.items():
            w = image(v)
            if w < best[i]:
                best[i] = w
    if count != math.factorial(8):
        raise ValueError("Incomplete group")
    if control_best != best[original]:
        raise ValueError("Positive control failed")
    print("Positive control passed. R02 recovered after swapping A and O and scaling by 3.")
    hashes = {}
    for i, row in enumerate(rows):
        ref = row["reference_hash"]
        h = key(best[i])
        if not re.fullmatch("[0-9a-f]{24}",h) or (ref and h!=ref):
            raise ValueError(f"Identifier mismatch for {row['entry']} ({h}, {ref})")
        hashes[i] = h
    targets = {row["entry"]:i for i,row in enumerate(rows) if row["source"]=="Target"}
    if set(targets)!={"R02","R03","R04"} or len({best[i] for i in targets.values()})!=3:
        raise ValueError("Expected three different targets")
    public = [i for i in hashes if i not in targets.values()]
    print(f"{count:,} permutations tested. {len(public)} comparison records.")
    print(f"{len(public)} coefficient vectors in {len({best[i] for i in public})} distinct orbits.")
    print(f"{len({hashes[i] for i in public})} distinct comparison identifiers in total.")
    print("Reference identifiers verified against supplied vectors:",
          sum(bool(rows[i]["reference_hash"]) for i in exact))
    def equal(i,t):
        return best[i]==best[t]
    for name,t in targets.items():
        matches = [(rows[i]["source"],rows[i]["entry"]) for i in public if equal(i,t)]
        print(name,hashes[t],matches if matches else "no match", 
              f"(stabilizer order {stabilizers[t]}, orbit size {count//stabilizers[t]})")
    stream = io.StringIO(newline="")
    out = csv.writer(stream)
    out.writerow(["source","entry","method","canonical_hash","left_terms","right_terms",
                  "left_weight","right_weight","max_coefficient",*targets])
    for i in public:
        row = rows[i]
        c = best[i]
        pos,neg = [x for x in c if x>0],[-x for x in c if x<0]
        stats = [len(pos),len(neg),sum(pos),sum(neg),max(map(abs,c))]
        out.writerow([row["source"],row["entry"],"full vector",
                      hashes[i],*stats,*["MATCH" if equal(i,t) else "different" for t in targets.values()]])
    # Compare parsed fields to avoid line-ending differences across platforms.
    stream.seek(0)
    with (HERE / "comparisons.csv").open(newline="", encoding="utf-8") as file:
        if list(csv.reader(stream)) != list(csv.reader(file)):
            raise ValueError("Computed results differ from comparisons.csv")
    print("All 100 rows agree with comparisons.csv.")



if __name__=="__main__":
    verify()
