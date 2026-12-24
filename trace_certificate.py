"""Inspect the published Werner certificate with the repository's own checks.

From the repository root, using the certificate distributed at 9a16fe4:
    python3 trace_certificate.py
    python3 trace_certificate.py --leaf 2014 2015 --all-axes
    python3 trace_certificate.py --cover 1567

Run in the repository root or pass --axis /path/to/axis. Only the Python
standard library is required. This script reads the released .b64 file,
checks it with verify.verify, and prints diagnostics without writing files.
Leaf numbers are zero-based in left-first traversal order. They differ
from the indices of the pseudo-POVMs in covers. All comparisons for
certification are delegated to the original code. Decimals are for display.
"""
import argparse
import base64
from collections import Counter
import gzip
from hashlib import sha256
from itertools import product
import json
from math import sqrt
from pathlib import Path
import sys

DIGEST = "6ff63b2432c434dc73c4f56a78f250c258c4c4242d212b1d3c571da0e14c373a"


def read_data(folder):
    payload = base64.b64decode(b"".join((folder/"proof.json.gz.b64").read_bytes().split()),
                               validate=True)
    if sha256(payload).hexdigest() != DIGEST:
        raise ValueError("Expected the distributed certificate at revision 9a16fe4.")
    proof = json.loads(gzip.decompress(payload))
    verify.verify(proof)
    return proof


def leaves(node, lo, hi):
    """Replay the two midpoint children in the same order as verify.visit."""
    if isinstance(node, list) and len(node) == 3:
        k, left, right = node
        lower, upper = lo[:], hi[:]
        lower[k] = upper[k] = (lo[k] + hi[k])/2
        yield from leaves(left, lo, upper)
        yield from leaves(right, lower, hi)
    else:
        yield node, lo, hi


def kind(node):
    return "i" if node is None else "ii" if isinstance(node, list) else "iii"


def check_all_axes(boxes):
    """Extra experiment. The released generator searches only premarked caps."""
    totals = Counter()
    found = Counter()
    same = pole = 0
    for node, lo, hi in boxes:
        k = kind(node)
        totals[k] += 1
        try:
            h, signs = axis_search.find_axis(lo, hi)
            verify.caps(h, signs, lo, hi)
        except ValueError:
            continue
        found[k] += 1
        if k == "ii":
            same += (node == [h, signs])
            pole += (h == [0, 0, 1])
    print("\nExtra run of find_axis and caps on every leaf")
    for k in ("i", "ii", "iii"):
        print(f"  Type ({k}) accepted by the cap test: {found[k]}/{totals[k]}")
    print(f"  Matched stored type (ii) axes and signs: {same}. Pole axes: {pole}.")


def diagnostics(node, lo, hi, covers):
    """Values displayed for the given leaf after its exact checks pass."""
    if node is None:
        return {"reason": verify.geometric(lo, hi)}
    if isinstance(node, list):
        h, signs = node
        verify.caps(h, signs, lo, hi)
        oriented, pts = axis_search._corners(lo, hi)
        if oriented != signs:
            raise ValueError("The stored signs differ from the reconstructed signs.")
        norm2 = verify.dot(h, h)
        dots = [verify.dot(h, p)/den/sqrt(norm2) for p, den in pts]
        return {"h": h, "signs": signs, "dots": dots,
                "squared_slack": min(25*verify.dot(h, p)**2 - 24*norm2*den**2
                                     for p, den in pts)}

    item = covers[node]
    cover = verify.rows(item)
    verify.support(cover, lo, hi)
    S, rows = cover
    scale = 12*verify.D*S
    coefs, margins = [], []
    for i, (m, a, b, c) in enumerate(rows):
        if i == 0:
            coef = None
            vals = [c-m]
        elif i == 1:
            coef = c-m
            vals = [2*a*u+c*(u*u-1)-m*(1+u*u) for u in (lo[0], hi[0])]
        else:
            j = 1 if i == 2 else 3
            if i == 3:
                b = -b
            coef = -(m+b)
            vals = [2*a*x+2*c*y+b-m-(m+b)*(x*x+y*y)
                    for x, y in product((lo[j], hi[j]), (lo[j+1], hi[j+1]))]
        if min(vals) < verify.MARGIN*S or (coef is not None and coef > -verify.MARGIN*S):
            raise ArithmeticError("Independent margin calculation failed.")
        coefs.append(None if coef is None else coef/scale)
        margins.append([float(value/scale) for value in vals])
    return {"index": node, "S": S, "rows": [[a/scale for a in row] for row in rows],
            "coefficients": coefs, "cleared": margins, "blocks": len(item[2]),
            "E": len(item[3]), "F": len(item[4])}


def main():
    global verify, axis_search
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    folder = Path("axis") if Path("axis/verify.py").is_file() else Path(".")
    parser.add_argument("--axis", type=Path, default=folder, help="Path to the repository's axis directory")
    choice = parser.add_mutually_exclusive_group()
    choice.add_argument("--leaf", type=int, nargs="+", help="Left-first leaf numbers, starting at 0")
    choice.add_argument("--cover", type=int, help="Show all leaves assigned to a given covers index")
    parser.add_argument("--all-axes", action="store_true", help="Also try the cap test on all 10,455 leaves")
    args = parser.parse_args()
    if not (args.axis/"proof.json.gz.b64").is_file():
        parser.error("Specify the repository's axis directory with --axis.")
    sys.path.insert(0, str(args.axis.resolve()))
    import verify
    import axis_search
    data = read_data(args.axis)
    boxes = list(leaves(data["tree"], *verify.root()))
    uses = Counter(n for n, _, _ in boxes if type(n) is int)
    if args.all_axes:
        check_all_axes(boxes)
    chosen = args.leaf or [2014, 2015]
    if args.cover is not None:
        chosen = [i for i, (n, _, _) in enumerate(boxes) if n == args.cover]
        if not chosen:
            parser.error("No leaf uses that cover.")
    for index in chosen:
        if not 0 <= index < len(boxes):
            parser.error("Leaf number out of range.")
        node, lo, hi = boxes[index]
        print(f"\nLeaf {index}  ·  type ({kind(node)})")
        for key, a, b in zip(("x2", "x3", "y3", "x4", "y4"), lo, hi):
            print(f"  {key} in [{a}, {b}]")
        d = diagnostics(node, lo, hi, data["covers"])
        if node is None:
            print("  Geometric exclusion:", d["reason"])
        elif isinstance(node, list):
            print("  h =", d["h"], " signs =", d["signs"])
            print("  Minimum signed projection:", min(d["dots"]), " threshold:", sqrt(24/25))
            print("  All signed projections:", d["dots"])
        else:
            print(f"  covers[{node}] is used by {uses[node]} box(es). S = {d['S']}.")
            print(f"  {d['blocks']} frame blocks, {d['E']} E vectors, {d['F']} free F vectors.")
            for i, (row, coeff, margins) in enumerate(zip(d["rows"], d["coefficients"], d["cleared"]), 1):
                print(f"  Outcome {i}  (mu,zX,zY,zZ) ~", *[f"{x:.10g}" for x in row])
                print("    Quadratic coefficient:", coeff, " cleared corner margins:", margins)
            if len(d["rows"]) == 3:
                print("  Outcome 4 is identically zero.")


if __name__ == "__main__":
    main()
