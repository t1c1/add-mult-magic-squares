"""Small complete runs of the search and enumeration programs, compared with known answers.

usage: python3 code/run_controls.py BUILD_DIR          (make controls builds the programs and calls this)

  bound5 200           the semi-magic squares of order 5 with entries at most 200    about one minute
  bound6 110           the semi-magic squares of order 6 with entries at most 110    about three minutes
  dlx_designs 6 1 0    the pair designs of order 6 with both diagonals, first row fixed
  dlx_designs 5 1 0    the same at order 5
  dlx_variant 0 0 0    the arrays of the variant with 11 symbols, repeated cell in a corner
  dlx_variant 0 1 0    the same with the repeated cell off the diagonals

The squares found are compared with the lists in data/, up to permutations of rows and of columns and
transposition. The exit status is 0 only if every control passes.
"""
import os
import re
import subprocess
import sys
import time

from common import RESULTS, check, load


def run(build, *cmd):
    start = time.time()
    done = subprocess.run([os.path.join(build, cmd[0])] + [str(a) for a in cmd[1:]], capture_output=True, text=True)
    return done.stdout + done.stderr, time.time() - start


def key(G):
    """A square up to permutations of rows, of columns and transposition."""
    return frozenset([frozenset(frozenset(r) for r in G), frozenset(frozenset(c) for c in zip(*G))])


def search(build, program, n, bound, datafile):
    out, seconds = run(build, program, bound)
    found = []
    for line in out.splitlines():
        m = re.match(r"(SEMI|MAGIC) .*grid=([\d,]+)$", line)
        if m:
            v = [int(x) for x in m.group(2).split(",")]
            found.append([v[n * i:n * i + n] for i in range(n)])
    listed = [q["grid"] for q in load(datafile)["squares"] if q["max"] <= bound]
    done = re.search(r"done .*squares=(\d+) magic=(\d+)", out)
    check("%s %d: the %d semi-magic square%s of order %d with entries at most %d, as in data/%s; none is magic"
          % (program, bound, len(listed), "" if len(listed) == 1 else "s", n, bound, datafile),
          done is not None and int(done.group(1)) == len(found) == len(listed) >= 1 and done.group(2) == "0"
          and {key(G) for G in found} == {key(G) for G in listed}, "%.0f s" % seconds)


def count(build, program, args, pattern, expected, what):
    out, seconds = run(build, program, *args)
    m = re.search(pattern, out)
    check("%s %s: %d %s" % (program, " ".join(str(a) for a in args), expected, what),
          m is not None and int(m.group(1)) == expected and "complete" in out, "%.0f s" % seconds)


if __name__ == "__main__":
    build = sys.argv[1]
    count(build, "dlx_designs", (6, 1, 0), r"solutions\(first row fixed\)=(\d+)", 4096,
          "pair designs of order 6 with both diagonals and the first row fixed (4 classes)")
    count(build, "dlx_designs", (5, 1, 0), r"solutions\(first row fixed\)=(\d+)", 128,
          "pair designs of order 5 with both diagonals and the first row fixed (2 classes)")
    count(build, "dlx_variant", (0, 0, 0), r"designs \(symbols 1\.\.10 normalised\) = (\d+)", 16,
          "arrays of the variant with 11 symbols, repeated cell in a corner (4 classes)")
    count(build, "dlx_variant", (0, 1, 0), r"designs \(symbols 1\.\.10 normalised\) = (\d+)", 0,
          "arrays of the variant with the repeated cell off the diagonals")
    search(build, "bound5", 5, 200, "semimagic_order5_max1200.json")
    search(build, "bound6", 6, 110, "semimagic_order6_max225.json")
    print("\n%d controls, %d failed" % (len(RESULTS), RESULTS.count(False)))
    raise SystemExit(1 if RESULTS.count(False) else 0)
