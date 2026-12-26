"""Run Singular again on the certificates of Section 6 and compare with the stored output.

usage: python3 code/rerun_certificates.py [--fast] [name ...]
  --fast   only the certificates that take seconds: order 5 and the second derivation for the design of Table 5
  name     part of a file name, for example D6-B or ND3

Needs Singular 4 (https://www.singular.uni-kl.de) on the PATH, or its path in the environment variable SINGULAR.
The stored outputs were produced with Singular 4.4.1. Library notices (lines starting with '// **') are ignored.
The exit status is 0 only if every output is reproduced line by line.
"""
import glob
import os
import subprocess
import sys
import time

from common import DATA

CERT = os.path.join(DATA, "pair_designs", "certificates")
FAST = ("order5", "D6-A-sub-char0-membership")


def lines(text):
    return [l.rstrip() for l in text.splitlines() if l.strip() and not l.startswith("// **")]


def main(args):
    fast = "--fast" in args
    names = [a for a in args if not a.startswith("--")]
    singular = os.environ.get("SINGULAR", "Singular")
    files = sorted(glob.glob(os.path.join(CERT, "order5", "*.sing")) + glob.glob(os.path.join(CERT, "order6", "*.sing")))
    files = [f for f in files if (not fast or any(k in f for k in FAST)) and (not names or any(k in f for k in names))]
    failed = 0
    for path in files:
        stem = os.path.splitext(path)[0]
        stored_path = stem + (".log" if os.path.exists(stem + ".log") else ".out")
        with open(stored_path) as f:
            stored = lines(f.read())
        start = time.time()
        with open(path) as f:
            run = subprocess.run([singular, "-q"], stdin=f, capture_output=True, text=True)
        got = lines(run.stdout)
        ok = run.returncode == 0 and got == stored
        failed += not ok
        print("%-4s %-34s %7.1f s" % ("ok" if ok else "DIFF", os.path.basename(path), time.time() - start), flush=True)
        if not ok:
            for a, b in zip(stored + [""] * len(got), got + [""] * len(stored)):
                if a != b:
                    print("     stored: %s\n     now:    %s" % (a[:150], b[:150]))
                    break
    print("\n%d certificates, %d not reproduced" % (len(files), failed))
    return 1 if failed or not files else 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
