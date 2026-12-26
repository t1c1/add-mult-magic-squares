"""Re-derive and check, in exact arithmetic, the squares, tables and explicit data of the paper.

Run:   python3 code/verify_all.py          (from the repository root, or python3 verify_all.py from this folder)
Needs only the Python standard library (3.9 or later). Prints one line per check and a final count; the exit
status is 0 only if every check passes.

What it covers, section by section of the paper:
  check_paper         the tables and explicit data printed in paper/note.tex are the ones checked below
  check_ceiling       Section 2, the two counting identities
  check_order7        Section 3, the squares of order 7 rebuilt from their curves
  check_search        Section 4, the lists of semi-magic squares, Tables 2, 3 and 4
  check_elliptic5     Section 5, the lemma on second diagonals, the two formulas, the real square
  check_designs       Section 6, the designs and the exact last step for the design of Table 5
  check_certificates  Section 6, the stored Singular certificates belong to the designs and say what the paper says

Not covered: the completeness of the two enumerations of Section 4 (programs/search) and a rerun of the Groebner
basis computations (make certificates, needs Singular).
"""
import check_ceiling
import check_certificates
import check_designs
import check_elliptic5
import check_order7
import check_paper
import check_search
from common import RESULTS

if __name__ == "__main__":
    for module in (check_paper, check_ceiling, check_order7, check_search, check_elliptic5, check_designs,
                   check_certificates):
        module.run()
    print("\n%d checks, %d failed" % (len(RESULTS), RESULTS.count(False)))
    raise SystemExit(1 if RESULTS.count(False) else 0)
