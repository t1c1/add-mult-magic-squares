# Changes

## Since version 1.1.2

- On phones narrower than 380 pixels the page puts the product of a line under its sum, so the words no longer break.

## Version 1.1.2, 27 December 2026

- The page also checks the square of order 6 with 27 of the 28 conditions (`data/near_miss_squares.json`, 6.5).

## Version 1.1.1, 26 December 2026

- The page has a picture for shared links (`docs/card.png`, drawn from `docs/card.html`) and a button that copies
  a square as tab-separated rows.
- A check ties the squares on the page and on the card to the tables of the paper: 93 checks.
- `LICENSE-CC-BY-4.0` holds the full text of the licence for the paper, the data and the page.

## Version 1.1, 26 December 2026

Paper
- Introduction: the question for order 5 is also Problem 2 of Cilleruelo and Luca; the paper of D. Weisenberg on
  the search for orders 5 and 6 is cited.
- Remark 11(iii): the list of order 6 was made with `boundn.c`, which uses the method of `bound5b.c`.
- No statement, table or number of version 1.0 changes.

Checks
- `code/verify_all.py` grows from 66 to 92 checks and is split into one module per section of the paper.
- New: the tables and the explicit data are read from `paper/note.tex` and compared with the data files, so a
  misprint in the paper fails a check.
- New: every stored Singular certificate is tied to its design and to the statement of the paper.
- New: `make controls` builds the search and enumeration programs and compares small complete runs with the
  lists in `data/`. `make certificates` runs Singular again and compares the output.
- The checks run on every change (GitHub Actions).

Data
- `order7_squares.json`: the points W are stored as printed in the paper, and the field `offset_e` is gone. The
  field `P_factored` is now `P_factorised`, as in the other files.
- `D6-A-sub-char0-membership.out` is the complete output of its input.

Programs
- The design programs create their output folder; before, they stopped when it did not exist.
- Removed `programs/designs/d6a_family.py` and `d6a_real.py`. The exact computation for the design of Table 5 is
  in `code/check_designs.py`.
- `bound5b.c`: an unused function removed.

Documentation
- New `data/README.md`, `programs/README.md`, `CITATION.cff`, and `docs/index.html`, a page that checks the
  squares in the browser, served at https://t1c1.github.io/add-mult-magic-squares/.

Licence and credit
- The programs are under the MIT licence; the paper, the data and the page are under CC BY 4.0.
- The data files name their source, and `found_by` marks the squares that are new here.

## Version 1.0, 26 December 2026

First public version: the paper (13 pages), the data, the programs and the verification script.
