# Additive-multiplicative magic squares: orders 5, 6 and 7

[![verify](https://github.com/t1c1/add-mult-magic-squares/actions/workflows/verify.yml/badge.svg)](https://github.com/t1c1/add-mult-magic-squares/actions/workflows/verify.yml)

An additive-multiplicative magic square has distinct entries and the same sum and the same product on every row,
every column and both diagonals. It is pandiagonal if the broken diagonals have that sum and that product as well.
Whether an additive-multiplicative magic square of positive integers exists is open for orders 5 and 6. These are
enigmas 6 and 6a of Christian Boyer's [multimagie.com](http://www.multimagie.com/English/Enigmas.htm).

This repository holds the paper

> Tom Ciszek, *Additive-multiplicative magic squares: a ceiling for parallel classes, pandiagonal squares of
> order 7, and elliptic squares of order 5*, 26 December 2026, version 1.1.
> [`paper/note.pdf`](paper/note.pdf), 13 pages.

with every square, the complete search lists, the certificates, the programs, and a script that checks all of
them in exact arithmetic. The paper does not solve either enigma.

The squares can be checked in the browser at **<https://t1c1.github.io/add-mult-magic-squares/>**.

## A pandiagonal square of order 7

```text
 746640   818125   896954   583440   859950   624750  1361360
 595595  1234800   571200   972400   959225   678249   879750
1106105   867969   701250  1245335   599760   616000   754800
 684250   553520   720720   937125  1055054  1244400   696150
1239504  1060800   674050   707625   559130   706860   943250
 631125   752675  1282820   874944   680000  1063010   606645
 888000   603330  1044225   570350  1178100   957950   649264
```

The 49 entries are distinct positive integers. The 7 rows, the 7 columns and the 14 diagonals, broken ones
included, all have sum 5 891 219 and product 2^15 · 3^7 · 5^12 · 7^6 · 11^3 · 13^3 · 17^6 · 23 · 31 · 37 · 61.
The square comes from the elliptic curve with parameter d = -45/11 in the family of curves with a rational point
of order 7. The paper gives infinitely many such squares; this is the smallest that was found.

To check it without anything from this repository, paste this into Python 3.8 or later:

```python
from math import prod

G = [[746640, 818125, 896954, 583440, 859950, 624750, 1361360],
     [595595, 1234800, 571200, 972400, 959225, 678249, 879750],
     [1106105, 867969, 701250, 1245335, 599760, 616000, 754800],
     [684250, 553520, 720720, 937125, 1055054, 1244400, 696150],
     [1239504, 1060800, 674050, 707625, 559130, 706860, 943250],
     [631125, 752675, 1282820, 874944, 680000, 1063010, 606645],
     [888000, 603330, 1044225, 570350, 1178100, 957950, 649264]]
n = 7
lines = [[G[i][j] for j in range(n)] for i in range(n)]               # rows
lines += [[G[i][j] for i in range(n)] for j in range(n)]              # columns
lines += [[G[i][(i + s) % n] for i in range(n)] for s in range(n)]    # diagonals, broken ones included
lines += [[G[i][(s - i) % n] for i in range(n)] for s in range(n)]    # diagonals of the other direction
assert len({x for row in G for x in row}) == 49
assert {sum(l) for l in lines} == {5891219} and len({prod(l) for l in lines}) == 1
print(len(lines), "lines, sum", sum(lines[0]), "product", prod(lines[0]))
```

The page <https://t1c1.github.io/add-mult-magic-squares/> does the same check in the browser, line by line, for
this square, for the squares of order 5 below and for a square of order 6 that meets 27 of the 28 conditions. Its
source is [`docs/index.html`](docs/index.html).

## Results

1. **A ceiling (Theorem 1).** An array on an affine plane of order n in which n - 1 of the n + 1 parallel classes
   of lines have one sum and one product each must repeat an entry. So there is no pandiagonal
   additive-multiplicative magic square of order 5, over any field of characteristic zero, and at a prime order n
   a square with distinct entries has at most n - 2 such classes: three at order 5, five at order 7.
2. **Order 7 (Theorem 6).** Elliptic curves with a rational point of order 7 give infinitely many pandiagonal
   additive-multiplicative magic squares of order 7 with distinct positive integer entries. Each has exactly five
   additive-multiplicative classes, the maximum. No pandiagonal additive-multiplicative square of positive
   integers was found in the literature: none of the squares of orders 7 to 32 printed on multimagie.com or
   offered there as files is pandiagonal.
3. **Order 5, complete search (Proposition 9).** No additive-multiplicative magic square of order 5 has distinct
   positive integer entries all at most 1 200. The published bound was 401. In that range there are 2 634
   semi-magic squares (rows and columns only). Seven meet 23 of the 24 conditions, six of them primitive, and
   four of the six are new.
4. **Order 5, elliptic squares (Section 5).** Complements to the
   [note of J. Bellver-Arnau](https://github.com/jesusbellver/add-mult-magic-squares-5x5) of 24 December 2026.
   An elliptic square with finite non-zero rational entries has rational data, which answers his second
   question. The two conditions for a second diagonal that is not a line are made explicit. An explicit square
   with 25 distinct positive real entries in Q(sqrt 8065, sqrt 1185) meets all 24 conditions. There are
   infinitely many squares of positive integers with 23 of the 24 conditions.
5. **Horner's construction (Theorem 19).** Horner's squares of orders 8 and 9 are products over pairs of
   orthogonal Latin squares. Extended to Howell designs with both diagonals, the construction gives no square
   of order 5 or 6.

## What is proved and what is computed

| Statement | Kind | How to check it |
|---|---|---|
| Theorem 1, Corollary 2: at most n - 2 classes, no pandiagonal square of order 5 | proof, one page | Read Section 2. Its two counting identities are also tested numerically. |
| Theorem 6, Table 1: pandiagonal squares of order 7 | proof, with exact computation for the example | `verify_all.py` rebuilds eight squares from their curves and points. |
| Proposition 9, Table 2: no square of order 5 up to 1 200 | computation | The complete list is in `data/`; `verify_all.py` rechecks every square and recounts the table. Completeness rests on `programs/search/bound5b.c`. |
| Proposition 10, Tables 3 and 4: the squares with 23 of 24 conditions are elliptic | exact computation | `verify_all.py` |
| Proposition 12, Corollary 13: rational entries force rational data | proof | Read Section 5. |
| Lemma 14, Proposition 15: second diagonals that are not lines | proof | Read Section 5. `verify_all.py` also enumerates the 600 maps and tests both formulas on random points. |
| Proposition 17: a positive real square with all 24 conditions | exact computation in Q(sqrt 8065, sqrt 1185) | `verify_all.py` |
| Theorem 19, Table 5: no square from pair designs at orders 5 and 6 | computation: enumeration and Groebner bases | `make controls` repeats the enumeration counts. The Singular input and output are in `data/pair_designs/certificates`; `verify_all.py` ties each to its design, and `make certificates` runs Singular again. |

## Verify

```sh
python3 code/verify_all.py     # 93 checks in a few seconds; Python 3.9 or later, standard library only
make controls                  # builds the C and C++ programs, runs small complete searches, compares with data/
make certificates              # runs Singular again on all 16 certificates and compares the output (half an hour)
```

`verify_all.py` prints one line per check and ends with `93 checks, 0 failed`. It reads the tables and the
explicit data straight from `paper/note.tex`, so a misprint in the paper fails a check. It rebuilds every square
from its parameters, rechecks the two complete lists square by square, and checks that each stored Singular
certificate belongs to its design and says what the paper says. It does not repeat the two complete searches or
the Groebner basis computations; the other two commands are for those.

The same checks run on every change to this repository; see the badge above.

## Contents

| Path | What |
|---|---|
| [`paper/`](paper) | the paper, `note.pdf` and its source `note.tex` |
| [`code/`](code) | `verify_all.py` with one module per section of the paper, `run_controls.py`, `rerun_certificates.py`; curve arithmetic over Q and over Q(sqrt 8065, sqrt 1185) |
| [`data/`](data) | the squares, the two complete lists, the pair designs and the Singular certificates; described in [`data/README.md`](data/README.md) |
| [`programs/`](programs) | the programs that produced the data: complete searches, design enumeration, the search for squares of order 7; described in [`programs/README.md`](programs/README.md) |
| [`docs/`](docs) | the page <https://t1c1.github.io/add-mult-magic-squares/>: the squares with a line-by-line check in the browser, and a copy of the paper |
| [`CHANGELOG.md`](CHANGELOG.md) | versions of the paper and of the repository |

## Reproduce the searches

```sh
make programs
./build/bound5 200               # the 5 semi-magic squares of order 5 with entries at most 200, one minute
./build/bound6 110               # the one semi-magic square of order 6 with entries at most 110, three minutes
./build/dlx_designs 6 1 0        # 4096 pair designs of order 6 with both diagonals, first row fixed: 4 classes
./build/dlx_designs 5 1 0        # 128 of order 5: 2 classes
```

The bound 1 200 for order 5 is `./build/bound5 1200 k 8` for k = 0, ..., 7. It visits 26 215 305 362 products and
took 37 hours on the eight cores of a laptop. The bound 225 for order 6 is `./build/bound6 225 k 8` and took 42
hours. [`programs/README.md`](programs/README.md) has every command, with the design classification and the
search for squares of order 7, which finds the square above in a few seconds.

## Open

- Enigmas 6 and 6a: an additive-multiplicative magic square of order 5 or 6 with distinct positive integers.
- Order 5 through elliptic squares: rational b, U, V, W with entries of one sign for which the first expression
  of Proposition 15 is 0 and the second is 1. Such data would give a square of order 5.
- Order 7: whether the family contains a square with largest entry below 1 361 360.

## Earlier work

The pages of C. Boyer collect the known squares, bounds and the two enigmas. The bounds and several of the
squares with 23 of 24 conditions are due to L. Morgenstern and J. Ticozzelli. The elliptic construction is due to
J. Bellver-Arnau; Sections 3 and 5 of the paper start from his note and use its notation. The statement that no
pandiagonal additive-multiplicative square of order 5 exists is asserted for real entries in an answer by
Aleksandr on [Mathematics Stack Exchange](https://math.stackexchange.com/a/5152654). The paper has the full list
of references.

## How this was made

The work was carried out with extensive use of frontier AI models, among them Anthropic's Claude and OpenAI's
Codex, for derivations, computation and drafting, and of programs written for this project. The author takes
full responsibility for its content.

## Cite

```bibtex
@misc{ciszek2026addmult,
  author = {Ciszek, Tom},
  title  = {Additive-multiplicative magic squares: a ceiling for parallel classes, pandiagonal squares of
            order 7, and elliptic squares of order 5},
  year   = {2026},
  month  = dec,
  note   = {Version 1.1},
  url    = {https://github.com/t1c1/add-mult-magic-squares}
}
```

An archived copy of this repository is held by
[Software Heritage](https://archive.softwareheritage.org/browse/origin/directory/?origin_url=https://github.com/t1c1/add-mult-magic-squares).

## Licence and credit

Copyright (c) 2026 Tom Ciszek.

- The programs in `code/` and `programs/` are under the [MIT licence](LICENSE).
- The paper, the data and the page in `docs/` are under [CC BY 4.0](LICENSE-CC-BY-4.0). You may reuse
  them, the squares included, with credit to the author and a link to this repository or to the paper.

The square of order 7, the four new squares of order 5 with 23 of 24 conditions and the square of order 6 with
27 of 28 (the entries marked `found_by` in `data/near_miss_squares.json`) were found by T. Ciszek in December
2026. The other squares in the data files carry the names of their authors.

## Corrections

Corrections are welcome: please [open an issue](https://github.com/t1c1/add-mult-magic-squares/issues).
