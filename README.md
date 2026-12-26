# Additive-multiplicative magic squares: orders 5, 6 and 7

An additive-multiplicative magic square has distinct entries and the same sum and the same product on every row,
every column and both diagonals. Whether one exists with positive integer entries is open for orders 5 and 6
(C. Boyer's enigmas 6 and 6a, http://www.multimagie.com/English/Enigmas.htm).

This repository holds the paper

> Tom Ciszek, *Additive-multiplicative magic squares: a ceiling for parallel classes, pandiagonal squares of
> order 7, and elliptic squares of order 5*, 26 December 2026. [`paper/note.pdf`](paper/note.pdf)

with all its squares, data and programs.

## Results

1. **A ceiling.** An array on an affine plane of order n in which n - 1 of the n + 1 parallel classes of lines have
   one sum and one product must repeat an entry. So there is no pandiagonal additive-multiplicative magic square of
   order 5, in any field of characteristic zero, and at a prime order n at most n - 2 classes can be
   additive-multiplicative.
2. **Order 7.** Elliptic curves with a rational point of order 7 give infinitely many pandiagonal
   additive-multiplicative magic squares of order 7 with distinct positive integer entries. Each has exactly five
   additive-multiplicative classes, the maximum. The smallest found:

   ```text
    746640   818125   896954   583440   859950   624750  1361360
    595595  1234800   571200   972400   959225   678249   879750
   1106105   867969   701250  1245335   599760   616000   754800
    684250   553520   720720   937125  1055054  1244400   696150
   1239504  1060800   674050   707625   559130   706860   943250
    631125   752675  1282820   874944   680000  1063010   606645
    888000   603330  1044225   570350  1178100   957950   649264
   ```

   All 7 rows, 7 columns and 14 diagonals (broken ones included) have sum 5 891 219 and product
   2^15 · 3^7 · 5^12 · 7^6 · 11^3 · 13^3 · 17^6 · 23 · 31 · 37 · 61.
3. **Order 5, complete search.** No additive-multiplicative magic square of order 5 has distinct positive integer
   entries all at most 1 200. There are 2 634 semi-magic squares in that range; seven meet 23 of the 24 conditions
   (six primitive), and four of those are new.
4. **Order 5, elliptic squares.** Complements to J. Bellver-Arnau's note of 24 December 2026
   (https://github.com/jesusbellver/add-mult-magic-squares-5x5): an elliptic square with finite non-zero rational entries
   has rational data; the two conditions for a second diagonal that is not a line; an explicit square with 25 distinct
   positive real entries that meets all 24 conditions; infinitely many integer squares with 23 of 24 conditions.
5. **Horner's construction** on pair designs (Howell designs with both diagonals) gives no square of order 5 or 6.

## Contents

| Path | What |
|---|---|
| `paper/note.pdf`, `paper/note.tex` | the paper |
| `code/verify_all.py` | rebuilds every square of the paper from its parameters and checks it in exact arithmetic |
| `code/elliptic.py`, `code/qfield.py` | curve arithmetic over Q and over Q(sqrt 8065, sqrt 1185) |
| `data/order7_squares.json` | eight pandiagonal squares of order 7 with their curve, points and scale |
| `data/near_miss_squares.json` | the squares of orders 5 and 6 that miss exactly one condition |
| `data/semimagic_order5_max1200.json` | all 2 634 semi-magic squares of order 5 with entries at most 1 200 |
| `data/semimagic_order6_max225.json` | all 10 321 semi-magic squares of order 6 with entries at most 225 |
| `data/horner8_pair_design.json` | Horner's square of order 8 written as a pair design |
| `data/pair_designs/` | the pair designs of orders 5 and 6 and the Singular certificates |
| `programs/search/` | `bound5b.c` and `boundn.c`: the complete searches for semi-magic squares of orders 5 and 6 |
| `programs/designs/` | enumeration of the pair designs (`dlx_designs.cpp`, `dlx_variant.cpp`, `enum_*.py`) and the exact study of the design of Table 5 |
| `programs/order7/` | curve arithmetic and the search for small squares of order 7 (needs PARI through `cypari`) |
| `programs/literature/` | test of the published squares of orders 8 to 32 for the pandiagonal property |

## Verify

```sh
cd code
python3 verify_all.py
```

Python 3 with the standard library is enough. The script prints one line per check and ends with
`66 checks, 0 failed`. It rebuilds the squares from their parameters and rechecks the tables and the explicit data
of the paper. It does not repeat the two complete searches or the Groebner basis computations.

The files in `data/pair_designs/certificates/` are input and output of Singular 4.4.1
(https://www.singular.uni-kl.de); rerun one with `Singular -q < file.sing`. Most take seconds, `D6-D-cert.sing`
about fifteen minutes.

## Reproduce the searches

```sh
cc -O2 -o bound5 programs/search/bound5b.c -lm
./bound5 200            # 5 semi-magic squares of order 5 with entries at most 200, about a minute
cc -O2 -DN=6 -o bound6 programs/search/boundn.c -lm
./bound6 110            # the one semi-magic square of order 6 with entries at most 110
c++ -O2 -std=c++17 -o dlx_designs programs/designs/dlx_designs.cpp
./dlx_designs 6 1 0     # 4096 pair designs of order 6 with both diagonals, first row fixed (4 classes)
./dlx_designs 5 1 0     # 128 of order 5 (2 classes)
```

The bound 1 200 for order 5 took about 26 billion products and several days on eight cores (`./bound5 1200 k 8`
for k = 0, ..., 7).
