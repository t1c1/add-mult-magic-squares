# Programs

The programs that produced the data. `make controls` builds the C and C++ programs, runs the small cases below
and compares the results with the lists in `data/`.

| Folder | Needs |
|---|---|
| `search/` | a C compiler |
| `designs/` | a C++17 compiler; the Python scripts need `numpy` |
| `order7/` | Python with `cypari` (PARI/GP); `ec7.py` alone needs nothing |
| `literature/` | Python with `xlrd` |

## `search/`: complete lists of semi-magic squares

`bound5b.c` lists every additive-multiplicative semi-magic square of order 5 with entries at most M, and
`boundn.c` does the same for order 5 or 6 (`-DN=5`, `-DN=6`). The method is in Section 4 of the paper and in the
comment at the top of each file. For every square the program tests all transversals and reports `best`, the
number of diagonal conditions (of four) that the best admissible pair of diagonals meets. A square with
`best=4` would be printed as `MAGIC`.

```sh
make programs
./build/bound5 200            # 5 squares, one minute
./build/bound5 275            # 20 squares, the count reported by L. Morgenstern
./build/bound6 110            # 1 square, three minutes
./build/bound5 1200 3 8       # shard 3 of 8 of the bound 1 200
```

Output, one line per square on standard output:

```text
SEMI P=5643237600 S=510 max=198 best=2 flags=1010 T=0 grid=52,140,45,174,99,...
```

`flags` are the four diagonal conditions of the printed arrangement (sum and product of the main diagonal, sum
and product of the anti-diagonal). The run ends with a line `done M=...: products=... squares=... magic=...` on
standard error. The two lists of the paper are the union of the eight shards of `bound5 1200` (37 hours on eight
cores) and of `bound6 225` (42 hours).

## `designs/`: pair designs

| Program | What it does |
|---|---|
| `dlx_designs.cpp` | all pair designs of order n with the first row fixed, by exact cover (dancing links) |
| `dlx_variant.cpp` | all arrays of the variant with 11 symbols at order 6, for a given position of the repeated cell |
| `classify6.py` | splits the output of `dlx_designs` into classes under the symmetries of the square and of the symbols |
| `classify_variant.py` | the same for the variant |
| `enum_howell.py`, `enum_diag.py`, `enum_nine.py` | order 5 by a second method: all Howell designs H(5,10), then the admissible pairs of diagonals; the variant with 9 symbols. Each ends with a mass-formula check of its count. |
| `ppd.py` | shared functions |

Order 6:

```sh
mkdir -p out
./build/dlx_designs 6 1 0 out/all6.txt                 # 4096 designs
python3 programs/designs/classify6.py out/all6.txt out # 4 classes: D6-A to D6-D, orbits 1024 + 1024 + 1536 + 512
./build/dlx_variant 0 0 0 out/loop00.txt               # 16 arrays with the repeated cell in a corner
./build/dlx_variant 0 1 0                              # none with the repeated cell off the diagonals
python3 programs/designs/classify_variant.py out/loop00.txt out \
    data/pair_designs/D6-C.json data/pair_designs/D6-D.json     # 4 classes: V11-1 to V11-4
```

Order 5:

```sh
./build/dlx_designs 5 1 0                              # 128 designs
python3 programs/designs/enum_howell.py out            # 6 Howell designs H(5,10), 20 seconds
python3 programs/designs/enum_diag.py out/howell_5_10.json out    # 2 classes with both diagonals
python3 programs/designs/enum_nine.py out              # 5 classes with 9 symbols, one minute
```

The classes written to `out/` are the files of `data/pair_designs`, cell for cell.

## `order7/`: squares of order 7

`ec7.py` is exact arithmetic on the curves with a point of order 7 and the function Phi. `survey.py` lists the
curves E_d with d of height at most H and uses PARI to find their rank and independent points. `search.py` tries
small combinations of those points and keeps the squares whose 49 entries are distinct and of one sign.

```sh
pip install cypari
mkdir -p out
python3 programs/order7/survey.py 45 out/survey45.jsonl 45        # the curves with d of height exactly 45
python3 programs/order7/search.py out/survey45.jsonl out/found45.jsonl 400 40 60
# ... best max entry 1361360 (7 digits) d=-45/11 ...
python3 programs/order7/survey.py 8 out/survey8.jsonl             # d of height at most 8
python3 programs/order7/search.py out/survey8.jsonl out/found8.jsonl 400 40 60
# ... best max entry 1772771 (7 digits) d=-7/8 ...
```

These two runs take a few seconds each and return the two smallest squares of the paper. The search behind the
paper ran over d of height at most 300.

## `literature/`: published squares

`scan_published_squares.py` reads the two Excel files of additive-multiplicative squares of orders 8 to 32 on
C. Boyer's site and tests each square for the pandiagonal property.

```sh
pip install xlrd
curl -O http://www.multimagie.com/AddMult8_32.xls -O http://www.multimagie.com/Moosavi16_25.xls
python3 programs/literature/scan_published_squares.py AddMult8_32.xls Moosavi16_25.xls
```

On the files as served on 26 December 2026 it finds 45 squares, 36 of them additive-multiplicative magic squares
and 9 semi-magic, and none pandiagonal.
