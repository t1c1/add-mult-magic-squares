"""Test the additive-multiplicative squares of orders 8 to 32 offered as Excel files on C. Boyer's site
(http://www.multimagie.com/AddMult8_32.xls and http://www.multimagie.com/Moosavi16_25.xls) for the pandiagonal
property. Each sheet holds one square; the sum and the product of every row follow in two more columns.

Usage:  python scan_published_squares.py AddMult8_32.xls Moosavi16_25.xls        (needs the package xlrd)

Result on the files as served on 26 December 2026: 45 squares, 36 of them additive-multiplicative magic squares,
none pandiagonal.
"""
import sys
from math import prod

import xlrd

total = magic_count = pandiagonal = 0
for path in sys.argv[1:]:
    for sheet in xlrd.open_workbook(path).sheets():
        n = sheet.ncols - 2
        r0 = next((r for r in range(sheet.nrows)
                   if all(sheet.cell(r, c).ctype == xlrd.XL_CELL_NUMBER for c in range(n))), None)
        if r0 is None or r0 + n > sheet.nrows:
            print("%s, sheet %s: no square found" % (path, sheet.name))
            continue
        G = [[int(sheet.cell(r0 + i, j).value) for j in range(n)] for i in range(n)]
        flat = [x for row in G for x in row]
        lines = G + [[G[i][j] for i in range(n)] for j in range(n)] \
            + [[G[i][i] for i in range(n)], [G[i][n - 1 - i] for i in range(n)]]
        S, P = sum(G[0]), prod(G[0])
        magic = len(set(flat)) == n * n and min(flat) > 0 and all(sum(l) == S and prod(l) == P for l in lines)
        broken = [[G[i][(i + s) % n] for i in range(n)] for s in range(n)] \
            + [[G[i][(s - i) % n] for i in range(n)] for s in range(n)]
        both = sum(1 for l in broken if sum(l) == S and prod(l) == P)
        total += 1
        magic_count += magic
        pandiagonal += magic and both == 2 * n
        print("sheet %-8s order %2d: add-mult magic %-5s, broken diagonals with the sum and the product: %d of %d"
              % (sheet.name, n, magic, both, 2 * n))
print("squares read: %d, add-mult magic: %d, pandiagonal: %d" % (total, magic_count, pandiagonal))
