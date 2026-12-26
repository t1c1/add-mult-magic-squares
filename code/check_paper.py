"""The numbers printed in the paper are the numbers checked.

Reads the tables and the explicit data from paper/note.tex and compares them with the data files and with the
constants that the other check modules use. A misprint in the paper makes one of these checks fail.
"""
import os
import re
from fractions import Fraction as F
from functools import reduce
from math import gcd, prod

import qfield
from check_designs import TABLE5
from check_elliptic5 import (REAL_A, REAL_B, REAL_C, REAL_CURVE_B, REAL_D, REAL_PERMUTATION, REAL_PRODUCT, REAL_SUM,
                             REAL_U, REAL_V, REMARK_3520, REMARK_6824)
from check_search import TABLE3, TABLE4
from common import ROOT, check, load, pt
from elliptic import Curve
from qfield import K


def clean(s):
    return s.replace("\\ ", "").replace("\\,", "").replace("$", "").replace(" ", "").replace("\n", "")


def number(s):
    """'5\\,891\\,219', '-\\tfrac{5}{63}', '+\\frac{7}{15}', '-7'  ->  Fraction"""
    s = clean(s).lstrip("+")
    m = re.fullmatch(r"(-?)\\[td]?frac\{(-?\d+)\}\{(\d+)\}", s)
    if m:
        return (-1 if m.group(1) else 1) * F(int(m.group(2)), int(m.group(3)))
    return F(int(s))


def point(s):
    """'(-\\tfrac{1}{12},\\ \\tfrac{1}{216})'  ->  pair of Fractions"""
    x, y = clean(s).strip("()").split(",")
    return (number(x), number(y))


def field(numerator, denominator):
    """'-8505-231a-217c-7ac', '256'  ->  element of Q(a, c)"""
    co = {"": 0, "a": 0, "c": 0, "ac": 0}
    for sign, digits, sym in re.findall(r"([+-]?)(\d*)(ac|a|c)?", numerator):
        if digits or sym:
            co[sym] += (-1 if sign == "-" else 1) * int(digits or 1)
    d = int(denominator)
    return K(F(co[""], d), F(co["a"], d), F(co["c"], d), F(co["ac"], d))


def table(tex, label):
    for m in re.finditer(r"\\begin\{table\}.*?\\end\{table\}", tex, re.S):
        if "\\label{%s}" % label in m.group(0):
            return m.group(0)
    raise ValueError("no table " + label)


def rows(body):
    """Body of an array or tabular  ->  list of rows, each a list of cell strings."""
    return [[c.strip() for c in r.split("&")] for r in re.split(r"\\\\(?:\[[^\]]*\])?", body) if r.strip()]


def int_rows(body):
    return [[int(c) for c in r] for r in rows(body)]


def table1(tex):
    block = table(tex, "tab:seven")
    grid = int_rows(re.search(r"\\begin\{array\}\{r+\}(.*?)\\end\{array\}", block, re.S).group(1))
    S = int(number(re.search(r"S=([\d\\,]+)", block).group(1)))
    P = 1
    for factor in re.search(r"P=([0-9^{}\\cdot]+)", block).group(1).split("\\cdot"):
        m = re.fullmatch(r"(\d+)(?:\^\{(\d+)\})?", factor)
        P *= int(m.group(1)) ** int(m.group(2) or 1)
    return grid, S, P


def run():
    with open(os.path.join(ROOT, "paper", "note.tex")) as f:
        tex = f.read()
    flat = re.sub(r"\s+", " ", tex)
    with open(os.path.join(ROOT, "paper", "note.pdf"), "rb") as f, open(os.path.join(ROOT, "docs", "note.pdf"), "rb") as g:
        check("Paper: docs/note.pdf, the copy served beside the page, is paper/note.pdf", f.read() == g.read())

    # ---- Table 1, Theorem (b) and the remark after it, against data/order7_squares.json
    sq = load("order7_squares.json")["squares"]
    grid, S, P = table1(tex)
    m = re.search(r"Let \$d=(-?\d+)/(\d+)\$, so that \$E_d\$ is \$y\^2([+-]\\frac\{\d+\}\{\d+\})xy"
                  r"([+-]\\frac\{\d+\}\{\d+\})y=x\^3([+-]\\frac\{\d+\}\{\d+\})x\^2\$", flat)
    d = F(int(m.group(1)), int(m.group(2)))
    E = Curve.order7(d)
    pts = dict(re.findall(r"([UVW])=\\Bigl\((.*?)\\Bigr\)", flat[m.end():m.end() + 400]))
    scale = re.search(r"\$(\d+)\\,M\(U,V,W\)\$ is the matrix of Table", flat).group(1)
    largest = int(number(re.search(r"largest entry \$([\d\\,]+)\$", flat).group(1)))
    nxt = re.findall(r"\$([\d\\,]+)\$ \$\(d=(-?\d+/\d+)\)\$",
                     re.search(r"largest entries (.*?)\. In our search", flat).group(1))
    check("Paper: Table 1, its sum and product, the curve, the points and the scale of Theorem (b), and the "
          "next largest entries, as printed, are the data of data/order7_squares.json",
          grid == sq[0]["grid"] and S == sq[0]["S"] == sum(grid[0]) and P == sq[0]["P"] == prod(grid[0])
          and str(d) == sq[0]["d"] and scale == sq[0]["scale"] and largest == sq[0]["max_entry"]
          and [number(m.group(k)) for k in (3, 4, 5)] == [E.a1, E.a3, E.a2]
          and all("(%s, %s)" % point(pts[k]) == sq[0][k] for k in "UVW")
          and [(int(number(a)), b) for a, b in nxt] == [(s["max_entry"], s["d"]) for s in sq[1:4]])
    with open(os.path.join(ROOT, "docs", "index.html")) as f:
        page = f.read()
    with open(os.path.join(ROOT, "docs", "card.html")) as f:
        card = [int(v) for v in re.findall(r"<td>(\d+)</td>", f.read())]
    arrays = lambda text: [[[int(v) for v in row.split(",")] for row in re.findall(r"\[([\d, ]+)\]", block)]
                           for block in re.findall(r"\[\s*((?:\[[\d, ]+\],?\s*)+)\]", text)]
    seven = arrays(page.split("const SEVEN =")[1].split("const FIVE =")[0])
    five = arrays(page.split("const FIVE =")[1].split("const SIX =")[0])
    six = arrays(page.split("const SIX =")[1].split("const group =")[0])
    new6 = [q["grid"] for q in load("near_miss_squares.json")["squares"] if q["order"] == 6 and "found_by" in q]
    check("Paper: the squares on the page docs/index.html and on its share card are Table 1, the six squares of "
          "Table 3 and the new square of order 6 of data/near_miss_squares.json",
          seven == [grid] and five == TABLE3 and six == new6 and len(new6) == 1
          and card == [x for row in grid for x in row])
    bad = tex.replace("746640", "746641", 1)
    check("Paper: control, Table 1 with one digit changed is rejected", table1(bad)[0] != sq[0]["grid"])

    # ---- Table 2 and the counts of the text, against the two complete lists
    c5, c6 = load("semimagic_order5_max1200.json")["squares"], load("semimagic_order6_max225.json")["squares"]
    t2 = {r[0]: [int(c) for c in r[1:]] for r in rows(re.search(r"\\toprule(.*?)\\bottomrule",
          table(tex, "tab:census"), re.S).group(1).replace("\\midrule", "")) if len(r) == 13}
    count = lambda B, keep: sum(1 for q in c5 if q["max"] <= B and keep(q))
    primitive = lambda q: reduce(gcd, [x for r in q["grid"] for x in r]) == 1
    bounds = t2["$B$"]
    check("Paper: Table 2 as printed is the recount of data/semimagic_order5_max1200.json",
          bounds[-1] == 1200 and t2["semi-magic"] == [count(B, lambda q: True) for B in bounds]
          and t2["primitive"] == [count(B, primitive) for B in bounds]
          and t2["23 of 24"] == [count(B, lambda q: q["diagonal_conditions_met"] == 3) for B in bounds]
          and t2["magic"] == [count(B, lambda q: q["diagonal_conditions_met"] == 4) for B in bounds])
    m5 = re.search(r"exactly \$([\d\\,]+)\$ semi-magic squares with all entries at most \$([\d\\,]+)\$, of which "
                   r"\$([\d\\,]+)\$ are primitive", flat)
    m6 = re.search(r"all \$([\d\\,]+)\$ semi-magic squares of order \$6\$ with entries at most \$(\d+)\$\. None is "
                   r"magic and none meets \$27\$ of the \$28\$ conditions; \$(\d+)\$ meet \$26\$", flat)
    check("Paper: the counts 2 634, 2 195, 10 321 and 427 of the text are those of the two lists",
          [int(number(g)) for g in m5.groups()] == [len(c5), max(q["max"] for q in c5), count(1200, primitive)]
          and [int(number(g)) for g in m6.groups()]
          == [len(c6), 225, sum(1 for q in c6 if q["diagonal_conditions_met"] == 2)]
          and max(q["max"] for q in c6) <= 225 and max(q["diagonal_conditions_met"] for q in c6) == 2)

    # ---- Table 3 with the line under each square, Table 4, Table 5
    block = table(tex, "tab:near")
    squares = [int_rows(b) for b in re.findall(r"\\begin\{array\}\{rrrrr\}(.*?)\\end\{array\}", block, re.S)]
    under = re.findall(r"S=(\d+),\\ \\text\{anti-diag\.\\ (sum|product) \}(\\tfrac\{\d+\}\{\d+\}P|\d+)", block)
    ok = squares == TABLE3 and len(under) == 6
    for G, (S, kind, value) in zip(TABLE3, under):
        anti = [G[i][4 - i] for i in range(5)]
        got = F(sum(anti)) if kind == "sum" else F(prod(anti), prod(G[0]))
        ok &= int(S) == sum(G[0]) and got == number(value.rstrip("P"))
    check("Paper: Table 3 as printed, with the sum and the failing condition under each square", ok)
    lines = [re.sub(r"\\\\(\[[^\]]*\])?\s*$", "", l).split(" & ") for l in table(tex, "tab:data").splitlines()
             if re.match(r"\$\d+\$ &", l)]
    check("Paper: Table 4 as printed (S, b, scale and the three points of each square)",
          [(int(number(r[0])), number(r[1]), int(number(r[2])), point(r[3]), point(r[4]), point(r[5])) for r in lines]
          == [(S, F(b), lam, pt(U), pt(V), pt(W)) for S, b, lam, U, V, W, _ in TABLE4])
    body = re.search(r"\\begin\{array\}\{c+\}(.*?)\\end\{array\}", table(tex, "tab:d6a"), re.S).group(1)
    check("Paper: Table 5 as printed is the design checked in Section 6",
          [[tuple(int(v) for v in c.split("\\ ")) for c in r] for r in rows(body)] == TABLE5)

    # ---- the two squares of the remark on second diagonals
    found = re.findall(r"\$(-?\d+)\\,M\(U,V,W\)\$ on \$E_\{(-?\d+/\d+)\}\$ (?:for|with) \$U=(\([^$]*\))\$, "
                       r"\$V=(\([^$]*\))\$, \$W=(\([^$]*\))\$", flat)
    ratios = re.findall(r"second is \$\\frac\{(\d+)\}\{(\d+)\}\$", flat)
    check("Paper: the data of the squares of sums 3520 and 6824 in the remark on second diagonals, as printed",
          len(found) == 2 and len(ratios) == 2
          and [(F(b), int(lam), point(U), point(V), point(W), F(int(r[0]), int(r[1])))
               for (lam, b, U, V, W), r in zip(found, ratios)]
          == [(F(b), lam, pt(U), pt(V), pt(W), F(r)) for b, lam, U, V, W, r in (REMARK_3520, REMARK_6824)])

    # ---- the positive real square
    mats = {k: int_rows(v) for k, v in re.findall(r"([ABCD])=\\begin\{pmatrix\}(.*?)\\end\{pmatrix\}", tex, re.S)}
    roots = re.search(r"\$a=\\sqrt\{(\d+)\}\$ and \$c=\\sqrt\{(\d+)\}\$", flat).groups()
    scales = re.search(r"M=\\frac1\{(\d+)\}\\bigl\(A\+aB\+cC\+\\frac\{ac\}\{(\d+)\}D\\bigr\)", flat).groups()
    sp = re.search(r"sum \$\\frac\{(\d+)\}\{(\d+)\}a\$ and product \$\\frac\{(\d+)\}\{(\d+)\}a\$", flat).groups()
    mb = re.search(r"\$b=\\frac\{(\d+)\}\{(\d+)\}\$ and the points", flat)
    uv = re.findall(r"([UV])=\\Bigl\(\\tfrac\{([^{}]*)\}\{(\d+)\},\\tfrac\{([^{}]*)\}\{(\d+)\}\\Bigr\)",
                    flat[mb.end():mb.end() + 400])
    perm = re.search(r"\(\\pi\(0\),\\dots,\\pi\(4\)\)=\(([-\d,]+)\)", flat).group(1)
    got = {name: (field(x, dx), field(y, dy)) for name, x, dx, y, dy in uv}
    check("Paper: the real square as printed: the matrices A, B, C, D, the field, the sum and the product, "
          "b, U, V and the permutation",
          [mats[k] for k in "ABCD"] == [REAL_A, REAL_B, REAL_C, REAL_D]
          and (int(roots[0]), int(roots[1])) == (qfield.A2, qfield.C2) and scales == ("64", "5")
          and K(0, F(int(sp[0]), int(sp[1]))) == REAL_SUM and K(0, F(int(sp[2]), int(sp[3]))) == REAL_PRODUCT
          and F(int(mb.group(1)), int(mb.group(2))) == REAL_CURVE_B
          and got == {"U": REAL_U, "V": REAL_V} and [int(v) for v in perm.split(",")] == REAL_PERMUTATION)
