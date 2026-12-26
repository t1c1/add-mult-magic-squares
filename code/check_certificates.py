"""Section 6 of the paper: the stored Singular certificates.

Singular is not run here (see rerun_certificates.py for that). For every certificate this checks, in exact
integer arithmetic, that
  - the ideal written in the Singular input is the ideal of the design: the differences of its line sums;
  - every difference x_a - x_c that the certificate uses joins two symbols with a common neighbour b, so that
    x_a = x_c makes the entries x_a x_b and x_c x_b coincide;
  - the stored output says what the paper says.
For the design of Table 5 it also checks that the three linear and three binary relations of the certificate are
exactly the family (m + h, m - h, m + t, m - t) with t^2 - 6ht + h^2 = 0, that is t = (3 +- 2 sqrt 2) h.
"""
import os
import re

from common import DATA, check, load

CERT = os.path.join(DATA, "pair_designs", "certificates")


class Poly(dict):
    """Polynomial with integer coefficients: {sorted tuple of variable indices: coefficient}."""

    @staticmethod
    def of(v):
        return v if isinstance(v, Poly) else Poly({(): v} if v else {})

    def __add__(self, o):
        r = Poly(self)
        for m, c in Poly.of(o).items():
            r[m] = r.get(m, 0) + c
            if r[m] == 0:
                del r[m]
        return r

    def __neg__(self):
        return Poly({m: -c for m, c in self.items()})

    def __sub__(self, o):
        return self + (-Poly.of(o))

    def __mul__(self, o):
        r = Poly()
        for m1, c1 in self.items():
            for m2, c2 in Poly.of(o).items():
                m = tuple(sorted(m1 + m2))
                r[m] = r.get(m, 0) + c1 * c2
                if r[m] == 0:
                    del r[m]
        return r

    __rmul__ = __mul__

    def __pow__(self, n):
        r = Poly.of(1)
        for _ in range(n):
            r = r * self
        return r


def var(k):
    return Poly({(k,): 1})


def parse(expr, x):
    """A Singular polynomial in x(k) or xk, with the values x[k] substituted."""
    py = re.sub(r"x\((\d+)\)|x(\d+)", lambda m: "x[%s]" % (m.group(1) or m.group(2)), expr.strip()).replace("^", "**")
    if not re.fullmatch(r"[0-9x\[\]()+\-* \n]*", py):
        raise ValueError("unexpected expression: " + expr[:60])
    return Poly.of(eval(py, {"__builtins__": {}}, {"x": x}))


def read(*parts):
    with open(os.path.join(CERT, *parts)) as f:
        return f.read()


def stored(text, name):
    """The generators of the last 'ideal <name> = ...;' of a Singular file (the one in characteristic 0)."""
    return re.findall(r"ideal %s = (.*?);" % name, text, re.S)[-1].split(",")


def design_ideal(cells, x):
    n = len(cells)
    lines = [cells[i] for i in range(n)] + [[cells[i][j] for i in range(n)] for j in range(n)] \
        + [[cells[i][i] for i in range(n)], [cells[i][n - 1 - i] for i in range(n)]]
    q = [sum((x[a] * x[b] for a, b in line), Poly()) for line in lines]
    return [qi - q[0] for qi in q[1:]]


def canon(polys):
    return sorted(sorted(p.items()) for p in polys)


def neighbours(cells):
    nb = {}
    for row in cells:
        for a, b in row:
            nb.setdefault(a, set()).add(b)
            nb.setdefault(b, set()).add(a)
    return nb


def order6(name):
    d = load(os.path.join("pair_designs", name + ".json"))
    cells, nsym = d["cells"], d["nsym"]
    text, out = read("order6", name + "-cert.sing"), read("order6", name + "-cert.out")
    nvars = int(re.findall(r"ring R = 0,\(x\(0\.\.(\d+)\)\),dp;", text)[-1]) + 1      # the last symbol is set to 0
    x = [var(k) if k < nvars else Poly() for k in range(nsym)]
    same = nvars == nsym - 1 and canon(parse(g, x) for g in stored(text, "I")) == canon(design_ideal(cells, x))
    nb = neighbours(cells)
    g = re.search(r"pruned product g = (.*)", out).group(1).strip()
    factors = re.findall(r"\(x\((\d+)\)(?:-x\((\d+)\))?\)", g)
    joined = bool(factors) and "".join("(x(%s)%s)" % (a, "-x(%s)" % c if c else "") for a, c in factors) == g \
        and all(nb[int(a)] & nb[int(c) if c else nsym - 1] for a, c in factors)
    power = re.search(r"char 0 MUST BE 0: g\^(\d+) mod G0 = (\S+)", out)
    says = power is not None and power.group(2) == "0" \
        and re.search(r"reduce\(I, G0\) size \(0 expected\): 0$", out, re.M) is not None \
        and re.search(r"char 0 control, must be nonzero \(1 = nonzero\): 1$", out, re.M) is not None
    check("Certificate %s: ideal of the design; g = %s, a product of differences of symbols with a common neighbour; "
          "g^%s lies in the ideal over Q" % (name, g, power.group(1) if power else "?"), same and joined and says)


def table5_design():
    cells = load(os.path.join("pair_designs", "D6-A.json"))["cells"]
    nb = neighbours(cells)
    plain = [var(k) if k < 11 else Poly() for k in range(12)]                          # x11 = 0
    # the three quadruples as (m + h, m - h, m + t, m - t); unknowns 0..2 = m, 3..5 = h, 6..8 = t; then x11 = 0
    y = [None] * 12
    for j, (p, q, r, s) in enumerate(((4, 6, 9, 3), (8, 11, 2, 1), (5, 10, 7, 0))):
        m, h, t = var(j), var(3 + j), var(6 + j)
        y[p], y[q], y[r], y[s] = m + h, m - h, m + t, m - t
    y = [v - y[11] for v in y]
    golden = [var(6 + j) * var(6 + j) - 6 * var(3 + j) * var(6 + j) + var(3 + j) * var(3 + j) for j in range(3)]

    text, out = read("order6", "D6-A-cert-verify-char0.sing"), read("order6", "D6-A-cert-verify-char0.out")
    same = canon(parse(g, plain) for g in stored(text, "I")) == canon(design_ideal(cells, plain))
    prods = re.findall(r"poly ([gh]) = (.*?);", text)
    joined = [name for name, _ in prods] == ["g", "h"] and all(
        nb[int(a)] & nb[int(c)] for _, body in prods for a, c in re.findall(r"\(x\((\d+)\)-x\((\d+)\)\)", body))
    family = all(not parse(e, y) for e in stored(text, "LF")) and [parse(e, y) for e in stored(text, "BF")] == golden
    says = all(re.search(p, out, re.M) is not None for p in (
        r"reduce\(I, G0\) size \(0 expected\): 0$",
        r"^MUST BE 0 0 0 : l_i \* g\^2 mod G0 : 0 0 0$", r"^MUST BE 0 0 0 : b_j \* h\^2 mod G1 : 0 0 0$",
        r"^control, must be nonzero: g\^2 mod G0 is zero\? 0 ; l_1 mod G0 is zero\? 0$",
        r"^control, must be nonzero: h\^2 mod G1 is zero\? 0 ; b_1 mod G1 is zero\? 0$"))
    check("Certificate D6-A (Table 5): ideal of the design; where g = (x0-x2)(x0-x3)(x1-x2) is not zero the three "
          "linear and three binary relations hold; they are the family t^2 - 6ht + h^2 = 0",
          same and joined and family and says)

    # second derivation: the linear relations substituted, saturation by all differences of two symbols
    text, out = read("order6", "D6-A-sub-char0-membership.sing"), read("order6", "D6-A-sub-char0-membership.out")
    z = [var(k) if k < 11 else Poly() for k in range(12)]
    z[0], z[1], z[3] = z[5] + z[10] - z[7], z[8] - z[2], z[4] + z[6] - z[9]
    same = canon(parse(g, plain) for g in stored(text, "I")) == canon(design_ideal(cells, z))
    family = [parse(e, y) for e in re.findall(r"poly f\d = (.*?);", text)] == golden
    says = re.search(r"^membership in J \(char 0\), must be 0 0 0: 0 0 0$", out, re.M) is not None \
        and re.search(r"^control, must be nonzero: 1$", out, re.M) is not None
    check("Certificate D6-A, second derivation: the design restricted to the three linear relations; the three "
          "binary relations lie in its saturation by the differences of the symbols", same and family and says)


def order5(entry, nsym):
    name, cells = entry["id"], entry["cells"]
    text = read("order5", name + "_diag_char0_cert.sing")
    log = read("order5", name + "_diag_char0_cert.log")
    x = [var(k) for k in range(nsym)]
    gens = [parse(g, x) for g in stored(text, "I")]
    quadrics = [p for p in gens if any(len(m) == 2 for m in p)]
    same = canon(quadrics) == canon(design_ideal(cells, x)) and len(gens) == len(quadrics) + 1   # one gauge equation
    nb = neighbours(cells)
    cellset = {tuple(sorted(c)) for r in cells for c in r}
    pair = lambda e: tuple(int(v) for v in re.fullmatch(r"x(\d+)-x(\d+)", e.strip()).groups())
    bad = [pair(e) for e in stored(text, "BAD")]
    dj = [(pair(e), pair(f)) for e, f in zip(stored(text, "DJ1"), stored(text, "DJ2"))]
    reasons = bool(bad) and all(nb[a] & nb[c] for a, c in bad) and len(stored(text, "DJ1")) == len(stored(text, "DJ2")) \
        and all(tuple(sorted((a, b))) in cellset and tuple(sorted((c, d))) in cellset for (a, c), (b, d) in dj)
    comps = re.findall(r"^COMP \d+ dim=\d+ mult=\d+ trivial=\d degenerate_reasons=(\d+) first:", log, re.M)
    ncomp = re.search(r"^NCOMP (\d+)$", log, re.M)
    says = ncomp is not None and len(comps) == int(ncomp.group(1)) >= 1 and all(int(c) >= 1 for c in comps) \
        and re.search(r"^CERT I_in_every_component=1 intersection_in_radical=1 ", log, re.M) is not None \
        and re.search(r"^NEGCTRL rad_con\(x0,I\)=0 \(must be 0\); .* remainder size=[1-9]\d* \(must be > 0\)$",
                      log, re.M) is not None and log.rstrip().endswith("DONE")
    check("Certificate %s (order 5): ideal of the design; the solution set is the union of %s components, each "
          "with two equal entries" % (name, ncomp.group(1) if ncomp else "?"), same and reasons and says)


def run():
    for name in ("D6-B", "D6-C", "D6-D", "V11-1", "V11-2", "V11-3", "V11-4"):
        order6(name)
    table5_design()
    d5 = load(os.path.join("pair_designs", "order5_designs.json"))
    for entry in d5["ten_symbols"]:
        order5(entry, 10)
    for entry in d5["nine_symbols"]:
        order5(entry, 9)
