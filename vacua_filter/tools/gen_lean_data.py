"""Generate vacua_filter/lean/VacuaFilter/Data.lean: the integer data the Lean statements talk about.

    python3 vacua_filter/tools/gen_lean_data.py          writes Data.lean (and checks everything in Python first)
    python3 vacua_filter/tools/gen_lean_data.py --check   exit 1 if Data.lean on disk differs from what is generated

Contents, all exact integers:
  k3Gram      3 U + 2 E8(-1), 22 x 22      (U = [[0,1],[1,0]]; E8 = Cartan matrix, Dynkin diagram T_{2,3,5})
  k3Inverse   its integer inverse           (certificate of unimodularity)
  k3P, k3D    P^T G P = diag(D)             (certificate of the signature, with k3Q, k3m: P Q = m I, m != 0)
  pythonTable the 75 Nikulin triples as enumerated by tools/nikulin_table.py (Lean re-enumerates them itself)
Python checks every identity before writing; Lean then checks them again in its kernel.
"""
import pathlib
import sys
from fractions import Fraction
from math import lcm

VF = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(VF))
from tools import nikulin_table                     # noqa: E402

OUT = VF / "lean" / "VacuaFilter" / "Data.lean"


def matmul(a, b):
    return [[sum(x * y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def transpose(a):
    return [list(c) for c in zip(*a)]


def identity(n, m=1):
    return [[m if i == j else 0 for j in range(n)] for i in range(n)]


def inverse(a):
    n = len(a)
    m = [[Fraction(x) for x in row] + [Fraction(int(i == j)) for j in range(n)] for i, row in enumerate(a)]
    for c in range(n):
        p = next(r for r in range(c, n) if m[r][c] != 0)
        m[c], m[p] = m[p], m[c]
        m[c] = [x / m[c][c] for x in m[c]]
        for r in range(n):
            if r != c and m[r][c] != 0:
                m[r] = [x - m[r][c] * y for x, y in zip(m[r], m[c])]
    return [row[n:] for row in m]


def ldl(a):
    """A = L D L^T for a symmetric positive definite A, in exact rationals."""
    n = len(a)
    L = [[Fraction(int(i == j)) for j in range(n)] for i in range(n)]
    D = [Fraction(0)] * n
    for j in range(n):
        D[j] = Fraction(a[j][j]) - sum(L[j][k] ** 2 * D[k] for k in range(j))
        for i in range(j + 1, n):
            L[i][j] = (Fraction(a[i][j]) - sum(L[i][k] * L[j][k] * D[k] for k in range(j))) / D[j]
    return L, D


def block_diag(blocks):
    n = sum(len(b) for b in blocks)
    out = [[0] * n for _ in range(n)]
    o = 0
    for b in blocks:
        for i, row in enumerate(b):
            for j, x in enumerate(row):
                out[o + i][o + j] = x
        o += len(b)
    return out


def build():
    U = [[0, 1], [1, 0]]
    edges = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (2, 7)]          # arms of 1, 2 and 4 nodes: E8
    E8 = [[2 if i == j else (-1 if (i, j) in edges or (j, i) in edges else 0) for j in range(8)] for i in range(8)]
    E8inv = inverse(E8)
    assert all(x.denominator == 1 for row in E8inv for x in row), "E8 is not unimodular?"
    E8inv = [[int(x) for x in row] for row in E8inv]
    assert matmul(E8, E8inv) == identity(8)
    # signature certificate for E8: P^T E8 P = D with P integer
    L, D = ldl(E8)
    assert all(d > 0 for d in D)
    Pq = transpose(inverse(L))                                                   # rational, P^T A P = D
    scale = [lcm(*[Pq[i][j].denominator for i in range(8)]) for j in range(8)]
    P8 = [[int(Pq[i][j] * scale[j]) for j in range(8)] for i in range(8)]
    D8 = matmul(matmul(transpose(P8), E8), P8)
    assert all(D8[i][j] == 0 for i in range(8) for j in range(8) if i != j) and all(D8[i][i] > 0 for i in range(8))
    P8inv = inverse(P8)
    PU, DU = [[1, 1], [1, -1]], [2, -2]
    assert matmul(matmul(transpose(PU), U), PU) == [[2, 0], [0, -2]]
    m = lcm(2, *[x.denominator for row in P8inv for x in row])
    Q8 = [[int(x * m) for x in row] for row in P8inv]
    QU = [[x * (m // 2) for x in row] for row in PU]                             # PU * PU = 2 I
    negE8 = [[-x for x in row] for row in E8]
    G = block_diag([U, U, U, negE8, negE8])
    negE8inv = [[-x for x in row] for row in E8inv]
    H = block_diag([U, U, U, negE8inv, negE8inv])
    P = block_diag([PU, PU, PU, P8, P8])
    Q = block_diag([QU, QU, QU, Q8, Q8])
    Dg = DU * 3 + [-D8[i][i] for i in range(8)] * 2
    n = 22
    assert len(G) == n and G == transpose(G) and all(G[i][i] % 2 == 0 for i in range(n))
    assert matmul(G, H) == identity(n) and matmul(H, G) == identity(n)
    assert matmul(matmul(transpose(P), G), P) == [[Dg[i] if i == j else 0 for j in range(n)] for i in range(n)]
    assert matmul(P, Q) == identity(n, m) and m != 0
    assert sum(1 for d in Dg if d > 0) == 3 and sum(1 for d in Dg if d < 0) == 19
    T = nikulin_table.triples()
    assert len(T) == 75
    return {"G": G, "H": H, "P": P, "Q": Q, "m": m, "D": Dg, "T": T}


def lean_mat(name, m):
    rows = ",\n   ".join("[" + ", ".join(str(x) for x in row) + "]" for row in m)
    return f"def {name} : Mat :=\n  [{rows}]\n"


def render(d):
    triples = ",\n   ".join(f"⟨{r}, {a}, {dl}⟩" for r, a, dl in d["T"])
    return ("/-\nGENERATED by vacua_filter/tools/gen_lean_data.py -- do not edit by hand.\n"
            "The integer data of the frozen statements: the K3 lattice 3U + 2E8(-1), its integer inverse, a\n"
            "congruence diagonalisation P^T G P = diag(D) with P Q = m I, and the 75 Nikulin triples as\n"
            "enumerated in Python. Every identity was checked in Python before this file was written; the\n"
            "theorems of Proofs.lean check them again in the kernel.\n-/\n"
            "import VacuaFilter.Defs\n\nnamespace VacuaFilter\n\n"
            + lean_mat("k3Gram", d["G"]) + "\n" + lean_mat("k3Inverse", d["H"]) + "\n"
            + lean_mat("k3P", d["P"]) + "\n" + lean_mat("k3Q", d["Q"]) + "\n"
            + f"def k3m : Int := {d['m']}\n\n"
            + "def k3D : List Int :=\n  [" + ", ".join(str(x) for x in d["D"]) + "]\n\n"
            + f"def pythonTable : List Triple :=\n  [{triples}]\n\n"
            + "end VacuaFilter\n")


if __name__ == "__main__":
    text = render(build())
    if "--check" in sys.argv:
        same = OUT.exists() and OUT.read_text(encoding="utf-8") == text
        print("Data.lean:", "up to date" if same else "DIFFERS from the generator")
        sys.exit(0 if same else 1)
    OUT.write_text(text, encoding="utf-8")
    print("wrote", OUT.relative_to(VF.parent), "| m =", build()["m"])
