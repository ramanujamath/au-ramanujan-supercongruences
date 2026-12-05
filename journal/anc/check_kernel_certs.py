#!/usr/bin/env python3
"""
Check the saved kernel certificates kernel_cert_*.txt (Appendix A.2) without
re-running the certificate search in prove.py.

For each file: read the recurrence coefficients c_0..c_J and the certificate g,
then check (i) the telescoping identity (13) exactly, (ii) that the closed form
satisfies the same inhomogeneous recurrence, and (iii) the initial values
A(n) = C(n) for 1 <= n <= J.

Usage (from this folder):  python3 check_kernel_certs.py
Needs sympy.
"""
import glob, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
from prove import W, CLOSED, numA, numC
from verify import verify
import ct

NS = {name: getattr(ct, name) for name in dir(ct) if isinstance(getattr(ct, name), sp.Symbol)}

def load(path):
    lines = [l.rstrip("\n") for l in open(path)]
    name = lines[0].split("name=")[1].split(",")[0].strip()
    i = lines.index(next(l for l in lines if l.startswith("# recurrence")))
    j = lines.index(next(l for l in lines if l.startswith("# certificate")))
    cj = [sp.sympify(l, locals=NS) for l in lines[i + 1:j] if l.strip()]
    g = sp.sympify(" ".join(l for l in lines[j + 1:] if l.strip()), locals=NS)
    return name, cj, g

ok_all = True
for path in sorted(glob.glob(os.path.join(os.path.dirname(os.path.abspath(__file__)), "kernel_cert_*.txt"))):
    name, cj, g = load(path)
    J = len(cj) - 1
    w = W[name][0]
    ok1, ok2 = verify(w, CLOSED[name], J, cj, g)
    init = all(numA(name, N) == numC(name, N) for N in range(1, J + 1))
    print(f"{os.path.basename(path)}: weight {name}, order {J}: telescoping {ok1}, boundary {ok2}, initial values {init}")
    ok_all &= ok1 and ok2 and init
print("ALL CERTIFICATES VERIFIED" if ok_all else "SOME CHECK FAILED")
sys.exit(0 if ok_all else 1)
