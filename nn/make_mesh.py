"""
make_mesh.py -- mesh file for make_vnn.py from the mapping radial_mesh of
inductiveN/testSuite/src/quadrature.f90 (reproduced in smsnn.radial_mesh).

  python3 make_mesh.py NP1 NP2 P1 P2 P3 OUTFILE

OUTFILE: one momentum (fm^-1) per line.  OUTFILE with the suffix .weights: momentum and weight per line.
"""
import sys

from smsnn import radial_mesh

np1, np2 = int(sys.argv[1]), int(sys.argv[2])
p1, p2, p3 = (float(x) for x in sys.argv[3:6])
out = sys.argv[6]
p, w = radial_mesh(np1, np2, p1, p2, p3)
with open(out, "w") as f:
    for x in p:
        f.write("%.17e\n" % x)
with open(out + ".weights", "w") as f:
    f.write("# radial_mesh(%d, %d, %g, %g, %g): p (fm^-1), weight (fm^-1)\n" % (np1, np2, p1, p2, p3))
    for x, a in zip(p, w):
        f.write("%.17e %.17e\n" % (x, a))
print("radial_mesh(%d, %d, %g, %g, %g): %d points, %.6e .. %.6f fm^-1, sum of weights %.12f (should be %g)"
      % (np1, np2, p1, p2, p3, p.size, p[0], p[-1], w.sum(), p3))
print("wrote %s and %s.weights" % (out, out))
