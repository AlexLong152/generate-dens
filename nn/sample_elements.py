"""
sample_elements.py -- a few elements of the potential files, to illustrate ordering and sign.

Run:  python3 sample_elements.py > logs/sample_elements.log
"""
from read_vnn import read_vnn

for lam in (450, 500):
    fn = "data/vnn_sms_n4lop_lam%d.bin" % lam
    p, blocks = read_vnn(fn)
    n = p.size
    print(fn)
    for h, V in blocks:
        key = (h["j"], h["s"], h["t"], h["mt"])
        if key == (1, 1, 0, 0):
            i, k = 19, 29       # 0-based: mesh points 20 and 30
            print("  3S1-3D1 np: p_20 = %.6f, p_30 = %.6f fm^-1" % (p[i], p[k]))
            print("    <p_20 3S1|V|p_30 3S1> = V(20, 30)       = %+.8e MeV fm^3" % V[i, k])
            print("    <p_20 3S1|V|p_30 3D1> = V(20, n+30)     = %+.8e" % V[i, n + k])
            print("    <p_20 3D1|V|p_30 3S1> = V(n+20, 30)     = %+.8e" % V[n + i, k])
            print("    <p_30 3D1|V|p_20 3S1> = V(n+30, 20)     = %+.8e" % V[n + k, i])
            print("    <p_20 3D1|V|p_30 3D1> = V(n+20, n+30)   = %+.8e" % V[n + i, n + k])
        if key in ((0, 0, 1, -1), (0, 0, 1, 0), (0, 0, 1, 1)):
            print("  1S0 mt=%+d: V(20, 20) = %+.8e, V(20, 30) = %+.8e MeV fm^3" % (h["mt"], V[19, 19], V[19, 29]))
