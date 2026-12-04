# One-nucleon density of the bare state from an SRG-evolved state, two-nucleon cluster level:
#
#   python cluster_1N.py BARE.bin EVOLVED.bin EVOLVED_ACTIVE1.bin BACK_ACTIVE1.bin [A [EVOLVED_ACTIVE1_ALLOWED_ONLY.bin]]
#
#   rho_1 ~ rho_1[Psi_lambda] + (A - 1) (rho_1^(1)[U^dagger(12) Psi_lambda] - rho_1^(1)[Psi_lambda]),
#
# rho_1^(1): nucleon 1 (a member of the transformed pair) active.  The files are OURS.bin files of construct
# (BARE and EVOLVED: classic generation; the other two: inductive generation, which has nucleon 1 active).
# Prints the deviations from BARE in units of the largest |rho_1| (K = 0 and K = 1 separately).
import sys, numpy as np
sys.path.insert(0, __import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)), '..', 'dens'))
import compare
a, b, c, d = (compare.read_dens(f) for f in sys.argv[1:5])
A = int(sys.argv[5]) if len(sys.argv) > 5 else 3
e = compare.read_dens(sys.argv[6]) if len(sys.argv) > 6 else None
for key, name in (('r1', 'K = 0'), ('r1k', 'K = 1')):
    ref = a[key]; G = np.abs(ref).max()
    cases = (('evolved, no transformation', b[key]),
             ('transformed pair, nucleon 1 active', d[key]),
             ('cluster formula', b[key] + (A - 1) * (d[key] - c[key])))
    print(f'rho_1, {name}: {ref.size} values, largest |value| of the bare density G = {G:.6f}')
    for lab, x in cases:
        dv = np.abs(x - ref) / G
        print(f'   {lab:38s} max |x - bare| / G = {dv.max():.3e}, rms = {np.sqrt((dv**2).mean()):.3e}')
    if e is not None:
        print(f'   check, evolved state with nucleon 1 active: with - without the forbidden pair states, / G: {np.abs(c[key] - e[key]).max() / G:.3e};  nucleon 1 active - nucleon 3 active: {np.abs(c[key] - b[key]).max() / G:.3e}')
    i = np.unravel_index(np.abs(ref).argmax(), ref.shape)
    print('   largest element: bare ' + f'{ref[i].real:.6f}' + ''.join(f', {lab.split(",")[0]} {x[i].real:.6f}' for lab, x in cases))
