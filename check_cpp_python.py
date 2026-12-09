"""
Check that libEED.so (C++) and EED.py (Python) give the same scores on the example files.

Run after changing either implementation (rebuild the .so first:
    g++ EED.cpp -shared -o libEED.so -std=c++11 -fPIC -O3
). Expect 0 differing sentences for all 4 (word_jumps, path_coverage) combos with max diff ~1e-6.
If a few hundred differ by small amounts, the tie-breaking order or EPS handling has drifted apart
between the two files (see the "Tie-breaking" notes at the top of EED.py).
wrapper() is the original ABI (both options off); wrapper_ex() takes norm, word_jumps, path_coverage.
"""
import ctypes, os, sys
import util
from EED import eed

lib = ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'libEED.so'))
lib.wrapper.restype = ctypes.c_float
lib.wrapper_ex.restype = ctypes.c_float


def eed_cpp(hyp, ref, alpha=2.0, deletion=0.2, insertion=1.0, substitution=1.0, rho=0.3,
            word_jumps=False, path_coverage=False):
    hyp, ref = ' ' + hyp + ' ', ' ' + ref + ' '
    h = (ctypes.c_ulonglong * len(hyp))(*map(ord, hyp))
    r = (ctypes.c_ulonglong * len(ref))(*map(ord, ref))
    f = ctypes.c_float
    return min(1.0, lib.wrapper_ex(h, r, len(hyp), len(ref), f(alpha), f(deletion), f(insertion),
                                   f(substitution), f(rho), len(ref), int(word_jumps), int(path_coverage)))


if __name__ == '__main__':
    d = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'examples')
    H = [util.preprocess(x, 'en') for x in open(os.path.join(d, 'newstest2016.uedin-syntax.4271.de-en'), encoding='utf8')]
    R = [util.preprocess(x, 'en') for x in open(os.path.join(d, 'newstest2016-deen-ref.en'), encoding='utf8')]
    ok = True
    for word_jumps in (False, True):
        for path_coverage in (False, True):
            kw = dict(word_jumps=word_jumps, path_coverage=path_coverage)
            c = [eed_cpp(h, r, **kw) for h, r in zip(H, R)]
            p = [eed(h, r, **kw) for h, r in zip(H, R)]
            diffs = [abs(a - b) for a, b in zip(c, p)]
            print(f"word_jumps={word_jumps!s:5} path_coverage={path_coverage!s:5}  "
                  f"C++ {sum(c) / len(c):.6f}  Python {sum(p) / len(p):.6f}  "
                  f"differing: {sum(x > 1e-4 for x in diffs)}/{len(diffs)}  max diff {max(diffs):.1e}")
            ok &= max(diffs) < 1e-4
    sys.exit(0 if ok else 1)
