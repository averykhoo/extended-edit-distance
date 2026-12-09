"""Check that libEED.so (C++) and EED.py (Python) give the same scores on the example files."""
import ctypes, os, sys
import util
from EED import eed

lib = ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'libEED.so'))
lib.wrapper.restype = ctypes.c_float


def eed_cpp(hyp, ref, alpha=2.0, deletion=0.2, insertion=1.0, substitution=1.0, rho=0.3):
    hyp, ref = ' ' + hyp + ' ', ' ' + ref + ' '
    h = (ctypes.c_ulonglong * len(hyp))(*map(ord, hyp))
    r = (ctypes.c_ulonglong * len(ref))(*map(ord, ref))
    f = ctypes.c_float
    return min(1.0, lib.wrapper(h, r, len(hyp), len(ref), f(alpha), f(deletion), f(insertion),
                                f(substitution), f(rho), len(ref)))


if __name__ == '__main__':
    d = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'examples')
    H = [util.preprocess(x, 'en') for x in open(os.path.join(d, 'newstest2016.uedin-syntax.4271.de-en'), encoding='utf8')]
    R = [util.preprocess(x, 'en') for x in open(os.path.join(d, 'newstest2016-deen-ref.en'), encoding='utf8')]
    c = [eed_cpp(h, r) for h, r in zip(H, R)]
    p = [eed(h, r) for h, r in zip(H, R)]
    diffs = [abs(a - b) for a, b in zip(c, p)]
    print(f"C++ system score {sum(c) / len(c):.6f}   Python system score {sum(p) / len(p):.6f}")
    print(f"sentences differing by >1e-4: {sum(x > 1e-4 for x in diffs)} / {len(diffs)}   max diff {max(diffs):.2e}")
    sys.exit(0 if max(diffs) < 1e-4 else 1)
