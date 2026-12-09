"""
Reproduce the `int minimum` bug in the original EED.cpp (still present upstream as of 2026-12).

Builds the original EED.cpp from git history twice -- as published, and with only `int minimum` changed
to `float minimum` -- and scores the example files with both, so the effect of that one line is isolated.

    python3 notes/repro_int_truncation.py [n_sentences]
"""
import ctypes, os, subprocess, sys, tempfile

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)
import util

ORIGINAL_COMMIT = '3be6e18'  # last commit before the fixes; EED.cpp identical to upstream 2019-05 except coverage


def build(src, out):
    with open(out + '.cpp', 'w') as f:
        f.write(src)
    subprocess.check_call(['g++', out + '.cpp', '-shared', '-o', out, '-std=c++11', '-fPIC', '-O2'])
    lib = ctypes.CDLL(out)
    lib.wrapper.restype = ctypes.c_float
    return lib


def score(lib, hyp, ref):
    hyp, ref = ' ' + hyp + ' ', ' ' + ref + ' '
    h = (ctypes.c_ulonglong * len(hyp))(*map(ord, hyp))
    r = (ctypes.c_ulonglong * len(ref))(*map(ord, ref))
    f = ctypes.c_float
    return min(1.0, lib.wrapper(h, r, len(hyp), len(ref), f(2.0), f(0.2), f(1.0), f(1.0), f(0.3), len(ref)))


if __name__ == '__main__':
    n = int(sys.argv[1]) if len(sys.argv) > 1 else None
    src = subprocess.check_output(['git', '-C', REPO, 'show', ORIGINAL_COMMIT + ':EED.cpp'], text=True)
    assert 'int minimum;' in src
    tmp = tempfile.mkdtemp()
    orig = build(src, os.path.join(tmp, 'orig.so'))
    fixed = build(src.replace('int minimum;', 'float minimum;'), os.path.join(tmp, 'float_min.so'))

    ex = os.path.join(REPO, 'examples')
    H = [util.preprocess(x, 'en') for x in open(os.path.join(ex, 'newstest2016.uedin-syntax.4271.de-en'), encoding='utf8')][:n]
    R = [util.preprocess(x, 'en') for x in open(os.path.join(ex, 'newstest2016-deen-ref.en'), encoding='utf8')][:n]
    a = [score(orig, h, r) for h, r in zip(H, R)]
    b = [score(fixed, h, r) for h, r in zip(H, R)]
    d = [abs(x - y) for x, y in zip(a, b)]
    print(f"int minimum  : system score {sum(a) / len(a):.6f}")
    print(f"float minimum: system score {sum(b) / len(b):.6f}")
    print(f"sentences changed by the one-line fix: {sum(x > 1e-6 for x in d)}/{len(d)}, max change {max(d):.4f}")

    # the mechanism, in miniature: the C++ argmin loop with an int running minimum
    row = [3.0, 2.4, 2.6, 2.2, 2.8]
    m, mi = int(row[0]), 0
    for i in range(1, len(row)):
        if row[i] < m:
            mi, m = i, int(row[i])
    print(f"\nrow {row}: int-minimum loop picks index {mi} ({row[mi]}), true argmin is index 3 (2.2)")
