"""
Extended Edit Distance (EED), a character-level MT metric (Stanchev, Wang & Ney, WMT 2019, W19-5359).

Notes for whoever works on this next (human or agent)
=====================================================

Formula
    EED = min(1, (errors + rho * v) / (|ref| + rho * v))
    where |ref| includes the two padding blanks (so it is len(ref) + 2), errors is the bottom-right cell
    of the DP table, and v = sum over hyp chars of |visits - 1| (coverage).

Grid
    Both strings are padded with ' ' at each end. Rows r = 0..len(ref) are ref characters (row r is
    "after consuming ref[r-1]"), columns i = 0..len(hyp) are hyp characters (column i is "after consuming
    hyp[i-1]"; column 0 is the empty prefix and is never counted for coverage).

Moves (names follow the original code, which reads oddly; trust this table)
    M / S  diagonal      ref char aligned to hyp char           0 / substitution (1.0)
    D      horizontal    hyp char with no ref char ("extra")    deletion (0.2)
    I      vertical      ref char with no hyp char ("missing")  insertion (1.0)
    J      within a row  jump to any column (or only word-boundary columns with word_jumps)   jump (alpha=2.0)
    START  row 0         row 0 is [0, 1, 1, ...]: the path may begin at any hyp column for 1.0
                         (a half-price jump; with word_jumps only at word boundaries, else inf)

    Jumps are only available on rows whose ref char is a blank (ASCII 32), are a flat alpha whatever
    the distance, and a row is clamped to (row min + alpha). Consequences worth knowing:
    - walking past k hyp chars costs 0.2*k, so skipping < 10 chars (alpha/deletion) is cheaper than jumping;
      that is why paths often cross the hyp "twice" (match, jump back, then walk the rest at 0.2/char)
    - jump (2.0) + 2 substitutions ties with 4 insertions, so with default settings a jump can land
      mid-word to reuse a few matching letters (e.g. 'and' aligned onto the 'alt' of 'salt').
      word_jumps forbids this; see notes/img/chips_*.png.
    - alpha and rho were tuned by the authors with the original (buggy int-truncating) C++ code.

Tie-breaking (must stay identical in EED.cpp, or the two diverge on ~1/3 of sentences)
    - EPS = 1e-4 tolerance on every cost comparison
    - per cell: DEL, then diagonal (MATCH/SUB), then INS, keep the first within EPS of the minimum
      (deletion-first avoids double-visiting the padding blank under path_coverage)
    - row argmin: first column within EPS of the minimum
    - a jump only replaces a cell whose cost is > jump_cost + EPS

Trace (return_trace=True) -> dict with
    hyp, ref      padded strings
    table         list of rows of floats (row 0 may contain inf when word_jumps=True)
    back          back[r][i] = (op, prev_r, prev_i); J points to (r, source column) in the same row
    argmins       cheapest column per row (where the default coverage counts visits)
    boundary      boundary[i] is True if column i is right after a hyp blank
    visits        visits per column; coverage = sum(|visits[1:] - 1|)
    path          [('START', 0, i0), (op, r, i), ...] ending at (len(ref), len(hyp))

Tools in this repo
    trace_eed.py         text table + alignment, flags mid-word jumps and coverage lag
    plot_eed.py          PNG of the table with the path and jump arrows (needs matplotlib)
    check_cpp_python.py  asserts EED.py == libEED.so on examples/ for all 4 option combos;
                         rebuild first: g++ EED.cpp -shared -o libEED.so -std=c++11 -fPIC -O3
    notes/INVESTIGATION.md   full history: the int-truncation bug, upstream commits, paper vs code,
                             known unfixed issues (case sensitivity, long-input float drift, util.py rules)
"""
import util


EPS = 1e-4  # cost comparison tolerance, so float (C++) and double (Python) rounding break ties identically


def eed(hyp, ref, deletion=0.2, insertion=1.0, substitution=1.0, jump=2.0, rho=0.3,
        word_jumps=False, path_coverage=False, return_trace=False):
    """
    Extended Edit Distance (https://www.aclweb.org/anthology/W19-5359)
    Calculates the (non-symmetric) EED from hypothesis to reference string
    Note: EED builds on  CDER (https://www.aclweb.org/anthology/E06-1031)

    Matches EED.cpp in this repo for every option combination (check_cpp_python.py verifies this).
    Upstream rwth-i6/ExtendedEditDistance has the coverage fix (Sept 2019) but still has the `int minimum` bug.

    Bugs fixed relative to the original port / original C++:
    - the C++ stored the running row minimum in an `int`, so costs like 2.4 were truncated to 2 and the
      argmin (used for both the coverage count and the jump cost) was often the wrong column
    - coverage is sum(|visits - 1|) over hyp characters, i.e. columns 1..len(hyp);
      column 0 is the empty prefix, not a character, and used to add a constant +1 to every sentence
    - ties are broken by "first within EPS of the minimum", so float vs double rounding
      (e.g. 5 x 0.2 vs 1.0) can't make the C++ and Python pick different cells

    Options (both default to the published behaviour):
    - word_jumps: jumps may only leave from / land on a hyp word boundary (the column right after a hyp blank).
      By default a jump can land mid-word, e.g. to match the 'a' inside 'talk' against 'and'.
    - path_coverage: count each ref char's coverage visit at the hyp column the optimal path aligns it to.
      By default the visit is counted at the cheapest cell of each row, which lags the real alignment by a
      character right after a jump (jump 2.0 > substitution 1.0), penalising perfectly reordered words.

    :param hyp: hypothesis sentence
    :param ref: reference sentence
    :param deletion: deletion cost
    :param insertion: insertion cost
    :param substitution: substitution cost
    :param jump: jump cost (alpha)
    :param rho: coverage cost weight
    :param word_jumps: restrict jumps to hyp word boundaries
    :param path_coverage: count coverage along the optimal alignment path instead of at row minima
    :param return_trace: also return a dict with the padded strings, full DP table, back-pointers,
                         row argmins, coverage counts and the backtraced alignment path
    :return: EED score of hyp given ref (not symmetric), or (score, trace)
    """

    # start and end with whitespace to facilitate jumps to front/end (part of the algorithm)
    hyp = ' ' + hyp + ' '
    ref = ' ' + ref + ' '
    n_cols = len(hyp) + 1

    # boundary[i]: column i sits right after a hyp blank, i.e. at the start of a hyp word
    boundary = [False] + [c == ' ' for c in hyp]

    # row[i] = cost of cheapest path from (0,0) to (ref_idx, i) in the CDER alignment grid
    row = [0.0] + [1.0] * len(hyp)  # CDER initial row: start anywhere for cost 1
    if word_jumps:  # only allow starting after whole skipped hyp words (ref[0] is the padding blank)
        row = [0.0] + [1.0 if hyp[i] == ' ' else float('inf') for i in range(1, len(hyp))] + [1.0]

    table = [row]
    back = [[('START', 0, 0)] * n_cols]  # back[r][i] = (op, prev_r, prev_i)
    argmins = []

    for ref_idx, ref_char in enumerate(ref):
        r = ref_idx + 1
        next_row = [row[0] + 1.0]  # the C++ hardcodes 1.0 here rather than `insertion`
        bp = [('I', r - 1, 0)]

        for hyp_idx, hyp_char in enumerate(hyp):
            i = hyp_idx + 1
            same = ref_char == hyp_char
            diag = row[i - 1] + (0.0 if same else substitution)
            dele = next_row[i - 1] + deletion
            ins = row[i] + insertion
            best = min(diag, dele, ins)
            next_row.append(best)
            # ties: deletion, then diagonal, then insertion (same order as the C++ std::min)
            if dele <= best + EPS:
                bp.append(('D', r, i - 1))
            elif diag <= best + EPS:
                bp.append(('M' if same else 'S', r - 1, i - 1))
            else:
                bp.append(('I', r - 1, i))

        # cheapest cell of this row: first one within EPS of the minimum (same as the C++)
        min_cost = min(next_row)
        min_cost_idx = next(i for i, x in enumerate(next_row) if x <= min_cost + EPS)
        argmins.append(min_cost_idx)

        # long jump allowed only if ref char is a blank (the C++ checks ascii 32 only)
        if ref_char == ' ':
            src = min_cost_idx
            if word_jumps:  # cheapest word-boundary cell (column 1 always qualifies thanks to the padding)
                best = float('inf')
                for i in range(1, n_cols):
                    if boundary[i] and next_row[i] < best - EPS:
                        best, src = next_row[i], i
            long_jump_cost = jump + next_row[src]
            for i in range(n_cols):
                if (not word_jumps or boundary[i]) and next_row[i] > long_jump_cost + EPS:
                    next_row[i] = long_jump_cost
                    bp[i] = ('J', r, src)

        table.append(next_row)
        back.append(bp)
        row = next_row

    # backtrace the optimal path from the bottom-right cell
    path = []
    r, i = len(ref), len(hyp)
    path_entry = []  # (ref row, hyp column) where the path enters each ref row
    while r > 0:
        op, pr, pi = back[r][i]
        path.append((op, r, i))
        if op in 'MSI':
            path_entry.append((r, i))
        r, i = pr, pi
    path.append(('START', 0, i))
    path.reverse()

    # coverage: count visits per hyp column (column 0 is the empty prefix, not a character)
    visit_coverage = [0] * n_cols
    if path_coverage:
        for _, i in path_entry:
            visit_coverage[i] += 1
    else:
        for i in argmins:
            visit_coverage[i] += 1
    coverage = sum(abs(num_visits - 1) for num_visits in visit_coverage[1:])

    # overall error == final cell of final row
    errors = row[-1]
    weighted_coverage = rho * coverage
    result = min(1.0, (errors + weighted_coverage) / (len(ref) + weighted_coverage))

    if not return_trace:
        return result

    return result, dict(hyp=hyp, ref=ref, table=table, back=back, argmins=argmins, boundary=boundary,
                        visits=visit_coverage, coverage=coverage, errors=errors, path=path)



# Provides System scoring with full preprocessing in the case where EED is used as an import
def score(hypIn, refIn, lang='en', **kwargs):
    """System score (average segment EED) for a hypothesis file against a reference file."""
    hyp = [util.preprocess(x, lang) for x in open(hypIn, mode='rt', encoding='utf-8')]
    ref = [util.preprocess(x, lang) for x in open(refIn, mode='rt', encoding='utf-8')]
    assert len(hyp) == len(ref)
    scores = [eed(h, r, **kwargs) for h, r in zip(hyp, ref)]
    return sum(scores) / len(scores)


def parse_args():
    import argparse
    parser = argparse.ArgumentParser(description='Extended Edit Distance Metric for Machine Translation')
    parser.add_argument('-ref', '--reference', help='Reference file', required=True)
    parser.add_argument('-hyp', '--hypothesis', help='Input(test) file', required=True)
    parser.add_argument('-v', '--verbose', help='Show scores of each sentence.',
                        action='store_true', default=False)
    parser.add_argument('--word-jumps', action='store_true', help='Only jump between hyp word boundaries.')
    parser.add_argument('--path-coverage', action='store_true',
                        help='Count coverage along the optimal alignment instead of at row minima.')
    return parser.parse_args()


def main():
    import sys
    args = parse_args()
    hlines = [util.preprocess(x, "en") for x in open(args.hypothesis, mode='rt', encoding='utf-8')]
    rlines = [util.preprocess(x, "en") for x in open(args.reference, mode='rt', encoding='utf-8')]
    if len(hlines) != len(rlines):
        print("Error: input file has {0} lines, but reference has {1} lines.".format(len(hlines), len(rlines)))
        sys.exit(1)
    scores = []
    for lineno, (hline, rline) in enumerate(zip(hlines, rlines), start=1):
        score = eed(hline, rline, word_jumps=args.word_jumps, path_coverage=args.path_coverage)
        scores.append(score)
        if args.verbose:
            print("Sentence {0}: {1:.4f}".format(lineno, score))

    print("System Score={0:.4f}".format(sum(scores) / len(scores)))
    sys.exit(0)


if __name__ == '__main__':
    main()
