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
def score(hypIn, refIn):
    import codecs
    hyp = [util.preprocess(x) for x in open(hypIn, mode='rt', encoding='utf-8').readlines()]
    ref = [util.preprocess(x) for x in open(refIn, mode='rt', encoding='utf-8').readlines()]
    assert len(hyp) == len(ref)
    scores = []
    for (h, r) in zip(hyp, ref):
        # h, r = list(h), list(r)
        score = eed(h, r)
        scores.append(score)
    return sum(scores) / len(scores)


def parse_args():
    import argparse
    parser = argparse.ArgumentParser(description='Extended Edit Distance Metric for Machine Translation')
    parser.add_argument('-ref', '--reference', help='Reference file', required=True)
    parser.add_argument('-hyp', '--hypothesis', help='Input(test) file', required=True)
    parser.add_argument('-v', '--verbose', help='Show scores of each sentence.',
                        action='store_true', default=False)
    return parser.parse_args()


def main():
    import sys
    import codecs
    args = parse_args()
    hlines = [util.preprocess(x, "en") for x in list(open(args.hypothesis, mode='rt', encoding='utf-8'))]
    rlines = [util.preprocess(x, "en") for x in list(open(args.reference, mode='rt', encoding='utf-8'))]
    if len(hlines) != len(rlines):
        print("Error: input file has {0} lines, but reference has {1} lines.".format(len(hlines), len(rlines)))
        sys.exit(1)
    scores = []
    for lineno, (hline, rline) in enumerate(zip(hlines, rlines), start=1):
        # rline, hline = list(rline), list(hline)
        score = eed(hline, rline)
        scores.append(score)
        if args.verbose:
            print("Sentence {0}: {1:.4f}".format(lineno, score))

    average = sum(scores) / len(scores)

    print("System Score={0:.4f}".format(average))
    sys.exit(0)


if __name__ == '__main__':
    # main()
    hyp_sent = 'The relationship between Obama and Netanyahu has been strained for years.'
    ref_sent = 'Relations between Obama and Netanyahu have been strained for years.'

    print(eed(hyp_sent, ref_sent))
    print(eed(ref_sent, hyp_sent))

    hyp_sent = 'super calloused fragile mystic hexed by haliotosis'
    ref_sent = 'supercalifragilisticexpialidocious'

    print(eed(hyp_sent, ref_sent))
    print(eed(ref_sent, hyp_sent))

    hyp_sent = 'qwerty say asdfg hello world'
    ref_sent = 'hello world asdfg say qwerty'

    print(eed(hyp_sent, ref_sent))
