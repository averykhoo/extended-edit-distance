import util


def eed(hyp, ref, deletion=0.2, insertion=1.0, substitution=1.0, jump=2.0, rho=0.3, return_trace=False):
    """
    Extended Edit Distance (https://www.aclweb.org/anthology/W19-5359)
    Calculates the (non-symmetric) EED from hypothesis to reference string
    Note: EED builds on  CDER (https://www.aclweb.org/anthology/E06-1031)

    Matches EED.cpp in this repo (check_cpp_python.py verifies this on the example files).
    Upstream rwth-i6/ExtendedEditDistance has the coverage fix (Sept 2019) but still has the `int minimum` bug.

    Bugs fixed relative to the original port / original C++:
    - the C++ stored the running row minimum in an `int`, so costs like 2.4 were truncated to 2 and the
      argmin (used for both the coverage count and the jump cost) was often the wrong column
    - coverage is sum(|visits - 1|) over hyp characters, i.e. columns 1..len(hyp);
      column 0 is the empty prefix, not a character, and used to add a constant +1 to every sentence
    - ties in the row argmin are broken by "first cell within 1e-4 of the minimum", so float vs double
      rounding (e.g. 5 x 0.2 vs 1.0) can't make the C++ and Python pick different cells

    Known quirk (by design, not an indexing bug): coverage is counted at the cheapest cell of each row,
    not along the optimal alignment path. Right after a jump (cost 2.0), continuing with a substitution
    (cost 1.0) is cheaper for one row, so the row-argmin lags the real path by a character or two.
    Use return_trace=True to see both.

    :param hyp: hypothesis sentence
    :param ref: reference sentence
    :param deletion: deletion cost
    :param insertion: insertion cost
    :param substitution: substitution cost
    :param jump: jump cost (alpha)
    :param rho: coverage cost weight
    :param return_trace: also return a dict with the padded strings, full DP table, back-pointers,
                         row argmins, coverage counts and the backtraced alignment path
    :return: EED score of hyp given ref (not symmetric), or (score, trace)
    """

    # start and end with whitespace to facilitate jumps to front/end (part of the algorithm)
    hyp = ' ' + hyp + ' '
    ref = ' ' + ref + ' '

    # coverage: count how many times each column is the cheapest cell of a row
    visit_coverage = [0] * (len(hyp) + 1)

    # row[i] = cost of cheapest path from (0,0) to (ref_idx, i) in the CDER alignment grid
    row = [0.0] + [1.0] * len(hyp)  # CDER initial row

    table = [row]
    back = [[None] * (len(hyp) + 1)]  # back[r][i] = (op, prev_r, prev_i)
    argmins = []

    for ref_idx, ref_char in enumerate(ref):
        r = ref_idx + 1
        next_row = [row[0] + 1.0]  # the C++ hardcodes 1.0 here rather than `insertion`
        bp = [('I', r - 1, 0)]

        for hyp_idx, hyp_char in enumerate(hyp):
            i = hyp_idx + 1
            options = [(next_row[i - 1] + deletion, ('D', r, i - 1)),
                       (row[i - 1] + (0.0 if ref_char == hyp_char else substitution),
                        ('M' if ref_char == hyp_char else 'S', r - 1, i - 1)),
                       (row[i] + insertion, ('I', r - 1, i))]
            cost, ptr = min(options, key=lambda x: x[0])  # first wins on ties, same as std::min
            next_row.append(cost)
            bp.append(ptr)

        # cheapest cell of this row. Ties are common (e.g. 5 deletions == 1 substitution) and float rounding
        # would break them arbitrarily, so take the first cell within eps of the minimum (same as the C++)
        min_cost = min(next_row)
        min_cost_idx = next(i for i, x in enumerate(next_row) if x <= min_cost + 1e-4)
        visit_coverage[min_cost_idx] += 1
        argmins.append(min_cost_idx)

        # long jump allowed only if ref char is a blank (the C++ checks ascii 32 only)
        if ref_char == ' ':
            long_jump_cost = jump + min_cost
            for i in range(len(next_row)):
                if next_row[i] > long_jump_cost:
                    next_row[i] = long_jump_cost
                    bp[i] = ('J', r, min_cost_idx)

        table.append(next_row)
        back.append(bp)
        row = next_row

    # overall error == final cell of final row
    errors = row[-1]
    coverage = sum(abs(num_visits - 1) for num_visits in visit_coverage[1:])  # skip column 0 (empty prefix)
    weighted_coverage = rho * coverage
    result = min(1.0, (errors + weighted_coverage) / (len(ref) + weighted_coverage))

    if not return_trace:
        return result

    # backtrace the optimal path from the bottom-right cell
    path = []
    r, i = len(ref), len(hyp)
    while (r, i) != (0, 0):
        op, pr, pi = back[r][i] if r > 0 else ('D', 0, i - 1)  # row 0: initial row, treat as skipped hyp chars
        path.append((op, r, i))
        r, i = pr, pi
    path.reverse()

    return result, dict(hyp=hyp, ref=ref, table=table, back=back, argmins=argmins,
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
