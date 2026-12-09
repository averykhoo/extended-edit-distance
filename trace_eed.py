"""
Show the EED cost table and alignment for a hyp/ref pair.

    python3 trace_eed.py "hyp sentence" "ref sentence" [--table] [--word-jumps] [--path-coverage]

Rows are reference characters, columns are hypothesis characters (both padded with a space).
In the table:  [x] = cell on the optimal (backtraced) path,  * = cheapest cell of the row
               (where the default coverage counts the visit),  j = value came from a long jump.
"""
import sys
from EED import eed

OPS = {'M': 'match', 'S': 'subst', 'I': 'insert (ref char missing from hyp)',
       'D': 'delete (extra hyp char)', 'J': 'JUMP'}


def show(hyp, ref, table=False, **kw):
    score, t = eed(hyp, ref, return_trace=True, **kw)
    H, R = t['hyp'], t['ref']
    on_path = {(r, i) for _, r, i in t['path']} | {(0, 0)}
    print(f"hyp = {H!r}\nref = {R!r}")
    print(f"EED = {score:.4f}   errors(incl. jumps) = {t['errors']:.2f}   coverage v = {t['coverage']}")

    if table:
        w = 5
        print('\n' + ' ' * 4 + ''.join(f"{('^' if i == 0 else repr(H[i - 1])[1:-1]):>{w}}" for i in range(len(H) + 1)))
        for r, row in enumerate(t['table']):
            label = '^' if r == 0 else repr(R[r - 1])[1:-1]
            cells = []
            for i, v in enumerate(row):
                txt = f"{v:.1f}"
                if r > 0 and t['back'][r][i][0] == 'J':
                    txt += 'j'
                if r > 0 and t['argmins'][r - 1] == i:
                    txt = '*' + txt
                if (r, i) in on_path:
                    txt = f"[{txt}]"
                cells.append(f"{txt:>{w}}")
            print(f"{label:>3} " + ''.join(cells))

    print('\nalignment (optimal path):')
    entry = {r: i for op, r, i in t['path'] if op in 'MSI'}  # column the path enters each ref row at
    for op, r, i in t['path']:
        rc = repr(R[r - 1]) if r > 0 else '   '
        hc = repr(H[i - 1]) if i > 0 else '^'
        if op == 'START':
            print(f"  START at hyp col {i}" + (f"  (skips {H[:i]!r}, cost 1)" if i else ''))
        elif op == 'J':
            src = t['back'][r][i][2]
            mid = '' if t['boundary'][i] and t['boundary'][src] else '   <- MID-WORD'
            print(f"  ref[{r - 1:2}] {rc:5}  JUMP  hyp col {src} -> {i}  (lands after {hc}){mid}")
        else:
            note = ''
            if op != 'D' and not kw.get('path_coverage') and t['argmins'][r - 1] != entry[r]:
                am = t['argmins'][r - 1]
                note = f"   <- coverage counted at col {am} ({H[am - 1]!r}) instead"
            if op == 'I':
                print(f"  ref[{r - 1:2}] {rc:5}  I  (stay at hyp col {i}){note}")
            else:
                print(f"  ref[{r - 1:2}] {rc:5}  {op}  hyp[{i - 1:2}] {hc}{note}")
    return score, t


if __name__ == '__main__':
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    show(args[0], args[1], table='--table' in sys.argv,
         word_jumps='--word-jumps' in sys.argv, path_coverage='--path-coverage' in sys.argv)
