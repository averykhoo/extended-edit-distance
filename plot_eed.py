"""
Render the EED DP table as an image, with the optimal path highlighted and jumps drawn as arrows.

    python3 plot_eed.py "hyp text" "ref text" out.png [--word-jumps] [--path-coverage] [--no-numbers]

Rows are reference characters, columns are hypothesis characters (both padded with a blank).
Cell colour = cost. Path cells are outlined; ordinary steps are thin arrows
(M match, S substitute, D skip a hyp char, I skip a ref char); jumps are thick red arcs;
the free start in row 0 is a dashed green arc. Coverage is shown under each hyp column.

Reading the picture
- A diagonal run of yellow cells is a matched stretch; a horizontal run is hyp chars being skipped at 0.2 each.
- Red arcs only start on rows whose ref char is a blank (that is the only place EED allows jumps).
  With --word-jumps both ends sit on shaded (word-boundary) columns; without it, look for arcs that land
  mid-word, which is the "off by one" behaviour of the published metric.
- Purple stars (default coverage only) mark the row argmin; wherever a star is not on the yellow path,
  the published coverage is counting a visit at the wrong column. Red numbers under the table are
  columns with visits != 1, which is what drives v.
- Row 0 shows inf for columns the path cannot start from under --word-jumps.

Examples used in notes/img/ (regenerate with these commands):
    python3 plot_eed.py "bread wholemeal sliced tip top 700g" "tip top sliced wholemeal bread 700g" \
        notes/img/bread.png --word-jumps --path-coverage      # start + 4 jumps, every char matched
    python3 plot_eed.py "chips salt vinegar kettle 175g" "kettle salt and vinegar chips 175g" \
        notes/img/chips_default.png                           # mid-word jump into 'salt' to match 'and'
    python3 plot_eed.py "chips salt vinegar kettle 175g" "kettle salt and vinegar chips 175g" \
        notes/img/chips_wordjumps.png --word-jumps --path-coverage   # same cost, inserts 'and ' instead

Tables get large fast (one cell per char pair); past ~60 chars use --no-numbers.
"""
import argparse

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Rectangle

from EED import eed


def show(ch):
    return '␣' if ch == ' ' else ch


def plot(hyp, ref, out, word_jumps=False, path_coverage=False, numbers=True, title=None):
    score, t = eed(hyp, ref, word_jumps=word_jumps, path_coverage=path_coverage, return_trace=True)
    H, R = t['hyp'], t['ref']
    table, back = t['table'], t['back']
    n_rows, n_cols = len(table), len(table[0])

    cell = 0.36
    fig, ax = plt.subplots(figsize=(n_cols * cell + 2.2, n_rows * cell + 2.6))
    import math
    vmax = max(v for r in table for v in r if math.isfinite(v))
    shown = [[min(v, vmax) for v in r] for r in table]
    ax.imshow(shown, cmap='Blues', vmin=0, vmax=vmax * 1.4, aspect='equal')

    # word-boundary columns (jump targets under --word-jumps)
    for i in range(n_cols):
        if t['boundary'][i]:
            ax.axvspan(i - 0.5, i + 0.5, color='#ffd27f', alpha=0.25, zorder=0.5)

    path_cells = {(r, i) for _, r, i in t['path']}
    argmin_cells = {(r, i) for r, i in enumerate(t['argmins'])}

    for r in range(n_rows):
        for i in range(n_cols):
            on = (r, i) in path_cells
            if on:
                ax.add_patch(Rectangle((i - 0.5, r - 0.5), 1, 1, fill=True, fc='#ffe066', ec='#b8860b', lw=1.2, zorder=1))
            if numbers:
                v = table[r][i]
                txt = '∞' if not math.isfinite(v) else ('%.1f' % v).rstrip('0').rstrip('.') if v < 10 else '%d' % v
                ax.text(i, r, txt, ha='center', va='center', fontsize=5.2,
                        color='black' if on or v < vmax * 0.8 else 'white', zorder=3,
                        fontweight='bold' if on else 'normal')
            if (r, i) in argmin_cells and not path_coverage:
                ax.plot(i + 0.33, r - 0.33, marker='*', ms=3.5, color='#7a3cff', zorder=4)

    # arrows along the path
    for op, r, i in t['path'][1:]:
        _, pr, pi = back[r][i]
        if op == 'J':
            rad = -0.35 if i > pi else 0.35
            ax.add_patch(FancyArrowPatch((pi, r - 0.15), (i, r - 0.15), connectionstyle='arc3,rad=%s' % rad,
                                         arrowstyle='-|>', mutation_scale=14, lw=2.2, color='#d62728', zorder=6))
            ax.text((pi + i) / 2, r - 0.3 - abs(i - pi) * 0.17, 'jump α=2',
                    ha='center', va='center', fontsize=6.5, color='#d62728', fontweight='bold', zorder=7,
                    bbox=dict(fc='white', ec='none', alpha=0.8, pad=0.5))
        else:
            color = {'M': '#2a7f2a', 'S': '#ff7f0e', 'D': '#555555', 'I': '#8c564b'}[op]
            ax.add_patch(FancyArrowPatch((pi, pr), (i, r), arrowstyle='-|>', mutation_scale=7,
                                         lw=1.0, color=color, shrinkA=4, shrinkB=4, zorder=5))
    _, _, start = t['path'][0]
    if start > 0:
        ax.add_patch(FancyArrowPatch((0, -0.15), (start, -0.15), connectionstyle='arc3,rad=-0.3',
                                     arrowstyle='-|>', mutation_scale=12, lw=1.8, ls='--',
                                     color='#2ca02c', zorder=6))
        ax.text(start / 2, -0.3 - start * 0.15, 'free start (1.0)', ha='center', fontsize=6.5,
                color='#2ca02c', fontweight='bold', zorder=7, bbox=dict(fc='white', ec='none', alpha=0.8, pad=0.5))

    ax.set_xticks(range(n_cols))
    ax.set_xticklabels([''] + [show(c) for c in H], fontsize=8, family='monospace')
    ax.xaxis.tick_top()
    ax.set_yticks(range(n_rows))
    ax.set_yticklabels([''] + [show(c) for c in R], fontsize=8, family='monospace')
    ax.tick_params(length=0)
    ax.set_xlim(-0.5, n_cols - 0.5)
    ax.set_ylim(n_rows - 0.5, -0.5 - max(2.5, n_cols * 0.12))  # room above row 0 for the start arc
    for s in ax.spines.values():
        s.set_visible(False)

    # coverage under each column
    for i in range(1, n_cols):
        v = t['visits'][i]
        ax.text(i, n_rows - 0.5 + 0.55, str(v), ha='center', va='center', fontsize=6.5,
                color='#2a7f2a' if v == 1 else '#d62728', fontweight='bold', clip_on=False)
    ax.text(-0.7, n_rows - 0.5 + 0.55, 'visits', ha='right', va='center', fontsize=7, clip_on=False)

    mode = []
    if word_jumps:
        mode.append('word_jumps')
    if path_coverage:
        mode.append('path_coverage')
    head = title or 'EED DP table'
    ax.set_title('%s   [%s]\nhyp (columns): "%s"\nref (rows): "%s"\nerrors %.1f · coverage v=%d · EED %.4f'
                 % (head, ', '.join(mode) or 'published defaults', hyp, ref, t['errors'], t['coverage'], score),
                 fontsize=9, loc='left', pad=12)
    ax.set_xlabel('★ = row argmin (where published coverage counts)    shaded = hyp word boundary    '
                  'green=match  orange=sub  grey=skip hyp char (0.2)  brown=skip ref char (1.0)',
                  fontsize=7, labelpad=18)
    fig.tight_layout()
    fig.savefig(out, dpi=170)
    plt.close(fig)
    return score, t


def main():
    p = argparse.ArgumentParser()
    p.add_argument('hyp')
    p.add_argument('ref')
    p.add_argument('out')
    p.add_argument('--word-jumps', action='store_true')
    p.add_argument('--path-coverage', action='store_true')
    p.add_argument('--no-numbers', action='store_true')
    a = p.parse_args()
    plot(a.hyp, a.ref, a.out, a.word_jumps, a.path_coverage, not a.no_numbers)


if __name__ == '__main__':
    main()
