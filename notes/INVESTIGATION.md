# EED investigation notes (Dec 2026)

Why the Python port of EED never matched the C++, what else was wrong, and what the fixes/options do.
All numbers are on `examples/` (2999 WMT16 de-en segments) with default parameters
(α=2.0, ρ=0.3, deletion 0.2, insertion/substitution 1.0).

## TL;DR

| Problem | Where | Status |
|---|---|---|
| Running row minimum declared `int`, so costs are truncated (2.4 → 2) and the wrong cell is used for coverage and jump cost | `EED.cpp` (`int minimum;`) | **Fixed**. Still present upstream. Explains the C++/Python mismatch. |
| Coverage counted full visits (`if lj>1: +lj`) and ignored unvisited chars | old `EED.cpp` | **Fixed** (= upstream commit `4896151`, 2019-09-11) |
| Python port counted column 0 (empty prefix, not a character) in coverage → constant +1 to v | `EED.py` | **Fixed** |
| float (C++) vs double (Python) rounding broke exact cost ties differently (5×0.2 vs 1.0) | both | **Fixed**: ties broken within 1e-4, same order in both |
| ~35% of jumps land mid-word (character-level shortcuts, e.g. the `a` in `talk` matched to `and`) | design | **Option** `word_jumps=True` |
| Coverage visit counted at each row's cheapest cell, not on the alignment: wrong on ~26% of ref chars, always one char behind after a jump, and a single substitution gives v=2 | design | **Option** `path_coverage=True` |
| CLI ignored its arguments (`main()` commented out); `score()` always raised (`util.preprocess` missing `lang`) | `EED.py` | **Fixed** |

Verification: `python3 check_cpp_python.py` (C++ and Python agree on all 2999 segments for all 4 option
combinations, max diff ~4e-7). `python3 notes/repro_int_truncation.py` isolates the `int minimum` bug.

## Upstream history (rwth-i6/ExtendedEditDistance)

| Commit | Date | What |
|---|---|---|
| 2881ac8 | 2019-05-23 | initial; `lj` init 0, coverage `if(lj[i] > 1) coverage += lj[i]`, `int minimum` |
| d075534 | 2019-05-24 | substitution cost param, `norm`; this fork's original EED.cpp is from here |
| 4896151 | 2019-09-11 | "Code clean up and coverage correction": `lj` init -1, coverage = Σ\|visits−1\| over columns 1..n. Followed a question to the author (2019-09-10) about code vs paper; the author's reply confirmed "penalise visits greater than one as well as characters which have not been visited at all", and that ρ etc. were tuned with the C++ code. |
| eb56455, f944adc | 2020-11-25 | EED.py only |

`int minimum;` is still on upstream master, so published EED scores (and the tuned α, ρ) come from the
truncating code.

## Bug 1: `int minimum` (the reason the port never matched)

```cpp
int minimum;                 // holds float costs
minimum = nextRow[0];        // 3.0 -> 3
if(nextRow[i] < minimum){ minInd = i; minimum = nextRow[minInd]; }   // 2.4 -> 2, then 2.2 < 2 is false
```
For row `[3.0, 2.4, 2.6, 2.2, 2.8]` it picks index 1 (2.4), not 3 (2.2). `minInd` is used for the
coverage visit *and* for the jump cost (`alpha + nextRow[minInd]`), so both are affected.

Evidence: a Python port that reproduces the truncation and uses float32 matches the original `libEED.so`
on 2999/2999 segments (max diff 0.0); the same port with a true argmin differs on 2520/2999 (max 0.043).

## Paper vs code

Paper (W19-5359, eq. 2): EED = min(((e + α·j) + ρ·v) / (|r| + ρ·v), 1), where v = "number of characters
that have been visited multiple times or not at all", jumps only "upon reaching a blank in the reference".

Kept as-is for compatibility (documented, not changed):
- Row 0 of the DP is all 1.0 (CDER init), so the alignment can *start* anywhere in the hyp for 1.0 instead
  of α. Leading junk in a hyp is therefore cheaper than trailing junk
  (`xxxxxxxxxxxx hello` vs `hello` → errors 1.0; `hello xxxxxxxxxxxx` → errors 2.0).
- Column 0 increments by a hardcoded 1.0 rather than `insertion` (only matters with custom costs).
- Normalisation divides by the *padded* reference length |r|+2; coverage includes the two padding blanks.
- "deletion" (0.2) = extra hyp character, "insertion" (1.0) = ref character missing from hyp, so
  over-long hypotheses are cheap by design.
- The implementation's v is Σ|visits−1| (author's stated intent), not a count of characters.

## The two options

Both default to off (published behaviour). C++: `wrapper_ex(..., norm, word_jumps, path_coverage)`;
`wrapper` keeps its original signature. Python: `eed(hyp, ref, word_jumps=..., path_coverage=...)`.
CLI: `--word-jumps --path-coverage`.

**`word_jumps`**: a jump may only leave from and land on a column right after a hyp blank, and the free
start in row 0 may only skip whole hyp words. On the example data: 2650 of 7526 jumps on optimal paths
were mid-word by default; 0 with the option.

**`path_coverage`**: back-pointers are kept, the optimal path is traced back, and each ref character's
visit is counted at the hyp column the path aligns it to (still exactly one visit per ref char, like the
original). Why the row argmin is wrong:
- after a jump (α=2.0) continuing with a substitution (1.0) is cheaper for one row, so the argmin stays
  on the pre-jump position: perfectly swapped words get v>0 (`say hi` vs `hi say`: v=2 → 0)
- on a substitution row the diagonal (1.0) ties with stay+insert (1.0) and first-wins picks the earlier
  column, so one substitution gives v=2 (`cat` vs `cut`: v=2 → 0, EED 0.286 → 0.200)
- inside differing words the argmin can run several columns ahead of the alignment

Back-pointer ties are broken deletion → diagonal → insertion (std::min's argument order). This matters
for coverage only: e.g. a final ref blank can match either of two hyp blanks at equal cost, and the
other order double-visits the final padding blank.

System scores (C++ = Python):

| word_jumps | path_coverage | score |
|---|---|---|
| off | off | 0.328518 |
| off | on | 0.292644 |
| on | off | 0.330248 |
| on | on | 0.294196 |
| original libEED.so (all bugs) | | 0.313352 |

α and ρ were tuned on the original code, so with the options on they should be re-tuned (e.g. against
WMT human judgements) before comparing to published EED numbers.

## Debugging tool

```
python3 trace_eed.py "say hi" "hi say" --table [--word-jumps] [--path-coverage]
```
Prints the DP table (`[x]` optimal path, `*` row argmin, `j` value from a jump), the alignment with
jumps (flagging `MID-WORD` ones), and each ref char whose coverage visit is counted somewhere other than
where the path aligns it.

## Not fixed (low impact or out of scope)

- C++ float vs Python double drift on very long inputs (~1e-3 at 1500 chars; ~4e-7 at sentence length).
- `util.preprocess_en`: inserts a space only *before* `.`, `,` etc., so the fix-up rules for `3.5`,
  `e.g.`, `U.S.` never fire (`3.5` → `3 .5`); the title regex has no word boundary; no Unicode
  normalisation (NFC vs NFD `café` scores 0.27). Same in upstream; applied to both hyp and ref.
- Only ASCII 32 counts as a blank for jumps (tabs etc. are collapsed by `preprocess_en`, but not by
  `preprocess_ja`).
- The 1e-4 tie tolerance assumes costs are not tiny (fine for multiples of ~0.1).
