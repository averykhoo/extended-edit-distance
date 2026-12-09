# Extended Edit Distance
This repository contains the latest code for the Extended Edit Distance (EED) metric for machine translation. The metric utilises the Levenshtein distance and extends it by adding an additional jump operation.

# Implementation 

The metric is implemented both in C++ and Python. The C++ implementation can be found in *EED.cpp*, where as the Python implementation in *EED.py*. EED.py also provides the entry point for the metric. It is a pure-Python implementation that gives the same scores as the compiled C++ variant *libEED.so* (see `check_cpp_python.py`).

# Prerequisites

* Python 3.5 with the packages  `ctypes` and  `codecs`
* C++ 11
 

# Usage Guide
Use:
`python3 EED.py -ref [reference]  -hyp [hypothesis]  [optional: -v] [--word-jumps] [--path-coverage]`
* The optional `-v` arguments toggles the verbosity of the output. If present the score for each segment will be shown. 
* It is assumed that each segment is on a separate line.
* The final system/file score is computed by taking the average of all segment scores.

# Customisation Guide
If changes to the metric are desired. The C++ code in EED.cpp has to be altered and recompiled.
Recompilation can be done via:

`g++ EED.cpp -shared -o libEED.so -std=c++11 -fPIC -O3 -flto -funroll-loops -frename-registers`

Further optimisation can be done by using `-fprofile-generate` and `-fprofile-use` as compiler options.

# Fixes in this fork

* `EED.cpp` stored the running row minimum in an `int`, truncating costs (2.4 -> 2) so the wrong cell was used for coverage and jump costs. Still present upstream.
* Coverage is `sum(|visits - 1|)` over hypothesis characters (columns 1..n), as in upstream's Sept 2019 fix; the Python port no longer counts column 0.
* Ties are broken within a 1e-4 tolerance in the same order in C++ and Python, so `check_cpp_python.py` shows both agree on all example sentences for every option combination.

# Options (default = published behaviour)

* `word_jumps=True`: jumps may only leave from / land on a hypothesis word boundary, and the free start (row 0) may only skip whole hypothesis words. By default about a third of the jumps on the example data land mid-word (e.g. matching the `a` inside `talk` against `and`).
* `path_coverage=True`: each reference character's coverage visit is counted at the hypothesis column the optimal alignment actually uses, instead of at the cheapest cell of its DP row. The row minimum disagrees with the real alignment on ~26% of reference characters; right after a jump it is always one character behind, so perfectly reordered words get a coverage penalty.

Python: `eed(hyp, ref, word_jumps=True, path_coverage=True)`. C++: `wrapper_ex(..., norm, word_jumps, path_coverage)`; `wrapper` keeps the original signature and behaviour.
Known differences from the paper that are kept for compatibility: starting the alignment part-way through the hypothesis costs 1.0 rather than alpha; normalisation uses the padded reference length |r| + 2; `util.preprocess_en` rules for `3.5`, `e.g.`, `U.S.` never fire (same as upstream).

Note: rho = 0.3 and alpha = 2.0 were tuned upstream with the original (buggy) behaviour, so scores with the options on are not directly comparable to published EED numbers.

# Debugging

See `notes/INVESTIGATION.md` for the full write-up (bugs, upstream history, paper vs code, numbers).


`python3 trace_eed.py "hyp" "ref" [--table] [--word-jumps] [--path-coverage]` prints the cost table, the optimal alignment (with jumps, flagging mid-word ones), and where the coverage visit is counted when it differs from the alignment.
