/*
 * Extended Edit Distance (Stanchev, Wang & Ney, WMT 2019), C++ implementation behind libEED.so.
 *
 * EED.py mirrors this file line for line; keep them in sync and run check_cpp_python.py after any change.
 * See the module docstring of EED.py for the grid layout, move costs, tie-breaking rules and why paths
 * look the way they do, and notes/INVESTIGATION.md for the bug history. In short:
 * - the original code kept the row minimum in an `int`, truncating costs like 2.4 to 2 (still on upstream
 *   master as of 2026); here it is a float, and every comparison uses EPS
 * - coverage starts lj at -1 (upstream fix 4896151, Sept 2019) and skips column 0
 * - word_jumps / path_coverage are opt-in; wrapper() keeps the original ABI with both off
 */
#include <limits>
#include <vector>
#include <algorithm>

using namespace std;

// Costs are compared with this tolerance so that float rounding (e.g. 5 x 0.2 vs 1.0) breaks ties the
// same way here as in EED.py (which uses double precision).
static const float EPS = 1e-4f;

// Back-pointer operations
enum Op : char { NONE = 0, MATCH = 'M', SUB = 'S', DEL = 'D', INS = 'I', JUMP = 'J' };

/*
 * Extended Edit Distance.
 * Rows are reference characters, columns are hypothesis characters; cell (w, i) is the cheapest way to
 * align ref[0:w] with hyp[0:i]. Both strings are expected to be padded with a blank at each end.
 *
 * word_jumps:    0 = jumps may go from / to any hyp column (original EED behaviour)
 *                1 = jumps may only leave from and land on a hyp word boundary (column right after a blank)
 * path_coverage: 0 = coverage visit counted at the cheapest cell of each row (original EED behaviour);
 *                    this lags behind the real alignment right after a jump
 *                1 = coverage visit counted at the hyp column the optimal path aligns each ref char to
 */
float EED(const std::vector<unsigned long long>& hyp, const std::vector<unsigned long long>& ref,
          const float alpha, const float deletion, const float insertion, const float substitution,
          const float rho, const int norm, const int word_jumps, const int path_coverage){

    const size_t H = hyp.size() + 1;  // columns
    const size_t R = ref.size() + 1;  // rows

    // boundary[i]: column i sits right after a hyp blank (i.e. at the start of a hyp word)
    std::vector<char> boundary(H, 0);
    for(size_t i = 1; i < H; ++i){
      boundary[i] = (hyp[i-1] == 32);
    }

    // Coverage tracker: starts at -1 so that after k visits lj[i] == k-1, i.e. |visits - 1| for visited cells
    std::vector<int> lj(H, -1);
    std::vector<float> row(H, 1);
    row[0] = float(0); //CDER initialisation 0,0 = 0 rest 1 (i.e. the path may start at any hyp column for 1.0)
    if(word_jumps){
      // only allow starting where whole hyp words have been skipped: ref[0] is the padding blank,
      // so the next hyp char must be a blank too
      for(size_t i = 1; i + 1 < H; ++i){
        if(hyp[i] != 32) row[i] = std::numeric_limits<float>::max();
      }
    }
    std::vector<float> nextRow(H, std::numeric_limits<float>::max());

    // back-pointers (only needed for path coverage)
    std::vector<char> op;
    std::vector<int> jumpFrom;
    if(path_coverage){
      op.assign(R * H, NONE);
      jumpFrom.assign(R, 0);
    }

    for(size_t w = 1; w < R; ++w){
        for(size_t i = 0; i < H; ++i){
            if(i > 0){
              const bool same = (ref[w-1] == hyp[i-1]);
              const float diag = row[i-1] + substitution*(!same);
              const float del  = nextRow[i-1] + deletion;
              const float ins  = row[i] + insertion;
              const float best = std::min({del, diag, ins});
              nextRow[i] = best;
              if(path_coverage){  // ties: deletion, then diagonal, then insertion (std::min's argument order above)
                op[w*H + i] = (del <= best + EPS) ? DEL : (diag <= best + EPS) ? (same ? MATCH : SUB) : INS;
              }
            }
            else{
              nextRow[i] = row[i] + 1.0;  // hardcoded 1.0 as in the published code (not `insertion`)
              if(path_coverage) op[w*H] = INS;
            }
        }

        // Cheapest cell of the row: first one within EPS of the minimum.
        float minimum = *std::min_element(nextRow.begin(), nextRow.end());
        int minInd = 0;
        while(nextRow[minInd] > minimum + EPS){
          ++minInd;
        }
        if(!path_coverage){
          lj[minInd] = lj[minInd] + 1;
        }

        //Long Jumps 32 is the magic number for white spaces
        if(ref[w-1] == 32){
          int src = minInd;
          if(word_jumps){
            // cheapest word-boundary cell (column 1 always qualifies because of the padding blank)
            float best = std::numeric_limits<float>::max();
            for(size_t i = 1; i < H; ++i){
              if(boundary[i] && nextRow[i] < best - EPS){ best = nextRow[i]; src = i; }
            }
          }
          float longJump = alpha + nextRow[src];
          for(size_t i = 0; i < H; ++i){
            if((!word_jumps || boundary[i]) && nextRow[i] > longJump + EPS){
              nextRow[i] = longJump;
              if(path_coverage) op[w*H + i] = JUMP;
            }
          }
          if(path_coverage) jumpFrom[w] = src;
        }
        row = nextRow;
        nextRow.assign(nextRow.size(), std::numeric_limits<float>::max());
    }

    if(path_coverage){
      // Backtrace from the bottom-right cell; count the column each ref row is entered at (via M, S or I).
      size_t w = R - 1, i = H - 1;
      while(w > 0){
        const char o = op[w*H + i];
        if(o == JUMP){ i = jumpFrom[w]; }
        else if(o == DEL){ i -= 1; }
        else{
          lj[i] = lj[i] + 1;
          if(o != INS) i -= 1;
          w -= 1;
        }
      }
    }

    float coverage = 0;
    for(size_t i = 1; i < H; ++i){
      // penalise unvisited characters (+1) and every extra visit (+visits-1); column 0 is not a character
      coverage += (lj[i] < 0) ? 1 : lj[i];
    }
    float errors = row[row.size()-1];
    return (errors + rho*coverage)/(norm + rho*coverage);
}

//C wrapper for the C++ implementation. Communication channel with Python. (Original signature: published behaviour.)
extern "C" float wrapper(const unsigned long long* hyp, const unsigned long long* ref, const int len_h, const int len_r, const float alpha, const float deletion,  const float insertion, const float substitution, const float rho, const int norm){
  std::vector<unsigned long long> hyp_vec(hyp,hyp+len_h);
  std::vector<unsigned long long> ref_vec(ref,ref+len_r);
  return EED(hyp_vec, ref_vec, alpha, deletion, insertion, substitution, rho, norm, 0, 0);
}

//Extended wrapper with the word_jumps / path_coverage options.
extern "C" float wrapper_ex(const unsigned long long* hyp, const unsigned long long* ref, const int len_h, const int len_r, const float alpha, const float deletion,  const float insertion, const float substitution, const float rho, const int norm, const int word_jumps, const int path_coverage){
  std::vector<unsigned long long> hyp_vec(hyp,hyp+len_h);
  std::vector<unsigned long long> ref_vec(ref,ref+len_r);
  return EED(hyp_vec, ref_vec, alpha, deletion, insertion, substitution, rho, norm, word_jumps, path_coverage);
}
