#include <limits>
#include <vector>
#include <algorithm>

using namespace std;

float EED(const std::vector<unsigned long long> hyp, const std::vector<unsigned long long> ref, const float alpha, const float deletion,  const float insertion, const float substitution, const float rho, const int norm){
    
    // Coverage tracker: starts at -1 so that after k visits lj[i] == k-1,
    // i.e. |visits - 1| for visited cells (matches upstream fix, Sept 2019)
    std::vector<int> lj(hyp.size() + 1, -1);
    std::vector<float> row(hyp.size() + 1, 1); 
    row[0] = float(0); //CDER initialisation 0,0 = 0 rest 1   
    std::vector<float> nextRow(hyp.size() + 1, std::numeric_limits<float>::max());

    int minInd; //Min index 
    float minimum; //Min value (was `int`, which truncated costs like 2.4 -> 2 and picked the wrong argmin)

    
    for(int w = 1; w < ref.size() + 1; ++w){      
        for(int i = 0; i < hyp.size() + 1; ++i){ 
            if(i > 0){      
              nextRow[i] = std::min({nextRow[i-1] + deletion, row[i-1] + substitution*(ref[w-1] != hyp[i-1]), row[i]+ insertion});        
            }
            else{
              nextRow[i] = row[i]+ 1.0;
            }
        }  
        // Find the cheapest cell. Ties are common (e.g. 5 deletions == 1 substitution), and float
        // rounding would otherwise break them arbitrarily, so take the first cell within eps of the minimum.
        minimum = *std::min_element(nextRow.begin(), nextRow.end());
        minInd = 0;
        while(nextRow[minInd] > minimum + 1e-4f){
          ++minInd;
        }
     
        lj[minInd] = lj[minInd] + 1;
        //Long Jumps 32 is the magic number for white spaces
        if(ref[w-1] == 32){
          float longJump = alpha + nextRow[minInd];
          for(int i = 0; i < nextRow.size(); ++i){
            if(nextRow[i] > longJump){
              nextRow[i] = longJump;
            }
          }
        } 
        row = nextRow;
        nextRow.assign(nextRow.size() ,std::numeric_limits<float>::max());
    }  
    float coverage = 0;
    for(int i = 1; i < lj.size(); ++i){
      // penalise unvisited characters (+1) and every extra visit (+visits-1)
      coverage += (lj[i] < 0) ? 1 : lj[i];
    } 
    float errors = row[row.size()-1];
    return (errors + rho*coverage)/(norm + rho*coverage);     
}

//C wrapper for the C++ implementation. Communication channel with Python.
extern "C" float wrapper(const unsigned long long* hyp, const unsigned long long* ref, const int len_h, const int len_r, const float alpha, const float deletion,  const float insertion, const float substitution, const float rho, const int norm){
  std::vector<unsigned long long> hyp_vec(hyp,hyp+len_h);
  std::vector<unsigned long long> ref_vec(ref,ref+len_r);
  
  return EED(hyp_vec, ref_vec, alpha, deletion, insertion, substitution, rho, norm);
}
