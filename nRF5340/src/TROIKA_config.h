#ifndef TROIKA_config
#define TROIKA_config

#define WIN_LENGTH   1000  //TODO: Create config file

// Preprocessing parameters
#define NUM_TAPS   31 /* Number of taps in the FIR filter (length of the moving average window) */
#define BLOCK_SIZE 50 /* Number of samples processed per block */

//Signal decomposition
#define L 900
#define K (WIN_LENGTH - L + 1)
#define VECTOR_COUNT 30
//SSR parameters
#define SAMPLE_RATE 125
#define density 200 // Since we use only part of the window (~4%) 4096*0.04~=200
#define SPARSITY 30 //Number of frequencies to keep (Sparsity)
#define iterations 4
#define mu 0.05  // Step size (Learning rate)
// Pre-calculated normalization multipliers (Calculated once at compile time!)
// 1.0 / sqrt(1000)
#define PHI_NORM_SCALE    (1.0f / 31.6227766f) 
#define FUNDAMENTAL_FREQUENCY ((2.0f * PI) / WIN_LENGTH)
#define LUT_SIZE 1024
#define LUT_MASK (LUT_SIZE - 1) // Fast modulo if size is power of 2

// Spectral peak tracking
#define MAX_HR_change 10
#define HR_step 2

#endif