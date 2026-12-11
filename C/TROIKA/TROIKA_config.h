#ifndef TROIKA_config
#define TROIKA_config

#define SAMPLE_RATE 125
#define WIN_LENGTH   (8*SAMPLE_RATE)
#define WIN_OVERLAP (2*SAMPLE_RATE)
// Preprocessing parameters
#define NUM_TAPS   62 /* Number of taps in the FIR filter (length of the moving average window) */
#define BLOCK_SIZE 100 /* Number of samples processed per block */

//Signal decomposition
#define VECTOR_COUNT 8
#define L 70
#define K (WIN_LENGTH - L)
#define N_FFT 1024

#define acc_low_freq 0.3f
#define acc_high_freq 4.5f
#define max_acc_peaks 8
#define ppg_low_freq 0.7f
#define ppg_high_freq 4.0f
#define freq_tollerance 0.15f
#define SSA_iterations VECTOR_COUNT
//SSR parameters

#define density 200 // Since we use only part of the window (~4%) 4096*0.04~=200
#define SSR_iterations 4
#define SPARSITY 8 //Number of frequencies to keep (Sparsity)
#define mu 0.00003  // Step size (Learning rate)
// Pre-calculated normalization multipliers (Calculated once at compile time!)
// 1.0 / sqrt(1000)
#define PHI_NORM_SCALE    (1.0f / 31.6227766f) 
#define FUNDAMENTAL_FREQUENCY ((2.0f * PI) / 1000.0f)
#define LUT_SIZE 4096
#define LUT_MASK (LUT_SIZE - 1) // Fast modulo if size is power of 2

// Spectral peak tracking
#define MAX_HR_change 10
#define HR_step 2
#define BASE_DELTA 10

#endif