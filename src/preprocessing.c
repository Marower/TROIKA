#include "preprocessing.h"
#include "arm_math.h"

#define NUM_TAPS   31 /* Number of taps in the FIR filter (length of the moving average window) */
#define BLOCK_SIZE 50 /* Number of samples processed per block */


float32_t firCoeffs[NUM_TAPS] = {-0.0007, -0.0001,  0.0009,  0.0027,  0.0059,  0.0107, 
	0.0174,  0.0259, 0.0359,  0.0469,  0.0582,  0.0691,  0.0787,  0.0861,  0.0909,
	0.0925, 0.0909,  0.0861,  0.0787,  0.0691,  0.0582,  0.0469,  0.0359,  0.0259, 
    0.0174,  0.0107,  0.0059,  0.0027,  0.0009, -0.0001, -0.0007};

arm_fir_instance_f32 sFIR;
float32_t firState[NUM_TAPS + BLOCK_SIZE - 1];


void apply_bandpass_filter(const float32_t* input, float32_t* output, uint32_t winLength)
{
	/* Initialize the FIR filter */
	arm_fir_init_f32(&sFIR, NUM_TAPS, firCoeffs, firState, BLOCK_SIZE);

	/* Apply the FIR filter to the signals and measure how many cycles this takes */
	for (int i = 0; i < winLength; i += BLOCK_SIZE) 
	{
    	arm_fir_f32(&sFIR, &input[i], &output[i], BLOCK_SIZE);
	}
}

void accel_calculate_magnitude (const float32_t* x, const float32_t* y, const float32_t* z,
     float32_t* output, uint32_t winLength)
{
    for (uint32_t i = 0; i < winLength; i++) {
        // Calculate X^2 + Y^2 + Z^2 for the current sample
        float32_t sum_squares = (x[i] * x[i]) + (y[i] * y[i]) + (z[i] * z[i]);
        
        // Use ARM's hardware-accelerated square root directly into the output
        arm_sqrt_f32(sum_squares, &output[i]);
    }
}

void troika_step1_preprocess (const float32_t* PPG_in, const float32_t* x, const float32_t* y, const float32_t* z,
    float32_t* PPG_out, float32_t* ACC_mag_out, uint32_t winLength)
{
    apply_bandpass_filter(PPG_in, PPG_out, winLength);
    float32_t acc_buffer[winLength];
    accel_calculate_magnitude (x, y, z, acc_buffer, winLength);
    apply_bandpass_filter(acc_buffer, ACC_mag_out, winLength);
}