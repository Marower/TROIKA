#include "TROIKA.h"
#include "arm_math.h"
#include "data.h"


#define NUM_TAPS   31 /* Number of taps in the FIR filter (length of the moving average window) */
#define BLOCK_SIZE 50 /* Number of samples processed per block */

#define winLength 1000
float32_t firCoeffs[NUM_TAPS] = {-0.0007, -0.0001,  0.0009,  0.0027,  0.0059,  0.0107, 
	0.0174,  0.0259, 0.0359,  0.0469,  0.0582,  0.0691,  0.0787,  0.0861,  0.0909,
	0.0925, 0.0909,  0.0861,  0.0787,  0.0691,  0.0582,  0.0469,  0.0359,  0.0259, 
    0.0174,  0.0107,  0.0059,  0.0027,  0.0009, -0.0001, -0.0007};

arm_fir_instance_f32 sFIR;
float32_t firState[NUM_TAPS + BLOCK_SIZE - 1];


void troika_process(const float32_t* raw_ppg) 
{
uint32_t start, end;

	// 1. Bandpass Filtering
	start = k_cycle_get_32();

	float32_t output[winLength];

	/* Initialize the FIR filter */
	arm_fir_init_f32(&sFIR, NUM_TAPS, firCoeffs, firState, BLOCK_SIZE);

	/* Apply the FIR filter to the signals and measure how many cycles this takes */
	
	for (int i = 0; i < winLength; i += BLOCK_SIZE) 
	{
    	arm_fir_f32(&sFIR, &PPG[i], &output[i], BLOCK_SIZE);
	}
	
	end = k_cycle_get_32();
	printf("Time: %u us (%u cycles)\n", k_cyc_to_us_floor32(end - start), end - start);

}