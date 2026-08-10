#include "preprocessing.h"
#include "arm_math.h"

#include "TROIKA_config.h"

float32_t firCoeffs[NUM_TAPS] = {-0.000890079246206932, -0.00114618302594354,	-0.00149610866906192,	
    -0.00196762836434556,	-0.00257880843922854,	-0.00333271723965721,	-0.00421299589391375,
    -0.00518078822221428,	-0.00617343795570636,	-0.00710523434871380,	-0.00787033034153882,
    -0.00834778253998872,	-0.00840848314171605,	-0.00792358503538327,	-0.00677387669608723,
    -0.00485945570663518,	-0.00210898864400778,	0.00151216289155442,	0.00599562279853843,
    0.0112860591957794,	0.0172800446721008,	0.0238279558911372,	0.0307389409139884,	0.0377887645269753,
    0.0447301314899029,	0.0513049009640595,	0.0572574568934415,	0.0623484005490591,	0.0663676909094402,
    0.0691463798336796,	0.0705661712365926,	0.0705661712365926,	0.0691463798336796, 0.0663676909094402,
    0.0623484005490591,	0.0572574568934415,	0.0513049009640595,	0.0447301314899029,	0.0377887645269753,
    0.0307389409139884,	0.0238279558911372,	0.0172800446721008,	0.0112860591957794,	0.00599562279853843,
    0.00151216289155442,	-0.00210898864400778,	-0.00485945570663518,	-0.00677387669608723,
    -0.00792358503538327,	-0.00840848314171605,	-0.00834778253998872,	-0.00787033034153882,
    -0.00710523434871380,	-0.00617343795570636,	-0.00518078822221428,	-0.00421299589391375,	
    -0.00333271723965721,	-0.00257880843922854,	-0.00196762836434556,	-0.00149610866906192,	
    -0.00114618302594354,	-0.000890079246206932};
arm_fir_instance_f32 sFIR;
float32_t firState[NUM_TAPS + BLOCK_SIZE - 1];


void apply_bandpass_filter(const float32_t* input, float32_t* output)
{
	/* Initialize the FIR filter */
	arm_fir_init_f32(&sFIR, NUM_TAPS, firCoeffs, firState, BLOCK_SIZE);

	/* Apply the FIR filter to the signals and measure how many cycles this takes */
	for (int i = 0; i < WIN_LENGTH; i += BLOCK_SIZE) 
	{
    	arm_fir_f32(&sFIR, &input[i], &output[i], BLOCK_SIZE);
	}
}

void accel_calculate_magnitude (const float32_t* x, const float32_t* y, const float32_t* z,
     float32_t* output)
{
    for (uint32_t i = 0; i < WIN_LENGTH; i++) {
        // Calculate X^2 + Y^2 + Z^2 for the current sample
        float32_t sum_squares = (x[i] * x[i]) + (y[i] * y[i]) + (z[i] * z[i]);
        
        // Use ARM's hardware-accelerated square root directly into the output
        arm_sqrt_f32(sum_squares, &output[i]);
    }
}

void troika_step1_preprocess (const float32_t* PPG_in, const float32_t* x, const float32_t* y, const float32_t* z,
    float32_t* PPG_out, float32_t* ACC_mag_out)
{
    apply_bandpass_filter(PPG_in, PPG_out);
    float32_t acc_buffer[WIN_LENGTH];
    accel_calculate_magnitude (x, y, z, acc_buffer);
    apply_bandpass_filter(acc_buffer, ACC_mag_out);
}