#include "SSR.h"
#include "SSR_const.h"
#include "TROIKA_config.h"
#include "arm_math.h"
#include <stdbool.h>
#include <stdio.h>

//TODO: Restore python version
volatile float32_t sine_lut[LUT_SIZE];
// Call this once at MCU startup //TODO: move to constants

void init_sine_lut(void) {
    for (int i = 0; i < LUT_SIZE; i++) {
        sine_lut[i] = sinf((2.0f * PI * (float32_t)i) / (float32_t)LUT_SIZE);
    }
}

void get_ssr_frequencies(float32_t* frequencies)
{
    float32_t scale = (SAMPLE_RATE / (float32_t)(WIN_LENGTH));
    arm_scale_f32 (omega_frequencies,scale,frequencies,density);
}


void troika_step4_SSR(const float32_t* input, float32_t* out_magnitudes)
{

    float32_t x_cmsis[2 * density] = {0};
    float32_t residual[WIN_LENGTH*2];
    float32_t magnitudes[density];
    uint32_t top_indices[SPARSITY];
    for (uint32_t k = 0; k < SPARSITY; k++) {
        top_indices[k] = k;
    }
    float32_t grad[density*2];

    for (uint32_t i = 0; i < iterations; i++)
    {
        // A. Calculate Prediction: prediction = Phi @ x
        float32_t predictions[2 * WIN_LENGTH];
        arm_fill_f32(0.0f, predictions, 2 * WIN_LENGTH);
        if(i>0)
        { //First time predictions are 0
            for (uint32_t j = 0; j < WIN_LENGTH; j++)
            {
            //get_virtual_column_on_the_fly(j, row_to_process, false);
            // Instead of a full CMSIS dot product on a vector full of zeros:
            // arm_cmplx_dot_prod_f32(row_to_process, x_cmsis, density, &predictions[j*2], &predictions[j*2+1]);
            // Do a sparse dot product manually:
            float32_t real_accum = 0.0f;
            float32_t imag_accum = 0.0f;
            float32_t omega = omega_frequencies[j] * FUNDAMENTAL_FREQUENCY * (1.0f / (2.0f * PI)); 
            float32_t phase = 0;       
            for (uint32_t idk = 0; idk < SPARSITY; idk++) {
                uint32_t iq = top_indices[idk]; // Only look at the non-zero indices
                phase += omega;
                uint32_t idx_sin = (uint32_t)(phase * LUT_SIZE) & LUT_MASK;
                uint32_t idx_cos = (idx_sin + (LUT_SIZE / 4)) & LUT_MASK;

                float32_t ph_re = sine_lut[idx_cos];
                float32_t ph_im = sine_lut[idx_sin];

                float32_t x_re = x_cmsis[2 * iq];
                float32_t x_im = x_cmsis[2 * iq + 1];
                // Complex multiplication accumulation
                real_accum += (ph_re * x_re) - (ph_im * x_im);
                imag_accum += (ph_re * x_im) + (ph_im * x_re);
            }
            predictions[j*2] = real_accum;
            predictions[j*2 + 1] = imag_accum;
             }
        }
        // B. Calculate Residual: r = y - y_hat
        for (uint32_t j = 0; j < WIN_LENGTH; j++)
        {
            // Real part
            residual[j*2] = input[j] - predictions[j*2];
            // Imaginary part
            residual[j*2+1] = -predictions[j*2+1];
        }
        // C. Gradient Step: x = x + mu * (Phi_T @ residual)
        for (uint32_t j = 0; j < density; j++)
        {
            float32_t omega = omega_frequencies[j] * FUNDAMENTAL_FREQUENCY * (1.0f / (2.0f * PI));
            float32_t phase = 0.0f;
            float32_t real_accum = 0.0f;
            float32_t imag_accum = 0.0f;

            for (uint32_t m = 0; m < WIN_LENGTH; m++) {
                phase += omega; // Just add phase step! Much faster than (float)m * omega
               if (phase >= 1.0f) {
                    phase -= floorf(phase); // Handles omega > 1.0f safely
                }
                uint32_t idx_sin = (uint32_t)(phase * LUT_SIZE) & LUT_MASK;
                uint32_t idx_cos = (idx_sin + (LUT_SIZE / 4)) & LUT_MASK;
                float32_t ph_re = sine_lut[idx_cos];
                float32_t ph_im = sine_lut[idx_sin]; // Transposed basis
                float32_t r_re = residual[2 * m];
                float32_t r_im = residual[2 * m + 1];

                // Complex Dot Product accumulation
                // (ph_re - i*ph_im) * (r_re + i*r_im) <- Conjugate for complex dot product
                real_accum += (ph_re * r_re) + (ph_im * r_im);
                imag_accum += (ph_re * r_im) - (ph_im * r_re);

                
            }

            grad[2 * j] = real_accum;
            grad[2 * j + 1] = imag_accum;
        }
        arm_scale_f32(grad, mu, grad, density*2);
        arm_add_f32(x_cmsis, grad,x_cmsis,density*2);
        // D. Hard Thresholding (Sparsity)
        arm_cmplx_mag_f32(x_cmsis,magnitudes, density);
        for (uint32_t j = 0; j < SPARSITY; j++)
        {
            float32_t value;
            arm_max_f32(magnitudes,density, &value, &top_indices[j]);
            magnitudes[top_indices[j]] = -1e38;
        }
        // Keep only top K frequencies
        // 1. Temporarily backup the values of the top elements
        float32_t backup_re[SPARSITY];
        float32_t backup_im[SPARSITY];
        for (uint32_t idk = 0; idk < SPARSITY; idk++) {
            uint32_t idx = top_indices[idk];
            backup_re[idk] = x_cmsis[2 * idx];
            backup_im[idk] = x_cmsis[2 * idx + 1];
        }

        // 2. Wipe the entire array instantly using optimized hardware block filling
        arm_fill_f32(0.0f, x_cmsis, density * 2);

        // 3. Restore only the top K elements
        for (uint32_t idk = 0; idk < SPARSITY; idk++) {
            uint32_t idx = top_indices[idk];
            x_cmsis[2 * idx] = backup_re[idk];
            x_cmsis[2 * idx + 1] = backup_im[idk];
        }

    }
    arm_cmplx_mag_f32(x_cmsis,out_magnitudes, density);
}