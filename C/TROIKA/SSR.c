#include "SSR.h"
#include "TROIKA_config.h"
#include "arm_math.h"
#include <stdbool.h>
#include <stdio.h>

float32_t sine_lut[LUT_SIZE];
//TODO: move to constants
float32_t omega_frequencies[density];

void init_sine_lut(void) {
    int k_min = (floor(ppg_low_freq * LUT_SIZE / SAMPLE_RATE));
    int k_max = (ceil(ppg_high_freq * LUT_SIZE / SAMPLE_RATE));
    float32_t step = (float32_t)(k_max-k_min)/density;
    omega_frequencies[0] = k_min;
    for (int i = 1; i < density; i++)
    {
        omega_frequencies[i] = omega_frequencies[i-1]+step; 
    }
    for (int i = 0; i < LUT_SIZE; i++) {
        sine_lut[i] = sinf((2.0f * PI * (float32_t)i) / (float32_t)LUT_SIZE);
    }
}

void get_ssr_frequencies(float32_t* frequencies)
{
    float32_t scale = (SAMPLE_RATE / (float32_t)(LUT_SIZE));
    arm_scale_f32 (omega_frequencies,scale,frequencies,density);
}


void troika_step4_SSR(const float32_t* input, float32_t* out_magnitudes)
{
    float32_t x_cmsis[2 * density];
    arm_fill_f32(0.0f, x_cmsis, 2 * density);

    float32_t residual[2 * WIN_LENGTH];
    float32_t magnitudes[density];
    float32_t grad[2 * density];
    uint32_t top_indices[SPARSITY];

    for (uint32_t k = 0; k < SPARSITY; k++) {
        top_indices[k] = k;
    }

    for (uint32_t iter = 0; iter < SSR_iterations; iter++)
    {
        // --- A. Calculate Prediction: y_hat = Phi @ x ---
        float32_t predictions[2 * WIN_LENGTH];
        arm_fill_f32(0.0f, predictions, 2 * WIN_LENGTH);

        if (iter > 0)
        {
            // Outer loop over TIME samples (m)
            for (uint32_t m = 0; m < WIN_LENGTH; m++)
            {
                float32_t real_accum = 0.0f;
                float32_t imag_accum = 0.0f;

                // Inner loop over active sparse frequency components
                for (uint32_t idk = 0; idk < SPARSITY; idk++)
                {
                    uint32_t iq = top_indices[idk];
                    // Phase increment per sample for frequency bin iq
                    float32_t phase_step = omega_frequencies[iq] / (float32_t)LUT_SIZE;
                    float32_t phase = (float32_t)m * phase_step;
                    phase -= floorf(phase); // Keep phase in [0, 1)

                    uint32_t idx_sin = (uint32_t)(phase * LUT_SIZE) & LUT_MASK;
                    uint32_t idx_cos = (idx_sin + (LUT_SIZE / 4)) & LUT_MASK;

                    float32_t ph_re = sine_lut[idx_cos];
                    float32_t ph_im = sine_lut[idx_sin];

                    float32_t x_re = x_cmsis[2 * iq];
                    float32_t x_im = x_cmsis[2 * iq + 1];

                    // Complex matrix-vector multiply accumulation
                    real_accum += (ph_re * x_re) - (ph_im * x_im);
                    imag_accum += (ph_re * x_im) + (ph_im * x_re);
                }
                predictions[2 * m]     = real_accum;
                predictions[2 * m + 1] = imag_accum;
            }
        }

        // --- B. Calculate Residual: r = y - y_hat ---
        for (uint32_t m = 0; m < WIN_LENGTH; m++)
        {
            residual[2 * m]     = input[m] - predictions[2 * m];
            residual[2 * m + 1] = -predictions[2 * m + 1];
        }

        // --- C. Gradient Step: grad = Phi_H @ residual ---
        for (uint32_t j = 0; j < density; j++)
        {
            float32_t phase_step = omega_frequencies[j] / (float32_t)LUT_SIZE;
            float32_t real_accum = 0.0f;
            float32_t imag_accum = 0.0f;

            for (uint32_t m = 0; m < WIN_LENGTH; m++)
            {
                float32_t phase = (float32_t)m * phase_step;
                phase -= floorf(phase);

                uint32_t idx_sin = (uint32_t)(phase * LUT_SIZE) & LUT_MASK;
                uint32_t idx_cos = (idx_sin + (LUT_SIZE / 4)) & LUT_MASK;

                float32_t ph_re = sine_lut[idx_cos];
                float32_t ph_im = sine_lut[idx_sin];

                float32_t r_re = residual[2 * m];
                float32_t r_im = residual[2 * m + 1];

                // Conjugate transpose dot product
                real_accum += (ph_re * r_re) + (ph_im * r_im);
                imag_accum += (ph_re * r_im) - (ph_im * r_re);
            }

            grad[2 * j]     = real_accum;
            grad[2 * j + 1] = imag_accum;
        }

        // Update x: x = x + mu * grad
        arm_scale_f32(grad, mu, grad, 2 * density);
        arm_add_f32(x_cmsis, grad, x_cmsis, 2 * density);

        // --- D. Hard Thresholding (Sparsity Enforcement) ---
        arm_cmplx_mag_f32(x_cmsis, magnitudes, density);
        
        // Find top-K largest frequency indices
        for (uint32_t k = 0; k < SPARSITY; k++)
        {
            float32_t max_val;
            arm_max_f32(magnitudes, density, &max_val, &top_indices[k]);
            magnitudes[top_indices[k]] = -1e38f;
        }

        // Mask out non-top-K elements
        float32_t backup_re[SPARSITY];
        float32_t backup_im[SPARSITY];
        for (uint32_t k = 0; k < SPARSITY; k++) {
            uint32_t idx = top_indices[k];
            backup_re[k] = x_cmsis[2 * idx];
            backup_im[k] = x_cmsis[2 * idx + 1];
        }

        arm_fill_f32(0.0f, x_cmsis, 2 * density);

        for (uint32_t k = 0; k < SPARSITY; k++) {
            uint32_t idx = top_indices[k];
            x_cmsis[2 * idx]     = backup_re[k];
            x_cmsis[2 * idx + 1] = backup_im[k];
        }
    }

    arm_cmplx_mag_f32(x_cmsis, out_magnitudes, density);
    /*Code for capture spectrum, used for plot preparation 
    const char *csv_path = "logs.csv";
    FILE *fp = fopen(csv_path, "a");
    if (fp == NULL) {
        perror("Failed to open CSV file for appending");
        return;
    }


        // Append all density values as a single comma-separated row
        for (uint32_t i = 0; i < density; i++) {
            if (i > 0) {
                fputc(',', fp);
            }
            fprintf(fp, "%.4f", (double)out_magnitudes[i]);
        }
        fputc('\n', fp);
    

    fclose(fp);
    */
   
}