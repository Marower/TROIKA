#include "SSR.h"
#include "SSR_const.h"
#include "arm_math.h"
#include <stdbool.h>


void get_virtual_column_on_the_fly(uint32_t col_idx, float32_t* output,  bool is_transposed) {
    if (!is_transposed) {
        // --- row OF PHI (Length is FREQ_BINS) ---
        uint32_t m = col_idx; 
        
        for (uint32_t n = 0; n < density; n++) {
            float32_t theta = (float32_t)m * omega_frequencies[n] * FUNDAMENTAL_FREQUENCY;
            
            // Generate and normalize instantly using the pre-calculated scale factor
            output[2 * n]     = arm_cos_f32(theta) * PHI_NORM_SCALE; // Normalized Real
            output[2 * n + 1] = arm_sin_f32(theta) * PHI_NORM_SCALE; // Normalized Imag
        }
    } else {
        // --- row OF PHI_T (Length is WIN_LENGTH) ---
        uint32_t n = col_idx; 
        float32_t omega = omega_frequencies[n] * FUNDAMENTAL_FREQUENCY;
        
        for (uint32_t m = 0; m < WIN_LENGTH; m++) {
            float32_t theta = (float32_t)m * omega;
            
            // Generate and normalize instantly using the pre-calculated scale factor
            output[2 * m]     = arm_cos_f32(theta) * PHI_NORM_SCALE;   // Normalized Real
            output[2 * m + 1] = arm_sin_f32(theta) * PHI_NORM_SCALE;   // Normalized Imag
        }
    }
}

void get_ssr_frequencies(float32_t* frequencies)
{
    arm_scale_f32 (omega_frequencies,(float32_t)((float32_t)SAMPLE_RATE / (float32_t)WIN_LENGTH),frequencies,density);
}

void perform_SSR(const float32_t* input, float32_t* out_magnitudes)
{
    float32_t x_cmsis[2 * density] = {0};
    for (uint32_t i = 0; i < iterations; i++)
    { 
        // A. Calculate Prediction: prediction = Phi @ x
        float32_t predictions[2 * WIN_LENGTH];
        float32_t row_to_process[2 * density];
        for (uint32_t j = 0; j < WIN_LENGTH; j++)
        {
            get_virtual_column_on_the_fly(j, row_to_process,  false);
            arm_cmplx_dot_prod_f32(row_to_process, x_cmsis, density, &predictions[j*2], &predictions[j*2+1]);
        }
        // B. Calculate Residual: r = y - y_hat
        float32_t residual[WIN_LENGTH*2];
        for (uint32_t j = 0; j < WIN_LENGTH; j++)
        {
            // Real part
            residual[j*2] = input[j] - predictions[j*2];
            // Imaginary part
            residual[j*2+1] = -predictions[j*2+1];
        }
        // C. Gradient Step: x = x + mu * (Phi_real_T @ residual)

        float32_t grad[density*2];
        for (uint32_t j = 0; j < density; j++)
        {
            float32_t basis_function_j[WIN_LENGTH*2];
            get_virtual_column_on_the_fly(j, basis_function_j,  true);
            arm_cmplx_dot_prod_f32(basis_function_j, residual, WIN_LENGTH, &grad[j*2], &grad[j*2+1]);
      
        }
  
        float32_t step[density*2];
        arm_scale_f32(grad, mu, step, density*2);
        arm_add_f32(x_cmsis, step,x_cmsis,density*2);
  
        // D. Hard Thresholding (Sparsity)
        float32_t magnitudes[density];
        arm_cmplx_mag_f32(x_cmsis,magnitudes, density);
        uint32_t top_indices[K];
        for (uint32_t j = 0; j < K; j++)
        {
            float32_t value;
            arm_max_f32(magnitudes,density, &value, &top_indices[j]);
            magnitudes[top_indices[j]] = -1e38;
        }
        // Keep only top K frequencies
        // 1. Create a quick lookup array initialized to false
        bool is_top_mask[density] = {false};

        // 2. Mark the indices that ARE top indices as true (takes very few cycles)
        for (uint32_t i = 0; i < K; i++) {
            is_top_mask[top_indices[i]] = true;
        }

        // 3. Run your main loop with an instant O(1) lookup
        for (uint32_t q = 0; q < density; q++) {
            if (!is_top_mask[q]) { // If it is NOT a top index
                x_cmsis[q * 2]     = 0.0f;
                x_cmsis[q * 2 + 1] = 0.0f;
            }
        }

    }
    arm_cmplx_mag_f32(x_cmsis,out_magnitudes, density);
}