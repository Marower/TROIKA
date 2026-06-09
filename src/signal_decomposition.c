#include "signal_decomposition.h"
#include "TROIKA_config.h"
#include "arm_math.h" 
#include <stdio.h>
#include <stdlib.h>

void compute_hankel_covariance(const float32_t* ppg_signal, float32_t* out) {
    for (uint32_t i = 0; i < WIN_LENGTH; i++) {
        for (uint32_t j = i; j < WIN_LENGTH; j++) { // Only compute upper triangle
            float32_t accum = 0.0f;
            
            // Sliding window dot product over the 600 columns
            for (uint32_t k = 0; k < K; k++) {
                accum += ppg_signal[i + k] * ppg_signal[j + k];
            }
            
            // Store symmetrically
            out[i * WIN_LENGTH + j] = accum;
            out[j * WIN_LENGTH + i] = accum;
        }
    }
}

void economy_qr_mgs(float32_t* Z, float32_t* Q, float32_t* R) {
     // Z will be overwritten directly

    for (uint32_t i = 0; i < VECTOR_COUNT; i++) {
        // 1. Extract i-th column of V
        // V is stored in row-major layout, so column fetching requires a stride
        static float32_t v_col[K];
        for (uint32_t r = 0; r < K; r++) v_col[r] = Z[r * K + i];

        // 2. Compute R[i,i] = norm(v_col)
        float32_t norm;
        arm_rms_f32(v_col, K, &norm);
        norm *= sqrtf(K); // Convert RMS to L2 norm
        R[i * K + i] = norm;

        // 3. Compute Q[:,i] = v_col / R[i,i]
        for (uint32_t r = 0; r < K; r++) {
            Q[r * VECTOR_COUNT + i] = v_col[r] / norm;
        }

        // 4. Project onto remaining columns (Only update up to N, but stop outer loop at k)
        for (uint32_t j = i + 1; j < K; j++) {
            // Compute dot product of Q[:,i] and V[:,j]
            float32_t dot = 0.0f;
            for (uint32_t r = 0; r < K; r++) {
                dot += Q[r * VECTOR_COUNT + i] * Z[r * K + j];
            }
            R[i * K + j] = dot;

            // Update V[:,j] = V[:,j] - R[i,j] * Q[:,i]
            for (uint32_t r = 0; r < K; r++) {
                Z[r * K + j] -= dot * Q[r * VECTOR_COUNT + i];
            }
        }
    }
}

void troika_step2_signal_decomposition (const float32_t* PPG_in, const float32_t* ACC_magnitude, float32_t* PPG_decomposed)
{
    // 1. Define your CMSIS Matrix Instances
    arm_matrix_instance_f32 A_cmsis;
    arm_matrix_instance_f32 Z_cmsis;
    arm_matrix_instance_f32 Q_cmsis;
    arm_matrix_instance_f32 R_cmsis;

    // 2. Define the raw flat arrays backing them
    static float32_t A_data[K * K];
    static float32_t Z_data[K * K];
    static float32_t Q_data[K * VECTOR_COUNT];
    static float32_t R_data[VECTOR_COUNT * VECTOR_COUNT];

    compute_hankel_covariance(PPG_in, A_data);
    //Fill with random values
    for (uint32_t i = 0; i < (K * VECTOR_COUNT); i++) {
        // Standard C rand() returns 0 to RAND_MAX
        Q_data[i] = (float32_t)rand() / (float32_t)RAND_MAX;
    }

    //Fill with random values
    for (uint32_t i = 0; i < (VECTOR_COUNT * VECTOR_COUNT); i++) {
        // Standard C rand() returns 0 to RAND_MAX
        R_data[i] = (float32_t)rand() / (float32_t)RAND_MAX;
    }

    economy_qr_mgs(Q_data, Q_data, R_data);

    arm_mat_init_f32(&A_cmsis, K, K, A_data);
    arm_mat_init_f32(&Z_cmsis, K, K, Z_data);
    arm_mat_init_f32(&Q_cmsis, K, VECTOR_COUNT,  Q_data);
    arm_mat_init_f32(&R_cmsis, VECTOR_COUNT,  K, R_data);

    for (uint32_t i = 0; i < VECTOR_COUNT; i++)
    {// the block power iteration without early stop
        arm_mat_mult_f32(&A_cmsis, &Q_cmsis, &Z_cmsis);
        economy_qr_mgs(Z_cmsis.pData, Q_cmsis.pData, R_cmsis.pData);
    }

    float32_t singular_values [VECTOR_COUNT];
    for (uint32_t idx = 0; idx< VECTOR_COUNT; idx++)
    {
        float32_t value = fabsf(R_cmsis.pData[idx*VECTOR_COUNT]);
        arm_sqrt_f32(value, &singular_values[idx]);
    }
    /*
    In my case:
    left_vecs = Q                                 # Shape: (n x k)
        _, right_vecs = dsp.arm_mat_trans_f32(left_vecs) # Shape: (k x n)
    TODO: 1. Implement reconstruction step
          2. Check if it work
          3. Implement grouping step
    */
    
}
