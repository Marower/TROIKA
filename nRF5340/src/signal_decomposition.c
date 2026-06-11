#include "signal_decomposition.h"
#include "TROIKA_config.h"
#include "arm_math.h" 
#include <stdlib.h>

void compute_hankel_covariance(const float32_t* ppg_signal, float32_t* out) {
    // ASSUMPTION: ppg_signal has a minimum size of WIN_LENGTH
    // ASSUMPTION: out has an allocated size of K * K
    
    for (uint32_t i = 0; i < K; i++) {
        for (uint32_t j = i; j < K; j++) { // Standard Upper Triangle Optimization
            float32_t accum = 0.0f;
            
            // Slide along the L columns of the trajectory matrix
            for (uint32_t k = 0; k < K; k++) {
                // Safe bounds verification: 
                // Max index = (K-1) + (WIN_LENGTH - K) = WIN_LENGTH - 1 (Perfect!)
                accum += ppg_signal[i + k] * ppg_signal[j + k];
            }
            
            // Store symmetrically using the K stride to match A_data[K * K]
            out[i * K + j] = accum;
            out[j * K + i] = accum;
        }
    }
}

void economy_qr_mgs(float32_t* Z, float32_t* Q, float32_t* R) {
    // Z: Input matrix of shape (K x VECTOR_COUNT)
    // Q: Output matrix of shape (K x VECTOR_COUNT)
    // R: Output matrix of shape (VECTOR_COUNT x VECTOR_COUNT)

    for (uint32_t i = 0; i < VECTOR_COUNT; i++) {
        // 1. Extract i-th column of Z (which has K elements)
        float32_t v_col[K];
        for (uint32_t r = 0; r < K; r++) {
            v_col[r] = Z[r * VECTOR_COUNT + i]; // Z has a row width of VECTOR_COUNT
        }

        // 2. Compute R[i,i] = norm(v_col)
        float32_t norm;
        arm_rms_f32(v_col, K, &norm); // FIX: Total elements in v_col is K
        norm *= sqrtf((float32_t)K);   // Convert RMS to L2 norm
        R[i * VECTOR_COUNT + i] = norm; // FIX: R has a row width of VECTOR_COUNT

        // SAFE GUARD: Check if the norm is effectively zero
        if (norm > 1e-9f) {
            float32_t inv_norm = 1.0f / norm; 
            
            // 3. Compute Q[:,i] = v_col / R[i,i]
            for (uint32_t r = 0; r < K; r++) {
                Q[r * VECTOR_COUNT + i] = v_col[r] * inv_norm; // FIX: Q row width is VECTOR_COUNT
            }
        } 
        else {
            // Unreached/flatline branch safety
            for (uint32_t r = 0; r < K; r++) {
                Q[r * VECTOR_COUNT + i] = 0.0f;
            }
            R[i * VECTOR_COUNT + i] = 0.0f; 
        }

        // 4. Project onto remaining columns of our economy size
        for (uint32_t j = i + 1; j < VECTOR_COUNT; j++) { // FIX: Loop bounds stop at VECTOR_COUNT
            // Compute dot product of Q[:,i] and Z[:,j]
            float32_t dot = 0.0f;
            for (uint32_t r = 0; r < K; r++) {
                dot += Q[r * VECTOR_COUNT + i] * Z[r * VECTOR_COUNT + j];
            }
            R[i * VECTOR_COUNT + j] = dot; // FIX: R row width is VECTOR_COUNT

            // Update Z[:,j] = Z[:,j] - R[i,j] * Q[:,i]
            for (uint32_t r = 0; r < K; r++) {
                Z[r * VECTOR_COUNT + j] -= dot * Q[r * VECTOR_COUNT + i];
            }
        }
    }
}

void troika_step2_signal_decomposition (const float32_t* PPG_in, const float32_t* ACC_magnitude, float32_t* PPG_decomposed)
{
  
    float32_t A_data[K*K];
    float32_t Z_data[K * VECTOR_COUNT];
    float32_t Q_data[K * VECTOR_COUNT];
    float32_t R_data[VECTOR_COUNT * VECTOR_COUNT];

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
    
    arm_matrix_instance_f32 A_cmsis;
    arm_matrix_instance_f32 Z_cmsis;
    arm_matrix_instance_f32 Q_cmsis;
    arm_mat_init_f32(&A_cmsis, K, K, A_data);
    arm_mat_init_f32(&Z_cmsis, K, VECTOR_COUNT, Z_data);
    arm_mat_init_f32(&Q_cmsis, K, VECTOR_COUNT,  Q_data);


    for (uint32_t i = 0; i < VECTOR_COUNT; i++)
    {// the block power iteration without early stop
        arm_mat_mult_f32(&A_cmsis, &Q_cmsis, &Z_cmsis);
        economy_qr_mgs(Z_cmsis.pData, Q_cmsis.pData, R_data);
    }

    float32_t singular_values [VECTOR_COUNT];
    for (uint32_t idx = 0; idx< VECTOR_COUNT; idx++)
    {
        float32_t value = fabsf(R_data[idx*VECTOR_COUNT]);
        arm_sqrt_f32(value, &singular_values[idx]);
    }
   
    float32_t right_vecs_data[K * VECTOR_COUNT];
   
    float32_t left_vecs_data[(WIN_LENGTH-K) * VECTOR_COUNT];
  
      arm_matrix_instance_f32 right_vecs_cmsis;
    arm_matrix_instance_f32 left_vecs_cmsis;
        arm_mat_init_f32(&right_vecs_cmsis, K, VECTOR_COUNT, right_vecs_data);
    arm_mat_init_f32(&left_vecs_cmsis, (WIN_LENGTH-K), VECTOR_COUNT, left_vecs_data);
   
 
    arm_mat_trans_f32(&Q_cmsis,&right_vecs_cmsis);
    arm_mat_mult_f32(&A_cmsis,&Q_cmsis,&left_vecs_cmsis);
    for (uint16_t scaleIdx = 0; scaleIdx < VECTOR_COUNT; scaleIdx++)
    {  
        float32_t scale = singular_values[scaleIdx];
        for (uint16_t row; row<(WIN_LENGTH-K); row++)
        {
            left_vecs_cmsis.pData[row*VECTOR_COUNT+scaleIdx] /= scale;
        }

    }

    /*
      # V (right_vecs) comes from the columns of Q, so V^T is Q.T
        _, right_vecs = dsp.arm_mat_trans_f32(Q)  

        _, T1_inst = dsp.arm_mat_mult_f32(A_orig, Q)
        left_vecs = np.zeros(T1_inst.shape)
        
        for idx in range(len(inv_s)):
            scale = inv_s[idx]
            left_vecs[:,idx] = dsp.arm_scale_f32(T1_inst[:,idx],scale)

    TODO: 1. Implement reconstruction step
          2. Check if it work
          3. Implement grouping step
    */

    // Step 3: Grouping 
    // A. Estimate dominant frequencies in Acc
    
    // B. Estimate dominant frequencies of left-singular vectors (U)


    // Step 4. Reconstructing
    
    float32_t PPG_clean[WIN_LENGTH];
    uint16_t diagonal_counts[WIN_LENGTH];
    uint16_t counts_initialized = 0;

    // 1. Wipe out our 4KB 1D reconstruction buffer
    arm_fill_f32(0.0f, PPG_clean, WIN_LENGTH);

    // 2. Pre-calculate diagonal weights once at system boot (Saves CPU cycles)
    if (counts_initialized==0) {
        memset(diagonal_counts, 0, sizeof(uint16_t) * WIN_LENGTH);
        for (uint32_t row = 0; row < L; row++) {
            for (uint32_t col = 0; col < K; col++) {
                diagonal_counts[row + col]++;
            }
        }
        counts_initialized = 1;
    }

    // 3. The Main Reconstruction Loop
    for (uint32_t i = 0; i < VECTOR_COUNT; i++) {
        float32_t sigma = singular_values[i];
        if (sigma == 0.0f) continue;
        /*
        // --- Frequency Filter Guards ---
        if (U_dominant_freqs[i] > 5.0f || U_dominant_freqs[i] < 0.3f) continue;

        // --- FIXED: Motion Artifact Filter Guard ---
        bool is_motion_artifact = false;
        for (uint32_t a = 0; a < num_acc_freqs; a++) {
            float32_t difference = U_dominant_freqs[i] - ACC_dominant_freq_hz[a];
            if (difference < 0.2f && difference > -0.2f) {
                is_motion_artifact = true;
                break; // Signal matches movement, trigger flag and exit loop
            }
        }
        if (is_motion_artifact) continue; // Skip this whole component safely
        */
        // --- Fused Outer Product + Diagonal Averaging ---
        for (uint32_t row = 0; row < L; row++) {
            // TODO: Rewrite using left and right vectors
            // Fetch U[:, i]. U is stored flat in row-major layout
            float32_t u_val = Q_cmsis.pData[i * VECTOR_COUNT + row]; 
            
            // Premultiply by sigma outside the innermost loop to save 600 multiplications per row!
            float32_t scaled_u = sigma * u_val;

            for (uint32_t col = 0; col < K; col++) {
                // ADJUSTMENT: Fetch Vt[i, col]. 
                // Since Vt is the transpose of Q, Vt[i, col] is exactly equal to Q[col, i].
                // Q has a row width of VECTOR_COUNT, so we stride down 'col' rows to get column 'i'.
                float32_t vt_val = Q_cmsis.pData[i * VECTOR_COUNT + col];

                // Map 2D matrix indices directly to the 1D time-domain index
                uint32_t t_idx = row + col;

                // Accumulate the scalar value straight into your 1D target buffer
                PPG_clean[t_idx] += scaled_u * vt_val;
            }
        }
    }

    // 4. Final Diagonal Averaging Step (Normalization)
    for (uint32_t t = 0; t < WIN_LENGTH; t++) {
        if (diagonal_counts[t] > 0) {
            PPG_clean[t] /= (float32_t)diagonal_counts[t];
        }
    }
}

