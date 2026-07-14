#include "signal_decomposition.h"
#include "TROIKA_config.h"
#include "arm_math.h" 
#include <stdlib.h>
#include <stdio.h>

// TODO: return to implementation from python

void hankel_LxK_mult_fast(const float32_t *pInput, 
                              const arm_matrix_instance_f32 *pQ, 
                              arm_matrix_instance_f32 *pOut) 
{
    uint16_t q_cols = pQ->numCols;
    float32_t *pQ_data = pQ->pData;
    float32_t *pOut_data = pOut->pData;

    // Loop over the L rows of the Hankel matrix
    for (uint16_t i = 0; i < L; i++) {
        
        // Optimization: Create a pointer to the start of the current Hankel row.
        // For a Hankel matrix, row 'i' is just a shifting window into the input signal.
        const float32_t *pInput_row = &pInput[i];
        
        // Loop over each column of the Q matrix
        for (uint16_t j = 0; j < q_cols; j++) {
            float32_t sum = 0.0f;
            
            // Pointer to the top of column 'j' in matrix Q
            float32_t *pQ_col = &pQ_data[j];

            // Unrolled or fast dot product over the 100 elements
            for (uint16_t k = 0; k < K; k++) {
                // pInput_row[k] reads input[i + k]
                // pQ_col[k * q_cols] jumps down rows in column j
                sum += pInput_row[k] * pQ_col[k * q_cols];
            }

            // Save directly to the output matrix
            pOut_data[i * q_cols + j] = sum;
        }
    }
}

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

void economy_qr_mgs(const float32_t* Z, float32_t* Q, float32_t* R) {
    // Z: Input matrix of shape (K x VECTOR_COUNT) - read only
    // Q: Output matrix of shape (K x VECTOR_COUNT)
    // R: Output matrix of shape (VECTOR_COUNT x VECTOR_COUNT)

    // Step 1: Pre-copy the input matrix Z into the output matrix Q.
    // In MGS, we progressively orthogonalize the columns of our target matrix.
    for (uint32_t r = 0; r < K; r++) {
        for (uint32_t c = 0; c < VECTOR_COUNT; c++) {
            Q[r * VECTOR_COUNT + c] = Z[r * VECTOR_COUNT + c];
        }
    }

    for (uint32_t i = 0; i < VECTOR_COUNT; i++) {
        // Step 2: Compute the norm of the i-th column of Q (which is already modified)
        float32_t norm_sq = 0.0f;
        for (uint32_t r = 0; r < K; r++) {
            float32_t val = Q[r * VECTOR_COUNT + i];
            norm_sq += val * val;
        }
        
        float32_t norm;
        arm_sqrt_f32(norm_sq, &norm);
        R[i * VECTOR_COUNT + i] = norm;

        // Step 3: Normalize the i-th column of Q in place
        if (norm > 1e-9f) {
            float32_t inv_norm = 1.0f / norm;
            for (uint32_t r = 0; r < K; r++) {
                Q[r * VECTOR_COUNT + i] *= inv_norm;
            }
        } else {
            // Handle rank-deficient column safely
            for (uint32_t r = 0; r < K; r++) {
                Q[r * VECTOR_COUNT + i] = 0.0f;
            }
            R[i * VECTOR_COUNT + i] = 0.0f;
            continue; // Skip projection since this direction has collapsed
        }

        // Step 4: Project the newly orthogonalized column i onto all remaining columns j
        for (uint32_t j = i + 1; j < VECTOR_COUNT; j++) {
            float32_t dot = 0.0f;
            // Compute dot product of Q[:, i] and the current state of Q[:, j]
            for (uint32_t r = 0; r < K; r++) {
                dot += Q[r * VECTOR_COUNT + i] * Q[r * VECTOR_COUNT + j];
            }
            R[i * VECTOR_COUNT + j] = dot;

            // Subtract the projection: Q[:, j] = Q[:, j] - R[i, j] * Q[:, i]
            for (uint32_t r = 0; r < K; r++) {
                Q[r * VECTOR_COUNT + j] -= dot * Q[r * VECTOR_COUNT + i];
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

    economy_qr_mgs(Q_data, Z_data, R_data);
    arm_copy_f32(Z_data, Q_data, K * VECTOR_COUNT);
    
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
        float32_t value = fabsf(R_data[idx * VECTOR_COUNT + idx]);
        arm_sqrt_f32(value, &singular_values[idx]);
    }
   
    float32_t right_vecs_data[K * VECTOR_COUNT];
    float32_t left_vecs_data[L * VECTOR_COUNT];
  
    arm_matrix_instance_f32 right_vecs_cmsis;
    arm_matrix_instance_f32 left_vecs_cmsis;
    arm_mat_init_f32(&right_vecs_cmsis, VECTOR_COUNT, K, right_vecs_data);
    arm_mat_init_f32(&left_vecs_cmsis, L, VECTOR_COUNT, left_vecs_data);
   
 
    arm_mat_trans_f32(&Q_cmsis,&right_vecs_cmsis);
    hankel_LxK_mult_fast(&PPG_in,&Q_cmsis,&left_vecs_cmsis);

    // Step 3: Grouping 
    // A. Estimate dominant frequencies in Acc

    float* padded_signal = (float*)calloc(N_FFT, sizeof(float)); // calloc zeroes out memory automatically
    memcpy(padded_signal, ACC_magnitude, 1000 * sizeof(float));
    
    float32_t fft_output_complex[N_FFT];

    arm_rfft_fast_instance_f32 rfft_instance;
    arm_status status = arm_rfft_fast_init_f32(&rfft_instance, N_FFT);

    if (status == ARM_MATH_SUCCESS) {
         arm_rfft_fast_f32(&rfft_instance, padded_signal, fft_output_complex, 0);
    }
    free(padded_signal);
    float32_t FFT_magnitudes_acc[N_FFT/2];
    arm_cmplx_mag_f32 (&fft_output_complex, &FFT_magnitudes_acc,N_FFT);
    
    uint32_t idx_low = round((acc_low_freq * N_FFT) / SAMPLE_RATE);
    uint32_t idx_high = round((acc_high_freq * N_FFT) / SAMPLE_RATE);    
    uint32_t slice_length = idx_high - idx_low;

    float32_t mean_val;
    float32_t std_val;

    arm_mean_f32(&FFT_magnitudes_acc[idx_low], slice_length, &mean_val);
    arm_std_f32(&FFT_magnitudes_acc[idx_low],  slice_length, &std_val);
    
    float32_t acc_peaks_freq [max_acc_peaks];
    uint8_t peaks_finded = 0;
    int16_t last_peak = -2;
    float32_t  dynamic_height_threshold = mean_val + (0.7f * std_val);
    for (uint16_t i = 1; i<slice_length; i++)
    {
        if ((FFT_magnitudes_acc[idx_low+i-1]<FFT_magnitudes_acc[idx_low+i]) && (FFT_magnitudes_acc[idx_low+i]>FFT_magnitudes_acc[idx_low+i+1]))
        {
            if (FFT_magnitudes_acc[idx_low+i]>dynamic_height_threshold)
            {
                if (i>(last_peak+3))
                {
                    acc_peaks_freq[peaks_finded] = (((float32_t)(idx_low + i) * SAMPLE_RATE) / N_FFT);
                    peaks_finded++;
                    last_peak = i;
                }
            }
        }
    }
    //TODO: Implement HR freq protection
    // B. Estimate dominant frequencies of left-singular vectors (U)
  
    // Step 4. Reconstructing
    
    uint16_t diagonal_counts[WIN_LENGTH] ={0};
    uint16_t counts_initialized = 0;

    // 1. Wipe out our 4KB 1D reconstruction buffer
    arm_fill_f32(0.0f, PPG_decomposed, WIN_LENGTH);

    //  The Main Reconstruction Loop

    for (uint32_t i = 0; i < VECTOR_COUNT; i++) 
    {
        float32_t sigma = singular_values[i];
        if (sigma <= 1e-6f) continue; 
        
        // --- Grouping rules ---

        // Fused Outer Product into X_clean
        for (uint32_t row = 0; row < L; row++) {
            //float32_t scaled_u = sigma * left_vecs_cmsis.pData[(row*VECTOR_COUNT) + i];//repeated divide and mutiplication  
            float32_t scaled_u = left_vecs_cmsis.pData[(row*VECTOR_COUNT) + i]; 
            for (uint32_t col = 0; col < K; col++) {
                float32_t vt_val = right_vecs_cmsis.pData[(i * K) + col];
                
                // Row-major index for our L x K matrix
                uint32_t mat_idx = row + col; 
                
                // Accumulate the outer product component
                PPG_decomposed[mat_idx] += scaled_u * vt_val;
                diagonal_counts[mat_idx]++;
            }
        }
    }

    // 4. Final Diagonal Averaging Step (Normalization)
    for (uint32_t t = 0; t < WIN_LENGTH; t++) {
        if (diagonal_counts[t] > 0) {
            diagonal_counts[t] /= VECTOR_COUNT;
            PPG_decomposed[t] /= (float32_t)diagonal_counts[t];
        }
    }
}

