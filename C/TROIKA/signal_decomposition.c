#include "signal_decomposition.h"
#include "TROIKA_config.h"
#include "arm_math.h" 
#include <stdlib.h>
#include <stdio.h>

// TODO: Describe step-by-step Python inplementation
void svd_simultaneous_power_iteration(const float32_t* Y, float32_t* U, float32_t* S, float32_t* Vt)
{
    float32_t epsilon=0.00001;

    float32_t A_data[K*K];
    float32_t Y_T[K*L];

    arm_matrix_instance_f32 Y_cmsis;
    arm_mat_init_f32(&Y_cmsis, K, L, (float32_t*)Y);
    arm_matrix_instance_f32 Y_T_cmsis;
    arm_mat_init_f32(&Y_T_cmsis, K, L, Y_T);
    arm_matrix_instance_f32 A_cmsis;
    arm_mat_init_f32(&A_cmsis, K, K, A_data);

    arm_mat_trans_f32(&Y_cmsis, &Y_T_cmsis);
    if (L>K)
    {
        arm_mat_mult_f32(&Y_T_cmsis, &Y_cmsis, &A_cmsis);
    }
    else
    {
        arm_mat_mult_f32(&Y_cmsis, &Y_T_cmsis, &A_cmsis);
    }
    
    float32_t Z_data[K * VECTOR_COUNT];
    float32_t Q_data[K * VECTOR_COUNT];
    float32_t R_data[VECTOR_COUNT * VECTOR_COUNT];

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
    

    arm_matrix_instance_f32 Z_cmsis;
    arm_matrix_instance_f32 Q_cmsis;
    arm_matrix_instance_f32 R_cmsis;
    
    arm_mat_init_f32(&Z_cmsis, K, VECTOR_COUNT, Z_data);
    arm_mat_init_f32(&Q_cmsis, K, VECTOR_COUNT,  Q_data);
    arm_mat_init_f32(&R_cmsis, VECTOR_COUNT, VECTOR_COUNT,  R_data);

    // Allocate memory buffers
    float32_t tau[K];       
    float32_t tmpA[VECTOR_COUNT];     
    float32_t tmpB[VECTOR_COUNT];
    arm_mat_qr_f32(&Q_cmsis,0.1,&R_cmsis,&Q_cmsis, tau, tmpA,tmpB);

    for (uint32_t i = 0; i < VECTOR_COUNT; i++)
    {// the block power iteration without early stop
        arm_mat_mult_f32(&A_cmsis, &Q_cmsis, &Z_cmsis);
        arm_mat_qr_f32(&Z_cmsis, 0.1,&R_cmsis,&Q_cmsis, tau, tmpA, tmpB);
    }


    for (uint32_t idx = 0; idx< VECTOR_COUNT; idx++)
    {
        float32_t value = fabsf(R_data[idx * VECTOR_COUNT + idx]);
        arm_sqrt_f32(value, &S[idx]);
    }

    //TODO: Check size of the results, maybe here we have missmach
    arm_matrix_instance_f32 Vt_cmsis;
    arm_mat_init_f32(&Vt_cmsis, VECTOR_COUNT, K, (float32_t*)Vt);
    arm_matrix_instance_f32 U_cmsis;
    arm_mat_init_f32(&U_cmsis, L, VECTOR_COUNT, (float32_t*)U);

    arm_mat_trans_f32(&Q_cmsis,&Vt_cmsis);

    arm_mat_mult_f32(&A_cmsis,&Q_cmsis,&U_cmsis);

   // Normalize columns of U by singular values
    for (uint32_t i = 0; i < L; i++)
    {
        for (uint32_t j = 0; j < VECTOR_COUNT; j++)
        {
            if (S[j] > 1e-6f)
            {
                U[i * VECTOR_COUNT + j] /= S[j];
            }
            else
            {
                U[i * VECTOR_COUNT + j] = 0.0f;
            }
        }
    }
}
   


void troika_step2_signal_decomposition (const float32_t* PPG_in, const float32_t* ACC_magnitude, float32_t* PPG_decomposed)
{
    float32_t Y[L*K];
    for (uint32_t i = 0; i < L; i++)
    {
        memcpy(&Y[i*K], &PPG_in[i], K);
    } 
    // SVD
    float32_t right_vecs_data[K * VECTOR_COUNT];
    float32_t left_vecs_data[L * VECTOR_COUNT];
    float32_t singular_values [VECTOR_COUNT];

    arm_matrix_instance_f32 right_vecs_cmsis;
    arm_matrix_instance_f32 left_vecs_cmsis;
    arm_mat_init_f32(&right_vecs_cmsis, VECTOR_COUNT, K, right_vecs_data);
    arm_mat_init_f32(&left_vecs_cmsis, L, VECTOR_COUNT, left_vecs_data);
   
    svd_simultaneous_power_iteration(Y, right_vecs_data, singular_values, left_vecs_data);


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
    arm_cmplx_mag_f32 (fft_output_complex, FFT_magnitudes_acc,N_FFT);
    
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


    // B. Estimate dominant frequencies of left-singular vectors and remove ACC magnitudes
  
    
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

