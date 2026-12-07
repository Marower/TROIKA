#include "signal_decomposition.h"
#include "TROIKA_config.h"
#include "arm_math.h" 
#include <stdlib.h>
#include <math.h>
#include <stdbool.h>
#include <stdio.h>
#include "TROIKA.h"

/**
 * @brief Computes V^T = U^T * Y^T (VECTOR_COUNT x K) directly from U (L x VECTOR_COUNT)
 *        and 1D PPG signal without materializing Y or Y^T.
 *
 * @param[in]  U        Row-major left singular vectors matrix of size L x VECTOR_COUNT.
 * @param[in]  ppg      Input PPG signal of length at least (L + K - 1).
 * @param[out] Vt_data  Row-major output matrix of size VECTOR_COUNT x K.
 */
void compute_Vt_from_U_and_ppg(const float32_t* U, const float32_t* ppg, float32_t* Vt_data)
{
    float32_t u_col[L];

    for (uint32_t i = 0; i < VECTOR_COUNT; i++) {
        // Extract column i of U (length L) into contiguous buffer
        for (uint32_t r = 0; r < L; r++) {
            u_col[r] = U[r * VECTOR_COUNT + i];
        }

        float32_t* vt_row = &Vt_data[i * K];
        for (uint32_t c = 0; c < K; c++) {
            arm_dot_prod_f32(u_col, &ppg[c], L, &vt_row[c]);
        }
    }
}

/**
 * @brief Checks if a CMSIS-DSP matrix contains any NaN or Inf values.
 * @param pMatrix Pointer to the ARM matrix instance to inspect
 * @param name Debug string identifier
 * @return true if valid, false if NaN or Inf is found
 */
bool validate_matrix(const arm_matrix_instance_f32* pMatrix, const char* name) {
    uint32_t total_elements = (uint32_t)pMatrix->numRows * (uint32_t)pMatrix->numCols;
    for (uint32_t i = 0; i < total_elements; i++) {
        if (isnan(pMatrix->pData[i]) || isinf(pMatrix->pData[i])) {
            printf("[ERROR] %s contains NaN or Inf at linear index %u!\n", name, i);
            return false;
        }
    }
    return true;
}

/**
 * @brief Populates symmetric L x L matrix A = Y * Y^T from a 1D signal
 *        for a Hankel trajectory matrix Y (L rows x K columns),
 *        where Y(r, c) = signal[r + c].
 *
 * @param[in]  signal   Input buffer of length at least (L + K - 1).
 * @param[in]  L        Embedding window length (rows of Y, dimension of A).
 * @param[in]  K        Number of lagged columns in Y.
 * @param[out] A_data   Row-major output buffer of size L * L.
 */
void build_cov_matrix_A_from_ppg(const float32_t* signal,
                                 float32_t* A_data)
{
    if ((signal == NULL) || (A_data == NULL) || (L == 0U) || (K == 0U)) {
        return;
    }

    for (uint32_t i = 0U; i < L; i++) {
        const float32_t* row_i = &signal[i];
        float32_t* a_row_i = &A_data[i * L];

        for (uint32_t j = i; j < L; j++) {
            float32_t dot = 0.0f;
            arm_dot_prod_f32(row_i, &signal[j], K, &dot);

            a_row_i[j] = dot;
            if (j != i) {
                A_data[j * L + i] = dot;
            }
        }
    }
}

void svd_simultaneous_power_iteration(const float32_t* Y, float32_t* U, float32_t* S, float32_t* Vt)
{
    float32_t A_data[L * L];
    //float32_t Y_T_data[L * K];

   // arm_matrix_instance_f32 Y_cmsis;
   // arm_matrix_instance_f32 Y_T_cmsis;
    arm_matrix_instance_f32 A_cmsis;

    // Y is L x K, Y_T is K x L
   // arm_mat_init_f32(&Y_cmsis, K, L, (float32_t*)Y);
   // arm_mat_init_f32(&Y_T_cmsis, L, K, Y_T_data);
    build_cov_matrix_A_from_ppg(Y, A_data);

    arm_mat_init_f32(&A_cmsis, L, L, A_data);

   // arm_mat_trans_f32(&Y_cmsis, &Y_T_cmsis);
    /*if (!validate_matrix(&Y_cmsis, "A_cmsis")) {
    // Handle error / break early
    }
     if (!validate_matrix(&Y_T_cmsis, "A_cmsis")) {
    // Handle error / break early
    }*/
    // Form symmetric covariance matrix A = Y^T * Y (K x K)
    /*if (L<=K)
    {
        arm_mat_mult_f32(&Y_T_cmsis, &Y_cmsis, &A_cmsis);
    }
    else
    {
        arm_mat_mult_f32(&Y_cmsis, &Y_T_cmsis, &A_cmsis);
    }*/


    // Buffers for QR decomposition
    float32_t Z_data[L * VECTOR_COUNT];
    float32_t Q_data[L * L]; 
    float32_t R_data[L * VECTOR_COUNT];

    // Set sead
    srand(42);
    // TODO: Evaluate impact of sead on accuracy
    // Initialize Q with uniform random values
    for (uint32_t i = 0; i < (L * L); i++) {
        Q_data[i] = (float32_t)rand() / (float32_t)RAND_MAX;
    }
    for (uint32_t i = 0; i < (L * VECTOR_COUNT); i++) {
        R_data[i] = (float32_t)rand() / (float32_t)RAND_MAX;
    }
    arm_matrix_instance_f32 Z_cmsis;
    arm_matrix_instance_f32 Q_cmsis;
    arm_matrix_instance_f32 R_cmsis;

    arm_mat_init_f32(&Z_cmsis, L, VECTOR_COUNT, Z_data);
    arm_mat_init_f32(&Q_cmsis, L, L, Q_data); 
    arm_mat_init_f32(&R_cmsis, L, VECTOR_COUNT, R_data);

    // Scratch buffers for arm_mat_qr_f32
    float32_t tau[L];       
    float32_t tmpA[L];     
    float32_t tmpB[L];

    // Initial QR decomposition to ensure Q is orthogonal from the start
    {//Copy is neccessery to keep origina Q matrix, {} provide scope and prevent store copy in memory
    float32_t Q_init_copy[L * L];
    arm_matrix_instance_f32 Q_init_mat;
    arm_mat_init_f32(&Q_init_mat, L, L, Q_init_copy);
    memcpy(Q_init_copy, Q_data, sizeof(Q_data));
    arm_mat_qr_f32(&Q_init_mat, 1e-6f, &R_cmsis, &Q_cmsis, tau, tmpA, tmpB);
    }
    // 1. Declare a dedicated buffer for the truncated sub-matrix Q
    float32_t Q_sub_data[L * VECTOR_COUNT];
    arm_matrix_instance_f32 Q_sub;
    arm_mat_init_f32(&Q_sub, L, VECTOR_COUNT, Q_sub_data);

    // 2. Inside the power iteration loop:
    for (uint32_t iter = 0; iter < SSA_iterations; iter++) 
    {
        // Extract first VECTOR_COUNT columns from the K x K matrix Q_data into packed Q_sub_data
        for (uint32_t r = 0; r < L; r++) {
            for (uint32_t c = 0; c < VECTOR_COUNT; c++) {
                Q_sub_data[r * VECTOR_COUNT + c] = Q_data[r * L + c]; // Notice stride L vs VECTOR_COUNT!
            }
        }
        // Z = A * Q_sub 
        arm_mat_mult_f32(&A_cmsis, &Q_sub, &Z_cmsis);
        
        // Execute QR: Q_cmsis receives full K x K result safely into Q_data
        arm_mat_qr_f32(&Z_cmsis, 1e-6f, &R_cmsis, &Q_cmsis, tau, tmpA, tmpB);
    }

    for (uint32_t idx = 0; idx < VECTOR_COUNT; idx++)
    {
        float32_t val = fabsf(R_data[idx * VECTOR_COUNT + idx]);
        arm_sqrt_f32(val, &S[idx]);
    }
    // Output V^T Matrix (VECTOR_COUNT x K):
    // Transpose top VECTOR_COUNT columns of Q (or first VECTOR_COUNT rows of Q^T)
    arm_matrix_instance_f32 Vt_cmsis;
    arm_mat_init_f32(&Vt_cmsis, VECTOR_COUNT, K, Vt);
  

    // Compute U = Y * V * S^-1 
    // Matrix dimensions: U (L x VECTOR_COUNT) = Y (L x K) * Q_sub (K x VECTOR_COUNT)
    arm_matrix_instance_f32 U_cmsis;
    arm_mat_init_f32(&U_cmsis, L, VECTOR_COUNT, U);
if (L<K)
{
    for (uint32_t r = 0; r < L; r++) {
        for (uint32_t c = 0; c < VECTOR_COUNT; c++) {
            U[r * VECTOR_COUNT + c] = Q_data[r * L + c]; // Notice stride L vs VECTOR_COUNT!
        }
    }
  
    arm_matrix_instance_f32 U_T_cmsis;
    float32_t U_T_data[VECTOR_COUNT*L];
    arm_mat_init_f32(&U_T_cmsis, VECTOR_COUNT, L, U_T_data);

    arm_mat_trans_f32(&U_cmsis, &U_T_cmsis);
    //arm_mat_mult_f32(&U_T_cmsis,&Y_T_cmsis,&Vt_cmsis);
    compute_Vt_from_U_and_ppg(U_T_data, Y, Vt);
    // Normalize each column j of U by its corresponding singular value S[j]
    
   for (uint32_t i = 0; i < VECTOR_COUNT; i++)
    {
        // Calculate offset to the start of row i
        uint32_t row_offset = i * K;
        
        if (S[i] > 1e-6f)
        {
            float inv_s = 1.0f / S[i];
            // Using CMSIS-DSP Vector Scale for hardware acceleration
            arm_scale_f32(&Vt[row_offset], inv_s, &Vt[row_offset], K);
        }
        else
        {
            // Set row to 0 if singular value is below numerical threshold
            // Using CMSIS-DSP arm_fill_f32 or memset
            arm_fill_f32(0.0f, &Vt[row_offset], K);
        }
    }
   
}
else
{
    arm_mat_trans_f32(&Q_sub, &Vt_cmsis);
    //arm_mat_mult_f32(&Y_cmsis, &Q_sub, &U_cmsis);

    for (uint32_t j = 0; j < VECTOR_COUNT; j++)
    {
        if (S[j] > 1e-6f)
        {
            float inv_s = 1.0f / S[j];
            for (uint32_t i = 0; i < L; i++)
            {
                U[i * VECTOR_COUNT + j] *= inv_s;
            }
        }
        else
        {
            for (uint32_t i = 0; i < L; i++)
            {
                U[i * VECTOR_COUNT + j] = 0.0f;
            }
        }
    }
}

}
   


void troika_step2_signal_decomposition (const float32_t* PPG_in, const float32_t* ACC_magnitude, float32_t previous_HR_freq, float32_t* PPG_decomposed)
{
  
    /*float32_t Y[K * L];
    // Create Hankel matrix, 
    for (uint32_t row = 0; row < K; row++)
    {
        memcpy(&Y[row * L], &PPG_in[row], L * sizeof(float32_t));
    }*/
     // SVD
    float32_t right_vecs_data[K * VECTOR_COUNT];
    float32_t left_vecs_data[L * VECTOR_COUNT];
    float32_t singular_values [VECTOR_COUNT];

    arm_matrix_instance_f32 right_vecs_cmsis;
    arm_matrix_instance_f32 left_vecs_cmsis;
    arm_mat_init_f32(&right_vecs_cmsis, VECTOR_COUNT, K, right_vecs_data);
    arm_mat_init_f32(&left_vecs_cmsis, L, VECTOR_COUNT, left_vecs_data);
   
    svd_simultaneous_power_iteration(PPG_in, left_vecs_data, singular_values, right_vecs_data);

    // Step 3: Grouping 
    // A. Estimate dominant frequencies in Acc

    float* padded_signal = (float*)calloc(N_FFT, sizeof(float)); // calloc zeroes out memory automatically
    memcpy(padded_signal, ACC_magnitude, 1000 * sizeof(float));
    
    float32_t fft_output_complex[N_FFT*2];

    arm_rfft_fast_instance_f32 rfft_instance;
    arm_status status = arm_rfft_fast_init_f32(&rfft_instance, N_FFT);

    if (status == ARM_MATH_SUCCESS) {
         arm_rfft_fast_f32(&rfft_instance, padded_signal, fft_output_complex, 0);
    }
    free(padded_signal);
    float32_t FFT_magnitudes_acc[N_FFT*2];
    arm_cmplx_mag_f32 (fft_output_complex, FFT_magnitudes_acc,N_FFT);
    
    uint32_t idx_low = round((acc_low_freq * N_FFT) / SAMPLE_RATE);
    uint32_t idx_high = round((acc_high_freq * N_FFT) / SAMPLE_RATE);    
    int16_t slice_length = idx_high - idx_low;

    float32_t mean_val;
    float32_t std_val;

    arm_mean_f32(&FFT_magnitudes_acc[idx_low], slice_length, &mean_val);
    arm_std_f32(&FFT_magnitudes_acc[idx_low],  slice_length, &std_val);
    
    float32_t acc_peaks_freq [max_acc_peaks];
    uint8_t peaks_finded = 0;
    int16_t last_peak = -2;
    float32_t  dynamic_height_threshold = mean_val + (0.7f * std_val);
    for (int16_t i = 1; i<slice_length; i++)
    {
        if ((FFT_magnitudes_acc[idx_low+i-1]<FFT_magnitudes_acc[idx_low+i]) && (FFT_magnitudes_acc[idx_low+i]>FFT_magnitudes_acc[idx_low+i+1]))
        {
            if (FFT_magnitudes_acc[idx_low+i]>dynamic_height_threshold)
            {
                if (i>(last_peak+3))
                {
                    float32_t acc_peak_freq = (((float32_t)(idx_low + i) * SAMPLE_RATE) / N_FFT);
                    if (fabsf (previous_HR_freq-acc_peak_freq)>freq_tollerance)
                    {
                        acc_peaks_freq[peaks_finded] = acc_peak_freq;
                        peaks_finded++;
                        last_peak = i;
                    }

                }
            }
        }
        if (max_acc_peaks == peaks_finded)
        {
            break;
        }
    }
// B. Estimate dominant frequencies of left-singular vectors (U columns)
 

    for (uint16_t i = 0; i < VECTOR_COUNT; i++)
    {
        
        float* padded_signal = (float*)calloc(N_FFT, sizeof(float)); // calloc zeroes out memory automatically

        // Extract non-contiguous column i from row-major U matrix into 1D array
        for (uint32_t row = 0; row < L; row++) {
            // Hanning window smooths the edges to 0 so the padding transition is seamless
            float32_t window = 0.5f * (1.0f - cosf((2.0f * M_PI * row) / (float32_t)(L - 1)));

            padded_signal[row] = left_vecs_data[row * VECTOR_COUNT + i]* window;
        }
      
        float32_t fft_output_complex[N_FFT];

        arm_rfft_fast_f32(&rfft_instance, padded_signal, fft_output_complex, 0);
        free(padded_signal);
       
        float32_t FFT_magnitudes_U [N_FFT*2];
        arm_cmplx_mag_f32 (fft_output_complex, FFT_magnitudes_U,N_FFT*2);
        float32_t peak_value;
        uint32_t peak_index;
        arm_max_f32(FFT_magnitudes_U,N_FFT/2,&peak_value, &peak_index);
        float32_t U_dominant_frequency_hz = ((float32_t)peak_index * SAMPLE_RATE) / N_FFT;
     // --- Grouping rules ---
     
        if (U_dominant_frequency_hz > ppg_high_freq)
            singular_values[i] = 0;
        if (U_dominant_frequency_hz < ppg_low_freq)
            singular_values[i] = 0;
        for (uint16_t p_idx = 0; p_idx < peaks_finded; p_idx++)
        {
            if (fabsf(U_dominant_frequency_hz-acc_peaks_freq[p_idx])<freq_tollerance)
            {
                if (previous_HR_freq>0)
                {
                    singular_values[i] = 0;
                }
                else
                {
                    singular_values[i]  *= 0.2f; //We don't know where HR is...
                }
                break;
            }
        }
    }
            
    // Step 4. Reconstructing
    // 1. Wipe out our 4KB 1D reconstruction buffer
    arm_fill_f32(0.0f, PPG_decomposed, WIN_LENGTH);

    for (uint32_t i = 0; i < VECTOR_COUNT; i++) 
    {
        if (singular_values[i] <= 0.1f) continue;

        for (uint32_t row = 0; row < L; row++) {
            float32_t scaled_u =  left_vecs_cmsis.pData[(row * VECTOR_COUNT) + i] * singular_values[i];
            for (uint32_t col = 0; col <K; col++) {
                PPG_decomposed[row + col] += scaled_u * right_vecs_cmsis.pData[(i * K) + col];
            }
        }
    }

    // 2. Anti-Diagonal Normalization (Universal: works for L >= K and L < K)
    uint32_t min_dim = (L < K) ? L : K;
    uint32_t max_dim = (L > K) ? L : K;

    for (uint32_t t = 0; t < WIN_LENGTH; t++) {
        uint32_t count;
        
        if (t < min_dim - 1) {
            // Ramp up region
            count = t + 1;
        } else if (t < max_dim) {
            // Flat plateau region (maximum overlap)
            count = min_dim;
        } else {
            // Ramp down region
            count = WIN_LENGTH - t; // where WIN_LENGTH = L + K - 1
        }
        
        PPG_decomposed[t] /= (float32_t)count;
    }
    //save_signal_to_csv("ppg_reconstructed.csv", PPG_decomposed, WIN_LENGTH);
   
}

