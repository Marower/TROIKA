#include "signal_decomposition.h"
#include "TROIKA_config.h"
#include "TROIKA.h"
#include "arm_math.h"
#include <math.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef PI_F32
#define PI_F32 3.14159265358979323846f
#endif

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
    if ((U == NULL) || (ppg == NULL) || (Vt_data == NULL) ||
        (L == 0U) || (K == 0U) || (VECTOR_COUNT == 0U)) {
        return;
    }

    float32_t u_col[L];

    for (uint32_t i = 0U; i < VECTOR_COUNT; i++) {
        for (uint32_t r = 0U; r < L; r++) {
            u_col[r] = U[r * VECTOR_COUNT + i];
        }

        float32_t* vt_row = &Vt_data[i * K];
        for (uint32_t c = 0U; c < K; c++) {
            arm_dot_prod_f32(u_col, &ppg[c], L, &vt_row[c]);
        }
    }
}

/**
 * @brief Checks if a CMSIS-DSP matrix contains any NaN or Inf values.
 */
bool validate_matrix(const arm_matrix_instance_f32* pMatrix, const char* name)
{
    if ((pMatrix == NULL) || (pMatrix->pData == NULL)) {
        printf("[ERROR] %s is NULL!\n", (name != NULL) ? name : "matrix");
        return false;
    }

    uint32_t total_elements = (uint32_t)pMatrix->numRows * (uint32_t)pMatrix->numCols;
    for (uint32_t i = 0U; i < total_elements; i++) {
        if (isnan(pMatrix->pData[i]) || isinf(pMatrix->pData[i])) {
            printf("[ERROR] %s contains NaN or Inf at linear index %u!\n",
                   (name != NULL) ? name : "matrix", (unsigned int)i);
            return false;
        }
    }
    return true;
}

/**
 * @brief Populates symmetric L x L matrix A = Y * Y^T from a 1D signal
 *        for a Hankel trajectory matrix Y (L rows x K columns),
 *        where Y(r, c) = signal[r + c].
 */
void build_cov_matrix_A_from_ppg(const float32_t* signal, float32_t* A_data)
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
    if ((Y == NULL) || (U == NULL) || (S == NULL) || (Vt == NULL) ||
        (L == 0U) || (K == 0U) || (VECTOR_COUNT == 0U) || (VECTOR_COUNT > L)) {
        return;
    }

    float32_t A_data[L * L];
    build_cov_matrix_A_from_ppg(Y, A_data);

    arm_matrix_instance_f32 A_cmsis;
    arm_mat_init_f32(&A_cmsis, (uint16_t)L, (uint16_t)L, A_data);

    float32_t Z_data[L * VECTOR_COUNT];
    float32_t Q_data[L * L];
    float32_t R_data[L * VECTOR_COUNT];

    srand(42U);
    for (uint32_t i = 0U; i < (L * L); i++) {
        Q_data[i] = (float32_t)rand() / (float32_t)RAND_MAX;
    }
    for (uint32_t i = 0U; i < (L * VECTOR_COUNT); i++) {
        R_data[i] = (float32_t)rand() / (float32_t)RAND_MAX;
    }

    arm_matrix_instance_f32 Z_cmsis;
    arm_matrix_instance_f32 Q_cmsis;
    arm_matrix_instance_f32 R_cmsis;

    arm_mat_init_f32(&Z_cmsis, (uint16_t)L, (uint16_t)VECTOR_COUNT, Z_data);
    arm_mat_init_f32(&Q_cmsis, (uint16_t)L, (uint16_t)L, Q_data);
    arm_mat_init_f32(&R_cmsis, (uint16_t)L, (uint16_t)VECTOR_COUNT, R_data);

    float32_t tau[L];
    float32_t tmpA[L];
    float32_t tmpB[L];

    {
        float32_t Q_init_copy[L * L];
        float32_t R_init_data[L * L];
        arm_matrix_instance_f32 Q_init_mat;
        arm_matrix_instance_f32 R_init_mat;

        arm_mat_init_f32(&Q_init_mat, (uint16_t)L, (uint16_t)L, Q_init_copy);
        arm_mat_init_f32(&R_init_mat, (uint16_t)L, (uint16_t)L, R_init_data);
        memcpy(Q_init_copy, Q_data, sizeof(Q_init_copy));
        arm_mat_qr_f32(&Q_init_mat, 1e-6f, &R_init_mat, &Q_cmsis, tau, tmpA, tmpB);
    }

    float32_t Q_sub_data[L * VECTOR_COUNT];
    arm_matrix_instance_f32 Q_sub;
    arm_mat_init_f32(&Q_sub, (uint16_t)L, (uint16_t)VECTOR_COUNT, Q_sub_data);

    for (uint32_t iter = 0U; iter < SSA_iterations; iter++) {
        for (uint32_t r = 0U; r < L; r++) {
            for (uint32_t c = 0U; c < VECTOR_COUNT; c++) {
                Q_sub_data[r * VECTOR_COUNT + c] = Q_data[r * L + c];
            }
        }

        arm_mat_mult_f32(&A_cmsis, &Q_sub, &Z_cmsis);
        arm_mat_qr_f32(&Z_cmsis, 1e-6f, &R_cmsis, &Q_cmsis, tau, tmpA, tmpB);
    }

    for (uint32_t idx = 0U; idx < VECTOR_COUNT; idx++) {
        float32_t val = fabsf(R_data[idx * VECTOR_COUNT + idx]);
        arm_sqrt_f32(val, &S[idx]);
    }

    arm_matrix_instance_f32 Vt_cmsis;
    arm_mat_init_f32(&Vt_cmsis, (uint16_t)VECTOR_COUNT, (uint16_t)K, Vt);

    arm_matrix_instance_f32 U_cmsis;
    arm_mat_init_f32(&U_cmsis, (uint16_t)L, (uint16_t)VECTOR_COUNT, U);

    if (L < K) {
        for (uint32_t r = 0U; r < L; r++) {
            for (uint32_t c = 0U; c < VECTOR_COUNT; c++) {
                U[r * VECTOR_COUNT + c] = Q_data[r * L + c];
            }
        }

        arm_matrix_instance_f32 U_T_cmsis;
        float32_t U_T_data[VECTOR_COUNT * L];
        arm_mat_init_f32(&U_T_cmsis, (uint16_t)VECTOR_COUNT, (uint16_t)L, U_T_data);
        arm_mat_trans_f32(&U_cmsis, &U_T_cmsis);

        compute_Vt_from_U_and_ppg(U_T_data, Y, Vt);

        for (uint32_t i = 0U; i < VECTOR_COUNT; i++) {
            uint32_t row_offset = i * K;
            if (S[i] > 1e-6f) {
                float32_t inv_s = 1.0f / S[i];
                arm_scale_f32(&Vt[row_offset], inv_s, &Vt[row_offset], K);
            } else {
                arm_fill_f32(0.0f, &Vt[row_offset], K);
            }
        }
    } else {
        arm_mat_trans_f32(&Q_sub, &Vt_cmsis);

        for (uint32_t j = 0U; j < VECTOR_COUNT; j++) {
            if (S[j] > 1e-6f) {
                float32_t inv_s = 1.0f / S[j];
                for (uint32_t i = 0U; i < L; i++) {
                    U[i * VECTOR_COUNT + j] *= inv_s;
                }
            } else {
                for (uint32_t i = 0U; i < L; i++) {
                    U[i * VECTOR_COUNT + j] = 0.0f;
                }
            }
        }
    }
}

void troika_step2_signal_decomposition(const float32_t* PPG_in,
                                       const float32_t* ACC_magnitude,
                                       float32_t previous_HR_freq,
                                       float32_t* PPG_decomposed)
{
    if ((PPG_in == NULL) || (ACC_magnitude == NULL) || (PPG_decomposed == NULL) ||
        (L == 0U) || (K == 0U) || (VECTOR_COUNT == 0U) || (WIN_LENGTH == 0U) ||
        (N_FFT == 0U) || (SAMPLE_RATE <= 0.0f)) {
        return;
    }

    float32_t right_vecs_data[K * VECTOR_COUNT];
    float32_t left_vecs_data[L * VECTOR_COUNT];
    float32_t singular_values[VECTOR_COUNT];

    arm_matrix_instance_f32 right_vecs_cmsis;
    arm_matrix_instance_f32 left_vecs_cmsis;
    arm_mat_init_f32(&right_vecs_cmsis, (uint16_t)VECTOR_COUNT, (uint16_t)K, right_vecs_data);
    arm_mat_init_f32(&left_vecs_cmsis, (uint16_t)L, (uint16_t)VECTOR_COUNT, left_vecs_data);

    svd_simultaneous_power_iteration(PPG_in, left_vecs_data, singular_values, right_vecs_data);

    /* Step 3A: Estimate dominant frequencies in ACC */
    float32_t padded_signal[N_FFT];
    arm_fill_f32(0.0f, padded_signal, N_FFT);

    uint32_t acc_copy_len = (1000U < N_FFT) ? 1000U : N_FFT;
    memcpy(padded_signal, ACC_magnitude, acc_copy_len * sizeof(float32_t));

    float32_t fft_output_complex[N_FFT * 2U];
    arm_fill_f32(0.0f, fft_output_complex, N_FFT * 2U);

    arm_rfft_fast_instance_f32 rfft_instance;
    arm_status status = arm_rfft_fast_init_f32(&rfft_instance, (uint16_t)N_FFT);

    float32_t FFT_magnitudes_acc[N_FFT * 2U];
    arm_fill_f32(0.0f, FFT_magnitudes_acc, N_FFT * 2U);

    if (status == ARM_MATH_SUCCESS) {
        arm_rfft_fast_f32(&rfft_instance, padded_signal, fft_output_complex, 0U);
        arm_cmplx_mag_f32(fft_output_complex, FFT_magnitudes_acc, N_FFT);
    }

    uint32_t idx_low = (uint32_t)roundf((acc_low_freq * (float32_t)N_FFT) / SAMPLE_RATE);
    uint32_t idx_high = (uint32_t)roundf((acc_high_freq * (float32_t)N_FFT) / SAMPLE_RATE);

    float32_t acc_peaks_freq[max_acc_peaks];
    uint8_t peaks_finded = 0U;

    if ((idx_low < idx_high) && ((idx_high + 1U) < (N_FFT * 2U))) {
        uint32_t slice_length = idx_high - idx_low;
        float32_t mean_val = 0.0f;
        float32_t std_val = 0.0f;

        arm_mean_f32(&FFT_magnitudes_acc[idx_low], slice_length, &mean_val);
        arm_std_f32(&FFT_magnitudes_acc[idx_low], slice_length, &std_val);

        int32_t last_peak = -2;
        float32_t dynamic_height_threshold = mean_val + (0.7f * std_val);

        for (uint32_t i = 1U; (i + 1U) < slice_length; i++) {
            uint32_t bin_idx = idx_low + i;

            if ((FFT_magnitudes_acc[bin_idx - 1U] < FFT_magnitudes_acc[bin_idx]) &&
                (FFT_magnitudes_acc[bin_idx] > FFT_magnitudes_acc[bin_idx + 1U])) {
                if (FFT_magnitudes_acc[bin_idx] > dynamic_height_threshold) {
                    if ((int32_t)i > (last_peak + 3)) {
                        float32_t acc_peak_freq = (((float32_t)bin_idx * SAMPLE_RATE) / (float32_t)N_FFT);
                        if (fabsf(previous_HR_freq - acc_peak_freq) > freq_tollerance) {
                            if (peaks_finded < max_acc_peaks) {
                                acc_peaks_freq[peaks_finded] = acc_peak_freq;
                                peaks_finded++;
                                last_peak = (int32_t)i;
                            }
                        }
                    }
                }
            }

            if (peaks_finded >= max_acc_peaks) {
                break;
            }
        }
    }

    /* Step 3B: Estimate dominant frequencies of left-singular vectors (U columns) */
    float32_t hann_window[L];
    float32_t denom = (L > 1U) ? (float32_t)(L - 1U) : 1.0f;
    for (uint32_t row = 0U; row < L; row++) {
        hann_window[row] = 0.5f * (1.0f - cosf((2.0f * PI_F32 * (float32_t)row) / denom));
    }

    uint32_t u_copy_len = (L < N_FFT) ? L : N_FFT;
    uint32_t mag_bins = (N_FFT / 2U);
    if (mag_bins == 0U) {
        mag_bins = 1U;
    }

    float32_t FFT_magnitudes_U[mag_bins];

    for (uint16_t i = 0U; i < VECTOR_COUNT; i++) {
        arm_fill_f32(0.0f, padded_signal, N_FFT);
        arm_fill_f32(0.0f, fft_output_complex, N_FFT * 2U);

        for (uint32_t row = 0U; row < u_copy_len; row++) {
            padded_signal[row] = left_vecs_data[(row * VECTOR_COUNT) + i] * hann_window[row];
        }

        if (status == ARM_MATH_SUCCESS) {
            arm_rfft_fast_f32(&rfft_instance, padded_signal, fft_output_complex, 0U);
        }

        arm_cmplx_mag_f32(fft_output_complex, FFT_magnitudes_U, mag_bins);

        float32_t peak_value = 0.0f;
        uint32_t peak_index = 0U;
        arm_max_f32(FFT_magnitudes_U, mag_bins, &peak_value, &peak_index);

        float32_t U_dominant_frequency_hz = ((float32_t)peak_index * SAMPLE_RATE) / (float32_t)N_FFT;

        if ((U_dominant_frequency_hz > ppg_high_freq) || (U_dominant_frequency_hz < ppg_low_freq)) {
            singular_values[i] = 0.0f;
        }

        for (uint16_t p_idx = 0U; p_idx < peaks_finded; p_idx++) {
            if (fabsf(U_dominant_frequency_hz - acc_peaks_freq[p_idx]) < freq_tollerance) {
                if (previous_HR_freq > 0.0f) {
                    singular_values[i] = 0.0f;
                } else {
                    singular_values[i] *= 0.2f;
                }
                break;
            }
        }
    }

    /* Step 4: Reconstruction */
    arm_fill_f32(0.0f, PPG_decomposed, WIN_LENGTH);

    for (uint32_t i = 0U; i < VECTOR_COUNT; i++) {
        if (singular_values[i] <= 0.1f) {
            continue;
        }

        for (uint32_t row = 0U; row < L; row++) {
            float32_t scaled_u = left_vecs_cmsis.pData[(row * VECTOR_COUNT) + i] * singular_values[i];
            for (uint32_t col = 0U; col < K; col++) {
                uint32_t out_idx = row + col;
                if (out_idx < WIN_LENGTH) {
                    PPG_decomposed[out_idx] += scaled_u * right_vecs_cmsis.pData[(i * K) + col];
                }
            }
        }
    }

    uint32_t min_dim = (L < K) ? L : K;
    uint32_t max_dim = (L > K) ? L : K;

    for (uint32_t t = 0U; t < WIN_LENGTH; t++) {
        uint32_t count = 1U;

        if ((min_dim > 0U) && (t < (min_dim - 1U))) {
            count = t + 1U;
        } else if (t < max_dim) {
            count = min_dim;
        } else {
            count = (WIN_LENGTH > t) ? (WIN_LENGTH - t) : 1U;
        }

        if (count > 0U) {
            PPG_decomposed[t] /= (float32_t)count;
        }
    }
}