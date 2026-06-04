#ifndef preprocessing
#define preprocessing
#include "arm_math.h"

/**
 * @brief Perfom signals preprocessing step of TROIKA pipline
 * @param[in]  PPG_in       Pointers to the raw input PPG data buffer.
 * @param[in]  x, y, z       Pointers to the raw input accelerometer axis data buffer.
 * @param[out] PPG_out      Pointer to the pre-allocated PPG destination buffer.
 * @param[out] ACC_mag_out      Pointer to the pre-allocated Acceleration magnitude destination buffer.
 * @param[in]  winLength        The number of samples to process (e.g., 1000).
 */
void troika_step1_preprocess (const float32_t* PPG_in, const float32_t* x, const float32_t* y, const float32_t* z,
    float32_t* PPG_out, float32_t* ACC_mag_out, uint32_t winLength);

/**
 * @brief Applies a bandpass filter to an input signal.
 * @param[in]  input       Pointer to the raw input data buffer.
 * @param[out] output      Pointer to the pre-allocated destination buffer.
 * @param[in]  winLength        The number of samples to process (e.g., 1000).
 */
void apply_bandpass_filter(const float32_t* input, float32_t* output, uint32_t winLength);

/**
 * @brief Calculate vector magnitude based on three axis.
 * @param[in]  x, y, z       Pointers to the raw input accelerometer axis data buffer.
 * @param[out] output      Pointer to the pre-allocated destination buffer.
 * @param[in]  winLength        The number of samples to process (e.g., 1000).
 */
void accel_calculate_magnitude (const float32_t* x, const float32_t* y, const float32_t* z,
     float32_t* output, uint32_t winLength);

#endif