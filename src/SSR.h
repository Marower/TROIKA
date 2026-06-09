#ifndef SSR
#define SSR
#include "arm_math.h"
#include <stdbool.h>
/**
 * @brief Perform SSR for spectrum estimation
 * @param[in]  input       Pointers to the input data buffer.
 * @param[out] magnitudes      Pointer to the destination buffer for magnitudes.
 */
void troika_step4_SSR(const float32_t* input, float32_t* out_magnitudes);

/**
 * @brief Init sin array for generate vectors from PHI and PHI_T matrixes
 */
void init_sine_lut(void);
/**
 * @brief Return frequencies of SSR
 * @param[out] frequencies      Pointer to the destination buffer.
 */
void get_ssr_frequencies(float32_t* frequencies);


#endif