#ifndef SSR
#define SSR
#include "arm_math.h"
#include <stdbool.h>
/**
 * @brief Perform SSR for spectrum estimation
 * @param[in]  input       Pointers to the input data buffer.
 * @param[out] magnitudes      Pointer to the destination buffer for magnitudes.
 */
void perform_SSR(const float32_t* input, float32_t* out_magnitudes);

/**
 * @brief Generates a L2-normalized Phi_complex or Phi_T_complex row on-the-fly
 * @param[in] row_idx      Number of row for which vector will be calculated
 * @param[out] output      Pointer to the vector destination buffer.
 * @param[in]  is_transposed Chose for which matrix row is clculated 
 */
void get_virtual_column_on_the_fly(uint32_t row_idx, float32_t* output,  bool is_transposed);

/**
 * @brief Return frequencies of SSR
 * @param[out] frequencies      Pointer to the destination buffer.
 */
void get_ssr_frequencies(float32_t* frequencies);


#endif