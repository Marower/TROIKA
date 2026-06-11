#ifndef signal_decomposition
#define signal_decomposition
#include "arm_math.h"

/**
 * @brief Track HR in spectrum
 * @param[in] PPG_in      Pointer to the buffer with input PPG signal.
 * @param[in] ACC_magnitude     Pointer to the buffer with magitude of acceleration.
 * @param[out] PPG_decomposed     Pointer to the buffer to store reconstructed PPG.
 * */

void troika_step2_signal_decomposition (const float32_t* PPG_in, const float32_t* ACC_magnitude, float32_t* PPG_decomposed);


#endif