#ifndef signal_decomposition
#define signal_decomposition
#include "arm_math.h"

#ifndef M_PI
    #define M_PI 3.14159265358979323846f
#endif

/**
 * @brief Perform signal decomposition and try to remove movment artifacts
 * @param[in] PPG_in      Pointer to the buffer with input PPG signal.
 * @param[in] ACC_magnitude     Pointer to the buffer with magitude of acceleration.
 * @param[in] previous_HR_freq     Frequency of previously found HR in Hz
 * @param[out] PPG_decomposed     Pointer to the buffer to store reconstructed PPG.
 * */

void troika_step2_signal_decomposition (const float32_t* PPG_in, const float32_t* ACC_magnitude, float32_t previous_HR_freq, float32_t* PPG_decomposed);


#endif