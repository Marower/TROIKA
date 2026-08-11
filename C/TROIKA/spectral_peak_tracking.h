#ifndef spectral_peak_tracking
#define spectral_peak_tracking
#include "arm_math.h"

/**
 * @brief Track HR in spectrum
 * @param[in] magnitudes      Pointer to the buffer with magnitudes.
 * @param[in] frequencies     Pointer to the buffer with frequecies.
 */
float32_t troika_step5_spectral_peak_tracking(float32_t* magnitudes, float32_t* frequencies);

/**
 * Restart tracker, back to begining - find new peak
 */
void troika_step5_restart(void);
#endif