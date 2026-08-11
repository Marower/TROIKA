#ifndef TROIKA
#define TROIKA
#include "arm_math.h"

float32_t troika_process(const float32_t* PPG, float32_t* ACC_x, float32_t* ACC_y, float32_t* ACC_z);
void troika_restart(void);
void save_signal_to_csv(const char* filename, const float32_t* data, uint32_t length);
#endif