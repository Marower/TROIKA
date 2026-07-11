#ifndef TROIKA
#define TROIKA
#include "arm_math.h"

void troika_process(const float32_t* PPG, float32_t* ACC_x, float32_t* ACC_y, float32_t* ACC_z);

#endif