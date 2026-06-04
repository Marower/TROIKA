#include "arm_math.h"
#include <stdio.h>
#include <zephyr/kernel.h>

#include "TROIKA.h"

#include "preprocessing.h"

#include "data.h"

#define winLength 1000


void troika_process(void) 
{
	uint32_t start, end;

	float32_t PPG_buffer[winLength];
    float32_t ACC_buffer[winLength];

	// 1. Bandpass Filtering
	start = k_cycle_get_32();

	troika_step1_preprocess (PPG, ACC_x, ACC_y, ACC_z, PPG_buffer, ACC_buffer,  winLength);
	
	end = k_cycle_get_32();
	printf("Preprocessing time: %u us (%u cycles)\n", k_cyc_to_us_floor32(end - start), end - start);

}