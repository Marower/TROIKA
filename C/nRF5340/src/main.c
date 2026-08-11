
#include <stdio.h>
#include <zephyr/kernel.h>

#include "arm_math.h"

#include "TROIKA.h"
#include "TROIKA_config.h"
#include "preprocessing.h"
#include "signal_decomposition.h"
#include "SSR.h"
#include "spectral_peak_tracking.h"

#include "data.h"



int main(void)
{
	uint32_t start, end;

	float32_t PPG_buffer[WIN_LENGTH];
    float32_t ACC_buffer[WIN_LENGTH];
	//troika_process() with time measurament
	// 1. Bandpass Filtering
	start = k_cycle_get_32();
	troika_step1_preprocess (PPG, ACC_x, ACC_y, ACC_z, PPG_buffer, ACC_buffer);
	end = k_cycle_get_32();
	printf("Preprocessing time: %u us (%u cycles)\n", k_cyc_to_us_floor32(end - start), end - start);
/*
	float32_t prev_HR_freq = -1;
	// # 2. Signal Decomposition
	start = k_cycle_get_32();
	troika_step2_signal_decomposition (PPG_buffer, ACC_buffer, prev_HR_freq, PPG_buffer);
	end = k_cycle_get_32();
	printf("Signal decompositiion: %u us (%u cycles)\n", k_cyc_to_us_floor32(end - start), end - start);
*/
	// 3. Temporal Difference Operation
	start = k_cycle_get_32();
	arm_sub_f32(&PPG_buffer[1], &PPG_buffer[0],PPG_buffer,WIN_LENGTH-1);
	PPG_buffer[WIN_LENGTH-1] = 0;
	end = k_cycle_get_32();
	printf("Temporal Difference time: %u us (%u cycles)\n", k_cyc_to_us_floor32(end - start), end - start);

	// 4. Sparse Signal Reconstruction (SSR)
	start = k_cycle_get_32();
	init_sine_lut();
	float32_t magnitudes[density];
	troika_step4_SSR(PPG_buffer, magnitudes);
	end = k_cycle_get_32();
	printf("SSR time: %u us (%u cycles)\n", k_cyc_to_us_floor32(end - start), end - start);

	// 5. Spectral Peak Tracking
	start = k_cycle_get_32();
	float32_t frequencies[density];
	get_ssr_frequencies(frequencies);
	float32_t HR = troika_step5_spectral_peak_tracking(magnitudes, frequencies);
	end = k_cycle_get_32();
	printf("Spectral Peak Tracking time: %u us (%u cycles)\n", k_cyc_to_us_floor32(end - start), end - start);
	printf("HR: %f\n", HR);

	return 0;
}
