//11.08.2026
//TODO: 1. Optimize SVD to run on NRF, reduce amount of required RAM
// 2. Prepare publication for ACM Transactions on Embedded Computing Systems

#include "arm_math.h"
#include <stdio.h>

#include "TROIKA.h"
#include "TROIKA_config.h"
#include "preprocessing.h"
#include "signal_decomposition.h"
#include "SSR.h"
#include "spectral_peak_tracking.h"

float32_t prev_HR_freq = - freq_tollerance;

void save_signal_to_csv(const char* filename, const float32_t* data, uint32_t length) {
    FILE* fp = fopen(filename, "w");
    if (!fp) {
        printf("Failed to open file for writing!\n");
        return;
    }
    fprintf(fp, "sample,value\n");
    for (uint32_t i = 0; i < length; i++) {
        fprintf(fp, "%u,%.6f\n", i, data[i]);
    }
    fclose(fp);
    printf("Signal successfully saved to %s\n", filename);
}

void troika_restart()
{
	prev_HR_freq = - freq_tollerance;
	troika_step5_restart();
}

float32_t troika_process(const float32_t* PPG, float32_t* ACC_x, float32_t* ACC_y, float32_t* ACC_z) 
{

	float32_t PPG_buffer[WIN_LENGTH];
    float32_t ACC_buffer[WIN_LENGTH];

	// 1. Bandpass Filtering
	troika_step1_preprocess (PPG, ACC_x, ACC_y, ACC_z, PPG_buffer, ACC_buffer);
	
	// # 2. Signal Decomposition
	troika_step2_signal_decomposition (PPG_buffer, ACC_buffer, prev_HR_freq, PPG_buffer);

	// 3. Temporal Difference Operation
	arm_sub_f32(&PPG_buffer[1], &PPG_buffer[0],PPG_buffer,WIN_LENGTH-1);
	PPG_buffer[WIN_LENGTH-1] = 0;

	// 4. Sparse Signal Reconstruction (SSR)
	float32_t magnitudes[density];
	if (prev_HR_freq<0)
	{
		init_sine_lut();
	}
	troika_step4_SSR(PPG_buffer, magnitudes);

	// 5. Spectral Peak Tracking
	float32_t frequencies[density];
	get_ssr_frequencies(frequencies);
	float32_t HR = troika_step5_spectral_peak_tracking(magnitudes, frequencies);
	prev_HR_freq = HR / 60.0f;
	return HR;
}
