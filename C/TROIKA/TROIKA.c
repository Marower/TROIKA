    /* 17.06.2026
	There is a problem with decomposition step. After decomposition values are small and HR detection is wrong.
	There may be two sources of error QR algorithm and reconstruction loop. I try to implement Modified 
	Gram-Schmidt QR method. 

    TODO: 
		  2. Go through literature check how proper Modified Gram-Schmidt method should look
          3. Check if the implementation is corect
          4. Implement grouping step
		  5. Check timing, can it work in real time?
    */


#include "arm_math.h"
#include <stdio.h>

#include "TROIKA.h"
#include "TROIKA_config.h"
#include "preprocessing.h"
#include "signal_decomposition.h"
#include "SSR.h"
#include "spectral_peak_tracking.h"

void troika_process(const float32_t* PPG, float32_t* ACC_x, float32_t* ACC_y, float32_t* ACC_z) 
{
	uint32_t start, end;

	float32_t PPG_buffer[WIN_LENGTH];
    float32_t ACC_buffer[WIN_LENGTH];

	// 1. Bandpass Filtering
	troika_step1_preprocess (PPG, ACC_x, ACC_y, ACC_z, PPG_buffer, ACC_buffer);
	
	// # 2. Signal Decomposition
	troika_step2_signal_decomposition (PPG_buffer, ACC_buffer, PPG_buffer);

	// 3. Temporal Difference Operation
	arm_sub_f32(&PPG_buffer[1], &PPG_buffer[0],PPG_buffer,WIN_LENGTH-1);
	PPG_buffer[WIN_LENGTH-1] = 0;

	// 4. Sparse Signal Reconstruction (SSR)
	float32_t magnitudes[density];
	troika_step4_SSR(PPG_buffer, magnitudes);

	// 5. Spectral Peak Tracking
	float32_t frequencies[density];
	get_ssr_frequencies(frequencies);
	float32_t HR = troika_step4_spectral_peak_tracking(magnitudes, frequencies);
	
}
