#include "spectral_peak_tracking.h"
#include "SSR.h"
#include "TROIKA_config.h"
#include <stdlib.h>

float32_t HR = 0.0f;
float32_t threshold = 0.0f;
int32_t N_prev, delta_s, h;
int32_t N_Trend = 1;

int find_three_highest_peak(const float32_t *magnitudes, int min_search, int max_search, float32_t serch_threshold, int *out_indices) {
    float32_t max_values[3] = {0.0f, 0.0f, 0.0f};
    int max_idx[3] = {-1, -1, -1};
    const int to_find = 3;

    for (int idx = min_search; idx < max_search; idx++) {
        // Use 0.7f to prevent implicit double promotion!
        if (magnitudes[idx] > (0.7f * serch_threshold)) {
            int result = -1;
            
            for (int i = 0; i < to_find; i++) {
                if (max_values[to_find - i - 1] > magnitudes[idx]) {
                    break;
                }
                result = i;
            }
            
            if (result > -1) {
                if (result > 0) {                 
                    max_values[2] = max_values[1];
                    max_idx[2] = max_idx[1];
                }
                if (result > 1) {                 
                    max_values[1] = max_values[0];
                    max_idx[1] = max_idx[0];
                }
                max_values[to_find - result - 1] = magnitudes[idx];
                max_idx[to_find - result - 1] = idx;
            }
        }
    }

    // Filter out the -1 values (mimicking Python's list comprehension)
    int valid_count = 0;
    for (int i = 0; i < to_find; i++) {
        if (max_idx[i] != -1) {
            valid_count++;
			out_indices[i] = max_idx[i];
        }
    }
    
    // Returns how many peaks were actually found (0, 1, 2, or 3)
    return valid_count; 
}

float32_t troika_step4_spectral_peak_tracking(float32_t* magnitudes, float32_t* frequencies)
{
	int32_t N_est;
	if (HR == 0.0f)
	{
		// Initialization
    	arm_max_f32(magnitudes, density, &threshold, &N_est);
		N_prev = N_est;
		delta_s = 16;
		h = 0;
	}
	else
	{
		// Peak selection
		int32_t min_search = N_prev-delta_s;
		int32_t max_search = N_prev+delta_s;
		if (min_search<0)
		{	min_search = 0;}
			
		if (max_search>density)
		{	max_search = density;}
		int32_t R0[3] = {-1, -1, -1};
		int32_t R1[3] = {-1, -1, -1};

		int32_t R0_count = find_three_highest_peak(magnitudes, min_search, max_search, threshold, R0);

		int32_t R1_count = 0; // Tracks if we found anything for R1

		if (2 * N_prev < density) {
			// Update your search windows
			int32_t harmonic_min_search = (2 * N_prev) - delta_s;
			int32_t harmonic_max_search = (2 * N_prev) + delta_s;
			
			// Call for the harmonic search range (R1)
			R1_count = find_three_highest_peak(magnitudes, harmonic_min_search, harmonic_max_search, threshold, R1);
		}
		if (R0_count>0)
		{
			h = 0;
        	delta_s = 16;
			if(R1_count>0)
			{
				float32_t base_freq[R0_count-1];
				for (uint32_t i = 0; i < (R0_count-1); i++)
				{
					base_freq[i] = frequencies[R0[i]];
				}
				float32_t harmonic_freq[R1_count-1];
				for (uint32_t i = 0; i < (R1_count-1); i++)
				{
					harmonic_freq[i] = frequencies[R1[i]];
				}

				float32_t tolerance = 0.06;
				uint32_t pair_count = 0;
				int32_t N_candidtes[3] = {-1, -1, -1};
				for (uint32_t i = 0; i < (R0_count-1); i++)
				{ //Look for harmonic pairs
					for (uint32_t j = 0; i < (R1_count-1); i++)
					{
						float32_t diff = base_freq[i]-harmonic_freq[j];
						if ((diff<tolerance) && (diff>-tolerance))
						{
							N_candidtes[pair_count] = R0[i];
							pair_count++;
							break;
						}
					}
				}
				if (pair_count>0)
				{ // Look for new estimate in pairs
					int32_t diff = 9999;
					for (uint16_t i = 0; i < pair_count; i++)
					{
						if (abs(N_candidtes[i]-N_prev)<diff)
						{
							N_est = N_candidtes[i];
							diff = abs(N_candidtes[i]-N_prev);
						}
					}
				}
				else
				{ // Look for new estimate in max peaks for base freq
					int32_t diff = 9999;
					for (uint16_t i = 0; i < R0_count; i++)
					{
						if (abs(R0[i]-N_prev)<diff)
						{
							N_est = R0[i];
							diff = abs(R0[i]-N_prev);
						}
					}
				}
			}
			else
			{
				// Look for new estimate in max peaks for base freq
				int32_t diff = 9999;
				for (uint16_t i = 0; i < R0_count; i++)
				{
					if (abs(R0[i]-N_prev)<diff)
					{
						N_est = R0[i];
						diff = abs(R0[i]-N_prev);
					}
				}
			}
		}
		else
		{
			// Case 3: If no peak has been found keep previous values
       		N_est = N_prev;		
        	h += 1;
		}
		// Verfication
		int32_t N_diff = N_est-N_prev;
		if (N_diff>0)
		{
			N_Trend = 1;
		}
		else
		{
			N_Trend = -1;
		}
		if (N_diff > MAX_HR_change)
		{
			N_est = N_prev + HR_step;
		}
		else if (N_diff < -MAX_HR_change)
		{
			N_est = N_prev - HR_step;
		}
		if (h > 2)
		{
			N_est = N_prev + (N_Trend * HR_step);
			if(delta_s<30)
			{
				delta_s += 2;
			}
		}
		N_prev = N_est;
   		threshold = magnitudes[N_est];
	}
	HR = (float32_t)(frequencies[N_est])*60.0f;
	return HR;
}