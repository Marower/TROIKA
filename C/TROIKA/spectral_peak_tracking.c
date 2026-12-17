#include "spectral_peak_tracking.h"
#include "SSR.h"
#include "TROIKA_config.h"
#include <stdlib.h>
#include <stdio.h>

#define HIST_SIZE 20

float32_t HR = 0.0f;
int restart = 1;
float32_t threshold = 0.0f;
int32_t N_prev, delta_s, h;


/**
 * Fits a linear function over Y values (with implicit X = 0, 1, ..., n-1)
 * and extrapolates the next sample at X = n.
 *
 * @param y Array of past HR values (e.g., state.hr_history)
 * @param n Length of the y array (must be >= 4 for degree 3)
 * @return Predicted value for the next sample (X = n)
 */
float32_t predict_next_sample_linear(const float32_t *y, int n) {
    if (n < 2) return (n > 0) ? y[n - 1] : 0.0f;

    float32_t sum_x = 0, sum_y = 0, sum_xy = 0, sum_xx = 0;
    for (int i = 0; i < n; i++) {
        sum_x += i;
        sum_y += y[i];
        sum_xy += i * y[i];
        sum_xx += i * i;
    }

    float32_t slope = (n * sum_xy - sum_x * sum_y) / (n * sum_xx - sum_x * sum_x);
    float32_t intercept = (sum_y - slope * sum_x) / n;

    return (float32_t)(slope * n + intercept);
}

uint16_t past_N_est[HIST_SIZE];
int buffer_index = 0;
uint16_t buffer_full = 0;

void put_on_buffet (uint32_t value)
{
	past_N_est[buffer_index] = value;
	buffer_index++;
	if(buffer_index==HIST_SIZE)
	{
		buffer_index = 0;
		buffer_full = 1;
	}
}

/**
 * Extracts values from the ring buffer into a sequential linear float array.
 * @return Number of valid elements copied (0 to 20)
 */
int extract_ordered_history(float *out_ordered)
{
    int count = 0;

    if (buffer_full)
    {
        // Buffer is full (20 elements).
        // Oldest element starts at buffer_index, wrapping around to buffer_index - 1
        for (int i = 0; i < HIST_SIZE; i++)
        {
            int idx = (buffer_index + i) % HIST_SIZE;
            out_ordered[i] = (float)past_N_est[idx];
        }
        count = HIST_SIZE;
    }
    else
    {
        // Buffer hasn't wrapped around yet (0 to buffer_index - 1 elements)
        for (int i = 0; i < buffer_index; i++)
        {
            out_ordered[i] = (float)past_N_est[i];
        }
        count = buffer_index;
    }

    return count;
}

int find_three_highest_peak(const float32_t *magnitudes, int min_search, int max_search, float32_t serch_threshold, int *out_indices) {
    float32_t max_values[3] = {0.0f, 0.0f, 0.0f};
    int max_idx[3] = {-1, -1, -1};
    const int to_find = 3;

    for (int idx = min_search; idx < max_search; idx++) {
        // Use f to prevent implicit double promotion!
        if (magnitudes[idx] > (0.3f * serch_threshold)) {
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

void troika_step5_restart(void)
{
	HR = 0.0f;
    restart = 1;
	threshold = 0.0f;
}

float32_t troika_step5_spectral_peak_tracking(float32_t* magnitudes, float32_t* frequencies)
{
	/*Track resets of troika
	const char *csv_path = "reset_logs.csv";
    FILE *fp = fopen(csv_path, "a");

	fprintf(fp, "%.4f", (double)restart);
	fputc('\n', fp);
    fclose(fp);
	*/
	uint32_t N_est;
	if (restart == 1)
	{
		// Initialization
		delta_s = BASE_DELTA;
		h = 0;
    	arm_max_f32(magnitudes, (density/2)-delta_s, &threshold, &N_est);
		if (N_est>50)
		{//Check half frequence
			int16_t search_min = (N_est/2) - BASE_DELTA;
			if (search_min < 0)
			{
				search_min = 0;
			}
			float32_t base_threshold;
			uint32_t base_N_est;
			arm_max_f32(&magnitudes[search_min], BASE_DELTA*2, &base_threshold, &base_N_est);
			if (base_threshold>0.8f*threshold)
			{
				N_est = base_N_est+search_min;
				threshold = base_threshold;
			}
		}
		if ((HR == 0) && (N_est<70)&&(threshold>0))
		{
			restart = 0;
		}
		else if (HR>0)
		{
			restart = 0;
		}
		
		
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
	
		if ((2 * N_prev) < (density-delta_s)) {
			// Update your search windows
			int32_t harmonic_min_search = (2 * N_prev) - delta_s;
			int32_t harmonic_max_search = (2 * N_prev) + delta_s;
			
			// Call for the harmonic search range (R1)
			R1_count = find_three_highest_peak(magnitudes, harmonic_min_search, harmonic_max_search, threshold, R1);
		}
		
		if (R0_count>0)
		{
			h = 0;
        	delta_s = BASE_DELTA;
			if(R1_count>0)
			{
				float32_t base_freq[R0_count];
				for (uint32_t i = 0; i < (R0_count); i++)
				{
					base_freq[i] = frequencies[R0[i]];
				}
				float32_t harmonic_freq[R1_count];
				for (uint32_t i = 0; i < (R1_count); i++)
				{
					harmonic_freq[i] = frequencies[R1[i]];
				}

				float32_t tolerance = 0.06;
				uint32_t pair_count = 0;
				int32_t N_candidtes[3] = {-1, -1, -1};
				for (uint32_t i = 0; i < R0_count; i++)
				{ //Look for harmonic pairs
					for (uint32_t j = 0; j < R1_count; j++)
					{
						float32_t diff = (2*base_freq[i])-harmonic_freq[j];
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
			delta_s = delta_s +2;
			threshold *= 0.7f;		
        	h += 1;
		}
		// Verfication
		int32_t N_diff = N_est-N_prev;
		
		if (abs(N_diff) > MAX_HR_change)
		{
			N_est = N_prev + HR_step;
		}
		else if (N_diff < -MAX_HR_change)
		{
			N_est = N_prev - HR_step;
		}
		if (h > 2)
		{
			float ordered_y[HIST_SIZE];
			int n_samples = extract_ordered_history(ordered_y);

			// Run polynomial prediction on the ordered history
			float predicted_N = predict_next_sample_linear(ordered_y, n_samples);

			// Convert to integer index and clamp bounds
			N_est = (int32_t)lroundf(predicted_N);
			if(delta_s<30)
			{
				delta_s += 2;
			}
			else
			{
				restart = 1;
			}
		}
	}
	if (N_est<0)
	{
		N_est = 0;
	}
	if (N_est>=density)
	{
		N_est=density-1;
	}
	put_on_buffet(N_est);

		N_prev = N_est;
		threshold = magnitudes[N_est];
		HR = (float32_t)(frequencies[N_est])*60.0f;

	return HR;
}