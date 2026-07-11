import cmsisdsp as dsp
import numpy as np
from .TROIKA_state import TROIKA_state

def peak_tracking (magnitudes, estimated_freqs, ACC_dominant_freq_hz, config, state):

    # 5. Spectral Peak Tracking
    if state is None:
        # Initialization
        treshold, N_est = dsp.arm_max_f32(magnitudes)

        # Check if this global max might actually be the 1st harmonic (2x the true HR)
        half_idx = int(round(N_est / 2))
        tolerance_bins = 15
        
        if half_idx > tolerance_bins: 
            search_window = magnitudes[half_idx - tolerance_bins : half_idx + tolerance_bins + 1]
            local_max, local_max_offset = dsp.arm_max_f32(search_window)
            
            if local_max > (0.1 * treshold): 
                N_est = (half_idx - tolerance_bins) + local_max_offset
                
        state = TROIKA_state(N_est)
    else:
        # Peak selection
        min_search = state.N_prev - state.delta_s
        max_search = state.N_prev + state.delta_s
        
        if min_search < 0:
            min_search = 0
        if max_search > config.density: 
            max_search = config.density

        # Find local maximum in the search range to determine the 30% threshold
        local_max = max(magnitudes[min_search:max_search]) if min_search < max_search else 0
        threshold_eta = 0.3 * local_max

        # Peak extraction helper function
        def find_three_highest_peak(magnitudes, min_search, max_search, threshold, estimated_freqs, ACC_dominant_freq_hz):
            max_values = [0, 0, 0]
            max_idx = [-1, -1, -1]
            to_find = len(max_values)
            
            # The strict frequency window (in Hz) around an acceleration peak to reject
            motion_rejection_tolerance = 0.06  # ~3.6 BPM
            
            for idx in range(min_search, max_search):
                if magnitudes[idx] >= threshold:
                    
                    # --- MOTION ARTIFACT REJECTION RULE ---
                    candidate_freq = estimated_freqs[idx]
                    is_pure_motion = False
                    
                    for acc_f in ACC_dominant_freq_hz:
                        if abs(candidate_freq - acc_f) < motion_rejection_tolerance:
                            is_pure_motion = True
                            break  # Exit acceleration loop early
                            
                    if is_pure_motion:
                        continue  # Skip this bin completely! It's a motion artifact.
                    # --------------------------------------

                    result = -1
                    for i in range(to_find):
                        if max_values[to_find - i - 1] > magnitudes[idx]:
                            break
                        result = i
                    if result > -1:
                        if result > 0:                 
                            max_values[2] = max_values[1]
                            max_idx[2] = max_idx[1]
                        if result > 1:                 
                            max_values[1] = max_values[0]
                            max_idx[1] = max_idx[0]
                        max_values[to_find - result - 1] = magnitudes[idx]
                        max_idx[to_find - result - 1] = idx
                        
            return [x for x in max_idx if x != -1]

        R0 = find_three_highest_peak(magnitudes, min_search, max_search, threshold_eta, estimated_freqs, ACC_dominant_freq_hz)
        
        # Harmonic window check
        R1 = []
        if (2 * state.N_prev) < config.density:
            min_search = (2 * state.N_prev) - state.delta_s
            max_search = (2 * state.N_prev) + state.delta_s
            
            if min_search < 0:
                min_search = 0
            if max_search > config.density: 
                max_search = config.density
                
            local_max_r1 = max(magnitudes[min_search:max_search]) if min_search < max_search else 0
            threshold_eta_r1 = 0.3 * local_max_r1
            R1 = find_three_highest_peak(magnitudes, min_search, max_search, threshold_eta_r1, estimated_freqs, ACC_dominant_freq_hz)

        # Harmonic verification logic
        if R0:
            state.h = 0
            state.delta_s = 12
            if R1 and (max(R0)<80):
                base_freqs = estimated_freqs[R0]
                harmonic_freqs = estimated_freqs[R1]
                tolerance = 0.5
                N_est = []
                index = 0
                for b in base_freqs:
                    for h in harmonic_freqs:
                        if abs(b*2 - h) <= tolerance:
                            if R0[index] not in N_est:
                                N_est.append(R0[index])
                    index += 1
                if len(N_est) > 0:
                    N_est = min(N_est, key=lambda x: abs(x - state.N_prev))
                else:
                    N_est = min(R0, key=lambda x: abs(x - state.N_prev))
            else:
                N_est = min(R0, key=lambda x: abs(x - state.N_prev))
        else:
            # Case 3: No peaks found
            N_est = state.N_prev
            state.h += 1
            state.delta_s += 4

        # Verification & Regularization Step
        step = 2
        diff = state.N_prev - N_est
        BPM_step = ((estimated_freqs[2] - estimated_freqs[1]) * 60)
        diff_tolerance = 10 / BPM_step
        
        if abs(diff) > diff_tolerance:
            if diff > diff_tolerance:
                N_est = state.N_prev - step
            else:
                N_est = state.N_prev + step
                
        # Tracking Loss Rule 
        if state.h > 2:
            # Create an x-axis representing past frames (e.g., [0, 1, 2... 19])
            x = np.arange(len(state.hr_history))
            y = np.array(state.hr_history)
            
            # Fit a 3rd-order polynomial curve: y = ax^3 + bx^2 + cx + d
            coefficients = np.polyfit(x, y, deg=3)
            
            # Predict the NEXT frame's index position (extrapolating 1 step ahead)
            next_frame_x = len(state.hr_history)
            predicted_N_est = np.polyval(coefficients, next_frame_x)
            
            N_est = int(round(predicted_N_est))
            if N_est < 0:
                N_est = 0
            if N_est >= config.density:
                N_est = config.density - 1
            
        
    state.N_prev = N_est
    HR = estimated_freqs[N_est] * 60
    state.hr_history.append(N_est)
    state.last_HR = HR
    return HR, state