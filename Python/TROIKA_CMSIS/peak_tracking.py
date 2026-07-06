import cmsisdsp as dsp
import numpy as np
from .TROIKA_state import TROIKA_state

def peak_tracking (magnitudes, estimated_freqs, config, state):

    # 5. Spectral Peak Tracking
    if state is None:
        # Initialization
        # "In the initialization stage, wearers are required to reduce hand motions 
        # as much as possible for several seconds. Thus, HR can be estimated by 
        # cśhoosing the highest spectral peak in a PPG spectrum during this stage."
        treshold, N_idx = dsp.arm_max_f32(magnitudes)
        N_est = N_idx
        state = TROIKA_state(N_est)
    else:
        # Peak selection
        # "Denote by Nprev the frequency location index ofś HR estimated in the previous time 
        # window. We set a search range for the fundamental frequency of HR in current time
        # window, denoted by R0=[Nprev−Δs,…,Nprev+Δs], where Δs is a small positive integer.
        # In our experiments, we set Δs=16. 
    
        min_search = state.N_prev-state.delta_s
        max_search = state.N_prev+state.delta_s
        if (min_search<0):
            min_search = 0
        if (max_search>config.density): 
            max_search = config.density

        # Find local maximum in the search range to determine the 30% threshold
        local_max = max(magnitudes[min_search:max_search])
        threshold_eta = 0.3 * local_max
        # In each search range, we select no more than three highest peaks with amplitude 
        # no less than a threshold η. In our experiments, η was set to 30% of the highest
        # peak amplitude in R0."
        def find_three_highest_peak(magnitudes,min_search,max_search):
            max_values = [0,0,0]
            max_idx = [-1,-1,-1]
            to_find = len(max_values)
            for idx in range(min_search,max_search):
                if (magnitudes[idx]>(0.7*threshold_eta)):
                    result = -1
                    for i in range(to_find):
                        if max_values[to_find-i-1]>magnitudes[idx]:
                            break
                        result = i
                    if result>-1:
                        if (result>0):                 
                            max_values[2] = max_values[1]
                            max_idx[2] = max_idx[1]
                        if (result>1):                 
                            max_values[1] = max_values[0]
                            max_idx[1] = max_idx[0]
                        max_values[to_find - result-1] = magnitudes[idx]
                        max_idx[to_find - result-1] = idx
            max_idx = [x for x in max_idx if x != -1]
            return max_idx
        R0 = find_three_highest_peak(magnitudes,min_search,max_search)
        # "Also, we set another search range for the first-order harmonic frequency of HR."
        R1 = []
        if(2*state.N_prev<config.density):
            min_search = (2*state.N_prev)-state.delta_s
            max_search = (2*state.N_prev)+state.delta_s
            if (min_search<0):
                min_search = 0
            if (max_search>config.density): 
                max_search = config.density
            local_max = max(magnitudes[min_search:max_search])
            threshold_eta = 0.3 * local_max
            R1 = find_three_highest_peak(magnitudes,min_search,max_search)
        # "Case 1: If there exists a peak pair (N0i,N1j)(i,j∈{1,2,3}) with a harmonic relation, 
        # then N0i is the frequency location index of HR"
        if R0:
            state.h = 0
            state.delta_s = 12
            if R1:
                base_freqs = estimated_freqs[R0]
                harmonic_freqs = estimated_freqs[R1]
                tolerance = 0.12
                N_est = []
                index = 0
                for b in base_freqs:
                    for h in harmonic_freqs:
                        if abs(b*2 - h) <= tolerance:
                            if R0[index] not in N_est:
                                N_est.append(R0[index])
                    index += 1
                if (len(N_est) > 0):
                    # If there are 2 or 3 pairs select the closest one to previous
                    N_est = min(N_est, key=lambda x: abs(x - state.N_prev))
                elif (len(N_est)==0):
                # Case 2: If there is no such a peak pair, they select the closest finded peak to previous one
                    N_est = min(R0, key=lambda x: abs(x -state.N_prev))
            else:
                N_est = min(R0, key=lambda x: abs(x - state.N_prev))
            
        else:
        # Case 3: If no peak has been found keep previous values
            N_est = state.N_prev
            state.h += 1
            # Also, when this situation occurs, the search range is broadened by setting Δs=20
            state.delta_s += 4
            # "The predicted BPM was obtained by using the third-order Polynomial curve fitting 
            # on the estimated BPM values in previous 20 time windows.

    # Verfication
        # "The first rule is to prevent a large change in the estimated BPM values in two 
        # successive time windows. The change of BPM values in two successive time windows 
        # rarely exceeds 10 BPM. Therefore, once the change exceeds 10 BPM, a regularization 
        # is performed"
        step=2
        diff = state.N_prev - N_est
        BPM_step = ((estimated_freqs[2]-estimated_freqs[1])* 60)
        diff_tolerance = 10 / BPM_step
        if (abs(diff) > diff_tolerance):
            if (diff > diff_tolerance):
                # N_est dropped too much -> bound the decrease
                N_est = state.N_prev - step
            else:
                # N_est jumped too much -> bound the increase
                N_est = state.N_prev + step
        if(state.h>2):
            #"The second rule is to prevent from losing tracking over long time. If strong MA 
            # interference continues over long time, the spectral peak selection by could 
            # happen in many successive time windows. Thus, the spectral peak associated with 
            # HR is lost and may not be found back. To avoid this situation, if Nˆ=Nprev for 
            # h successive time windows, then N_est=N_prev+2⋅N_Trend
            # "NTrend∈{−1,0,1}  indicating the change direction of the HR peak location. 
        
            N_est=state.N_prev+2*state.N_Trend
            if (N_est < 0):
                N_est = 0
            if (N_est>config.density):
                N_est = config.density
            
    if (N_est>state.N_prev):
        state.N_Trend = 1
    if (N_est<state.N_prev):
        state.N_Trend = -1
    state.N_prev = N_est
    HR = estimated_freqs[N_est] * 60
    state.last_HR = HR
    return HR, state