# TODO: implement use of functions, make script calling this class

class TroikaEstimator:
    def __init__(self, config):
        self.config = config
        self.last_hr = None  # <--- This memory is why we use a class!

    def estimate_frame_hr(self, ppg_frame, acc_frame):
        # 2. Call your stateless functions for the heavy math lifting
        cleaned_ppg = denoise_signal(ppg_frame, acc_frame)

        # 3. Temporal Difference Operation
        # "To further improve robustness of the framework, we suggest temporally differentiating the cleansed PPG 
        # signal output by SSA and then performing SSR-based spectrum estimation.
        # For a periodic time series h=[h(1),h(2),…,h(M)], its first-order difference, defined as h′≜[h(2)−h(1),h(3)−h(2),…,h(M)−h(M−1)], 
        # maintains the fundamental frequency and harmonic frequencies. As long as k is not large, the spectrum of the kth-order difference 
        # of the time series significantly presents the fundamental frequency and its harmonic frequencies. In contrast, this phenomenon is 
        # not observed from a nonperiodic time series. Note that the PPG component associated with HR is approximately periodic 
        # in a short time window, while motion artefacts is generally aperiodic (except to the components corresponding to rhythmic hand swing)."

        srcA = ppg_window[1:]
        srcB = ppg_window[:-1]

        # The wrapper returns the destination array directly
        ppg_window = dsp.arm_sub_f32(srcA, srcB)

        
        spectrum = sparse_reconstruction(cleaned_ppg, self.config)
        
        # 3. Use the class memory to intelligently track the peak
        current_hr = track_peak(spectrum, self.last_hr, self.config)
        
        # Update memory for the next frame
        self.last_hr = current_hr 
        return current_hr