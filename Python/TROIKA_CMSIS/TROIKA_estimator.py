# TODO: make script calling this class

import cmsisdsp as dsp

from .denoise_signals import denoise_signals
from .ppg_decomposition import ppg_decomposition
from .sparse_signal_reconstruction import sparse_signal_reconstruction
from .peak_tracking import peak_tracking


class TroikaEstimator:
    def __init__(self, config):
        self.config = config
        self.state = None 

    def estimate_frame_hr(self, ppg_frame, acc_frame):
        # 1. Denoise
        cleaned_ppg, acc_mag = denoise_signals(ppg_frame, acc_frame, self.config)

        # 2.Signal decomposition
        cleaned_ppg, ACC_dominant_freq_hz = ppg_decomposition(cleaned_ppg, acc_mag, self.config, self.state)

        # 3. Temporal Difference Operation
        srcA = cleaned_ppg[1:]
        srcB = cleaned_ppg[:-1]

        cleaned_ppg[:-1] = dsp.arm_sub_f32(srcA, srcB)
        cleaned_ppg[-1] = 0

        # 4. Sparse reconstruction
        magnitudes, estimated_freqs = sparse_signal_reconstruction(cleaned_ppg, self.config)
        
        # 5. Peak tracking
        current_hr, self.state = peak_tracking(magnitudes, estimated_freqs, ACC_dominant_freq_hz, self.config, self.state)
        
        return current_hr