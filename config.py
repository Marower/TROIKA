import numpy as np

class TROIKAConfig:
    def __init__(self, sampling_rate=125, win_duration=8, block_size=32, L = 900, vector_count = 30, N_fft = 1024,
        low_freq = 0.4, high_freq = 5.0,  density = 200, iterations=50, mu = 0.05):
        # Configuration attributes
        self.samplerate = sampling_rate
        self.winDuration = win_duration
        self.winLength = int(np.floor(self.samplerate*self.winDuration))     # 8-second windows

        # denoise config
        self.coefficients = np.array([
        -0.0007, -0.0001,  0.0009,  0.0027,  0.0059,  0.0107,  0.0174,  0.0259, 
        0.0359,  0.0469,  0.0582,  0.0691,  0.0787,  0.0861,  0.0909,  0.0925, 
        0.0909,  0.0861,  0.0787,  0.0691,  0.0582,  0.0469,  0.0359,  0.0259, 
        0.0174,  0.0107,  0.0059,  0.0027,  0.0009, -0.0001, -0.0007
        ], dtype=np.float32)
        self.num_taps = len(self.coefficients)
        self.block_size = block_size

        # Decomposition
        self.L = L
        self.vector_count = vector_count
        self.N_fft = N_fft
        self.low_freq = low_freq
        self.high_freq = high_freq
        self.density = density # Since we use only part of the window (~4%) 4096*0.04~=200
        self.iterations=iterations
        self.mu = mu  # Step size (Learning rate)

