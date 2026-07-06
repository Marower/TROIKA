class TROIKA_state:
    def __init__(self, N_prev, delta_s = 16, h = 0, N_trend = 0):
        self.N_prev = N_prev
        self.delta_s = delta_s
        self.h = h
        self.N_trend = N_trend
