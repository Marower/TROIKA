from collections import deque

class TROIKA_state:
    def __init__(self, N_prev, delta_s = 16, h = 0):
        self.N_prev = N_prev
        self.delta_s = delta_s
        self.h = h
        self.hr_history = deque(maxlen=20)
