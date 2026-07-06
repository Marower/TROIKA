'''
17.06.2026 
TODO: 1. Convert this into python script that evaluate whole file
      2. Compare accuracy with reported in original paper
'''

# Load packages

import numpy as np
from numpy.lib.stride_tricks import sliding_window_view
import scipy.io
from TROIKA_config import TROIKAConfig
from TROIKA_CMSIS.TROIKA_estimator import TroikaEstimator

config = TROIKAConfig()
winLength = int(np.floor(config.samplerate*config.winDuration))
winOverlap = int(np.floor(config.samplerate*config.winOverlap))


TROIKA = TroikaEstimator(config)

# Load dataset, run script in terminal with TROIKA folder
ppg_path = 'datasets/IEEE_SPC_2015/Training_data/DATA_01_TYPE01.mat'
hr_path = 'datasets/IEEE_SPC_2015/Training_data/DATA_01_TYPE01_BPMtrace.mat'
ppg_dataset = scipy.io.loadmat(ppg_path)
hr_dataset = scipy.io.loadmat(hr_path)
ground_truth_hr = hr_dataset['BPM0']

ppg = ppg_dataset['sig'][1]
acc = ppg_dataset['sig'][3:,:]
# Convert your PPG and Acc arrays immediately after loading/creating
ppg = ppg.astype(np.float32)
acc = acc.astype(np.float32)

PPG_slices = sliding_window_view(ppg,winLength)[::winOverlap,:]
ACC_slices = sliding_window_view(acc, window_shape=winLength, axis=1)[:,::winOverlap]

data_shape = PPG_slices.shape

average_absolut_error = 0
average_absolute_error_percentage = 0
BPM = []
for iteration in range(data_shape[0]):
      print(f"\rIteration: {iteration + 1}/{data_shape[0]}", end="")
      if iteration == 55:
            print("problem")
      if iteration == 78:
            print("problem")
      ppg_window = PPG_slices[iteration]

      acc_window = ACC_slices[:,iteration,:]
      x = ACC_slices[0,iteration,:]
      y = ACC_slices[1,iteration,:]
      z = ACC_slices[2,iteration,:]

      HR = TROIKA.estimate_frame_hr (ppg_window,acc_window)
      average_absolut_error += abs(HR - ground_truth_hr[iteration])
      average_absolute_error_percentage += (abs(HR - ground_truth_hr[iteration])) / ground_truth_hr[iteration]
      BPM.append(HR)
# TODO: Debug peak tracking, error is enourmous...
# It lose track in 50 iteration...
data_to_save = {"Estimations": BPM}

# 3. Save it to a .mat file
scipy.io.savemat("est_BPM.mat", data_to_save)
print("Error 1: ")
print(average_absolut_error/data_shape[0])

print("Error 2: ")
print(average_absolute_error_percentage/data_shape[0])