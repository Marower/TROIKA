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

from pathlib import Path
import re

def get_dataset_pairs(data_dir):
    path = Path(data_dir)
    
    # Pattern to capture the core identifier, e.g., "DATA_01_TYPE01"
    # It avoids matching the "_BPMtrace" part as the base identifier
    pattern = re.compile(r'^(DATA_\d+_TYPE\d+)(?!_BPMtrace)\.mat$')
    
    pairs = []
    
    # Iterate through all files in the directory
    for file in path.iterdir():
        match = pattern.match(file.name)
        if match:
            base_identifier = match.group(1)
            
            # Construct the expected path for the corresponding BPM trace file
            hr_filename = f"{base_identifier}_BPMtrace.mat"
            hr_file = path / hr_filename
            
            # Verify that the companion HR file actually exists before pairing
            if hr_file.exists():
                pairs.append({
                    'ppg_path': str(file),
                    'hr_path': str(hr_file)
                })
                
    # Sort pairs alphabetically by filename so they process in order (DATA_01, DATA_02...)
    pairs.sort(key=lambda x: x['ppg_path'])
    return pairs

# --- Example Usage ---
dataset_folder = 'datasets/IEEE_SPC_2015/Training_data'
file_pairs = get_dataset_pairs(dataset_folder)

config = TROIKAConfig()
winLength = int(np.floor(config.samplerate*config.winDuration))
winOverlap = int(np.floor(config.samplerate*config.winOverlap))

idx = 1
my_iterator = iter(file_pairs)

# Skip the first element safely
#next(my_iterator, None)
#idx += 1
for pair in my_iterator:
      print(f"Processing Pair:")
      print(f"  PPG: {pair['ppg_path']}")
      print(f"  HR : {pair['hr_path']}\n")
      # Load dataset, run script in terminal with TROIKA folder
      ppg_path = pair['ppg_path']
      hr_path = pair['hr_path']       

      TROIKA = TroikaEstimator(config)


      hr_dataset = scipy.io.loadmat(hr_path)
      ground_truth_hr = hr_dataset['BPM0']

      ppg_dataset = scipy.io.loadmat(ppg_path)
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

            ppg_window = PPG_slices[iteration]

            acc_window = ACC_slices[:,iteration,:]
            x = ACC_slices[0,iteration,:]
            y = ACC_slices[1,iteration,:]
            z = ACC_slices[2,iteration,:]

            HR = TROIKA.estimate_frame_hr (ppg_window,acc_window)
            average_absolut_error += abs(HR - ground_truth_hr[iteration])
            average_absolute_error_percentage += (abs(HR - ground_truth_hr[iteration])) / ground_truth_hr[iteration]
            BPM.append(HR)

      data_to_save = {"Estimations": BPM}

      filename = f"est_BPM_{idx:02d}.mat" 
      idx +=1
      scipy.io.savemat(filename, data_to_save)
      print("\rError 1: ")
      print(average_absolut_error/data_shape[0])

      print("Error 2: ")
      print(average_absolute_error_percentage/data_shape[0])