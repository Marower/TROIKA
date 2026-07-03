import cmsisdsp as dsp
import numpy as np

def denoise_signals (ppg_frame, acc_frame, config):
    # Predefined ACC format
    x = acc_frame[0,:]
    y = acc_frame[1,:]
    z = acc_frame[2,:]

    # 1. Bandpass Filtering
    # "Before TROIKA starts, the raw PPG signal and the acceleration signal in a given time window are first 
    # bandpass filtered from 0.4 and 5 Hz. This preprocessing removes noise and MA outside of the frequency
    # band of interest, which also sparsifies the spectra."
    # coefficients design using instruction from:
    # https://arm-software.github.io/CMSIS-DSP/v1.15.0/group__FIRLPF.html
    #  h = fir1(30,[0.5/62.5, 4/62.5])
    # coefficients = fliplr(h)

    coefficients = config.coefficients
    NUM_TAPS = config.num_taps
    BLOCK_SIZE = config.block_size

    #arm_fir_instance_q31 sFIR;
    firF32 = dsp.arm_fir_instance_f32()
    firState = np.zeros(NUM_TAPS + BLOCK_SIZE - 1, dtype=np.float32)
    #/* Initialize the FIR filter */
    #arm_fir_init_q31(&sFIR, NUM_TAPS, firCoeffs, firState, BLOCK_SIZE);
    # Corrected: Only 4 arguments
    dsp.arm_fir_init_f32(firF32, NUM_TAPS, coefficients, firState)
    #/* Apply the FIR filter to the input data and measure how many cycles this takes */
    #arm_fir_q31(&sFIR, input, output, BLOCK_SIZE);
    # Use the instance object to call the processing function
    output = np.zeros(1000, dtype=np.float32)

    for i in range(0, 1000, BLOCK_SIZE):
        # Grab a slice of 32 samples
        input_chunk = ppg_frame[i : i + BLOCK_SIZE]
        
        # Process the chunk (the state buffer updates automatically)
        output_chunk = dsp.arm_fir_f32(firF32, input_chunk)
        
        # Store it back
        output[i : i + BLOCK_SIZE] = output_chunk


    ppg_out = output
    #end = k_cycle_get_32();

    # Also Filter Acceleration data
    ACC_X_squred = dsp.arm_mult_f32(x, x)  
    ACC_Y_squred = dsp.arm_mult_f32(y, y)  
    ACC_Z_squred = dsp.arm_mult_f32(z, z)

    sum_xyz = dsp.arm_add_f32(ACC_X_squred, ACC_Y_squred, ) 
    sum_xyz = dsp.arm_add_f32(sum_xyz, ACC_Z_squred)    

    N_fft = 1024
    ACC_mag = np.zeros(len(sum_xyz), dtype=np.float32)
    for i in range(len(sum_xyz)):
        _, mag = dsp.arm_sqrt_f32(sum_xyz[i])
        ACC_mag[i] = mag #TODO: During C implementatio check 
        # arm_vsqrt_f32 function

    #arm_fir_instance_q31 sFIR;
    firF32 = dsp.arm_fir_instance_f32()
    firState = np.zeros(NUM_TAPS + BLOCK_SIZE - 1, dtype=np.float32)
    #/* Initialize the FIR filter */
    #arm_fir_init_q31(&sFIR, NUM_TAPS, firCoeffs, firState, BLOCK_SIZE);
    # Corrected: Only 4 arguments
    dsp.arm_fir_init_f32(firF32, NUM_TAPS, coefficients, firState)

    #arm_fir_q31(&sFIR, input, output, BLOCK_SIZE);
    # Use the instance object to call the processing function
    output = np.zeros(1000, dtype=np.float32)

    for i in range(0, 1000, BLOCK_SIZE):
        # Grab a slice of 32 samples
        input_chunk = ACC_mag[i : i + BLOCK_SIZE]
        
        # Process the chunk (the state buffer updates automatically)
        output_chunk = dsp.arm_fir_f32(firF32, input_chunk)    
        # Store it back
        output[i : i + BLOCK_SIZE] = output_chunk

    mag_out = output
    return ppg_out, mag_out