import cmsisdsp as dsp
import numpy as np

def ppg_decomposition (ppg_window, mag_window, config):
    # 2. Signal Decomposition
    # "Singular spectrum analysis (SSA) decomposes a time series into oscillatory components and
    # noise. It includes four steps: Embedding, Singular Value Decomposition (SVD), Grouping, and 
    # Reconstruction."

    # Step 1: Embedding
    # take a time-window and arrange it into a Trajectory Matrix (specifically a Hankel Matrix). 
    # This is done by taking shifted, overlapping segments of the time series and stacking them 
    # as rows. "In the Embedding Step, a time series y≜[y1,…,yM]T is mapped into an L×K matrix 
    # (K=M−L+1,L<M/2) called L-trajectory matrix"

    #TODO: Move this into config and implement it
    L = config.L
    vector_count = config.vector_count

    N_fft = config.N_fft
    low_freq = config.low_freq
    high_freq = config.high_freq
    samplerate = config.samplerate

    M = len(ppg_window)
    K = M - L + 1

    Y = np.zeros((L, K), dtype=np.float32)

    for i in range(L):
        Y[i, :] = ppg_window[i:(K+i)]

    # Step 2: Singular Value Decomposition (SVD)

    def svd_simultaneous_power_iteration(A, k, epsilon=0.00001):
        # Code from: https://builtin.com/articles/svd-algorithm
        # source https://mlwiki.org/index.php/Power_Iteration

        n_orig, m_orig = A.shape
        if k is None:
            k=min(n_orig,m_orig)
        A_orig=A.copy()
        if n_orig > m_orig:
            _, A_T = dsp.arm_mat_trans_f32(A)
            _, A = dsp.arm_mat_mult_f32(A_T, A)
            n, m = A.shape
        elif n_orig < m_orig:
            _, A_T = dsp.arm_mat_trans_f32(A)
            _, A = dsp.arm_mat_mult_f32(A, A_T)
            n, m = A.shape
        else:
            n,m=n_orig, m_orig
            
        Q = np.random.rand(n, k)
        R = np.random.rand(k, k)

        _, _, Q_out, _ = dsp.arm_mat_qr_f32(Q,0.1,R,Q)
        Q = Q_out[:, :k]
        Q_prev = Q_out
        #this part does the block power iteration
        for i in range(K):
            _, Z = dsp.arm_mat_mult_f32(A, Q)
            _, R_out, Q_out, _ = dsp.arm_mat_qr_f32(Z,0.1,R,Q)
            Q = Q_out[:, :k]
            R = R_out[:k, :]
            #err = ((Q - Q_prev) ** 2).sum()
            _, Q_diff = dsp.arm_mat_sub_f32(Q, Q_prev)
            Q_diff_sqrt = dsp.arm_mult_f32(Q_diff,Q_diff) 
            err = dsp.arm_accumulate_f32(Q_diff_sqrt)
            Q_prev = Q
            if err < epsilon:
                break
        _, R_idx = R.shape
        singular_values = np.zeros([R_idx])
        for idx in range(R_idx):
            _, singular_values[idx] = dsp.arm_sqrt_f32(np.abs(R[idx,idx]))
        # singular_values=np.sqrt(np.abs(np.diag(R))) 
        # Safe element-wise reciprocal to avoid Singular Matrix crashes
        inv_s = np.zeros(singular_values.shape)
        for idx in range(len(singular_values)):
            if(singular_values[idx]>1e-12):
                inv_s[idx] = 1.0 / singular_values[idx]
            else:
                inv_s[idx] = 0.0
        # 3. Corrected SVD Reconstruction Math
        if n_orig < m_orig: 
            # U (left_vecs) comes from the columns of Q
            left_vecs = Q                              # Shape: (400 x k)
            _, left_vecs_T = dsp.arm_mat_trans_f32(left_vecs)
            _, T1_inst = dsp.arm_mat_mult_f32(left_vecs_T, A_orig)

            right_vecs = np.zeros(T1_inst.shape)
            
            for idx in range(len(inv_s)):
                scale = inv_s[idx]
                right_vecs[idx,:] = dsp.arm_scale_f32(T1_inst[idx,:],scale)      
        elif n_orig == m_orig:
            left_vecs = Q                                 # Shape: (n x k)
            _, right_vecs = dsp.arm_mat_trans_f32(left_vecs) # Shape: (k x n)
        else: # n_orig > m_orig
            # V (right_vecs) comes from the columns of Q, so V^T is Q.T
            _, right_vecs = dsp.arm_mat_trans_f32(Q)  

            _, T1_inst = dsp.arm_mat_mult_f32(A_orig, Q)
            left_vecs = np.zeros(T1_inst.shape)
            
            for idx in range(len(inv_s)):
                scale = inv_s[idx]
                left_vecs[:,idx] = dsp.arm_scale_f32(T1_inst[:,idx],scale)
        return left_vecs, singular_values, right_vecs

    U, s, Vt = svd_simultaneous_power_iteration(Y, vector_count)

    # Step 3: Grouping 
    # A. Estimate dominant frequencies in Acc
    # Zero-pad the 1000 samples to the next power of 2 (1024)


    padded_signal = np.zeros(N_fft, dtype=np.float32)
    padded_signal[:len(mag_window)] = mag_window
            
    # Execute the Real FFT
    rfft_instance = dsp.arm_rfft_fast_instance_f32()
    status = dsp.arm_rfft_fast_init_f32(rfft_instance, N_fft)
    fft_output_complex = dsp.arm_rfft_fast_f32(rfft_instance, padded_signal, 0)

    # 5. Calculate Magnitudes
    # The output buffer is packed as: [R0, I0, R1, I1, R2, I2...]
    # We want the absolute magnitude of each complex bin: sqrt(R^2 + I^2)
    # CMSIS-DSP provides an optimized function to calculate vector magnitudes
    # We pass it the interleaved array, and it populates our magnitude array
    FFT_magnitudes_acc = dsp.arm_cmplx_mag_f32(fft_output_complex)

    idx_low = int(np.round((low_freq * N_fft) / samplerate))
    idx_max = int(np.round((high_freq * N_fft) / samplerate))
    slice_f32 = FFT_magnitudes_acc[idx_low:idx_max]
    mean_val = dsp.arm_mean_f32(slice_f32)
    std_val  = dsp.arm_std_f32(slice_f32)

    relative_peak_indices = []
    last_peak_idx = -1  # Initialize to allow a peak at index 0
    dynamic_height_threshold = mean_val + (0.7 * std_val)
    # Perform localized Peak Detection Loop (Optimized Element-wise comparison)
    # A point is a peak if it's greater than its neighbors AND above the threshold
    for i in range(1, len(slice_f32) - 1):
        current_val = slice_f32[i]
        
        # Condition A: Local Maxima check
        if current_val > slice_f32[i - 1] and current_val > slice_f32[i + 1]:
            # Condition B: Adaptive Height Threshold check
            if current_val > dynamic_height_threshold:
                # Condition C: Minimum Distance separation check
                if (i - last_peak_idx) >= 3:
                    relative_peak_indices.append(i)
                    last_peak_idx = i
    # Calculate the true physical frequency
    ACC_dominant_freq_hz = [((idx_low + rel_idx) * samplerate) / N_fft for rel_idx in relative_peak_indices]

    if 'N_prev' in locals() or 'N_prev' in globals():
        HR_freq = estimated_freqs[N_est]
        for peak in ACC_dominant_freq_hz:
            difference = peak- HR_freq
            if difference < 0.2 and difference > -0.2:
                ACC_dominant_freq_hz.remove(peak)

    # B. Estimate dominant frequencies of left-singular vectors (U)
    _, num_components = U.shape
    U_dominant_frequencies = np.zeros(num_components, dtype=np.float32)
    # Iterate through the columns (components)
    for i in range(num_components):
        component_vector = U[:, i]
        padded_signal = np.zeros(N_fft, dtype=np.float32)
        padded_signal[:len(component_vector)] = component_vector
        fft_output_complex = dsp.arm_rfft_fast_f32(rfft_instance, padded_signal, 0)

        FFT_magnitudes = dsp.arm_cmplx_mag_f32(fft_output_complex)
        peak_value, peak_index = dsp.arm_max_f32(FFT_magnitudes)
        
        dominant_frequency_hz = (peak_index * samplerate) / N_fft
        U_dominant_frequencies[i] = dominant_frequency_hz

    # Step 4. Reconstructing

    Trajectory_reconstructed = np.zeros((L, K), dtype=np.float32)
    u_col_2d = np.zeros((L, 1), dtype=np.float32)
    v_row_2d = np.zeros((1, K), dtype=np.float32)

    # --- 3. The Reconstruction Loop ---
    # We loop through the singular values up to length L (the number of components)
    for i in range(len(s)):
        sigma = s[i]
        
        # If dominat frequency of component is out of range, skip
        if (U_dominant_frequencies[i] > 5.0):
            continue
        if (U_dominant_frequencies[i] < 0.3):
            continue
        # Skip if component is associated with movement
        is_motion_artifact = False
        for ACC_freq in ACC_dominant_freq_hz:
            difference = U_dominant_frequencies[i] - ACC_freq
            if difference < 0.2 and difference > -0.2:
                is_motion_artifact = True
                break # Breaks out of the ACC loop
                
        if is_motion_artifact:
            continue #
        
        if sigma == 0.0:
            continue
                
        # Extract the i-th component vectors and load them into our 2D buffers
        u_col_2d[:, 0] = U[:, i] 
        v_row_2d[0, :] = Vt[i, :] 
        
        # Outer Product: (L x 1) multiplied by (1 x K) yields an (L x K) matrix
        _, component_matrix = dsp.arm_mat_mult_f32(u_col_2d, v_row_2d)
        
        # Scale by the singular value weight
        _, scaled_component_matrix = dsp.arm_mat_scale_f32(component_matrix, sigma)
        _, Trajectory_reconstructed = dsp.arm_mat_add_f32(Trajectory_reconstructed, scaled_component_matrix)   


    reconstructed_signal = np.zeros(M, dtype=np.float32)
    counts = np.zeros(M, dtype=np.float32)

    for i in range(L):
        for j in range(K):
            # The anti-diagonal index in the 1D array is simply the sum of row and column indices
            time_index = i + j
            
            # Accumulate the value from the matrix into the 1D signal
            reconstructed_signal[time_index] += Trajectory_reconstructed[i, j]
            
            # Increment the overlap counter for this specific time step
            counts[time_index] += 1.0

    # Divide by counts to get the True Mathematical Average
    reconstructed_signal /= counts
    ppg_window = reconstructed_signal
    return reconstructed_signal