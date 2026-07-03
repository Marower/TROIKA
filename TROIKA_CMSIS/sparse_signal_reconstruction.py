import cmsisdsp as dsp
import numpy as np

def sparse_signal_reconstruction (ppg_frame, config):
    # 4. Sparse Signal Reconstruction (SSR) for spectrum estimation 
    # Technique that identifies the frequency components of a signal by solving an optimization problem.
    # y=Φx+n
    # y: 1000 samples from a PPG sensor
    # Φ (The Dictionary): A matrix where each column is  a specific frequency.
    # x (The Spectrum): The weights of those frequencies.

    # "When performing SSR with the model (7)–​(9), the size of Φ is very large, implying large computational load. 
    # However, a simple pruning procedure to Φ before running SSR algorithms can largely reduce computational load. 
    # The signal has been bandpass filtered from 0.4 to 5 Hz. Thus, only the spectrum coefficients with the location 
    # indexes Nf satisfying Nf∈IΦ have nonzero values"

    #TODO: Move this into config and implement it
    N = len(ppg_frame)
    samplerate = config.samplerate
    low_freq = config.low_freq
    high_freq = config.high_freq
    # Calculate bin indices
    k_min = int(np.floor(low_freq * N / samplerate))
    k_max = int(np.ceil(high_freq * N / samplerate))

    # "Therefore, we suggest setting N such that each frequency grid fs/N*60 corresponds 
    # to about 1 BPM. Since in our experiments fs=125 Hz, we set N=4096. Also, since each
    # time window lasts T=8 s, M=8×125=1000."
    density = config.density # Since we use only part of the window (~4%) 4096*0.04~=200
    iterations=config.iterations
    mu = config.mu  # Step size (Learning rate)
    
    I_phi = np.linspace(k_min, k_max, density)

    # Generate the matrix
    M_idx = np.arange(N)[:, np.newaxis]
    # Use np.exp() instead of np.e ** (...) for better numerical stability
    exponent = 1j * 2 * np.pi / N * M_idx * I_phi

    # 2. Generate the complex matrix
    Phi_complex = np.exp(exponent).astype(np.complex64)


    # If ppg_window is (1000,), ppg_complex becomes (1000,) of complex64
    ppg_complex = ppg_frame.astype(np.complex64)

    # Calculate the norm of each column
    # (axis=0 because Phi is N_samples x N_frequencies)
    column_norms = np.linalg.norm(Phi_complex, axis=0)

    # Divide each column by its norm
    # This ensures each column has an L2 norm of exactly 1.0
    Phi_complex = Phi_complex / column_norms

    Phi_T = np.transpose(Phi_complex)
    # Convert to CMSIS complex number notation
    ppg_cmsis = ppg_complex.view(np.float32)
    Phi_cmsis = Phi_complex.view(np.float32)
    Phi_T_cmsis = Phi_T.copy().view(np.float32)

    # Initialize x as (2M,) real (M frequencies, each has a Real and Imag component)
    x_cmsis = np.zeros(2 * Phi_complex.shape[1], dtype=np.float32)

    K=int(np.ceil(0.15*density)) #Number of frequencies to keep (Sparsity)


    for _ in range(iterations):
        # A. Calculate Prediction: prediction = Phi @ x

        predictions = np.zeros(Phi_cmsis.shape[0]*2)
        for i in range(Phi_cmsis.shape[0]):
            row_to_process = np.ascontiguousarray(Phi_cmsis[i, :])
            res = dsp.arm_cmplx_dot_prod_f32(row_to_process, x_cmsis)
        
            predictions[i*2] = res[0]
            predictions[i*2+1] = res[1]
        # B. Calculate Residual: r = y - y_hat
        residual = dsp.arm_sub_f32(ppg_cmsis, predictions)
    
        # C. Gradient Step: x = x + mu * (Phi_real_T @ residual)
        # We need the transpose of the real-equivalent matrix
        # grad will hold 38 complex numbers (76 floats)
        grad = np.zeros(Phi_T_cmsis.shape[0]*2, dtype=np.float32)

        for j in range(Phi_T_cmsis.shape[0]):
            # 1. Extract the j-th row of the transposed matrix
            # (This is the j-th frequency column from the original Phi)
            # Length: 2 * 999 = 1998 floats
            basis_function_j = Phi_T_cmsis[j, :]
            
            # 2. Complex Dot Product: Basis_j . Residual
            # Returns (real, imag) tuple
            res_r, res_i = dsp.arm_cmplx_dot_prod_f32(basis_function_j, residual)
            
            # 3. Store in the interleaved grad vector
            grad[2 * j] = res_r
            grad[2 * j + 1] = res_i
        step = dsp.arm_scale_f32(grad, mu)
        x_cmsis = dsp.arm_add_f32(x_cmsis, step)
        # D. Hard Thresholding (Sparsity)
        magnitudes = dsp.arm_cmplx_mag_f32(x_cmsis)
        M = len(magnitudes)
        top_indices = np.zeros(K, dtype=np.int32)

        # Keep only top K frequencies
        for k in range(K):
            # arm_max_f32 returns (value, index)
            _, max_idx = dsp.arm_max_f32(magnitudes)
            top_indices[k] = max_idx
            
            # Mask the value so it isn't picked again
            magnitudes[max_idx] = -1e38 
            
        for q in range(M):
            if q not in top_indices:
                x_cmsis[q*2] = 0
                x_cmsis[q*2+1] = 0
    # Result of SSR
    magnitudes = dsp.arm_cmplx_mag_f32(x_cmsis)
    estimated_freqs = I_phi * samplerate / N
    return magnitudes, estimated_freqs