// TODO: 1. Perform evaluation like for python code
//.      2. Describe up to date code

#include <stdio.h>
#include <stdlib.h>
#include "matio.h"
#include "TROIKA.h"
#include "TROIKA_config.h"

int main() {
    // 1. Load your dataset via matio (as established previously)
    const char *ppg_path = "../../datasets/IEEE_SPC_2015/Training_data/DATA_01_TYPE01.mat";
    mat_t *ppg_file = Mat_Open(ppg_path, MAT_ACC_RDONLY);
    if (!ppg_file) return 1;



    matvar_t *sig_var = Mat_VarRead(ppg_file, "sig");

    double *sig_data = (double *)(sig_var->data);
    
    int total_rows = sig_var->dims[0]; // e.g., 6 channels (1 PPG, 3 ACC, etc)
    int total_cols = sig_var->dims[1]; // Total length of the time-series signal

    // 2. Allocate C buffers for current working windows (Slices)
    float *ppg_window = malloc(WIN_LENGTH * sizeof(float));
    float *acc_x      = malloc(WIN_LENGTH * sizeof(float));
    float *acc_y      = malloc(WIN_LENGTH * sizeof(float));
    float *acc_z      = malloc(WIN_LENGTH * sizeof(float));


// 3. Sliding Window Loop across the Column-Major matrix
    // We increment 'start_col' by WIN_OVERLAP each iteration
    for (int start_col = 0; start_col + WIN_LENGTH <= total_cols; start_col += WIN_OVERLAP) {
        
        for (int i = 0; i < WIN_LENGTH; i++) {
            int current_col = start_col + i;
            
            // Row 1: PPG
            ppg_window[i] = (float)sig_data[1 + current_col * total_rows];
            
            // Row 3: Accelerometer X axis
            acc_x[i]      = (float)sig_data[3 + current_col * total_rows];
            
            // Row 4: Accelerometer Y axis
            acc_y[i]      = (float)sig_data[4 + current_col * total_rows];
            
            // Row 5: Accelerometer Z axis
            acc_z[i]      = (float)sig_data[5 + current_col * total_rows];
        }

        // 4. Pass the extracted float32 slices to your processing functions
        float32_t HR = troika_process(ppg_window, acc_x, acc_y, acc_z);
    }
    
    // Clean up
    free(ppg_window);
    free(acc_x);
    free(acc_y);
    free(acc_z);
    Mat_VarFree(sig_var);
    Mat_Close(ppg_file);

    return 0;
}