// TODO: 1. Perform evaluation like for python code
//.      2. Describe up to date code

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <dirent.h>
#include <unistd.h>
#include "matio.h"
#include "TROIKA.h"
#include "TROIKA_config.h"

#define MAX_PATH 1024

typedef struct {
    char ppg_path[MAX_PATH];
    char trueBPM_path[MAX_PATH];
} FilePair;

// Utility function to check if a filename matches "DATA_XX_TYPEXX.mat"
int is_ppg_file(const char *filename) {
    int xx1, xx2;
    // Ensure exact match format without trailing characters before .mat
    return (sscanf(filename, "DATA_%d_TYPE%d.mat", &xx1, &xx2) == 2) &&
           (strstr(filename, "_BPMtrace.mat") == NULL);
}

FilePair* find_dataset_pairs(const char *dir_path, size_t *count) {
    DIR *dir = opendir(dir_path);
    if (!dir) {
        perror("Failed to open directory");
        *count = 0;
        return NULL;
    }

    size_t capacity = 10;
    *count = 0;
    FilePair *pairs = malloc(capacity * sizeof(FilePair));

    struct dirent *entry;
    while ((entry = readdir(dir)) != NULL) {
        if (is_ppg_file(entry->d_name)) {
            char ppg_full_path[MAX_PATH];
            char bpm_full_path[MAX_PATH];
            char prefix[MAX_PATH];

            // Build full PPG path
            snprintf(ppg_full_path, sizeof(ppg_full_path), "%s/%s", dir_path, entry->d_name);

            // Strip ".mat" extension to construct the corresponding BPM trace path
            size_t len = strlen(entry->d_name);
            strncpy(prefix, entry->d_name, len - 4);
            prefix[len - 4] = '\0';

            snprintf(bpm_full_path, sizeof(bpm_full_path), "%s/%s_BPMtrace.mat", dir_path, prefix);

            // Check if corresponding _BPMtrace.mat file exists on disk
            if (access(bpm_full_path, F_OK) == 0) {
                if (*count >= capacity) {
                    capacity *= 2;
                    pairs = realloc(pairs, capacity * sizeof(FilePair));
                }

                strncpy(pairs[*count].ppg_path, ppg_full_path, MAX_PATH);
                strncpy(pairs[*count].trueBPM_path, bpm_full_path, MAX_PATH);
                (*count)++;
            }
        }
    }

    closedir(dir);
    return pairs;
}

int main() {
    // 1. Load your dataset via matio 
    const char *folder_path = "../../datasets/IEEE_SPC_2015/Training_data";
    size_t count = 0;

    FilePair *dataset_pairs = find_dataset_pairs(folder_path, &count);

    for (size_t file_idx = 0; file_idx < count; file_idx++) {
        const char *data_ptr = strstr(dataset_pairs[file_idx].ppg_path, "DATA_");
        int number = 0;
        sscanf(data_ptr + 5, "%d", &number);
        printf("Recording:     %d\n", number);
        const char *ppg_path = dataset_pairs[file_idx].ppg_path;
        const char *trueBPM_path = dataset_pairs[file_idx].trueBPM_path;
        troika_restart();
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




        mat_t *trueBPM_file = Mat_Open(trueBPM_path, MAT_ACC_RDONLY);
        if (!trueBPM_file) return 1;

        matvar_t *trueBPM_var = Mat_VarRead(trueBPM_file, "BPM0");
        double *trueHR = (double *)(trueBPM_var->data);
        int total_windows = trueBPM_var->dims[0];
        int window_idx = 0;
        float estimatet_BPM[total_windows];
        float average_absolut_error = 0;
        float average_absolute_error_percentage = 0;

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
            average_absolut_error += fabs(HR - (float)trueHR[window_idx]);
            average_absolute_error_percentage += (fabs(HR - (float)trueHR[window_idx])) / (float)trueHR[window_idx];
            estimatet_BPM[window_idx] = HR;
            window_idx++;
            printf("\rWindow: %d", window_idx);
            printf(" Average absolute error: %f", average_absolut_error/window_idx);
            fflush(stdout);
            
        }
        printf("\rAverage absolute error: %f\r\n", average_absolut_error/total_windows);
        printf("Average absolute percentage error: %f\r\n", average_absolute_error_percentage/total_windows);

        char buffer[16];
        
        // %02d formats an integer with at least 2 digits, padded with leading zeros
        snprintf(buffer, sizeof(buffer), "estBPM_%02d_C.csv", number);
        save_signal_to_csv(buffer, estimatet_BPM, total_windows);
        // Clean up
        free(ppg_window);
        free(acc_x);
        free(acc_y);
        free(acc_z);
        Mat_VarFree(sig_var);
        Mat_Close(ppg_file);

        Mat_VarFree(trueBPM_var);
        Mat_Close(trueBPM_file);
    }
    free(dataset_pairs);

    return 0;
}