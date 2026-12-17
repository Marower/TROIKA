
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


static int has_suffix(const char *s, const char *suf) {
    size_t slen = strlen(s);
    size_t xlen = strlen(suf);
    return slen >= xlen && strcmp(s + slen - xlen, suf) == 0;
}

static int is_ppg_file(const char *name) {
    return strncmp(name, "DATA_", 5) == 0 &&
           has_suffix(name, ".mat") &&
           !has_suffix(name, "_BPMtrace.mat") &&
           !has_suffix(name, "_BMPtrace.mat");
}

FilePair* find_dataset_pairs(const char *dir_path, size_t *count) {
    *count = 0;
    DIR *dir = opendir(dir_path);
    if (!dir) {
        perror("Failed to open directory");
        return NULL;
    }

    size_t capacity = 16;
    FilePair *pairs = malloc(capacity * sizeof(FilePair));
    if (!pairs) {
        closedir(dir);
        return NULL;
    }

    struct dirent *entry;
    while ((entry = readdir(dir)) != NULL) {
        if (!is_ppg_file(entry->d_name)) {
            continue;
        }

        size_t name_len = strlen(entry->d_name);
        if (name_len <= 4) {
            continue;
        }

        char prefix[MAX_PATH];
        size_t stem_len = name_len - 4;
        if (stem_len >= sizeof(prefix)) {
            stem_len = sizeof(prefix) - 1;
        }
        memcpy(prefix, entry->d_name, stem_len);
        prefix[stem_len] = '\0';

        char ppg_full_path[MAX_PATH];
        char bpm_full_path[MAX_PATH];
        snprintf(ppg_full_path, sizeof(ppg_full_path), "%s/%s", dir_path, entry->d_name);
        snprintf(bpm_full_path, sizeof(bpm_full_path), "%s/%s_BPMtrace.mat", dir_path, prefix);

        /* Fall back to same file if separate _BPMtrace.mat does not exist */
        if (access(bpm_full_path, F_OK) != 0) {
            snprintf(bpm_full_path, sizeof(bpm_full_path), "%s", ppg_full_path);
        }

        if (*count >= capacity) {
            capacity *= 2;
            FilePair *tmp = realloc(pairs, capacity * sizeof(FilePair));
            if (!tmp) {
                free(pairs);
                closedir(dir);
                *count = 0;
                return NULL;
            }
            pairs = tmp;
        }

        snprintf(pairs[*count].ppg_path, MAX_PATH, "%s", ppg_full_path);
        snprintf(pairs[*count].trueBPM_path, MAX_PATH, "%s", bpm_full_path);
        (*count)++;
    }

    closedir(dir);
    return pairs;
}

int main() {
    // 1. Load your dataset via matio 
    //const char *folder_path = "../../datasets/IEEE_SPC_2015/Training_data"; //TROIKA Dataset
    //const char *folder_path = "../../datasets/EarSet_synchronized";
    const char *folder_path = "../../datasets/SRR_plot";
    size_t count = 0;

    FilePair *dataset_pairs = find_dataset_pairs(folder_path, &count);

    for (size_t file_idx = 0; file_idx < count; file_idx++) {
        const char *ppg_path = dataset_pairs[file_idx].ppg_path;
        const char *trueBPM_path = dataset_pairs[file_idx].trueBPM_path;

        int number = 0;
        char tag[128] = "unknown";

        const char *data_ptr = strstr(ppg_path, "DATA_");
        if (data_ptr != NULL) {
            const char *after_prefix = data_ptr + 5; /* skip "DATA_" */

            if (sscanf(after_prefix, "%d", &number) == 1) {
                /* Advance past the subject number digits */
                const char *p = after_prefix;
                while (*p >= '0' && *p <= '9') {
                    p++;
                }

                /* Optional: extract everything after "_<number>_" up to ".mat" (or end of string) */
                if (*p == '_') {
                    p++; /* skip '_' */
                    const char *ext = strstr(p, ".mat");
                    size_t len = (ext != NULL) ? (size_t)(ext - p) : strlen(p);
                    if (len > 0) {
                        if (len >= sizeof(tag)) {
                            len = sizeof(tag) - 1;
                        }
                        memcpy(tag, p, len);
                        tag[len] = '\0';
                    }
                }
            }
        }

        printf("Recording:     %d (%s)\n", number, tag);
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
    
        float estimatet_BPM[total_windows];
        
        for (int channel_idx = 0; channel_idx<1; channel_idx++)
        {
        troika_restart();
        float average_absolut_error = 0;
        float average_absolute_error_percentage = 0;
        int window_idx = 0;
    // 3. Sliding Window Loop across the Column-Major matrix
        // We increment 'start_col' by WIN_OVERLAP each iteration
        uint16_t counter = 0;
        for (int start_col = 0; start_col + WIN_LENGTH <= total_cols; start_col += WIN_OVERLAP) {
            counter++;
            if(counter==29)
            {
                counter=29;
            }
            for (int i = 0; i < WIN_LENGTH; i++) {
                int current_col = start_col + i;
                
                // Row 1 and 2: PPG
                ppg_window[i] = (float)sig_data[1 + channel_idx + current_col * total_rows];
                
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
        printf("For channel: %d\r\n", channel_idx);

        char buffer[50];
        
        // %02d formats an integer with at least 2 digits, padded with leading zeros
        snprintf(buffer, sizeof(buffer), "estBPM_%01d_%02d_%s.csv", channel_idx, number, tag);
        save_signal_to_csv(buffer, estimatet_BPM, total_windows);
        }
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