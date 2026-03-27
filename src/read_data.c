#include "myheader.h"

int read_data(double **data, int *Ndays){
 // Loading data
    int size_of_string = 100;
    char path[size_of_string];
    char filename[6][size_of_string];
    // Filenames
    strcpy(path, "../data_Julien/");
    snprintf(filename[0], size_of_string, "%s%s", path, "tsave.txt");
    snprintf(filename[1], size_of_string, "%s%s", path, "Twall1.txt");
    snprintf(filename[2], size_of_string, "%s%s", path, "Twall2.txt");
    snprintf(filename[3], size_of_string, "%s%s", path, "Twall3.txt");
    snprintf(filename[4], size_of_string, "%s%s", path, "Tx0.txt");
    snprintf(filename[5], size_of_string, "%s%s", path, "TxL.txt");
    // Reading number of data points
    *Ndays = 0;
    FILE *file = fopen(filename[0], "r");
    if(file == NULL){
        printf("Error opening file %s\n", filename[0]);
        return 1;
    }else {
        int line_count = 0;
        char ch;
        while((ch = fgetc(file)) != EOF){
            if(ch == '\n')line_count++;
        }
        *Ndays = line_count;
    }
    fclose(file);
    // Reading data
    *data = calloc(*Ndays * 6, sizeof(double));
    for(int i = 0; i < 6; i++){
        FILE *file = fopen(filename[i], "r");
        if(file == NULL){
            printf("Error opening file %s\n", filename[i]);
            return 1;
        }
        for(int j = 0; j < *Ndays; j++){
            fscanf(file, "%lf", &(*data)[i * (*Ndays) + j]);
        }
        fclose(file);
    }
    return 0;
}