#ifndef GAUSS_H
#define GAUSS_H


#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#define TINY 1e-12


int gauss_solve(int n, double **A, double *b, double *x){
    int i, j, k, max_row;
    double tmp, factor;

    double **aug = malloc(n * sizeof(double*));
    for (i = 0; i<n; i++){
        aug[i] = malloc((n+1) * sizeof(double));
        for (j=0; j<n; j++) aug[i][j] = A[i][j];
        aug[i][n] = b[i];
    }

    //Forward elimination
    for (k=0; k<n; k++){
        max_row = k;
        double max_val = fabs(aug[k][k]);
        for (i=k+1; i<n; i++){
            if (fabs(aug[i][k]) > max_val) {
                max_val = fabs(aug[i][k]);
                max_row = i;
            }
        }

        if (max_val < TINY) {
            for (i=0; i<n; i++) free(aug[i]);
            free(aug);
            return -1;
        }

        if (max_row != k){
            double *tmp_row = aug[k];
            aug[k] = aug[max_row];
            aug[max_row] = tmp_row;
        }

        for (i=k+1; i<n; i++){
            factor = aug[i][k] / aug[k][k];
            for (j=k; j<=n; j++){
                aug[i][j] -= factor * aug[k][j];
            }
        }
    }

        //Back sub


    for (i=n-1; i>=0; i--){
        double sum = 0.0;
        for (j=i+1; j<n; j++){
            sum += aug[i][j] * x[j];
        }
        x[i] = (aug[i][n] - sum) / aug[i][i];
    }

    for (i=0; i<n; i++) free(aug[i]);
    free(aug);
    return 0;

}

/*int main(){
    int n = 3;
    double *A[3];
    double b[3] = {6, 5, -1};
    double x[3];

    A[0] = (double[]){2, -1, 0};
    A[1] = (double[]){-1, 2, -1};
    A[2] = (double[]){0, -1, 2};

    if (gauss_solve(n, A, b, x) == 0){
        printf("Solution:\n");
        for (int i=0; i<n; i++){
            printf("x[%d] = %lf\n", i, x[i]);
        }
    } else {
        printf("The system has no unique solution.\n");
    }

    return 0;

}*/
#endif