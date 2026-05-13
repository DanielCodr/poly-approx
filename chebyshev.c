#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "taylor.c"
#include "gauss.c"

void chebyshev_coeffs(double (*func)(double), double a, double b, int n, double *coeffs){
    int m = n+1;
    double *x_nodes = (double*)malloc(m * sizeof(double));
    double *y_nodes = (double*)malloc(m * sizeof(double));


    double mid = (a+b)/2.0;
    double half_len = (b-a)/2.0;
    for (int k=0; k<m; k++){
        double angle = (2*k+1) * M_PI / (2*m);
        x_nodes[k] = mid + half_len * cos(angle);
        y_nodes[k] = func(x_nodes[k]);
    }

    //Vandermonde matrix
    double **V = malloc(m * sizeof(double*));
    for (int i=0; i<m; i++){
        V[i] = malloc(m * sizeof(double));
        double x = x_nodes[i];
        double pow_x = 1.0;
        for (int j=0; j<m; j++){
            V[i][j] = pow_x;
            pow_x *= x;
        }
    }

    if (gauss_solve(m, V, y_nodes, coeffs) != 0){
        fprintf(stderr, "Warning: Vandermonde matrix is singular.");
    }

    free(x_nodes);
    free(y_nodes);
    for (int i=0; i<m; i++) free(V[i]);
    free(V);

}

/*int main(){
    double a = -10, b= 10;
    int n = 5;
    double *coeffs = malloc((n+1)*sizeof(double));
    chebyshev_coeffs(func_exp, a, b, n, coeffs);

    for (int i=0; i<=n; i++){
        printf("c[%d] = %g\n", i, coeffs[i]);
    }
}*/





