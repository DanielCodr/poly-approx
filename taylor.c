#ifndef TAYLOR_H
#define TAYLOR_H

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

double eval_horner(const double *coeff, int n, double x){
    double result = coeff[n];
    for (int i=n-1; i>=0; i--){
        result = result * x + coeff[i];
    }
    return result;
}

double eval_taylor(const double *coeff, int n, double x, double x0){
    double t = x-x0;
    return eval_horner(coeff, n, t);
}

void taylor_coeffs(const double *derivs, int n, double *coeffs){
    double fact = 1.0;
    for (int k=0; k<=n; k++){
        coeffs[k] = derivs[k] / fact;
        fact *= (k+1);
    }
}

void exp_derivatives(double x0, int n, double *derivs){
    double exp_x0 = exp(x0);
    for (int k=0; k<=n; k++){
        derivs[k] = exp_x0;
    }
}

void lawn_derivatives(double x0, int n, double *derivs) {
    derivs[0] = log(x0 + 1.0);
    double sign = 1.0, fact = 1.0, denom_pow = x0 + 1.0;
    for (int k = 1; k <= n; k++) {
        derivs[k] = sign * fact / denom_pow;
        sign      = -sign;
        fact      *= k;
        denom_pow *= (x0 + 1.0);
    }
}

void sin_derivatives(double x0, int n, double *derivs){
    double s = sin(x0);
    double c = cos(x0);

    for (int k=0; k<=n; k++){
        switch (k % 4){
            case 0: derivs[k] = s; break;
            case 1: derivs[k] = c; break;
            case 2: derivs[k] = -s; break;
            case 3: derivs[k] = -c; break;
        }
    }
}


/*int main(){
    double x0 = 0.0;
    int n = 5;
    double *derivs = malloc((n+1)*sizeof(double));
    double *coeffs = malloc((n+1)*sizeof(double));
    exp_derivatives(x0, n, derivs);
    taylor_coeffs(derivs, n, coeffs);

    double x_vals[] = {-1.0, -0.5, 0.0, 0.5, 1.0};
    int n_vals = sizeof(x_vals)/sizeof(x_vals[0]);
    //Coefficients
    for (int k=0; k<=n; k++){
            printf("c[%d] = %g ", k, coeffs[k]);
        }
    printf("Taylor expansion of exp(x) around x0=%.1f, degree %d:\n", x0, n);
    for (int i=0; i<n_vals; i++){
        double x = x_vals[i];
        double taylor_approx = eval_taylor(coeffs, n, x, x0);
        double actual = exp(x);
        
        printf("x = %4.1f : Taylor = %9.6f , Actual = %9.6f , error = %10.3e\n",
               x, taylor_approx, actual, fabs(actual - taylor_approx));


    }

    free(derivs);
    free(coeffs);
    return 0;
}*/

#endif