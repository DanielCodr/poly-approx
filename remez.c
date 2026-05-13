#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "gauss.c"
#include "taylor.c"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif



typedef struct {
    int degree; // n
    double *coeff; // coefficients
    double error; // equioscillation error
} RemezPolynomial;



void build_remez_system(int degree, const double *xk, const double *yk,
double **A, double *b){
    int m = degree + 2;
    for (int i=0; i<m; i++){
        double x = xk[i];
        double pow_x = 1.0;
        for (int j=0; j<=degree; j++){
            A[i][j] = pow_x;
            pow_x *= x;
        }
        A[i][degree+1] = (i % 2 == 0) ? 1.0 : -1.0; 
        b[i] = yk[i];

    }
}


double bisection_method(double (*f)(double), double* coeffs, int degree, double a, double b, double tol, int max_iter){
    double fa = f(a) - eval_horner(coeffs, degree, a);
    double fb = f(b) - eval_horner(coeffs, degree, b);

    if (fa * fb >= 0){
        // No sign change: return midpoint as fallback
        return (a + b) / 2.0;
    }

    for (int iter=0; iter<max_iter; iter++){
        double c = (a + b) / 2.0;
        double fc = f(c) - eval_horner(coeffs, degree, c);
        if (fabs(fc) < tol || (b - a) / 2.0 < tol){
            return c;
        }
        if (fa * fc < 0){
            b = c;
            fb = fc;
        } else {
            a = c;
            fa = fc;
        }
    }
    return (a + b) / 2.0;  // return best estimate instead of NAN
}

double golden_section_search(double (*f)(double), double* coeffs, int degree, 
                              double a, double b, double tol, int max_iter){
    const double phi = (1.0 + sqrt(5.0)) / 2.0;
    const double resphi = 2.0 - phi;  // = 1 - 1/phi, the golden ratio complement

    double c = a + resphi * (b - a);
    double d = b - resphi * (b - a);
    double fc = fabs(f(c) - eval_horner(coeffs, degree, c));
    double fd = fabs(f(d) - eval_horner(coeffs, degree, d));

    for (int iter = 0; iter < max_iter; iter++){
        if (fabs(b - a) < tol){
            return (a + b) / 2.0;
        }
        if (fc > fd){
            // Maximum is in [a, d]
            b = d;
            d = c;
            fd = fc;
            c = a + resphi * (b - a);
            fc = fabs(f(c) - eval_horner(coeffs, degree, c));
        } else {
            // Maximum is in [c, b]
            a = c;
            c = d;
            fc = fd;
            d = b - resphi * (b - a);
            fd = fabs(f(d) - eval_horner(coeffs, degree, d));
        }
    }
    return (a + b) / 2.0;
}

int remez(int degree, double a, double b,
double (*func)(double), double tol, int max_iter,
RemezPolynomial *result){
    int m = degree + 2;
    double *xk = malloc(m * sizeof(double));
    double *yk = malloc(m * sizeof(double));
    double *coeff = malloc((degree+1) * sizeof(double));
    double *sol = malloc(m * sizeof(double));
    double *roots = malloc((degree+1) * sizeof(double));

    //Initial guess: chebyshev extrema
    double mid = (a + b)/2.0;
    double half = (b - a)/2.0;
    for (int i=0; i<m; i++){
        double angle = M_PI * i / (degree + 1);
        xk[i] = mid - half * cos(angle);
        yk[i] = func(xk[i]);
    }

    double **A = malloc(m * sizeof(double*));
    for (int i=0; i<m; i++){
        A[i] = malloc(m*sizeof(double));
    }
    double *b_rhs = malloc(m*sizeof(double));

    double new_E = 0.0;  // FIX: declare here so it's accessible at convergence

    for (int iter=0; iter<max_iter; iter++){
        build_remez_system(degree, xk, yk, A, b_rhs);
        if (gauss_solve(m, A, b_rhs, sol) != 0){
            fprintf(stderr, "Remez: singular matrix at iteration %d\n", iter);
            free(xk); free(yk); free(coeff); free(sol);
            for (int i=0; i<m; i++) free(A[i]);
            free(A); free(b_rhs);
            free(roots);
            return -1;
        }

        //Extract polynomial coeffs and error E
        for (int j=0; j<=degree; j++){
            coeff[j] = sol[j];
        }
        double E = sol[degree+1];

        //Find roots of error function between consecutive reference points
        for (int j=0; j<=degree; j++){
            roots[j] = bisection_method(
                func, coeff, degree,
                xk[j], xk[j+1], tol, 1000
            );
        }

        printf("\nRoots on iteration %d:\n", iter);
        for (int j=0; j<=degree; j++){
            printf("root[%d] = %12.8f\n", j, roots[j]);
        }
        printf("\n");
        printf("Iter %d: Current x-values and errors:\n", iter);
        for (int j=0; j<m; j++){
            printf("x[%d] = %12.8f, f(x[%d]) = %12.8f, error = %12.8f\n",
                   j, xk[j], j, yk[j], yk[j] - eval_horner(coeff, degree, xk[j]));
        }
        printf("\n");

        printf("Iter %d: E = %g\n", iter, E);

        //Golden section search for max error in each sub-interval
        xk[0] = golden_section_search(func, coeff, degree, a, roots[0], tol, 1000);
        for (int j=1; j<m-1; j++){
            xk[j] = golden_section_search(func, coeff, degree, roots[j-1], roots[j], tol, 1000);
        }
        xk[m-1] = golden_section_search(func, coeff, degree, roots[m-2], b, tol, 1000);

        new_E = 0.0;
        for (int j=0; j<m; j++){
            yk[j] = func(xk[j]);
            new_E = fmax(new_E, fabs(yk[j] - eval_horner(coeff, degree, xk[j])));
        }

        printf("New E = %g\n", new_E);

        printf("Change in E = %g\n", fabs(new_E - fabs(E)));
        printf("New coefficients:\n");
        for (int j=0; j<=degree; j++){
            printf("c[%d] = %12.8f ", j, coeff[j]);
        } 
        printf("\n"); 

        if (fabs(new_E - fabs(E)) < tol){
            printf("Converged!\n");
            printf("Final x-values where equioscillation occurs:\n");
            for (int j=0; j<m; j++){
                printf("x[%d] = %12.8f, f(x[%d]) = %12.8f, error = %12.8f\n",
                       j, xk[j], j, yk[j], yk[j] - eval_horner(coeff, degree, xk[j]));
            }
            printf("\n");
            result->degree = degree;
            result->coeff = malloc((degree+1)*sizeof(double));
            for (int j=0; j<=degree; j++){
                result->coeff[j] = coeff[j];
            }
            result->error = new_E; 
            
            free(xk); free(yk); free(coeff); free(sol);
            for (int i=0; i<m; i++) free(A[i]);
            free(A); free(b_rhs); free(roots);
            return 0;
        }
    }

    free(xk); free(yk); free(coeff); free(sol);
    for (int i=0; i<m; i++) free(A[i]);
    free(A); free(b_rhs);
    free(roots);
    return -2;
}

/*int main(){
    int degree = 4;
    double a = -0.5, b = 4;
    double tol = 1e-12;
    int max_iter = 100;

    RemezPolynomial remez_poly;
    if (remez(degree, a, b, func_lawn_p_one, tol, max_iter, &remez_poly) == 0){
        printf("Remez converged. Error E = %g\n", remez_poly.error);
        printf("Coefficients:\n");
        for (int j=0; j<=degree; j++){
            printf("c[%d] = %12.8f\n", j, remez_poly.coeff[j]);
        }

        
        
        free(remez_poly.coeff);
    } else {
        printf("Remez failed to converge.\n");
    }
    
    return 0;
}*/