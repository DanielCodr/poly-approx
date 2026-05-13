#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "gauss.c"
#include "taylor.c"
#include "chebyshev.c"
#include "remez.c"

static double func_exp(double x)        { return exp(x); }
static double func_sin(double x)        { return sin(x); }
static double func_lawn_p_one(double x) { return log(x + 1.0); }

static void usage(const char *prog) {
    fprintf(stderr,
        "Usage: %s <function> <a> <b> <degree>\n"
        "  function: exp | sin | lawn_p_one\n"
        "  lawn_p_one requires -1 < a < b\n",
        prog);
}

static void write_results(const char *path, const char *fname,
                          double a, double b, int deg,
                          const char *names[], double *x0s,
                          double **coeffs, int n_methods) {
    FILE *f = fopen(path, "w");
    if (!f) { perror("fopen"); return; }
    fprintf(f, "FUNCTION %s\nINTERVAL %.10g %.10g\nDEGREE %d\n", fname, a, b, deg);
    for (int m = 0; m < n_methods; m++) {
        fprintf(f, "METHOD %s\nX0 %.10g\nCOEFFS", names[m], x0s[m]);
        for (int j = 0; j <= deg; j++) fprintf(f, " %.15g", coeffs[m][j]);
        fprintf(f, "\n");
    }
    fclose(f);
    printf("Results written to %s\n", path);
}

int main(int argc, char *argv[]) {
    if (argc != 5) { usage(argv[0]); return 1; }

    const char *func_name = argv[1];
    double a   = atof(argv[2]);
    double b   = atof(argv[3]);
    int    deg = atoi(argv[4]);

    if (a >= b) {
        fprintf(stderr, "Error: a must be less than b.\n");
        return 1;
    }
    if (deg < 1) {
        fprintf(stderr, "Error: degree must be at least 1.\n");
        return 1;
    }

    // Function selection
    double (*func)(double)             = NULL;
    void   (*deriv_fn)(double, int, double*) = NULL;

    if (strcmp(func_name, "exp") == 0) {
        func     = func_exp;
        deriv_fn = exp_derivatives;
    } else if (strcmp(func_name, "sin") == 0) {
        func     = func_sin;
        deriv_fn = sin_derivatives;
    } else if (strcmp(func_name, "lawn_p_one") == 0) {
        if (a <= -1.0) {
            fprintf(stderr, "Error: lawn_p_one requires a > -1 (got a = %g).\n", a);
            return 1;
        }
        func     = func_lawn_p_one;
        deriv_fn = lawn_derivatives;
    } else {
        fprintf(stderr, "Error: unknown function '%s'.\n", func_name);
        usage(argv[0]);
        return 1;
    }

    // Taylor
    double x0 = (a + b) / 2.0;
    double *t_derivs = malloc((deg + 1) * sizeof(double));
    double *t_coeffs = malloc((deg + 1) * sizeof(double));
    deriv_fn(x0, deg, t_derivs);
    taylor_coeffs(t_derivs, deg, t_coeffs);
    free(t_derivs);

    // Chebyshev
    double *c_coeffs = malloc((deg + 1) * sizeof(double));
    chebyshev_coeffs(func, a, b, deg, c_coeffs);

    // Remez
    RemezPolynomial rp;
    if (remez(deg, a, b, func, 1e-12, 100, &rp) != 0) {
        fprintf(stderr, "Remez failed to converge.\n");
        free(t_coeffs); free(c_coeffs);
        return 1;
    }
    printf("Remez sup-norm error: %g\n", rp.error);

    const char *names[] = {"Taylor", "Chebyshev", "Remez"};
    double      x0s[]   = {x0, 0.0, 0.0};
    double     *coeffs[] = {t_coeffs, c_coeffs, rp.coeff};

    write_results("results.txt", func_name, a, b, deg, names, x0s, coeffs, 3);

    free(t_coeffs); free(c_coeffs); free(rp.coeff);
    return 0;
}