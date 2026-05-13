# Polynomial Approximation Comparison

Compares three classical methods for degree-n polynomial approximation of a
continuous function on a closed interval [a, b], implemented from scratch in C.
Error analysis and plots are handled by a small Python script.

## Methods

**Taylor series** — expands around the midpoint x₀ = (a + b) / 2 using the
function's derivatives. Tends to be accurate near the center and degrades toward
the endpoints.

**Chebyshev interpolation** — interpolates at Chebyshev nodes (roots of Tₙ₊₁),
which are clustered near the endpoints to suppress Runge's phenomenon. The
resulting Vandermonde system is solved by Gaussian elimination.

**Remez algorithm** — iteratively computes the minimax polynomial: the unique
degree-n polynomial that minimizes the worst-case error over the interval. By the
equioscillation theorem, the error of the minimax polynomial alternates in sign at
exactly n + 2 points with equal magnitude. The implementation uses golden section
search to locate error extrema and the bisection method to find the sign-change roots between
them.

## Error Metrics

- **Sup norm** — max|f(x) − p(x)| over the interval (the quantity Remez minimizes)
- **L2 norm** — sqrt(integral of |f(x) - p(x)|^2 dx)
- **L1 norm** — integral of |f(x) - p(x)| dx

## Supported Functions

| Name | Expression | Restriction |
|---|---|---|
| `exp` | e^x | none |
| `sin` | sin(x) | none |
| `lawn_p_one` | ln(x + 1) | a > -1 |

## Build & Run

Compile and run the C driver:

    gcc -O2 -o approx main.c -lm
    ./approx <function> <a> <b> <degree>

Then generate the plot and metrics table:

    python3 plot.py

Outputs approximation_plot.png and metrics_table.txt.

## Example — exp on [-1, 1], degree 3

    Function: exp  |  interval [-1.0, 1.0]  |  degree 3

    Method             Sup norm        L2 norm        L1 norm
    ----------------------------------------------------------
    Taylor         5.161516e-02   2.050909e-02   1.706908e-02
    Chebyshev      6.656866e-03   5.432925e-03   6.859721e-03
    Remez          5.528370e-03   5.484294e-03   6.967541e-03
    ----------------------------------------------------------

![Approximation plot](example.png)

The error panel shows Remez achieving the tightest sup norm with a clean
equioscillation pattern, while Taylor's error grows monotonically toward the
endpoints since it only uses local information at x0.

## Files

    gauss.c      # Gaussian elimination with partial pivoting
    taylor.c     # Taylor coefficients, Horner evaluation
    chebyshev.c  # Chebyshev node interpolation via Vandermonde system
    remez.c      # Remez exchange algorithm
    main.c       # Runs all three methods, writes results.txt
    plot.py      # Reads results.txt, produces plot and metrics table
