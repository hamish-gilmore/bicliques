# bicliques

Programs for computing polynomials related to the chromatic polynomial of bicliques, as defined in my Master's thesis (see https://hdl.handle.net/10289/9367).

Each folder holds one standalone C program with its own `Makefile` and `README.md`.

| Folder | What it computes | Thesis | Needs |
|---|---|---|---|
| [`gen_if`](gen_if/README.md) | The interesting factor of the chromatic polynomial of a biclique, a polynomial in X with coefficients in the parameters N_Y | Equation 6.5 | C compiler, [FLINT](https://flintlib.org) and GMP |
| [`gen_ineq`](gen_ineq/README.md) | One linear polynomial in the N_Y for each nonempty proper subset X of {1, …, k} | Equation 6.7 | C compiler |

Both programs use the same naming for the parameters: N_Y, for a nonempty subset Y of {1, …, k}, prints as `N_` followed by the elements of Y, so N_{1,3} is `N_13`. Both take the size of the set with `-d` (1 to 9, default 2) and the parameter letter with `-p` (default `N`), so their output can be used together.

## Building

Run `make` in a folder to build its program, or from this folder:

    make -C gen_if      # builds gen_if/gen_if
    make -C gen_ineq    # builds gen_ineq/gen_ineq

See each folder's README for usage, output formats and examples.
