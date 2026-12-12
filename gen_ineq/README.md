# gen_ineq

Computes the polynomials defined in my Master's thesis (see https://hdl.handle.net/10289/9367, Equation 6.7).

For a nonempty proper subset $X$ of $V = \{1, \dots, k\}$, with $\overline{X} = V \setminus X$ its complement,

$$
\sum_{\overline{X} \subseteq Y \subseteq V} (-1)^{|\overline{X}| + |Y| + 1} N_Y
$$

The program `gen_ineq` prints, for a given degree k, one linear polynomial for each nonempty proper subset X of V = {1, …, k}.

## What it computes

For an integer k between 1 and 9, let N_Y be one variable for each nonempty subset Y of V = {1, …, k}. The program works in the polynomial ring

    Z[N_Y : Y a nonempty subset of {1, ..., k}]

and for each nonempty proper subset X of V (that is, X ≠ ∅ and X ≠ V) computes

    P_X = sum over nonempty Y with c(X) ⊆ Y ⊆ V of (-1)^(|c(X)| + |Y| + 1) * N_Y

where c(X) = V \ X is the complement of X in V. Each such Y is c(X) together with some subset of X, so P_X has 2^|X| terms, each with coefficient 1 or −1. Since X ≠ V, c(X) is nonempty, so every Y in the sum is nonempty too.

For example, with k = 2 the nonempty proper subsets are {1} and {2}:

    P_{1} = -N_2 + N_12        (c(X) = {2}, Y = {2} or {1,2})
    P_{2} = -N_1 + N_12        (c(X) = {1}, Y = {1} or {1,2})

There are 2^k − 2 polynomials in all. For k = 1 there are none, and the program prints nothing.

### Naming

- Each variable is the letter `N` (change it with `-p`), followed by `_` and the elements of the subset written out, so N_{1,3} prints as `N_13`. Every element is a single digit because k ≤ 9, so each name stands for exactly one subset.

## Building

The program needs only a C compiler:

    make          # builds ./gen_ineq
    make clean    # removes it

## Usage

    ./gen_ineq [-d degree] [-p parameter] [-l] [-h]

| Flag | Meaning | Default |
|---|---|---|
| `-d degree` | k, the size of the set V = {1, …, k}. Must be 1 to 9. | `2` |
| `-p parameter` | single letter for the variables | `N` |
| `-l` | put the subset X in front of each polynomial (see below) | off |
| `-h` | show help and exit | |

Flags can come in any order. The value can follow its flag with or without a space: `-d 3` and `-d3` both work.

### Default output

One polynomial per line, one line for each nonempty proper subset X. The lines are ordered by the size of X, then by its elements, so {1}, {2}, {3} come before {1,2}, {1,3}, {2,3}. Within a polynomial the terms are ordered the same way by Y.

    $ ./gen_ineq
    -N_2 + N_12
    -N_1 + N_12

    $ ./gen_ineq -d 3 -p t
    -t_23 + t_123
    -t_13 + t_123
    -t_12 + t_123
    -t_3 + t_13 + t_23 - t_123
    -t_2 + t_12 + t_23 - t_123
    -t_1 + t_12 + t_13 - t_123

### `-l`: label each polynomial with its subset

Each line starts with X, written as a set, followed by `: `:

    $ ./gen_ineq -l -d 3
    {1}: -N_23 + N_123
    {2}: -N_13 + N_123
    {3}: -N_12 + N_123
    {1,2}: -N_3 + N_13 + N_23 - N_123
    {1,3}: -N_2 + N_12 + N_23 - N_123
    {2,3}: -N_1 + N_12 + N_13 - N_123

### Errors

Invalid input prints a message to stderr and exits with status 1. This happens for:

- a degree outside 1 to 9;
- a parameter that isn't a single letter;
- an unknown flag;
- a flag with no value.

For example:

    $ ./gen_ineq -d 10
    ./gen_ineq: degree must be between 1 and 9, got 10

## Code overview

Everything is in `gen_ineq.c`. A subset of V is stored as a bitmask, where bit i−1 is set when i is in the subset.

| Function | Purpose |
|---|---|
| `subset_order` | list all subsets of V by size, then by bitmask; used to order both the lines and the terms |
| `print_var` | print the variable N_Y for a nonempty subset Y, e.g. `N_13` |
| `print_set` | print a subset as `{1,3}`, for the `-l` labels |
| `print_poly` | print P_X: loop over the nonempty Y containing c(X) and print each term with its sign |
| `main` | parse the flags and print P_X for every nonempty proper subset X |
