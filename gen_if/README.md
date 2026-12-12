# gen_if

Computes the interesting factor of the chromatic polynomial of a biclique
as defined in my Master's thesis (see https://hdl.handle.net/10289/9367, Equation 6.5).

Let the graph G be a biclique with degree $(j, k)$ and $j$-clique $V$.
The interesting factor of the chromatic polynomial of $G$ is

$$
g(G; V; X) = (-1)^j \sum_{\rho \le \{V\}} (-1)^{|\rho|} \prod_{\sigma \in \rho} (|\sigma| - 1)! \, \bigl(X - N_{G,V}(\sigma)\bigr)
$$

Here $\rho' \le \rho$ means that $\rho'$ is a refinement of the partition $\rho$, so the sum is over all partitions $\rho$ of $V$.
The notation $N_{G,V}(\sigma)$ is the number of vertices in the $k$-clique that are adjacent to at least one vertex of $\sigma \subseteq V$.


The program `gen_if` computes the **interesting factor** for a given degree j and prints it in one of three forms: grouped by powers of the variable (the default), fully expanded, or one coefficient per line.

## What it computes

For an integer j between 1 and 9, let N_Y be one parameter for each nonempty subset Y of {1, …, j}. The program works in the polynomial ring

    Z[X, N_Y : Y a nonempty subset of {1, ..., j}]

and computes

    F = (-1)^j * sum over partitions P of {1..j} of (-1)^|P| * prod over blocks A of P of (|A|-1)! * (X - N_A)

where |P| is the number of blocks of P and |A| is the size of block A.

For example, with j = 2 there are two partitions, {1,2} and {1},{2}:

    F = -(X - N_12) + (X - N_1)(X - N_2)
      = X^2 - X*N_1 - X*N_2 - X + N_1*N_2 + N_12

### Naming

- The variable is `X` by default. Change it with `-v`.
- Each parameter is the letter `N` (change it with `-p`), followed by `_` and the elements of the subset written out, so N_{1,3} prints as `N_13`. Every element is a single digit because j ≤ 9, so each name stands for exactly one subset.


## Usage

    ./gen_if [-d degree] [-v variable] [-p parameter] [-C | -E] [-h]

| Flag | Meaning | Default |
|---|---|---|
| `-d degree` | j, the size of the set {1, …, j}, which is also the degree of F in the variable. Must be 1 to 9. | `2` |
| `-v variable` | single letter for the polynomial variable | `X` |
| `-p parameter` | single letter for the parameters | `N` |
| `-C` | print one coefficient per line instead of the whole polynomial (see below) | off |
| `-E` | print the polynomial fully expanded instead of grouped (see below) | off |
| `-h` | show help and exit | |

Flags can come in any order. The value can follow its flag with or without a space: `-d 3` and `-d3` both work. The variable and parameter letters must differ, so `-v N` on its own is an error; give a different `-p` with it.

### Default output: grouped by powers of the variable

F is printed on one line, with the terms for each power of the variable gathered together, highest power first:

    $ ./gen_if
    X^2 - (N_1+N_2+1)*X + (N_1*N_2+N_12)

    $ ./gen_if -d 3 -v Y -p t
    Y^3 - (t_1+t_2+t_3+3)*Y^2 + (t_1*t_2+t_1*t_3+t_1+t_2*t_3+t_2+t_12+t_3+t_13+t_23+2)*Y - (t_1*t_2*t_3+t_1*t_23+t_2*t_13+t_12*t_3+2*t_123)

The formatting rules are:

- A coefficient with more than one term is put in parentheses.
- If a coefficient's first term is negative, the minus sign is moved in front of the parentheses: `- (N_1+N_2+1)*X`, not `+ (-N_1-N_2-1)*X`.
- Coefficients of 1 and −1 are left out, as in `X^2` or `- Y`.
- Powers whose coefficient is zero are skipped.

### `-E`: fully expanded

Every term is printed separately, with no grouping:

    $ ./gen_if -E
    X^2-X*N_1-X*N_2-X+N_1*N_2+N_12

### `-C`: coefficients of each power of the variable

Each line is `k,c`, where `c` is the coefficient of variable^k: a polynomial in the parameters, printed as `0` if it is zero. Lines go from the highest power down to 0.

    $ ./gen_if -C
    2,1
    1,-N_1-N_2-1
    0,N_1*N_2+N_12

    $ ./gen_if -C -d 3 -v Y -p t
    3,1
    2,-t_1-t_2-t_3-3
    1,t_1*t_2+t_1*t_3+t_1+t_2*t_3+t_2+t_12+t_3+t_13+t_23+2
    0,-t_1*t_2*t_3-t_1*t_23-t_2*t_13-t_12*t_3-2*t_123

### Errors

Invalid input prints a message to stderr and exits with status 1. This happens for:

- a degree outside 1 to 9;
- a variable or parameter that isn't a single letter;
- the same letter for the variable and the parameter;
- an unknown flag;
- a flag with no value.

For example:

    $ ./gen_if -d 10
    ./gen_if: degree must be between 1 and 9, got 10

## Code overview

Everything is in `gen_if.c`:

| Function | Purpose |
|---|---|
| `factorial(n)` | n! as `uint64_t`; exits with an error on overflow (n > 20) |
| `part_init`, `part_next`, `part_block`, `part_free` | iterate over all partitions of {1, …, j}, generated as restricted growth strings (Knuth, TAOCP 7.2.1.5); each partition gives `nblocks`, `size[b]` and the elements of each block |
| `ring_init`, `ring_clear` | create and free the FLINT ring Z[X, N_Y]; X is variable 0, and N_Y is variable number `mask(Y)`, where bit i−1 is set when i is in Y |
| `ring_X`, `ring_a`, `ring_subset_index` | get X, N_Y, or the variable index of N_Y |
| `ring_print` | print a polynomial using the ring's variable names |
| `block_poly` | (\|A\|−1)! · (X − N_A) for one block A |
| `partition_poly` | the product of `block_poly` over all blocks of a partition |
| `interesting_factor` | build the ring and compute F |
| `print_collected` | the default grouped output |
| `print_coefficients` | the `-C` output |
