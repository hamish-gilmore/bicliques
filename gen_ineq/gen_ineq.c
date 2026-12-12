#include <ctype.h>
#include <errno.h>
#include <limits.h>
#include <stdio.h>
#include <stdlib.h>
#include <unistd.h>

#define DEFAULT_DEGREE    2
#define DEFAULT_PARAMETER 'N'
#define MAX_DEGREE        9   /* elements must be single digits */

/* ------------------------------------------------------------------------
 * Subsets of V = {1, ..., k} are bitmasks: bit i-1 is set iff i is in the
 * subset, so they range over 0 .. 2^k - 1.
 *
 * For each nonempty proper subset X of V the program prints the linear
 * polynomial
 *
 *   P_X = sum over nonempty Y with c(X) <= Y <= V of
 *         (-1)^(|c(X)| + |Y| + 1) * N_Y
 *
 * where c(X) = V \ X. Such a Y is c(X) together with any subset of X.
 * Since Y is never empty, there is no variable N_{} (k >= 1, so every P_X
 * has at least the term N_V).
 * ------------------------------------------------------------------------ */

/* Order subsets by size, then by bitmask; fills order[0 .. 2^k - 1]. */
static void subset_order(int k, unsigned *order)
{
    unsigned n = 1u << k, t = 0;
    for (int size = 0; size <= k; size++)
        for (unsigned m = 0; m < n; m++)
            if (__builtin_popcount(m) == size)
                order[t++] = m;
}

/* Print the variable name for subset `mask`: the parameter letter, '_', then
 * the elements in increasing order, e.g. N_13 for {1,3}. Only called for
 * nonempty subsets. */
static void print_var(char par, unsigned mask, int k)
{
    printf("%c_", par);
    for (int i = 1; i <= k; i++)
        if (mask & (1u << (i - 1)))
            putchar('0' + i);
}

/* Print a subset as {1,3}, or {} for the empty set. */
static void print_set(unsigned mask, int k)
{
    int first = 1;
    putchar('{');
    for (int i = 1; i <= k; i++)
        if (mask & (1u << (i - 1))) {
            if (!first) putchar(',');
            printf("%d", i);
            first = 0;
        }
    putchar('}');
}

/* Print P_X on one line, terms in the order given by `order`. */
static void print_poly(unsigned X, int k, char par, const unsigned *order)
{
    unsigned V  = (1u << k) - 1;
    unsigned cX = V & ~X;
    int first = 1;

    for (unsigned t = 0; t <= V; t++) {
        unsigned Y = order[t];
        if (Y == 0) continue;                       /* only nonempty Y */
        if ((Y & cX) != cX) continue;               /* need c(X) <= Y */

        int neg = (__builtin_popcount(cX) + __builtin_popcount(Y) + 1) % 2;
        if (first) fputs(neg ? "-" : "", stdout);
        else       fputs(neg ? " - " : " + ", stdout);
        first = 0;
        print_var(par, Y, k);
    }
    putchar('\n');
}

static void usage(const char *prog, FILE *out)
{
    fprintf(out, "usage: %s [-d degree] [-p parameter] [-l] [-h]\n", prog);
    fprintf(out, "  -d degree     k, the size of V = {1..k}, 1 to %d (default %d)\n",
            MAX_DEGREE, DEFAULT_DEGREE);
    fprintf(out, "  -p parameter  single letter for the variables N_X (default %c)\n",
            DEFAULT_PARAMETER);
    fprintf(out, "  -l            prefix each polynomial with its subset X, e.g. {1,2}: \n");
    fprintf(out, "  -h            show this help and exit\n");
}

/* Parse a non-negative int. Returns 0 on success, -1 on error. */
static int parse_degree(const char *prog, const char *s, int *out)
{
    char *end;
    errno = 0;
    long val = strtol(s, &end, 10);

    if (end == s || *end != '\0') {
        fprintf(stderr, "%s: degree must be an integer, got '%s'\n", prog, s);
        return -1;
    }
    if (errno == ERANGE || val < 0 || val > INT_MAX) {
        fprintf(stderr, "%s: degree must be between 1 and %d, got '%s'\n",
                prog, MAX_DEGREE, s);
        return -1;
    }
    *out = (int) val;
    return 0;
}

/* Parse a single letter. Returns 0 on success, -1 on error. */
static int parse_letter(const char *prog, const char *what, const char *s, char *out)
{
    if (s[0] == '\0' || s[1] != '\0' || !isalpha((unsigned char) s[0])) {
        fprintf(stderr, "%s: %s must be a single letter, got '%s'\n", prog, what, s);
        return -1;
    }
    *out = s[0];
    return 0;
}

int main(int argc, char **argv)
{
    int  degree    = DEFAULT_DEGREE;
    char parameter = DEFAULT_PARAMETER;
    int  labels    = 0;
    int  opt;

    while ((opt = getopt(argc, argv, "d:p:lh")) != -1) {
        switch (opt) {
        case 'd':
            if (parse_degree(argv[0], optarg, &degree) != 0)
                return EXIT_FAILURE;
            break;
        case 'p':
            if (parse_letter(argv[0], "parameter", optarg, &parameter) != 0)
                return EXIT_FAILURE;
            break;
        case 'l':
            labels = 1;
            break;
        case 'h':
            usage(argv[0], stdout);
            return EXIT_SUCCESS;
        default: /* getopt has already printed an error */
            usage(argv[0], stderr);
            return EXIT_FAILURE;
        }
    }

    if (optind < argc) {
        fprintf(stderr, "%s: unexpected argument '%s'\n", argv[0], argv[optind]);
        usage(argv[0], stderr);
        return EXIT_FAILURE;
    }

    if (degree < 1 || degree > MAX_DEGREE) {
        fprintf(stderr, "%s: degree must be between 1 and %d, got %d\n",
                argv[0], MAX_DEGREE, degree);
        return EXIT_FAILURE;
    }

    unsigned order[1u << MAX_DEGREE];
    subset_order(degree, order);

    unsigned V = (1u << degree) - 1;
    for (unsigned t = 0; t <= V; t++) {
        unsigned X = order[t];
        if (X == 0 || X == V) continue;   /* only nonempty proper subsets */
        if (labels) {
            print_set(X, degree);
            fputs(": ", stdout);
        }
        print_poly(X, degree, parameter, order);
    }
    return EXIT_SUCCESS;
}
