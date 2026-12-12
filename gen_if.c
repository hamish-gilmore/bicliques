#include <ctype.h>
#include <errno.h>
#include <limits.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <unistd.h>

#include <flint/flint.h>
#include <flint/fmpz.h>
#include <flint/fmpz_mpoly.h>

#define DEFAULT_DEGREE    2
#define DEFAULT_VARIABLE  'X'
#define DEFAULT_PARAMETER 'N'

/* n! = 1*2*...*n, with 0! = 1.
 * Exits with an error if n < 0 or n! overflows uint64_t (n > 20). */
uint64_t factorial(int n)
{
    if (n < 0) {
        fprintf(stderr, "factorial: n must be non-negative, got %d\n", n);
        exit(EXIT_FAILURE);
    }
    uint64_t r = 1;
    for (int i = 2; i <= n; i++) {
        if (__builtin_mul_overflow(r, (uint64_t) i, &r)) {
            fprintf(stderr, "factorial(%d): result overflows uint64_t\n", n);
            exit(EXIT_FAILURE);
        }
    }
    return r;
}

/* ------------------------------------------------------------------------
 * Iterator over all set partitions of {1, ..., j}.
 *
 * After part_init() and after every part_next() that returns 1:
 *   it.nblocks          number of blocks (subsets) in the current partition
 *   it.size[b]          number of elements in block b, 0 <= b < nblocks
 *   part_block(&it, b)  the elements of block b, in increasing order
 * Blocks are ordered by their smallest element, so block 0 always contains 1.
 *
 * Partitions are generated as restricted growth strings (Knuth, TAOCP
 * 7.2.1.5); there are B_k of them (the Bell number), e.g. B_10 = 115975.
 * ------------------------------------------------------------------------ */
typedef struct {
    int  j;
    int  nblocks;  /* blocks in the current partition           */
    int *size;     /* size[b]: number of elements in block b    */
    int *start;    /* block b is elems[start[b] .. +size[b]-1]  */
    int *elems;    /* all j elements, grouped by block          */
    int *a;        /* a[i]: block of element i+1                */
    int *m;        /* m[i] = max(a[0..i])                       */
} partition_iter;

/* Fill size/start/elems from the growth string a[]. */
static void part_build_blocks(partition_iter *it)
{
    int j = it->j;
    it->nblocks = it->m[j - 1] + 1;
    for (int b = 0; b < it->nblocks; b++) it->size[b] = 0;
    for (int i = 0; i < j; i++) it->size[it->a[i]]++;
    it->start[0] = 0;
    for (int b = 1; b < it->nblocks; b++) it->start[b] = it->start[b - 1] + it->size[b - 1];
    /* place elements; use size[] as a running counter, then restore it */
    for (int b = 0; b < it->nblocks; b++) it->size[b] = 0;
    for (int i = 0; i < j; i++) {
        int b = it->a[i];
        it->elems[it->start[b] + it->size[b]++] = i + 1;
    }
}

/* Set up the iterator at the first partition, {1,...,j} as one block.
 * Returns 0 on success, -1 if j < 1 or out of memory. */
int part_init(partition_iter *it, int j)
{
    if (j < 1) return -1;
    it->j     = j;
    it->size  = calloc(j, sizeof *it->size);
    it->start = calloc(j, sizeof *it->start);
    it->elems = calloc(j, sizeof *it->elems);
    it->a     = calloc(j, sizeof *it->a);
    it->m     = calloc(j, sizeof *it->m);
    if (!it->size || !it->start || !it->elems || !it->a || !it->m) {
        free(it->size); free(it->start); free(it->elems); free(it->a); free(it->m);
        return -1;
    }
    part_build_blocks(it);
    return 0;
}

/* Advance to the next partition. Returns 1 if there is one, 0 when done. */
int part_next(partition_iter *it)
{
    int j = it->j, *a = it->a, *m = it->m;
    int i = j - 1;
    while (i > 0 && a[i] > m[i - 1]) i--;
    if (i == 0) return 0;
    a[i]++;
    m[i] = a[i] > m[i - 1] ? a[i] : m[i - 1];
    for (int t = i + 1; t < j; t++) { a[t] = 0; m[t] = m[i]; }
    part_build_blocks(it);
    return 1;
}

/* Elements of block b of the current partition (it->size[b] of them). */
const int *part_block(const partition_iter *it, int b)
{
    return it->elems + it->start[b];
}

void part_free(partition_iter *it)
{
    free(it->size); free(it->start); free(it->elems); free(it->a); free(it->m);
    it->size = it->start = it->elems = it->a = it->m = NULL;
}

/* ------------------------------------------------------------------------
 * The polynomial ring Z[X, a_Y : Y a nonempty subset of {1, ..., j}].
 *
 * Variable indices:
 *   0           the variable X (named by `var`, default 'X')
 *   mask(Y)     a_Y, where mask(Y) has bit i-1 set iff i is in Y,
 *               so mask ranges over 1 .. 2^j - 1
 * That gives nvars = 2^j variables in total.
 *
 * Names (for printing) are "X" and e.g. "a_13" for Y = {1,3}; since
 * j <= 9, every element is a single digit, so the names are unambiguous.
 * j = 9 gives 512 variables.
 * ------------------------------------------------------------------------ */
#define RING_MAX_J 9   /* elements must be single digits */

typedef struct {
    int               j;
    slong             nvars;  /* 2^j: X plus one a_Y per nonempty Y        */
    fmpz_mpoly_ctx_t  ctx;
    char            **names;  /* names[i] is the name of variable i         */
} poly_ring;

/* Create the ring for subsets of {1..j}. `var` names X, `par` names the a's.
 * Returns 0 on success, -1 if j is out of range or out of memory. */
int ring_init(poly_ring *R, int j, char var, char par)
{
    if (j < 1 || j > RING_MAX_J) return -1;
    R->j     = j;
    R->nvars = (slong) 1 << j;
    R->names = calloc(R->nvars, sizeof *R->names);
    if (!R->names) return -1;

    size_t len = 3 + (size_t) j + 1;   /* "a_" + up to j digits + NUL */
    for (slong i = 0; i < R->nvars; i++) {
        R->names[i] = malloc(len);
        if (!R->names[i]) {
            for (slong t = 0; t < i; t++) free(R->names[t]);
            free(R->names);
            return -1;
        }
    }
    snprintf(R->names[0], len, "%c", var);
    for (slong mask = 1; mask < R->nvars; mask++) {
        char *p = R->names[mask];
        *p++ = par;
        *p++ = '_';
        for (int i = 1; i <= j; i++)
            if (mask & ((slong) 1 << (i - 1)))
                *p++ = (char) ('0' + i);
        *p = '\0';
    }

    fmpz_mpoly_ctx_init(R->ctx, R->nvars, ORD_LEX);
    return 0;
}

void ring_clear(poly_ring *R)
{
    fmpz_mpoly_ctx_clear(R->ctx);
    for (slong i = 0; i < R->nvars; i++) free(R->names[i]);
    free(R->names);
    R->names = NULL;
}

/* Index of a_Y for Y = {elems[0], ..., elems[size-1]} (e.g. a partition block). */
slong ring_subset_index(const int *elems, int size)
{
    slong mask = 0;
    for (int t = 0; t < size; t++) mask |= (slong) 1 << (elems[t] - 1);
    return mask;
}

/* Set p to the variable X. */
void ring_X(fmpz_mpoly_t p, const poly_ring *R)
{
    fmpz_mpoly_gen(p, 0, R->ctx);
}

/* Set p to the variable a_Y for Y = {elems[0], ..., elems[size-1]}. */
void ring_a(fmpz_mpoly_t p, const poly_ring *R, const int *elems, int size)
{
    fmpz_mpoly_gen(p, ring_subset_index(elems, size), R->ctx);
}

/* Print p using the ring's variable names. */
void ring_print(const fmpz_mpoly_t p, const poly_ring *R)
{
    char *str = fmpz_mpoly_get_str_pretty(p, (const char **) R->names, R->ctx);
    fputs(str, stdout);
    flint_free(str);
}

/* f = (|A|-1)! * (X - a_A) for one block A = {elems[0], ..., elems[size-1]}. */
void block_poly(fmpz_mpoly_t f, const poly_ring *R, const int *elems, int size)
{
    fmpz_mpoly_t a;
    fmpz_mpoly_init(a, R->ctx);
    ring_X(f, R);
    ring_a(a, R, elems, size);
    fmpz_mpoly_sub(f, f, a, R->ctx);
    fmpz_mpoly_scalar_mul_ui(f, f, factorial(size - 1), R->ctx);
    fmpz_mpoly_clear(a, R->ctx);
}

/* p = product over the blocks A of the current partition of (|A|-1)! * (X - a_A). */
void partition_poly(fmpz_mpoly_t p, const poly_ring *R, const partition_iter *it)
{
    fmpz_mpoly_t f;
    fmpz_mpoly_init(f, R->ctx);
    fmpz_mpoly_one(p, R->ctx);
    for (int b = 0; b < it->nblocks; b++) {
        block_poly(f, R, part_block(it, b), it->size[b]);
        fmpz_mpoly_mul(p, p, f, R->ctx);
    }
    fmpz_mpoly_clear(f, R->ctx);
}

/* The interesting factor
 *   F = (-1)^j * sum over partitions P of {1..j} of (-1)^|P| * partition_poly(P),
 * where |P| is the number of blocks of P.
 *
 * Creates the ring R = Z[var, par_Y : Y a nonempty subset of {1..j}], with
 * `var` as the polynomial variable (in place of X) and `par` as the letter
 * for the parameters (in place of a), and initialises F in that ring.
 * On success the caller owns both and must call
 *   fmpz_mpoly_clear(F, R->ctx); ring_clear(R);
 * Returns 0 on success, -1 if j is out of range, var or par is not a letter,
 * var == par, or out of memory (nothing is left to free then). */
int interesting_factor(fmpz_mpoly_t F, poly_ring *R, int j, char var, char par)
{
    if (!isalpha((unsigned char) var) || !isalpha((unsigned char) par) || var == par)
        return -1;
    if (ring_init(R, j, var, par) != 0) return -1;

    partition_iter it;
    if (part_init(&it, j) != 0) {
        ring_clear(R);
        return -1;
    }

    fmpz_mpoly_t p;
    fmpz_mpoly_init(F, R->ctx);
    fmpz_mpoly_init(p, R->ctx);
    do {
        partition_poly(p, R, &it);
        if (it.nblocks % 2 == 0)
            fmpz_mpoly_add(F, F, p, R->ctx);
        else
            fmpz_mpoly_sub(F, F, p, R->ctx);
    } while (part_next(&it));

    if (j % 2 == 1)                    /* the overall factor (-1)^j */
        fmpz_mpoly_neg(F, F, R->ctx);

    fmpz_mpoly_clear(p, R->ctx);
    part_free(&it);
    return 0;
}

/* Print, for k = deg down to 0, a line "k,c_k" where c_k is the coefficient of
 * variable^k in F (a polynomial in the parameters, printed as 0 if zero). */
void print_coefficients(const fmpz_mpoly_t F, const poly_ring *R)
{
    slong deg = fmpz_mpoly_degree_si(F, 0, R->ctx);
    slong var = 0;
    fmpz_mpoly_t c;
    fmpz_mpoly_init(c, R->ctx);
    for (slong k = deg; k >= 0; k--) {
        ulong e = (ulong) k;
        fmpz_mpoly_get_coeff_vars_ui(c, F, &var, &e, 1, R->ctx);
        printf("%ld,", (long) k);
        ring_print(c, R);
        printf("\n");
    }
    fmpz_mpoly_clear(c, R->ctx);
}

/* Print F grouped by powers of the variable, highest first, e.g.
 *   X^2 - (a_1+a_2+1)*X + (a_1*a_2+a_12)
 * A coefficient with more than one term is put in parentheses, and if its
 * leading term is negative the minus sign is pulled out in front.
 * Coefficients 1 and -1 are omitted; zero coefficients are skipped. */
void print_collected(const fmpz_mpoly_t F, const poly_ring *R)
{
    slong deg = fmpz_mpoly_degree_si(F, 0, R->ctx);
    slong var = 0;
    int first = 1;
    fmpz_mpoly_t c;
    fmpz_mpoly_init(c, R->ctx);
    for (slong k = deg; k >= 0; k--) {
        ulong e = (ulong) k;
        fmpz_mpoly_get_coeff_vars_ui(c, F, &var, &e, 1, R->ctx);
        if (fmpz_mpoly_is_zero(c, R->ctx)) continue;

        int neg = fmpz_sgn(fmpz_mpoly_term_coeff_ref(c, 0, R->ctx)) < 0;
        if (neg) fmpz_mpoly_neg(c, c, R->ctx);
        if (first) fputs(neg ? "-" : "", stdout);
        else       fputs(neg ? " - " : " + ", stdout);
        first = 0;

        if (k > 0 && fmpz_mpoly_is_one(c, R->ctx)) {
            /* just the power of the variable */
        } else if (fmpz_mpoly_length(c, R->ctx) == 1) {
            ring_print(c, R);
            if (k > 0) fputs("*", stdout);
        } else {
            fputs("(", stdout);
            ring_print(c, R);
            fputs(k > 0 ? ")*" : ")", stdout);
        }
        if (k == 1)     printf("%s", R->names[0]);
        else if (k > 1) printf("%s^%ld", R->names[0], (long) k);
    }
    if (first) fputs("0", stdout);
    printf("\n");
    fmpz_mpoly_clear(c, R->ctx);
}

static void usage(const char *prog, FILE *out)
{
    fprintf(out, "usage: %s [-d degree] [-v variable] [-p parameter] [-C | -E] [-h]\n", prog);
    fprintf(out, "  -d degree     degree of the polynomial, 1 to %d (default %d)\n",
            RING_MAX_J, DEFAULT_DEGREE);
    fprintf(out, "  -v variable   single letter for the polynomial variable (default %c)\n",
            DEFAULT_VARIABLE);
    fprintf(out, "  -p parameter  single letter for the parameter (default %c)\n",
            DEFAULT_PARAMETER);
    fprintf(out, "  -C            print the coefficient of each power of the variable,\n");
    fprintf(out, "                one line per power, highest first: k,coefficient\n");
    fprintf(out, "  -E            print the polynomial fully expanded\n");
    fprintf(out, "                (default: grouped by powers of the variable)\n");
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
        fprintf(stderr, "%s: degree must be between 0 and %d, got '%s'\n",
                prog, INT_MAX, s);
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
    char variable  = DEFAULT_VARIABLE;
    char parameter = DEFAULT_PARAMETER;
    enum { OUT_COLLECTED, OUT_COEFFS, OUT_EXPANDED } style = OUT_COLLECTED;
    int  opt;

    while ((opt = getopt(argc, argv, "d:v:p:CEh")) != -1) {
        switch (opt) {
        case 'd':
            if (parse_degree(argv[0], optarg, &degree) != 0)
                return EXIT_FAILURE;
            break;
        case 'v':
            if (parse_letter(argv[0], "variable", optarg, &variable) != 0)
                return EXIT_FAILURE;
            break;
        case 'p':
            if (parse_letter(argv[0], "parameter", optarg, &parameter) != 0)
                return EXIT_FAILURE;
            break;
        case 'C':
            style = OUT_COEFFS;
            break;
        case 'E':
            style = OUT_EXPANDED;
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

    if (variable == parameter) {
        fprintf(stderr, "%s: variable and parameter must differ, both are '%c'\n",
                argv[0], variable);
        return EXIT_FAILURE;
    }

    if (degree < 1 || degree > RING_MAX_J) {
        fprintf(stderr, "%s: degree must be between 1 and %d, got %d\n",
                argv[0], RING_MAX_J, degree);
        return EXIT_FAILURE;
    }

    poly_ring R;
    fmpz_mpoly_t F;
    if (interesting_factor(F, &R, degree, variable, parameter) != 0) {
        fprintf(stderr, "%s: failed to compute the interesting factor\n", argv[0]);
        return EXIT_FAILURE;
    }
    if (style == OUT_COEFFS)
        print_coefficients(F, &R);
    else if (style == OUT_EXPANDED) {
        ring_print(F, &R);
        printf("\n");
    } else
        print_collected(F, &R);

    fmpz_mpoly_clear(F, R.ctx);
    ring_clear(&R);
    return EXIT_SUCCESS;
}
