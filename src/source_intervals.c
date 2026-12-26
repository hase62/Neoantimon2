#if defined(__APPLE__) && defined(__clang__)
# pragma clang diagnostic push
# pragma clang diagnostic ignored "-Wunknown-warning-option"
#endif
#include <R.h>
#include <Rinternals.h>
#if defined(__APPLE__) && defined(__clang__)
# pragma clang diagnostic pop
#endif

/* Use the midpoint of each start-sorted subarray as its root. The maximum
 * end in that subtree lets queries skip subtrees even when an earlier,
 * distant interval extends across the query. */
static double max_ends(const double *end, double *max_end, int lo, int hi)
{
    int mid = lo + (hi - lo) / 2;
    double right = end[mid];
    if (lo < mid) {
        double child = max_ends(end, max_end, lo, mid - 1);
        if (child > right) right = child;
    }
    if (mid < hi) {
        double child = max_ends(end, max_end, mid + 1, hi);
        if (child > right) right = child;
    }
    return max_end[mid] = right;
}

SEXP neo_interval_max_ends(SEXP ends)
{
    SEXP result = PROTECT(Rf_allocVector(REALSXP, XLENGTH(ends)));
    if (XLENGTH(ends))
        max_ends(REAL(ends), REAL(result), 0, LENGTH(ends) - 1);
    UNPROTECT(1);
    return result;
}

static void collect(const double *end, const double *max_end, int lo,
                    int hi, int last, double start, int *result, R_xlen_t *count)
{
    if (lo > last)
        return;
    int mid = lo + (hi - lo) / 2;
    if (max_end[mid] < start)
        return;
    if (lo < mid)
        collect(end, max_end, lo, mid - 1, last, start, result, count);
    if (mid > last)
        return;
    if (end[mid] >= start) {
        if (result)
            result[*count] = mid + 1;
        ++(*count);
    }
    if (mid < hi)
        collect(end, max_end, mid + 1, hi, last, start, result, count);
}

static int last_start(const double *starts, int n, double upper)
{
    int lo = 0, hi = n;
    while (lo < hi) {
        int mid = lo + (hi - lo) / 2;
        if (starts[mid] <= upper)
            lo = mid + 1;
        else
            hi = mid;
    }
    return lo - 1;
}

SEXP neo_interval_hits(SEXP starts, SEXP ends, SEXP subtree, SEXP lower, SEXP upper)
{
    const double *begin = REAL(starts), *end = REAL(ends), *max_end = REAL(subtree);
    const double *from = REAL(lower), *to = REAL(upper);
    int n = LENGTH(ends);
    R_xlen_t n_queries = XLENGTH(lower);
    int *last = (int *) R_alloc(n_queries, sizeof(int));
    R_xlen_t count = 0;
    for (R_xlen_t i = 0; i < n_queries; ++i) {
        if ((i & 65535) == 0)
            R_CheckUserInterrupt();
        last[i] = last_start(begin, n, to[i]);
        if (last[i] >= 0)
            collect(end, max_end, 0, n - 1, last[i], from[i], NULL, &count);
    }
    SEXP result = PROTECT(Rf_allocVector(INTSXP, count));
    count = 0;
    for (R_xlen_t i = 0; i < n_queries; ++i)
        if (last[i] >= 0)
            collect(end, max_end, 0, n - 1, last[i], from[i], INTEGER(result), &count);
    UNPROTECT(1);
    return result;
}
