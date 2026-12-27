#if defined(__APPLE__) && defined(__clang__)
# pragma clang diagnostic push
# pragma clang diagnostic ignored "-Wunknown-warning-option"
#endif
#include <R.h>
#include <Rinternals.h>
#if defined(__APPLE__) && defined(__clang__)
# pragma clang diagnostic pop
#endif

/* A node's parity is its orientation relative to its parent. Compress the
 * traversed path only after computing its parity relative to the root. */
static int root_of(int node, int *parent, int *parity, int *side)
{
    int root = node;
    *side = 0;
    while (parent[root] != root) {
        *side ^= parity[root];
        root = parent[root];
    }
    int relative = *side;
    while (parent[node] != node) {
        int next = parent[node];
        int link = parity[node];
        parent[node] = root;
        parity[node] = relative;
        relative ^= link;
        node = next;
    }
    return root;
}

SEXP neo_phase_conflicts(SEXP from, SEXP to, SEXP direction, SEXP count)
{
    int n = Rf_asInteger(count);
    int *parent = (int *) R_alloc(n, sizeof(int));
    int *size = (int *) R_alloc(n, sizeof(int));
    int *parity = (int *) R_alloc(n, sizeof(int));
    int *bad = (int *) R_alloc(n, sizeof(int));
    for (int i = 0; i < n; ++i) {
        parent[i] = i;
        size[i] = 1;
        parity[i] = bad[i] = 0;
    }

    R_xlen_t edges = XLENGTH(from);
    const int *source = INTEGER(from), *target = INTEGER(to), *wanted = INTEGER(direction);
    for (R_xlen_t i = 0; i < edges; ++i) {
        if ((i & 65535) == 0)
            R_CheckUserInterrupt();
        int left, right;
        int a = root_of(source[i] - 1, parent, parity, &left);
        int b = root_of(target[i] - 1, parent, parity, &right);
        if (wanted[i] == NA_INTEGER) {
            /* Contradictory edges poison both components without joining them. */
            bad[a] = bad[b] = 1;
        } else if (a == b) {
            if ((left ^ right) != wanted[i])
                bad[a] = 1;
        } else {
            if (size[a] < size[b]) {
                int tmp = a;
                a = b;
                b = tmp;
            }
            parent[b] = a;
            parity[b] = left ^ right ^ wanted[i];
            size[a] += size[b];
            bad[a] |= bad[b];
        }
    }

    SEXP result = PROTECT(Rf_allocVector(LGLSXP, edges));
    for (R_xlen_t i = 0; i < edges; ++i) {
        int side;
        LOGICAL(result)[i] = bad[root_of(source[i] - 1, parent, parity, &side)];
    }
    UNPROTECT(1);
    return result;
}
