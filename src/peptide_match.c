#if defined(__APPLE__) && defined(__clang__)
/* R 4.5 headers use a diagnostic removed in newer Apple clang versions. */
# pragma clang diagnostic push
# pragma clang diagnostic ignored "-Wunknown-warning-option"
#endif
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>
#include <R_ext/Visibility.h>
#if defined(__APPLE__) && defined(__clang__)
# pragma clang diagnostic pop
#endif
#include <limits.h>
#include <stdint.h>
#include <stdlib.h>

/* Node zero is the root and also the sentinel for absent edges and links. */
typedef struct {
    int child, sibling, failure, output, key;
    unsigned char letter;
} node;

typedef struct {
    node *nodes;
    int used, capacity;
    int root_edges[128];
} automaton;

static void automaton_release(SEXP pointer)
{
    automaton *index = R_ExternalPtrAddr(pointer);
    if (index != NULL) {
        free(index->nodes);
        free(index);
        R_ClearExternalPtr(pointer);
    }
}

static int add_node(automaton *index, unsigned char letter)
{
    if (index->used == index->capacity) {
        if (index->capacity == INT_MAX)
            Rf_error("Too many peptide search states");
        int size = index->capacity == 0 ? 1024 :
            index->capacity > INT_MAX / 2 ? INT_MAX : index->capacity * 2;
        if ((size_t) size > SIZE_MAX / sizeof(node))
            Rf_error("Peptide search index exceeds addressable memory");
        node *allocated = realloc(index->nodes, (size_t) size * sizeof(node));
        if (allocated == NULL)
            Rf_error("Could not allocate peptide search index");
        index->nodes = allocated;
        index->capacity = size;
    }
    int id = index->used++;
    index->nodes[id] = (node) { .letter = letter };
    return id;
}

static int edge(const automaton *index, int from, unsigned char letter)
{
    if (from == 0)
        return letter < 128 ? index->root_edges[letter] : 0;
    for (int id = index->nodes[from].child; id; id = index->nodes[id].sibling)
        if (index->nodes[id].letter == letter)
            return id;
    return 0;
}

static SEXP peptide_match_index(SEXP keys)
{
    if (TYPEOF(keys) != STRSXP || XLENGTH(keys) >= INT_MAX)
        Rf_error("Invalid peptide search keys");
    SEXP pointer = PROTECT(R_MakeExternalPtr(NULL, Rf_install("neo_peptide_index"), R_NilValue));
    R_RegisterCFinalizerEx(pointer, automaton_release, TRUE);
    automaton *index = calloc(1, sizeof(automaton));
    if (index == NULL)
        Rf_error("Could not allocate peptide search index");
    R_SetExternalPtrAddr(pointer, index);
    add_node(index, 0);
    for (int i = 0; i < LENGTH(keys); ++i) {
        if (i % 4096 == 0)
            R_CheckUserInterrupt();
        SEXP key = STRING_ELT(keys, i);
        if (key == NA_STRING || !LENGTH(key))
            Rf_error("Invalid empty peptide search key");
        const unsigned char *text = (const unsigned char *) CHAR(key);
        int state = 0;
        for (int j = 0; j < LENGTH(key); ++j) {
            if (j && j % 65536 == 0)
                R_CheckUserInterrupt();
            unsigned char letter = text[j];
            if (letter < 'A' || letter > 'Z')
                Rf_error("Invalid peptide search key character");
            int next = edge(index, state, letter);
            if (next == 0) {
                next = add_node(index, letter);
                index->nodes[next].sibling = index->nodes[state].child;
                index->nodes[state].child = next;
                if (state == 0)
                    index->root_edges[letter] = next;
            }
            state = next;
        }
        if (index->nodes[state].key)
            Rf_error("Duplicate peptide search key");
        index->nodes[state].key = i + 1;
    }

    int *queue = (int *) R_alloc((size_t) index->used, sizeof(int));
    int front = 0, back = 0;
    for (int id = index->nodes[0].child; id; id = index->nodes[id].sibling)
        queue[back++] = id;
    while (front < back) {
        if (front % 65536 == 0)
            R_CheckUserInterrupt();
        int from = queue[front++];
        for (int id = index->nodes[from].child; id; id = index->nodes[id].sibling) {
            unsigned char letter = index->nodes[id].letter;
            int fail = index->nodes[from].failure;
            int next = edge(index, fail, letter);
            while (!next && fail) {
                fail = index->nodes[fail].failure;
                next = edge(index, fail, letter);
            }
            index->nodes[id].failure = next;
            index->nodes[id].output = index->nodes[next].key ? next : index->nodes[next].output;
            queue[back++] = id;
        }
    }
    UNPROTECT(1);
    return pointer;
}

enum { hits_per_block = 4096 };
typedef struct { int key, record, end; } hit;
typedef struct hit_block {
    struct hit_block *next;
    hit entries[hits_per_block];
} hit_block;

static SEXP peptide_match_scan(SEXP pointer, SEXP proteins)
{
    if (TYPEOF(pointer) != EXTPTRSXP ||
        R_ExternalPtrTag(pointer) != Rf_install("neo_peptide_index") ||
        TYPEOF(proteins) != STRSXP || XLENGTH(proteins) >= INT_MAX)
        Rf_error("Invalid peptide search input");
    const automaton *index = R_ExternalPtrAddr(pointer);
    if (index == NULL)
        Rf_error("Peptide search index is unavailable");
    hit_block *first = NULL, *last = NULL;
    int count = 0;
    for (int i = 0; i < LENGTH(proteins); ++i) {
        if (i % 256 == 0)
            R_CheckUserInterrupt();
        SEXP protein = STRING_ELT(proteins, i);
        if (protein == NA_STRING)
            Rf_error("Invalid missing protein sequence");
        const unsigned char *text = (const unsigned char *) CHAR(protein);
        int state = 0;
        for (int j = 0; j < LENGTH(protein); ++j) {
            if (j && j % 65536 == 0)
                R_CheckUserInterrupt();
            if (text[j] >= 128)
                Rf_error("Peptide search scanner requires ASCII proteins");
            int next = edge(index, state, text[j]);
            while (!next && state) {
                state = index->nodes[state].failure;
                next = edge(index, state, text[j]);
            }
            state = next;
            for (int id = index->nodes[state].key ? state : index->nodes[state].output;
                 id; id = index->nodes[id].output) {
                if (count == INT_MAX)
                    Rf_error("Too many peptide matches in a reference batch");
                if (count % hits_per_block == 0) {
                    hit_block *block = (hit_block *) R_alloc(1, sizeof(hit_block));
                    block->next = NULL;
                    if (last) last->next = block;
                    else first = block;
                    last = block;
                    R_CheckUserInterrupt();
                }
                last->entries[count++ % hits_per_block] = (hit) {index->nodes[id].key, i + 1, j + 1};
            }
        }
    }

    SEXP hits = PROTECT(Rf_allocMatrix(INTSXP, count, 3));
    int *keys = INTEGER(hits), *records = keys + count, *ends = records + count;
    int i = 0;
    for (hit_block *block = first; block; block = block->next) {
        R_CheckUserInterrupt();
        for (int j = 0; j < hits_per_block && i < count; ++i, ++j) {
            const hit *value = &block->entries[j];
            keys[i] = value->key;
            records[i] = value->record;
            ends[i] = value->end;
        }
    }
    UNPROTECT(1);
    return hits;
}

static SEXP peptide_match_release(SEXP pointer)
{
    if (TYPEOF(pointer) != EXTPTRSXP ||
        R_ExternalPtrTag(pointer) != Rf_install("neo_peptide_index"))
        Rf_error("Invalid peptide search index");
    automaton_release(pointer);
    return R_NilValue;
}

extern SEXP neo_report_json(SEXP x);
extern SEXP neo_pretty_json(SEXP value, SEXP encode_numbers);
extern SEXP neo_json_open(SEXP path);
extern SEXP neo_json_next(SEXP pointer, SEXP value);
extern SEXP neo_json_close(SEXP pointer);
extern SEXP neo_json_array_cells(SEXP, SEXP);
extern SEXP neo_json_plain_records(SEXP);
extern SEXP neo_process_memory(void);
extern SEXP neo_interval_max_ends(SEXP);
extern SEXP neo_interval_hits(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP neo_phase_conflicts(SEXP, SEXP, SEXP, SEXP);

static const R_CallMethodDef methods[] = {
    {"neo_interval_max_ends", (DL_FUNC) &neo_interval_max_ends, 1},
    {"neo_interval_hits", (DL_FUNC) &neo_interval_hits, 5},
    {"neo_phase_conflicts", (DL_FUNC) &neo_phase_conflicts, 4},
    {"neo_report_json", (DL_FUNC) &neo_report_json, 1},
    {"neo_pretty_json", (DL_FUNC) &neo_pretty_json, 2},
    {"neo_json_open", (DL_FUNC) &neo_json_open, 1},
    {"neo_json_next", (DL_FUNC) &neo_json_next, 2},
    {"neo_json_close", (DL_FUNC) &neo_json_close, 1},
    {"neo_json_array_cells", (DL_FUNC) &neo_json_array_cells, 2},
    {"neo_json_plain_records", (DL_FUNC) &neo_json_plain_records, 1},
    {"neo_process_memory", (DL_FUNC) &neo_process_memory, 0},
    {"neo_peptide_match_index", (DL_FUNC) &peptide_match_index, 1},
    {"neo_peptide_match_scan", (DL_FUNC) &peptide_match_scan, 2},
    {"neo_peptide_match_release", (DL_FUNC) &peptide_match_release, 1},
    {NULL, NULL, 0}
};

void attribute_visible R_init_Neoantimon2(DllInfo *dll)
{
    R_registerRoutines(dll, NULL, methods, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
    R_forceSymbols(dll, TRUE);
}
