/* Frame trusted-size JSON slices without giving YAJL the complete file. R
 * validates the grammar of each framed value and of the outer envelope. */
#if defined(__APPLE__) && defined(__clang__)
# pragma clang diagnostic push
# pragma clang diagnostic ignored "-Wunknown-warning-option"
#endif
#include <R.h>
#include <Rinternals.h>
#if defined(__APPLE__) && defined(__clang__)
# pragma clang diagnostic pop
#endif
#include <limits.h>
#include <stdio.h>
#include <stdlib.h>

typedef struct {
    FILE *file;
    char *buffer;
    size_t capacity;
} json_reader;

static void close_reader(SEXP pointer)
{
    json_reader *reader = R_ExternalPtrAddr(pointer);
    if (reader) {
        if (reader->file)
            fclose(reader->file);
        free(reader->buffer);
        free(reader);
        R_ClearExternalPtr(pointer);
    }
}

SEXP neo_json_close(SEXP pointer)
{
    close_reader(pointer);
    return R_NilValue;
}

SEXP neo_json_open(SEXP path)
{
    SEXP pointer = PROTECT(R_MakeExternalPtr(NULL, R_NilValue, R_NilValue));
    json_reader *reader = calloc(1, sizeof(*reader));
    if (!reader)
        Rf_error("Cannot allocate JSON reader");
    R_SetExternalPtrAddr(pointer, reader);
    R_RegisterCFinalizerEx(pointer, close_reader, TRUE);
    reader->file = fopen(R_ExpandFileName(Rf_translateChar(STRING_ELT(path, 0))), "rb");
    if (!reader->file) {
        close_reader(pointer);
        Rf_error("Cannot open JSON stream");
    }
    UNPROTECT(1);
    return pointer;
}

static int space(int c)
{
    return c == ' ' || c == '\n' || c == '\r' || c == '\t';
}

static int input(json_reader *reader)
{
    int c = getc(reader->file);
    if (c == EOF && ferror(reader->file))
        Rf_error("Cannot read JSON stream");
    return c;
}

static void store(json_reader *reader, size_t *size, int c)
{
    if (!c)
        Rf_error("NUL byte in JSON stream");
    if (*size == reader->capacity) {
        if (reader->capacity >= (size_t) INT_MAX)
            Rf_error("Individual JSON record exceeds R's string size limit");
        size_t capacity = reader->capacity ? reader->capacity * 2 : 4096;
        if (capacity > (size_t) INT_MAX)
            capacity = INT_MAX;
        char *buffer = realloc(reader->buffer, capacity);
        if (!buffer)
            Rf_error("Cannot grow JSON record buffer");
        reader->buffer = buffer;
        reader->capacity = capacity;
    }
    reader->buffer[(*size)++] = (char) c;
}

SEXP neo_json_next(SEXP pointer, SEXP value)
{
    json_reader *reader = R_ExternalPtrAddr(pointer);
    if (!reader)
        Rf_error("JSON stream is closed");
    int c;
    do {
        c = input(reader);
    } while (space(c));
    if (c == EOF)
        return R_NilValue;
    size_t size = 0;
    store(reader, &size, c);
    if (Rf_asLogical(value) && c != ']' && c != '}' && c != ',' && c != ':') {
        int depth = (c == '[' || c == '{');
        int quoted = c == '"', escaped = 0;
        if (!depth && !quoted) {
            while ((c = input(reader)) != EOF && !space(c) && c != ',' && c != '}' && c != ']')
                store(reader, &size, c);
            if (c != EOF && !space(c) && ungetc(c, reader->file) == EOF)
                Rf_error("Cannot frame JSON stream");
        } else while (depth || quoted) {
            c = input(reader);
            if (c == EOF)
                Rf_error("Truncated JSON value");
            store(reader, &size, c);
            if (quoted) {
                if (escaped)
                    escaped = 0;
                else if (c == '\\')
                    escaped = 1;
                else if (c == '"')
                    quoted = 0;
            } else if (c == '"')
                quoted = 1;
            else if (c == '[' || c == '{')
                ++depth;
            else if (c == ']' || c == '}')
                --depth;
        }
    }
    return Rf_ScalarString(Rf_mkCharLenCE(reader->buffer, (int) size, CE_UTF8));
}

/* The caller supplies a compact array just encoded by jsonlite. Split its
 * cells without re-encoding the individual values or changing their bytes. */
SEXP neo_json_array_cells(SEXP encoded, SEXP count)
{
    const char *p = Rf_translateCharUTF8(STRING_ELT(encoded, 0));
    int n = Rf_asInteger(count);
    if (n < 0 || *p++ != '[')
        Rf_error("Invalid JSON cell array");
    SEXP cells = PROTECT(Rf_allocVector(STRSXP, n));
    for (int i = 0; i < n; ++i) {
        const char *start = p;
        int depth = 0, quoted = 0, escaped = 0;
        for (; *p; ++p) {
            if (quoted) {
                if (escaped)
                    escaped = 0;
                else if (*p == '\\')
                    escaped = 1;
                else if (*p == '"')
                    quoted = 0;
            } else if (*p == '"')
                quoted = 1;
            else if (!depth && (*p == ',' || *p == ']'))
                break;
            else if (*p == '[' || *p == '{')
                ++depth;
            else if (*p == ']' || *p == '}')
                --depth;
        }
        if (*p != (i + 1 == n ? ']' : ',') || start == p ||
            (size_t) (p - start) > INT_MAX)
            Rf_error("Invalid or oversized JSON cell");
        SET_STRING_ELT(cells, i, Rf_mkCharLenCE(start, (int) (p - start), CE_UTF8));
        if (i + 1 < n)
            ++p;
    }
    if (*p != ']' || p[1] != '\0')
        Rf_error("Invalid JSON cell array length");
    UNPROTECT(1);
    return cells;
}
