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

/* Split the compact array just serialized by jsonlite, without decoding or
 * re-encoding any cells. Commas inside strings or containers are untouched. */
SEXP neo_json_array_cells(SEXP text, SEXP count)
{
    SEXP string = STRING_ELT(text, 0);
    const char *value = CHAR(string);
    int size = Rf_length(string), n = Rf_asInteger(count);
    if (size < 2 || value[0] != '[' || value[size - 1] != ']')
        Rf_error("Invalid JSON array for TSV encoding");
    SEXP result = PROTECT(Rf_allocVector(STRSXP, n));
    int start = 1, depth = 0, quote = 0, escaped = 0, cell = 0;
    for (int i = 1; i < size; ++i) {
        char c = value[i];
        if (quote) {
            if (escaped) escaped = 0;
            else if (c == '\\') escaped = 1;
            else if (c == '"') quote = 0;
        } else if (!depth && (c == ',' || i == size - 1)) {
            if (cell >= n || i <= start)
                Rf_error("JSON array length differs from TSV cell count");
            SET_STRING_ELT(result, cell++, Rf_mkCharLenCE(value + start, i - start, CE_UTF8));
            start = i + 1;
        } else if (c == '"') quote = 1;
        else if (c == '[' || c == '{') ++depth;
        else if (c == ']' || c == '}') --depth;
    }
    if (cell != n || quote || depth)
        Rf_error("JSON array length differs from TSV cell count");
    UNPROTECT(1);
    return result;
}

/* Normalize the common plain record types without making an intermediate
 * JSON string. Unusual types go through jsonlite so its numeric, class,
 * encoding and attribute behavior remains authoritative. */
static int ascii_plain(SEXP x)
{
    if (Rf_getCharCE(x) == CE_BYTES)
        return 0;
    const unsigned char *value = (const unsigned char *) CHAR(x);
    for (int i = 0; i < LENGTH(x); ++i)
        if (value[i] >= 128)
            return 0;
    return 1;
}

static SEXP plain_record(SEXP x, int depth)
{
    if (x == R_NilValue)
        return x;
    if (depth >= 128 || Rf_isObject(x))
        return R_UnboundValue;
    SEXPTYPE type = TYPEOF(x);
    int list = type == VECSXP;
    if (!(list || type == INTSXP || type == LGLSXP || type == STRSXP))
        return R_UnboundValue;
    SEXP attrs = ATTRIB(x);
    SEXP names = list ? Rf_getAttrib(x, R_NamesSymbol) : R_NilValue;
    if (attrs != R_NilValue && (TAG(attrs) != R_NamesSymbol ||
        CDR(attrs) != R_NilValue || !list))
        return R_UnboundValue;
    if (names != R_NilValue && Rf_any_duplicated(names, FALSE))
        return R_UnboundValue;
    R_xlen_t n = XLENGTH(x);
    int array = list || n != 1;
    SEXP result = PROTECT(array ? Rf_allocVector(VECSXP, n) : R_NilValue);
    int changed = !list;
    for (R_xlen_t i = 0; i < n; ++i) {
        if (names != R_NilValue) {
            SEXP name = STRING_ELT(names, i);
            if (name == NA_STRING || !LENGTH(name) || !ascii_plain(name)) {
                UNPROTECT(1);
                return R_UnboundValue;
            }
        }
        SEXP value = R_NilValue;
        if (list) {
            SEXP original = VECTOR_ELT(x, i);
            value = plain_record(original, depth + 1);
            changed |= value != original;
        } else if (type == INTSXP) {
            int element = INTEGER_ELT(x, i);
            value = element == NA_INTEGER ? R_UnboundValue :
                array ? Rf_ScalarInteger(element) : x;
        } else if (type == LGLSXP) {
            int element = LOGICAL_ELT(x, i);
            value = element == NA_LOGICAL ? R_UnboundValue :
                array ? Rf_ScalarLogical(element) : x;
        } else {
            SEXP element = STRING_ELT(x, i);
            value = element == NA_STRING || !ascii_plain(element) ? R_UnboundValue :
                array ? Rf_ScalarString(element) : x;
        }
        if (value == R_UnboundValue || !array) {
            UNPROTECT(1);
            return value;
        }
        SET_VECTOR_ELT(result, i, value);
    }
    if (names != R_NilValue && changed)
        Rf_setAttrib(result, R_NamesSymbol, names);
    UNPROTECT(1);
    return changed ? result : x;
}

/* NA means normalization needs jsonlite for this particular record.
 * NULL is still a normal JSON value. */
SEXP neo_json_plain_records(SEXP rows)
{
    R_xlen_t n = XLENGTH(rows);
    SEXP result = PROTECT(Rf_allocVector(VECSXP, n));
    for (R_xlen_t i = 0; i < n; ++i) {
        if ((i & 511) == 0)
            R_CheckUserInterrupt();
        SEXP value = plain_record(VECTOR_ELT(rows, i), 0);
        SET_VECTOR_ELT(result, i, value == R_UnboundValue ? Rf_ScalarLogical(NA_LOGICAL) : value);
    }
    UNPROTECT(1);
    return result;
}
