#if defined(__APPLE__) && defined(__clang__)
# pragma clang diagnostic push
# pragma clang diagnostic ignored "-Wunknown-warning-option"
#endif
#include <R.h>
#include <Rinternals.h>
#if defined(__APPLE__) && defined(__clang__)
# pragma clang diagnostic pop
#endif
#include <stdio.h>
#include <string.h>

enum { INITIAL_CAPACITY = 2048, MAX_CAPACITY = 4 * 1024 * 1024, MAX_DEPTH = 128 };

typedef struct {
    char *data;
    size_t length, capacity;
} json_buffer;

static int append(json_buffer *b, const char *text, size_t length)
{
    if (length > MAX_CAPACITY - b->length)
        return 0;
    if (b->length + length > b->capacity) {
        size_t capacity = b->capacity;
        while (capacity < b->length + length)
            capacity *= 2;
        char *data = R_alloc(capacity, 1);
        memcpy(data, b->data, b->length);
        b->data = data;
        b->capacity = capacity;
    }
    memcpy(b->data + b->length, text, length);
    b->length += length;
    return 1;
}

#define APPEND(b, literal) append(b, literal, sizeof(literal) - 1)

/* jsonlite handles non-ASCII and marked byte strings on the fallback path. */
static int string_json(json_buffer *b, SEXP value, int jsonlite)
{
    if (value == NA_STRING)
        return APPEND(b, "null");
    if (Rf_getCharCE(value) == CE_BYTES)
        return 0;
    const unsigned char *text = (const unsigned char *) CHAR(value);
    size_t length = LENGTH(value);
    if (!APPEND(b, "\""))
        return 0;
    size_t start = 0;
    for (size_t i = 0; i < length; ++i) {
        unsigned char c = text[i];
        if (c >= 128)
            return 0;
        int script_slash = jsonlite && c == '/' && i && text[i - 1] == '<';
        if (c >= 32 && c != '"' && c != '\\' && !script_slash)
            continue;
        if (!append(b, (const char *) text + start, i - start))
            return 0;
        const char *escape = NULL;
        switch (c) {
        case '/': escape = "\\/"; break;
        case '"': escape = "\\\""; break;
        case '\\': escape = "\\\\"; break;
        case '\b': escape = "\\b"; break;
        case '\t': escape = "\\t"; break;
        case '\n': escape = "\\n"; break;
        case '\f': escape = "\\f"; break;
        case '\r': escape = "\\r"; break;
        }
        if (escape != NULL) {
            if (!append(b, escape, 2))
                return 0;
        } else {
            const char digits[] = "0123456789abcdef";
            char unicode[] = {'\\', 'u', '0', '0', digits[c >> 4], digits[c & 15]};
            if (!append(b, unicode, sizeof(unicode)))
                return 0;
        }
        start = i + 1;
    }
    return append(b, (const char *) text + start, length - start) && APPEND(b, "\"");
}

static int scalar_json(json_buffer *b, SEXP x, R_xlen_t i)
{
    char number[32];
    int length;
    switch (TYPEOF(x)) {
    case STRSXP:
        return string_json(b, STRING_ELT(x, i), 0);
    case LGLSXP: {
        int value = LOGICAL_ELT(x, i);
        if (value == NA_LOGICAL)
            return APPEND(b, "null");
        return value ? APPEND(b, "true") : APPEND(b, "false");
    }
    case INTSXP: {
        int value = INTEGER_ELT(x, i);
        if (value == NA_INTEGER)
            return APPEND(b, "null");
        length = snprintf(number, sizeof(number), "%d", value);
        break;
    }
    case REALSXP: {
        double value = REAL_ELT(x, i);
        if (!R_FINITE(value))
            return APPEND(b, "null");
        length = snprintf(number, sizeof(number), "%.17g", value);
        break;
    }
    default:
        return 0;
    }
    return length >= 0 && (size_t) length < sizeof(number) && append(b, number, length);
}

static int encode(json_buffer *b, SEXP x, int depth)
{
    if (x == R_NilValue)
        return APPEND(b, "null");
    if (depth >= MAX_DEPTH || Rf_isObject(x))
        return 0;

    switch (TYPEOF(x)) {
    case VECSXP: case STRSXP: case LGLSXP: case INTSXP: case REALSXP:
        break;
    default:
        return 0;
    }

    R_xlen_t length = XLENGTH(x);
    int list = TYPEOF(x) == VECSXP;
    SEXP names = list ? Rf_getAttrib(x, R_NamesSymbol) : R_NilValue;
    int object = names != R_NilValue;
    if (object && Rf_any_duplicated(names, FALSE))
        return 0;
    int container = list || length != 1;
    if (container && !(object ? APPEND(b, "{") : APPEND(b, "[")))
        return 0;
    for (R_xlen_t i = 0; i < length; ++i) {
        if (i && !APPEND(b, ","))
            return 0;
        if (object) {
            SEXP key = STRING_ELT(names, i);
            if (key == NA_STRING || !LENGTH(key) || !string_json(b, key, 0) || !APPEND(b, ":"))
                return 0;
        }
        if (!(list ? encode(b, VECTOR_ELT(x, i), depth + 1) : scalar_json(b, x, i)))
            return 0;
    }
    return !container || (object ? APPEND(b, "}") : APPEND(b, "]"));
}

/* Returning NULL delegates unusual records to the established R encoder. */
SEXP neo_report_json(SEXP x)
{
    char initial[INITIAL_CAPACITY];
    json_buffer buffer = {initial, 0, sizeof(initial)};
    if (!encode(&buffer, x, 0))
        return R_NilValue;
    return Rf_ScalarString(Rf_mkCharLenCE(buffer.data, (int) buffer.length, CE_UTF8));
}

/* jsonlite pretty layout for plain values. The compact report writer above
 * has a different numerical and missing-value contract. Reuse its buffer
 * and ASCII escaping, and delegate doubles to jsonlite's public encoder. */
static int plain_json_sizes(SEXP x, int depth, R_xlen_t *numbers)
{
    if (x == R_NilValue)
        return 1;
    if (depth >= MAX_DEPTH || Rf_isObject(x))
        return 0;
    SEXP attrs = ATTRIB(x);
    if (attrs != R_NilValue && (TYPEOF(x) != VECSXP ||
        TAG(attrs) != R_NamesSymbol || CDR(attrs) != R_NilValue))
        return 0;
    switch (TYPEOF(x)) {
    case VECSXP: {
        SEXP names = Rf_getAttrib(x, R_NamesSymbol);
        if (names != R_NilValue) {
            if (Rf_any_duplicated(names, FALSE))
                return 0;
            for (R_xlen_t i = 0; i < XLENGTH(names); ++i) {
                SEXP key = STRING_ELT(names, i);
                if (key == NA_STRING || !LENGTH(key))
                    return 0;
            }
        }
        for (R_xlen_t i = 0; i < XLENGTH(x); ++i)
            if (!plain_json_sizes(VECTOR_ELT(x, i), depth + 1, numbers))
                return 0;
        return 1;
    }
    case REALSXP:
        if (XLENGTH(x) > MAX_CAPACITY - *numbers)
            return 0;
        *numbers += XLENGTH(x);
        return 1;
    case STRSXP: case LGLSXP: case INTSXP:
        return 1;
    default:
        return 0;
    }
}

static void collect_doubles(SEXP x, double **out)
{
    if (TYPEOF(x) == VECSXP) {
        for (R_xlen_t i = 0; i < XLENGTH(x); ++i)
            collect_doubles(VECTOR_ELT(x, i), out);
    } else if (TYPEOF(x) == REALSXP) {
        R_xlen_t n = XLENGTH(x);
        R_xlen_t copied = REAL_GET_REGION(x, 0, n, *out);
        for (; copied < n; ++copied)
            (*out)[copied] = REAL_ELT(x, copied);
        *out += n;
    }
}

static int indent_json(json_buffer *b, int depth)
{
    const char spaces[] = "                                ";
    if (!APPEND(b, "\n"))
        return 0;
    int count = 2 * depth;
    while (count > (int) sizeof(spaces) - 1) {
        if (!append(b, spaces, sizeof(spaces) - 1))
            return 0;
        count -= sizeof(spaces) - 1;
    }
    return append(b, spaces, count);
}

static int pretty_json(json_buffer *b, SEXP x, int depth, SEXP number_tokens,
                       R_xlen_t *number_at)
{
    if (x == R_NilValue)
        return APPEND(b, "null");

    R_xlen_t n = XLENGTH(x);
    int list = TYPEOF(x) == VECSXP;
    SEXP names = list ? Rf_getAttrib(x, R_NamesSymbol) : R_NilValue;
    int object = names != R_NilValue;
    int container = list || n != 1;
    if (container && !(object ? APPEND(b, "{") : APPEND(b, "[")))
        return 0;
    for (R_xlen_t i = 0; i < n; ++i) {
        if (i && !(list ? APPEND(b, ",") : APPEND(b, ", ")))
            return 0;
        if (list && !indent_json(b, depth + 1))
            return 0;
        if (object && (!string_json(b, STRING_ELT(names, i), 1) || !APPEND(b, ": ")))
            return 0;
        int ok;
        switch (TYPEOF(x)) {
        case VECSXP:
            ok = pretty_json(b, VECTOR_ELT(x, i), depth + 1, number_tokens, number_at);
            break;
        case STRSXP:
            ok = string_json(b, STRING_ELT(x, i), 1);
            break;
        case REALSXP: {
            SEXP tok = STRING_ELT(number_tokens, (*number_at)++);
            ok = append(b, CHAR(tok), LENGTH(tok));
            break;
        }
        case INTSXP:
            ok = INTEGER_ELT(x, i) == NA_INTEGER ? APPEND(b, "\"NA\"") : scalar_json(b, x, i);
            break;
        default:
            ok = scalar_json(b, x, i);
            break;
        }
        if (!ok)
            return 0;
    }
    if (list && n && !indent_json(b, depth))
        return 0;
    return !container || (object ? APPEND(b, "}") : APPEND(b, "]"));
}

/* A bounded leaf is emitted as a single string for the existing validation
 * and publication path. NULL means use the original jsonlite leaf encoder. */
SEXP neo_pretty_json(SEXP value, SEXP encode_numbers)
{
    R_xlen_t count = 0;
    if (!plain_json_sizes(value, 0, &count))
        return R_NilValue;
    SEXP tokens = R_NilValue;
    int protected = 0;
    if (count) {
        SEXP values = PROTECT(Rf_allocVector(REALSXP, count));
        double *out = REAL(values);
        collect_doubles(value, &out);
        SEXP call = PROTECT(Rf_lang2(encode_numbers, values));
        tokens = PROTECT(Rf_eval(call, R_BaseEnv));
        protected = 3;
        if (TYPEOF(tokens) != STRSXP || XLENGTH(tokens) != count)
            Rf_error("JSON number encoder returned an invalid token vector");
    }
    char initial[INITIAL_CAPACITY];
    json_buffer buffer = {initial, 0, sizeof(initial)};
    R_xlen_t at = 0;
    SEXP result = pretty_json(&buffer, value, 0, tokens, &at)
        ? Rf_ScalarString(Rf_mkCharLenCE(buffer.data, (int) buffer.length, CE_UTF8))
        : R_NilValue;
    UNPROTECT(protected);
    return result;
}
