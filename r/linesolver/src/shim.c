/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 *
 * The R glue over the LINE C ABI.
 *
 * THIS FILE IS C AND NOT C++, and that is load-bearing rather than incidental.
 * R's own headers are C, the registration table is C, and compiling the ABI
 * header here as C is what proves it really is the C header it claims to be:
 * a stray `bool`, a default argument or a leaked namespace in line_capi.h
 * would compile silently in the C++ test suite and fail here.
 *
 * IT DOES NO WORK. Every function below converts an R object into the ABI's
 * arguments, calls one ABI function, and wraps the returned string as an R
 * character vector. The parsing, the table assembly and the error mapping are
 * all in R, where they can be tested without a compiler.
 */

#include <stdlib.h>
#include <string.h>

#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>

#ifdef LINE_CAPI_ABSENT
/*
 * AN INSTALLATION WITH NO ENGINE IS A REDUCED PACKAGE, NOT A BROKEN ONE.
 *
 * Building a model and reading or writing `line-model` JSON is pure R and is
 * useful on its own: it makes R a first-class PRODUCER of models the other four
 * codebases solve, on a machine that has no LINE build at all. So configure
 * falls back to this rather than failing the install, and the stubs below keep
 * the file to ONE code path: the registration table, the SEXP conversions and
 * the ownership rule are the same whether or not there is an engine behind
 * them.
 *
 * Every stub reports MISUSE with a message naming the cause. `.onLoad` sees the
 * ABI version disagree, sets `capi_available()` to FALSE, and every R entry
 * point that needs the engine then refuses by name long before reaching here.
 */
#define LINE_CAPI_ABI_VERSION 1
#define LINE_CAPI_CAPTURE_TEXT 0x1u
#define LINE_CAPI_CAPTURE_DIAG 0x2u
#define LINE_CAPI_COLLECT_JSON 0x4u
#define LINE_CAPI_MISUSE 4

static char *line_capi_absent_doc(void) {
    static const char *msg =
        "{\"abi\":0,\"status\":4,\"documents\":[],\"text\":\"\",\"diagnostics\":\"\","
        "\"error\":{\"id\":\"line:unsupported\",\"message\":\"this installation of "
        "linesolver was built without the LINE engine; models can be built, saved and "
        "loaded but not solved\"}}";
    char *p = (char *)malloc(strlen(msg) + 1);
    if (p != NULL) strcpy(p, msg);
    return p;
}

/* Zero, deliberately: it can never equal LINE_CAPI_ABI_VERSION, so the check in
 * .onLoad fails and says so instead of the package pretending to work. */
static int line_capi_abi_version(void) { return 0; }
static void line_capi_free(char *p) { free(p); }
static int line_capi_run(int argc, const char *const *argv, const char *stdin_text,
                         unsigned flags, char **out) {
    (void)argc; (void)argv; (void)stdin_text; (void)flags;
    if (out != NULL) *out = line_capi_absent_doc();
    return LINE_CAPI_MISUSE;
}
static int line_capi_api_invoke(const char *n, const char *a, const char *g, char **out) {
    (void)n; (void)a; (void)g;
    if (out != NULL) *out = line_capi_absent_doc();
    return LINE_CAPI_MISUSE;
}
static char *line_capi_api_list(void) { return line_capi_absent_doc(); }
static char *line_capi_version_json(void) { return line_capi_absent_doc(); }
static int line_capi_model_index(const char *m, char **out) {
    (void)m;
    if (out != NULL) *out = line_capi_absent_doc();
    return LINE_CAPI_MISUSE;
}
static int line_capi_validate(const char *m, char **out) {
    (void)m;
    if (out != NULL) *out = line_capi_absent_doc();
    return LINE_CAPI_MISUSE;
}
static void line_capi_set_interrupt(int (*cb)(void *user), void *user) {
    (void)cb; (void)user;
}
#else
#include "line/capi/line_capi.h"
#endif

/*
 * CTRL-C, AS FAR AS THE ENGINE LETS A HOST REACH.
 *
 * The engine polls this between the analyses of a comma list and after each
 * document it emits (poll_interrupt in line_cli.cpp), always on the calling
 * thread, which is R's main thread. R_CheckUserInterrupt() itself LONGJMPS,
 * and a longjmp must never cross the C++ frames between here and the poll, so
 * it runs under R_ToplevelExec: that returns FALSE when the check jumped,
 * which is exactly "an interrupt is pending", and the jump stops at its own
 * boundary. The engine then throws, unwinds normally and returns an envelope
 * whose error id is line:interrupt, which capi_stop() raises as an R error.
 */
static void line_r_check_interrupt(void *unused) {
    (void)unused;
    R_CheckUserInterrupt();
}

static int line_r_interrupt_pending(void *unused) {
    (void)unused;
    return R_ToplevelExec(line_r_check_interrupt, NULL) == FALSE ? 1 : 0;
}

/*
 * Hand a library-allocated string to R and release it.
 *
 * mkCharCE with CE_UTF8: the engine's messages can carry a model's own node
 * names, which are whatever the user typed. Marking them native would leave
 * the encoding to the locale and mojibake a name on a machine whose locale is
 * not UTF-8; marking them UTF-8 is what they actually are, because every
 * document that reached the engine was JSON.
 */
static SEXP take_string(char *s) {
    SEXP out;
    if (s == NULL) {
        return Rf_mkString("{\"abi\":1,\"status\":4,\"documents\":[],\"text\":\"\","
                           "\"diagnostics\":\"\",\"error\":{\"id\":\"line:internal\","
                           "\"message\":\"the engine returned no document\"}}");
    }
    PROTECT(out = Rf_allocVector(STRSXP, 1));
    SET_STRING_ELT(out, 0, Rf_mkCharCE(s, CE_UTF8));
    line_capi_free(s);
    UNPROTECT(1);
    return out;
}

/*
 * Turn an R character vector into the argv the ABI expects.
 *
 * The pointers borrow R's own storage, which is valid for the duration of the
 * call because the SEXP is protected by the caller's argument list and nothing
 * here allocates in R. Only the array of pointers is owned, and it is freed on
 * every path including the error one.
 */
SEXP line_capi_run_sexp(SEXP argv, SEXP model, SEXP collect) {
    int n, i, rc;
    const char **cargv;
    const char *stdin_text = NULL;
    char *out = NULL;
    unsigned flags = LINE_CAPI_CAPTURE_TEXT | LINE_CAPI_CAPTURE_DIAG;
    SEXP res;

    if (TYPEOF(argv) != STRSXP) Rf_error("argv must be a character vector");
    n = LENGTH(argv);

    if (model != R_NilValue) {
        if (TYPEOF(model) != STRSXP || LENGTH(model) != 1)
            Rf_error("model must be a single string or NULL");
        stdin_text = Rf_translateCharUTF8(STRING_ELT(model, 0));
    }
    if (Rf_asLogical(collect) == TRUE) flags |= LINE_CAPI_COLLECT_JSON;

    cargv = (const char **)R_alloc((size_t)(n > 0 ? n : 1), sizeof(const char *));
    for (i = 0; i < n; i++) cargv[i] = Rf_translateCharUTF8(STRING_ELT(argv, i));

    rc = line_capi_run(n, cargv, stdin_text, flags, &out);
    (void)rc; /* the status is in the document; the return value repeats it */
    res = take_string(out);
    return res;
}

SEXP line_capi_version_sexp(void) {
    return take_string(line_capi_version_json());
}

SEXP line_capi_api_list_sexp(void) {
    return take_string(line_capi_api_list());
}

SEXP line_capi_api_invoke_sexp(SEXP name, SEXP arith, SEXP args) {
    char *out = NULL;
    if (TYPEOF(name) != STRSXP || LENGTH(name) != 1)
        Rf_error("name must be a single string");
    line_capi_api_invoke(Rf_translateCharUTF8(STRING_ELT(name, 0)),
                         arith == R_NilValue ? NULL
                                             : Rf_translateCharUTF8(STRING_ELT(arith, 0)),
                         args == R_NilValue ? NULL
                                            : Rf_translateCharUTF8(STRING_ELT(args, 0)),
                         &out);
    return take_string(out);
}

SEXP line_capi_model_index_sexp(SEXP model) {
    char *out = NULL;
    if (TYPEOF(model) != STRSXP || LENGTH(model) != 1)
        Rf_error("model must be a single string");
    line_capi_model_index(Rf_translateCharUTF8(STRING_ELT(model, 0)), &out);
    return take_string(out);
}

SEXP line_capi_validate_sexp(SEXP model) {
    char *out = NULL;
    if (TYPEOF(model) != STRSXP || LENGTH(model) != 1)
        Rf_error("model must be a single string");
    line_capi_validate(Rf_translateCharUTF8(STRING_ELT(model, 0)), &out);
    return take_string(out);
}

/*
 * The ABI version the LOADED library reports, against the one this file was
 * COMPILED against. With a static link the two cannot differ, which is the
 * point: the check costs an integer comparison and it is the only thing that
 * turns a mismatched shared object into a message instead of a segfault.
 */
SEXP line_capi_abi_check_sexp(void) {
    SEXP out = PROTECT(Rf_allocVector(INTSXP, 2));
    INTEGER(out)[0] = LINE_CAPI_ABI_VERSION;
    INTEGER(out)[1] = line_capi_abi_version();
    UNPROTECT(1);
    return out;
}

/*
 * THE NAMES HERE CARRY NO `C_` PREFIX, AND THAT IS NOT AN OVERSIGHT.
 *
 * NAMESPACE declares `useDynLib(linesolver, .registration = TRUE, .fixes =
 * "C_")`, and `.fixes` PREPENDS that prefix to whatever is registered here. A
 * table spelling them `C_line_capi_run` therefore produces R objects called
 * `C_C_line_capi_run`, and every .Call fails with "object 'C_line_capi_run'
 * not found" -- which reads as a missing library rather than as a doubled
 * prefix, and is how this was first diagnosed as a link failure.
 */
static const R_CallMethodDef CallEntries[] = {
    {"line_capi_run",         (DL_FUNC)&line_capi_run_sexp,         3},
    {"line_capi_version",     (DL_FUNC)&line_capi_version_sexp,     0},
    {"line_capi_api_list",    (DL_FUNC)&line_capi_api_list_sexp,    0},
    {"line_capi_api_invoke",  (DL_FUNC)&line_capi_api_invoke_sexp,  3},
    {"line_capi_model_index", (DL_FUNC)&line_capi_model_index_sexp, 1},
    {"line_capi_validate",    (DL_FUNC)&line_capi_validate_sexp,    1},
    {"line_capi_abi_check",   (DL_FUNC)&line_capi_abi_check_sexp,   0},
    {NULL, NULL, 0}
};

void R_init_linesolver(DllInfo *dll) {
    R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
    /*
     * FALSE and not TRUE. Dynamic symbol lookup is what lets a user reach an
     * unregistered entry point by name, which is exactly what a package should
     * not offer: the registered table above is the interface.
     */
    R_useDynamicSymbols(dll, FALSE);
    R_forceSymbols(dll, TRUE);
    line_capi_set_interrupt(line_r_interrupt_pending, NULL);
}

/* Drop the callback before the code it points into goes away. */
void R_unload_linesolver(DllInfo *dll) {
    (void)dll;
    line_capi_set_interrupt(NULL, NULL);
}
