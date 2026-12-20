/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 *
 * A C99 compile-and-run check of the C ABI.
 *
 * WHY THIS EXISTS WHEN THERE IS ALREADY A C++ SUITE. The doctest suite compiles
 * line_capi.h as C++, to which a default argument, a bare `bool`, an overload or
 * a leaked `namespace` in that header are all perfectly ordinary. R's src/ is
 * compiled by the C driver, and so is every other foreign-function boundary that
 * will ever reach this library, so a header that only happens to parse as C++ is
 * a header none of them can use. This file is the guard, and it is built with
 * -std=c99 -Wall -Wextra -Werror precisely so the guard has teeth.
 *
 * It also checks the two things a host can get wrong before it gets anything
 * right: that ownership really is "free it with line_capi_free", and that a
 * misuse is reported rather than crashed on.
 *
 *   cc -std=c99 -Wall -Wextra -Werror -I../capi/include capi_smoke.c \
 *      -o capi_smoke <libline_capi.a> -lstdc++ -lm $(lapack) && ./capi_smoke
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "line/capi/line_capi.h"

/*
 * A real `line-model` document, as the R writer produces it. NOT a hand-typed
 * one: the reader refuses a shape it does not implement, by name, and a fixture
 * invented here would be testing the fixture rather than the boundary.
 */
static const char *kMM1 =
    "{\"format\":\"line-model\",\"version\":\"1.0\",\"model\":{\"type\":\"Network\""
    ",\"name\":\"M/M/1\",\"nodes\":[{\"name\":\"Source\",\"type\":\"Source\",\"serv"
    "ice\":{\"Class1\":{\"type\":\"Exp\",\"params\":{\"lambda\":1}}}},{\"name\":\"Q"
    "ueue\",\"type\":\"Queue\",\"scheduling\":\"FCFS\",\"service\":{\"Class1\":{\"t"
    "ype\":\"Exp\",\"params\":{\"lambda\":2}}}},{\"name\":\"Sink\",\"type\":\"Sink\""
    "}],\"classes\":[{\"name\":\"Class1\",\"type\":\"Open\"}],\"routing\":{\"type\""
    ":\"matrix\",\"matrix\":{\"Class1,Class1\":{\"Source\":{\"Queue\":1},\"Queue\":"
    "{\"Sink\":1}}}}}}";

static int failures = 0;

static void check(int ok, const char *what) {
    if (ok) {
        printf("ok       %s\n", what);
    } else {
        printf("NOT OK   %s\n", what);
        failures++;
    }
}

static int contains(const char *haystack, const char *needle) {
    return haystack != NULL && strstr(haystack, needle) != NULL;
}

int main(void) {
    char *out = NULL;
    int rc;

    check(line_capi_abi_version() == LINE_CAPI_ABI_VERSION,
          "the library reports the header's ABI version");

    /* A NULL out pointer is a misuse and must be reported, not crashed on. */
    rc = line_capi_run(0, NULL, NULL, LINE_CAPI_DEFAULT, NULL);
    check(rc == LINE_CAPI_MISUSE, "a null out pointer is refused as misuse");

    {
        const char *argv[] = {"-s", "mva", "-a", "avg", "-o", "json"};
        rc = line_capi_run(6, argv, kMM1, LINE_CAPI_DEFAULT, &out);
        check(rc == LINE_CAPI_OK, "an M/M/1 solve succeeds");
        check(contains(out, "\"documents\""), "the result carries a documents array");
        /*
         * A DOCUMENT IS A STRING INSIDE THE RESULT, not a nested object, so its
         * own quotes arrive escaped. That is the whole point of the design: the
         * bytes the CLI printed are carried through unparsed and unreformatted,
         * so a host sees exactly what the command line would have shown it.
         * Looking for a bare "avg" here would quietly never match.
         */
        check(contains(out, "\\\"avg\\\""), "the document is an avg envelope");
        check(contains(out, "\"status\":0"), "the status is zero");
        /* The banner is captured rather than escaping to this program's stdout;
         * if it escaped, it would have appeared above this line. */
        check(contains(out, "SolverMVA"), "the solver banner was captured as text");
        line_capi_free(out);
        out = NULL;
    }

    {
        /* A refusal arrives with a stable identifier, which is the whole point
         * of the error block: a host keys on the kind, not on the wording. */
        const char *argv[] = {"-s", "nosuch", "-a", "avg"};
        rc = line_capi_run(4, argv, kMM1, LINE_CAPI_DEFAULT, &out);
        check(rc != LINE_CAPI_OK, "an unknown solver is refused");
        check(contains(out, "\"id\":\"line:"), "the refusal carries a line: identifier");
        line_capi_free(out);
        out = NULL;
    }

    {
        rc = line_capi_model_index(kMM1, &out);
        check(rc == LINE_CAPI_OK, "the model index is available");
        check(contains(out, "\\\"stations\\\""), "the index names the stations");
        check(contains(out, "\\\"nodeToStation\\\""), "the index carries the node map");
        line_capi_free(out);
        out = NULL;
    }

    {
        rc = line_capi_validate(kMM1, &out);
        check(rc == LINE_CAPI_OK, "a well-formed model validates");
        line_capi_free(out);
        out = NULL;

        rc = line_capi_validate("{\"model\":{\"type\":\"Network\"", &out);
        check(rc != LINE_CAPI_OK, "malformed JSON is refused by the validator");
        check(contains(out, "line:input"), "malformed JSON is an input error");
        line_capi_free(out);
        out = NULL;
    }

    {
        char *v = line_capi_version_json();
        check(contains(v, "\"features\""), "the version reports build features");
        check(contains(v, "\"lapack\""), "the features name lapack");
        check(contains(v, "\"highs\""), "the features name highs");
        line_capi_free(v);
    }

    {
        char *l = line_capi_api_list();
        check(l != NULL && l[0] == '[', "the api list is a JSON array");
        line_capi_free(l);
    }

    /* A null free is a no-op, which every host relies on when a call failed. */
    line_capi_free(NULL);
    check(1, "freeing NULL is a no-op");

    {
        /* Called in a loop, as a sweep would. Not a leak test (that is the C++
         * suite's, with a descriptor count), but it would catch a crash on the
         * second call, which process-global state used to cause. */
        int i;
        int all_ok = 1;
        const char *argv[] = {"-s", "mva", "-a", "avg", "-o", "json"};
        for (i = 0; i < 50; i++) {
            if (line_capi_run(6, argv, kMM1, LINE_CAPI_DEFAULT, &out) != LINE_CAPI_OK)
                all_ok = 0;
            line_capi_free(out);
            out = NULL;
        }
        check(all_ok, "fifty successive solves all succeed");
    }

    printf("%s: %d failure(s)\n", failures == 0 ? "PASS" : "FAIL", failures);
    return failures == 0 ? 0 : 1;
}
