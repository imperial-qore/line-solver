/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 *
 * The C ABI over the LINE engine: the only new translation unit this binding
 * adds, and deliberately the only one.
 *
 * IT HOLDS NO POLICY. Everything here converts, locks, or copies. The dispatch
 * is `line::cli::run`, the registry call is `line::reg::api_invoke`, the model
 * reader is `line::io::build_network_from_json` and the error identity is
 * `line::io::error_id`. Each of those already exists, is already tested, and is
 * already what the command line uses, so a caller reaching the engine through
 * this header and a caller reaching it through `line-cli` take the same path
 * and must get the same numbers. Anything decided HERE would be a decision the
 * command line does not make, and the two would drift.
 *
 * THE NAMES IT DEPENDS ON ARE FEW AND THEY ARE IN THIS TREE. That is what
 * reconciles shipping a library with the port's "no shipped .so" policy
 * (_kb/12-interfaces-and-docs.md): the frozen surface is the C header, not the
 * C++ entities behind it, and a rename of any of those entities fails to
 * compile THIS file, in THIS build, before anything ships.
 */

#include "line/capi/line_capi.h"

#include <cstdlib>
#include <cstring>
#include <mutex>
#include <string>
#include <vector>

#include "line/cli/cli_run.h"
#include "line/io/marshal.h"
#include "line/io/network_reader.h"
#include "line/lang/qn/network_builder.h"
#include "line/reg/api_dispatch.h"
#include "line/util/error.h"

namespace {

using Json = line::reg::Json;

/*
 * ONE MUTEX FOR THE WHOLE BOUNDARY.
 *
 * Three separate things force it, and none of the three is cheap to remove:
 * `line_cli.cpp` holds file-scope state that one invocation sets and the next
 * would inherit; `LineConsole` is a session singleton whose nesting behaviour
 * is deliberate; and capturing output means redirecting fd 1 and fd 2, which
 * are process-global by definition. A finer lock would protect one of the three
 * and leave the other two, which is not a lock at all.
 *
 * R calls into `.Call` from one thread, so an R host pays nothing for it.
 */
std::mutex& boundary_mutex() {
    static std::mutex m;
    return m;
}

int (*g_interrupt_cb)(void*) = nullptr;
void* g_interrupt_user = nullptr;

/** Duplicate a std::string into storage line_capi_free releases. */
char* dup_string(const std::string& s) {
    char* p = static_cast<char*>(std::malloc(s.size() + 1));
    if (p == nullptr) return nullptr;
    std::memcpy(p, s.data(), s.size());
    p[s.size()] = '\0';
    return p;
}

/**
 * The one result shape, built in one place.
 *
 * `documents` carries the emitted JSON as STRINGS rather than as parsed values.
 * The eleven emission sites in the CLI use three different indents and print
 * their numbers at full precision precisely so a cross-codebase diff is not
 * capped; parsing and re-dumping here would quietly reformat both, and the
 * reformatting would stay invisible until someone diffed a golden. A host that
 * wants values parses these strings once, at its own boundary.
 */
Json envelope(int status) {
    Json j;
    j["abi"] = LINE_CAPI_ABI_VERSION;
    j["status"] = status;
    j["documents"] = Json::array();
    j["text"] = "";
    j["diagnostics"] = "";
    j["error"] = nullptr;
    return j;
}

void set_error(Json& j, const std::string& id, const std::string& message) {
    Json e;
    e["id"] = id;
    e["message"] = message;
    j["error"] = e;
}

/** Fill an envelope from a thrown exception, keeping the stable identifier. */
Json envelope_from_exception(const std::exception& e, const line::Error* le) {
    Json j = envelope(le != nullptr ? LINE_CAPI_ERROR : LINE_CAPI_INTERNAL);
    set_error(j, le != nullptr ? line::io::error_id(*le) : "line:internal", e.what());
    return j;
}

int emit(Json& j, char** out) {
    if (out == nullptr) return LINE_CAPI_MISUSE;
    *out = dup_string(j.dump());
    return j["status"].get<int>();
}

/** Parse a model document, refusing malformed JSON as an InputError. */
Json parse_document(const char* text, const char* what) {
    if (text == nullptr) throw line::InputError(std::string(what) + ": no model document was given");
    try {
        return Json::parse(text);
    } catch (const Json::parse_error& e) {
        throw line::InputError(std::string(what) + ": malformed JSON: " + e.what());
    }
}

}  // namespace

extern "C" {

int line_capi_abi_version(void) { return LINE_CAPI_ABI_VERSION; }

void line_capi_free(char* p) { std::free(p); }

void line_capi_set_interrupt(int (*cb)(void* user), void* user) {
    std::lock_guard<std::mutex> lock(boundary_mutex());
    g_interrupt_cb = cb;
    g_interrupt_user = user;
}

int line_capi_run(int argc, const char* const* argv, const char* stdin_text, unsigned flags,
                  char** out_json) {
    if (out_json == nullptr) return LINE_CAPI_MISUSE;
    *out_json = nullptr;
    if (argc < 0 || (argc > 0 && argv == nullptr)) {
        Json j = envelope(LINE_CAPI_MISUSE);
        set_error(j, "line:input", "line_capi_run: a negative argc, or a null argv with argc > 0");
        return emit(j, out_json);
    }

    std::lock_guard<std::mutex> lock(boundary_mutex());
    try {
        line::cli::Request req;
        req.argv.reserve(static_cast<std::size_t>(argc));
        for (int i = 0; i < argc; ++i) {
            if (argv[i] == nullptr) throw line::InputError("line_capi_run: a null element in argv");
            req.argv.push_back(std::string(argv[i]));
        }
        if (stdin_text != nullptr) {
            req.stdin_text = stdin_text;
            req.has_stdin = true;
        }
        req.collect_json = (flags & LINE_CAPI_COLLECT_JSON) != 0u;
        req.capture_stdout = (flags & LINE_CAPI_CAPTURE_TEXT) != 0u;
        req.capture_stderr = (flags & LINE_CAPI_CAPTURE_DIAG) != 0u;
        req.allow_server = (flags & LINE_CAPI_ALLOW_SERVER) != 0u;
        req.interrupt = g_interrupt_cb;
        req.interrupt_user = g_interrupt_user;

        const line::cli::Response res = line::cli::run(req);

        Json j = envelope(res.exit_code);
        for (std::size_t i = 0; i < res.documents.size(); ++i) j["documents"].push_back(res.documents[i]);
        j["text"] = res.text;
        j["diagnostics"] = res.diagnostics;
        if (!res.error.empty())
            set_error(j, res.error_id.empty() ? "line:error" : res.error_id, res.error);
        return emit(j, out_json);
    } catch (const line::Error& e) {
        Json j = envelope_from_exception(e, &e);
        return emit(j, out_json);
    } catch (const std::exception& e) {
        Json j = envelope_from_exception(e, nullptr);
        return emit(j, out_json);
    }
}

int line_capi_api_invoke(const char* name, const char* arith, const char* args_json,
                         char** out_json) {
    if (out_json == nullptr) return LINE_CAPI_MISUSE;
    *out_json = nullptr;
    std::lock_guard<std::mutex> lock(boundary_mutex());
    try {
        if (name == nullptr) throw line::InputError("line_capi_api_invoke: no function name");
        Json args = Json::object();
        if (args_json != nullptr && *args_json != '\0') {
            try {
                args = Json::parse(args_json);
            } catch (const Json::parse_error& e) {
                throw line::InputError(std::string("line_capi_api_invoke: malformed args JSON: ") +
                                       e.what());
            }
        }
        const Json result =
            line::reg::api_invoke(name, arith != nullptr ? arith : "double", args);
        Json j = envelope(LINE_CAPI_OK);
        j["documents"].push_back(result.dump());
        return emit(j, out_json);
    } catch (const line::Error& e) {
        Json j = envelope_from_exception(e, &e);
        return emit(j, out_json);
    } catch (const std::exception& e) {
        Json j = envelope_from_exception(e, nullptr);
        return emit(j, out_json);
    }
}

char* line_capi_api_list(void) {
    try {
        const std::vector<std::string> names = line::reg::api_exposed_functions();
        Json j = Json::array();
        for (std::size_t i = 0; i < names.size(); ++i) j.push_back(names[i]);
        return dup_string(j.dump());
    } catch (...) {
        return dup_string("[]");
    }
}

char* line_capi_version_json(void) {
    Json j;
    j["abi"] = LINE_CAPI_ABI_VERSION;
    /*
     * THE TWO VERSIONS ARE REPORTED SEPARATELY AND NOT RECONCILED. line-cli's
     * own kVersion has drifted from the project's, and reporting one number
     * would pick a winner and hide the drift instead of showing it.
     */
    j["cli"] = LINE_CAPI_CLI_VERSION;
    j["project"] = LINE_CAPI_PROJECT_VERSION;
    Json f;
#ifdef LINE_MP_HAVE_LAPACK
    f["lapack"] = true;
#else
    f["lapack"] = false;
#endif
#ifdef LINE_MP_HAVE_HIGHS
    f["highs"] = true;
#else
    f["highs"] = false;
#endif
#ifdef LINE_MP_USE_SYMENGINE
    f["symengine"] = true;
#else
    f["symengine"] = false;
#endif
    j["features"] = f;
    return dup_string(j.dump());
}

int line_capi_model_index(const char* model_json, char** out_json) {
    if (out_json == nullptr) return LINE_CAPI_MISUSE;
    *out_json = nullptr;
    std::lock_guard<std::mutex> lock(boundary_mutex());
    try {
        const Json doc = parse_document(model_json, "line_capi_model_index");
        line::qn::Network<double> net = line::io::build_network_from_json<double>(doc);
        const line::qn::NetworkStruct<double>& sn = net.get_struct();

        Json j;
        j["nodes"] = Json::array();
        j["nodeTypes"] = Json::array();
        j["stations"] = Json::array();
        j["classes"] = Json::array();
        j["classTypes"] = Json::array();
        j["nodeToStation"] = Json::array();
        j["stationToNode"] = Json::array();
        j["refstat"] = Json::array();

        /*
         * THE STRUCT IS 1-BASED AND THE WIRE IS 0-BASED, and the conversion
         * happens HERE rather than in the host. NetworkStruct indexes stations
         * and nodes from one, as MATLAB does and as every analyzer in this port
         * expects; the `line-model` document and every `indexBase` the CLI
         * emits count from zero. A host that received the struct's own numbers
         * would have to know which of the two conventions it was holding, and
         * that is exactly the knowledge this call exists to spare it.
         *
         * A NODE THAT IS NOT A STATION IS -1 AND NOT 0. Zero is the struct's
         * "absent", and zero is also a valid 0-based index, so carrying it
         * through unchanged would make the first station and "no station"
         * the same value.
         */
        for (std::size_t i = 0; i < sn.nodes.size(); ++i) {
            j["nodes"].push_back(sn.nodes[i].name);
            j["nodeTypes"].push_back(line::lang::node_type_to_text(sn.nodes[i].nodetype));
            const std::size_t st = sn.nodes[i].station;
            j["nodeToStation"].push_back(st == 0 ? -1 : static_cast<int>(st) - 1);
        }
        for (std::size_t k = 0; k < sn.station_to_node.size(); ++k) {
            const std::size_t nd = sn.station_to_node[k];
            j["stationToNode"].push_back(nd == 0 ? -1 : static_cast<int>(nd) - 1);
            if (nd >= 1 && nd <= sn.nodes.size()) j["stations"].push_back(sn.nodes[nd - 1].name);
            else j["stations"].push_back(k < sn.stations.size() ? sn.stations[k].name : std::string());
        }
        for (std::size_t r = 0; r < sn.classes.size(); ++r) {
            j["classes"].push_back(sn.classes[r].name);
            j["classTypes"].push_back(
                sn.classes[r].type == line::lang::JobClassType::CLOSED ? "ClosedClass" : "OpenClass");
            const std::size_t rs = sn.classes[r].refstat;
            j["refstat"].push_back(rs == 0 ? -1 : static_cast<int>(rs) - 1);
        }

        Json env = envelope(LINE_CAPI_OK);
        env["documents"].push_back(j.dump());
        return emit(env, out_json);
    } catch (const line::Error& e) {
        Json j = envelope_from_exception(e, &e);
        return emit(j, out_json);
    } catch (const std::exception& e) {
        Json j = envelope_from_exception(e, nullptr);
        return emit(j, out_json);
    }
}

int line_capi_validate(const char* model_json, char** out_json) {
    if (out_json == nullptr) return LINE_CAPI_MISUSE;
    *out_json = nullptr;
    std::lock_guard<std::mutex> lock(boundary_mutex());
    try {
        const Json doc = parse_document(model_json, "line_capi_validate");
        line::qn::Network<double> net = line::io::build_network_from_json<double>(doc);
        /*
         * READING IS NOT ENOUGH: the reader builds the objects and the refresh
         * chain is what checks that they fit together (a routing matrix whose
         * rows do not sum, a class with no reference station). get_struct runs
         * it, which is why this is a validate and not a parse.
         */
        (void)net.get_struct();
        Json j;
        j["valid"] = true;
        Json env = envelope(LINE_CAPI_OK);
        env["documents"].push_back(j.dump());
        return emit(env, out_json);
    } catch (const line::Error& e) {
        Json j = envelope_from_exception(e, &e);
        return emit(j, out_json);
    } catch (const std::exception& e) {
        Json j = envelope_from_exception(e, nullptr);
        return emit(j, out_json);
    }
}

}  // extern "C"
