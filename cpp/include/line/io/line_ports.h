/**
 * @file line_ports.h
 * @brief Host ports of the LINE service containers.
 *
 * Every imperialqore/ *-rest image listens on 8080 INSIDE its container; that is
 * the image contract and does not change. What is allocated here is the HOST
 * port each service is published on by default, so that two LINE services can
 * run side by side. Mirrors matlab/src/io/line_ports.m,
 * line_solver.api.io.ports and jline.io.LinePorts; the four tables must agree.
 *
 * The block 29200-29229 is unassigned in the IANA registry, needs no root to
 * bind, and sits BELOW 32768, the floor of the Linux ephemeral range: RFC 6335
 * points unregistered services at 49152-65535, but that is where operating
 * systems draw outbound source ports from, so a fixed listener there can lose
 * its bind to an outgoing connection, intermittently and only under load.
 *
 * Offsets are permanent: one is retired, never reused for another tool. Offset
 * 0 is kept free for an aggregating gateway; offsets 5-15 are reserved for the
 * wrapper packages that ship outside this tree.
 *
 * Copyright (c) 2012-2026, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_IO_LINE_PORTS_H
#define LINE_IO_LINE_PORTS_H

#include <cstdio>
#include <exception>
#include <stdexcept>
#include <string>

#include "json.hpp"
#include "line/util/http.h"

namespace line {
namespace ports {

/** First host port of the reserved block. */
constexpr int BLOCK_FIRST = 29200;
/** Last host port of the reserved block. */
constexpr int BLOCK_LAST = 29229;
/** Port every service image listens on inside its container. */
constexpr int CONTAINER_PORT = 8080;
/** Host port every service used before the allocation; a verified fallback only. */
constexpr int LEGACY_PORT = 8080;

/** Host port for a given offset within the LINE block. */
inline int allocate(int offset) {
    const int port = BLOCK_FIRST + offset;
    if (port < BLOCK_FIRST || port > BLOCK_LAST)
        throw std::invalid_argument("offset " + std::to_string(offset) + " maps to port " +
                                    std::to_string(port) + ", outside the LINE block " +
                                    std::to_string(BLOCK_FIRST) + "-" + std::to_string(BLOCK_LAST));
    return port;
}

/** imperialqore/jmt-rest. */
constexpr int JMT_PORT = BLOCK_FIRST + 1;
/** imperialqore/line-lqns-rest (lqns, lqsim and qnsolver share the image). */
constexpr int LQNS_PORT = BLOCK_FIRST + 2;
/** imperialqore/ldes-rest. */
constexpr int LDES_PORT = BLOCK_FIRST + 3;
/** imperialqore/line-sage-rest. */
constexpr int SAGE_PORT = BLOCK_FIRST + 4;

/** Base URL a service published on `port` of localhost is reachable at. */
inline std::string default_url(int port) { return "http://localhost:" + std::to_string(port); }

/** Default LqnsOptions::remote_url. */
inline std::string lqns_default_url() { return default_url(LQNS_PORT); }

namespace detail {
constexpr int PROBE_TIMEOUT_MS = 2000;

inline std::string trim_slashes(std::string s) {
    while (!s.empty() && s[s.size() - 1] == '/') s.erase(s.size() - 1);
    return s;
}
}  // namespace detail

/** True when `<base>/api/v1/health` answers 2xx. */
inline bool is_healthy(const std::string& base) {
    try {
        const http::Response r = http::get(detail::trim_slashes(base) + "/api/v1/health",
                                           detail::PROBE_TIMEOUT_MS);
        return r.status >= 200 && r.status < 300;
    } catch (const std::exception&) {
        return false;
    }
}

/**
 * True when `/api/v1/info` lists a tool named `lqns`. Identity is read, not
 * assumed from the port: a line-sage-rest started by hand on 8080 answers
 * /health just as an lqns-rest does.
 */
inline bool is_lqns_service(const std::string& base) {
    try {
        const http::Response r = http::get(detail::trim_slashes(base) + "/api/v1/info",
                                           detail::PROBE_TIMEOUT_MS);
        if (r.status < 200 || r.status >= 300) return false;
        const nlohmann::json info = nlohmann::json::parse(r.body);
        if (!info.is_object() || !info.contains("tools") || !info["tools"].is_array()) return false;
        for (const auto& t : info["tools"])
            if (t.is_object() && t.contains("name") && t["name"].is_string() &&
                t["name"].get<std::string>() == "lqns")
                return true;
        return false;
    } catch (const std::exception&) {
        return false;
    }
}

/**
 * URL the SolverLQNS remote path posts to, given LqnsOptions::remote_url.
 *
 * A URL other than the default is used exactly as given. The default is used
 * when it answers; otherwise an lqns-rest still published on the legacy port
 * 8080, verified through /api/v1/info, is used with a warning telling the user
 * to republish it. When neither answers the default is returned, so the
 * request fails naming the URL the service is expected at.
 */
inline std::string resolve_lqns_url(const std::string& configured) {
    const std::string url = detail::trim_slashes(configured);
    if (url != lqns_default_url()) return configured;
    if (is_healthy(url)) return url;
    const std::string legacy = default_url(LEGACY_PORT);
    if (is_lqns_service(legacy)) {
        std::fprintf(stderr,
                     "[LINE] Warning: SolverLQNS: Found lqns-rest on the legacy port %d and using "
                     "it. The default is now %s; republish the service with \"docker run -d -p "
                     "%d:%d <image>\" or set remote_url. The %d fallback will be removed.\n",
                     LEGACY_PORT, lqns_default_url().c_str(), LQNS_PORT, CONTAINER_PORT,
                     LEGACY_PORT);
        return legacy;
    }
    return url;
}

}  // namespace ports
}  // namespace line

#endif  // LINE_IO_LINE_PORTS_H
