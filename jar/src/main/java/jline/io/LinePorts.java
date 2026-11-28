package jline.io;

import com.google.gson.JsonArray;
import com.google.gson.JsonElement;
import com.google.gson.JsonObject;
import com.google.gson.JsonParser;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.InputStream;
import java.net.HttpURLConnection;
import java.net.URL;
import java.nio.charset.StandardCharsets;

/**
 * Host ports of the LINE service containers.
 *
 * <p>Every {@code imperialqore/*-rest} image listens on 8080 <em>inside</em> its
 * container; that is the image contract and does not change. What is allocated
 * here is the <em>host</em> port each service is published on by default, so
 * that two LINE services can run side by side. Mirrors
 * {@code matlab/src/io/line_ports.m}, {@code line_solver.api.io.ports} and
 * {@code cpp/include/line/io/line_ports.h}; the four tables must agree.</p>
 *
 * <p>The block 29200-29229 is unassigned in the IANA registry, needs no root to
 * bind, and sits <em>below</em> 32768, the floor of the Linux ephemeral range:
 * RFC 6335 points unregistered services at 49152-65535, but that is where
 * operating systems draw outbound source ports from, so a fixed listener there
 * can lose its bind to an outgoing connection, intermittently and only under
 * load.</p>
 *
 * <p>Offsets are permanent: one is retired, never reused for another tool.
 * Offset 0 is kept free for an aggregating gateway; offsets 5-15 are reserved
 * for the wrapper packages that ship outside this tree.</p>
 *
 * Copyright (c) 2012-2026, Imperial College London
 * All rights reserved.
 */
public final class LinePorts {

    /** First host port of the reserved block. */
    public static final int BLOCK_FIRST = 29200;
    /** Last host port of the reserved block. */
    public static final int BLOCK_LAST = 29229;
    /** Port every service image listens on inside its container. */
    public static final int CONTAINER_PORT = 8080;
    /**
     * Host port every service used before the allocation (the old documented
     * {@code docker run -p 8080:8080}); consulted only as a fallback verified
     * through {@code /api/v1/info}.
     */
    public static final int LEGACY_PORT = 8080;

    /** {@code imperialqore/jmt-rest}. */
    public static final int JMT_PORT = allocate(1);
    /** {@code imperialqore/line-lqns-rest} (lqns, lqsim and qnsolver share the image). */
    public static final int LQNS_PORT = allocate(2);
    /** {@code imperialqore/ldes-rest}. */
    public static final int LDES_PORT = allocate(3);
    /** {@code imperialqore/line-sage-rest}. */
    public static final int SAGE_PORT = allocate(4);

    /** Default {@code options.config.remote_url} of SolverLQNS. */
    public static final String LQNS_DEFAULT_URL = defaultUrl(LQNS_PORT);

    private static final int PROBE_TIMEOUT_MS = 2000;

    private LinePorts() {
    }

    /**
     * Host port for a given offset within the LINE block.
     *
     * @param offset position in the block, 0-29
     * @return the absolute host port
     * @throws IllegalArgumentException if the offset falls outside the block
     */
    public static int allocate(int offset) {
        int port = BLOCK_FIRST + offset;
        if (port < BLOCK_FIRST || port > BLOCK_LAST) {
            throw new IllegalArgumentException("offset " + offset + " maps to port " + port
                    + ", outside the LINE block " + BLOCK_FIRST + "-" + BLOCK_LAST);
        }
        return port;
    }

    /**
     * Base URL a service published on {@code port} of localhost is reachable at.
     *
     * @param port host port
     * @return {@code http://localhost:<port>}
     */
    public static String defaultUrl(int port) {
        return "http://localhost:" + port;
    }

    /**
     * URL the SolverLQNS remote path should post to, given
     * {@code options.config.remote_url}.
     *
     * <p>A URL other than the default is used exactly as given. The default is
     * used when it answers; otherwise an lqns-rest still published on the legacy
     * port 8080, verified through {@code /api/v1/info}, is used with a warning
     * telling the user to republish it. When neither answers the default is
     * returned, so the request fails naming the URL the service is expected
     * at.</p>
     *
     * @param configured {@code options.config.remote_url}
     * @return the URL to use
     */
    public static String resolveLqnsUrl(String configured) {
        String url = configured == null ? "" : configured.replaceAll("/+$", "");
        if (!url.equals(LQNS_DEFAULT_URL)) {
            return configured;
        }
        if (isHealthy(url)) {
            return url;
        }
        String legacy = defaultUrl(LEGACY_PORT);
        if (isLqnsService(legacy)) {
            InputOutput.line_warning("SolverLQNS", "Found lqns-rest on the legacy port %d and using it. "
                            + "The default is now %s; republish the service with "
                            + "\"docker run -d -p %d:%d <image>\" or set options.config.remote_url. "
                            + "The %d fallback will be removed.\n",
                    LEGACY_PORT, LQNS_DEFAULT_URL, LQNS_PORT, CONTAINER_PORT, LEGACY_PORT);
            return legacy;
        }
        return url;
    }

    /**
     * True when {@code <baseUrl>/api/v1/health} answers 2xx.
     *
     * @param baseUrl service base URL
     * @return whether the service is up
     */
    public static boolean isHealthy(String baseUrl) {
        try {
            HttpURLConnection c = open(baseUrl.replaceAll("/+$", "") + "/api/v1/health");
            try {
                int code = c.getResponseCode();
                return code >= 200 && code < 300;
            } finally {
                c.disconnect();
            }
        } catch (IOException | RuntimeException e) {
            return false;
        }
    }

    /**
     * True when {@code /api/v1/info} lists a tool named {@code lqns}. Identity is
     * read, not assumed from the port: a line-sage-rest started by hand on 8080
     * answers {@code /health} just as an lqns-rest does.
     *
     * @param baseUrl service base URL
     * @return whether the service is lqns-rest
     */
    public static boolean isLqnsService(String baseUrl) {
        try {
            HttpURLConnection c = open(baseUrl.replaceAll("/+$", "") + "/api/v1/info");
            try {
                if (c.getResponseCode() / 100 != 2) {
                    return false;
                }
                JsonElement root;
                InputStream in = c.getInputStream();
                try {
                    root = JsonParser.parseString(readAll(in));
                } finally {
                    in.close();
                }
                if (!root.isJsonObject()) {
                    return false;
                }
                JsonObject info = root.getAsJsonObject();
                if (!info.has("tools") || !info.get("tools").isJsonArray()) {
                    return false;
                }
                JsonArray tools = info.getAsJsonArray("tools");
                for (JsonElement t : tools) {
                    if (t.isJsonObject() && t.getAsJsonObject().has("name")
                            && "lqns".equals(t.getAsJsonObject().get("name").getAsString())) {
                        return true;
                    }
                }
                return false;
            } finally {
                c.disconnect();
            }
        } catch (IOException | RuntimeException e) {
            return false;
        }
    }

    private static HttpURLConnection open(String url) throws IOException {
        HttpURLConnection c = (HttpURLConnection) new URL(url).openConnection();
        c.setConnectTimeout(PROBE_TIMEOUT_MS);
        c.setReadTimeout(PROBE_TIMEOUT_MS);
        c.setRequestMethod("GET");
        return c;
    }

    private static String readAll(InputStream in) throws IOException {
        ByteArrayOutputStream out = new ByteArrayOutputStream();
        byte[] buf = new byte[4096];
        int n;
        while ((n = in.read(buf)) > 0) {
            out.write(buf, 0, n);
        }
        return new String(out.toByteArray(), StandardCharsets.UTF_8);
    }
}
