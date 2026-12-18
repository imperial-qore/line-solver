/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_UTIL_LINE_WARNING_H
#define LINE_UTIL_LINE_WARNING_H

/**
 * @file
 * @ingroup line_util
 * The C++ counterpart of MATLAB's `line_warning(who, fmt, ...)`: a condition
 * that does not stop the solve and still changes what the caller should believe
 * about the answer (a measure reported as NaN, a method that fell back).
 *
 * THE LIBRARY NEVER WRITES TO stderr ITSELF, as `error.h` promises for failures.
 * A warning is QUEUED here and the host decides where it goes: `line-cli` prints
 * each as `Warning: <text>` on stderr after the run and adds them to the JSON
 * answer under `warnings`; a binding can drain them with `LineWarnings::take()`.
 * Identical consecutive texts are kept once, as MATLAB's warning de-duplication
 * does for a loop that trips the same condition per item.
 */

#include <cstdarg>
#include <cstdio>
#include <mutex>
#include <string>
#include <vector>

namespace line {
namespace util {

/** One queued warning: the emitting function and its formatted text. */
struct LineWarningEntry {
    std::string who;
    std::string text;
};

class LineWarnings {
public:
    /** Queue a warning from `who` (the analogue of `mfilename`). */
    static void add(const std::string& who, const std::string& text) {
        State& st = state();
        std::lock_guard<std::mutex> lock(st.mu);
        if (!st.entries.empty() && st.entries.back().who == who && st.entries.back().text == text)
            return;
        LineWarningEntry e;
        e.who = who;
        e.text = text;
        st.entries.push_back(e);
    }

    /** printf-style form of add(), the shape `line_warning` has in MATLAB. */
    static void addf(const std::string& who, const char* fmt, ...) {
        va_list args;
        va_start(args, fmt);
        const std::string text = vformat(fmt, args);
        va_end(args);
        add(who, text);
    }

    /** Remove and return every queued warning, oldest first. */
    static std::vector<LineWarningEntry> take() {
        State& st = state();
        std::lock_guard<std::mutex> lock(st.mu);
        std::vector<LineWarningEntry> out;
        out.swap(st.entries);
        return out;
    }

    /** Drop every queued warning without reading it. */
    static void clear() {
        State& st = state();
        std::lock_guard<std::mutex> lock(st.mu);
        st.entries.clear();
    }

private:
    struct State {
        std::mutex mu;
        std::vector<LineWarningEntry> entries;
    };

    static State& state() {
        static State st;
        return st;
    }

    static std::string vformat(const char* fmt, va_list args) {
        va_list copy;
        va_copy(copy, args);
        const int n = std::vsnprintf(NULL, 0, fmt, copy);
        va_end(copy);
        if (n < 0) return std::string(fmt);
        std::vector<char> buf(static_cast<std::size_t>(n) + 1);
        std::vsnprintf(buf.data(), buf.size(), fmt, args);
        return std::string(buf.data(), static_cast<std::size_t>(n));
    }
};

}  // namespace util
}  // namespace line

#endif  // LINE_UTIL_LINE_WARNING_H
