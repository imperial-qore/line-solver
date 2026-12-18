/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

/**
 * @file
 * The Windows (mingw-w64, UCRT) definitions behind include/line/util/platform.h
 * and the two subprocess runners of include/line/util/subprocess.h.
 *
 * Built only on WIN32, as the `line_mp_platform` archive. It is the ONE
 * translation unit that includes <windows.h> and <winsock2.h>, so their macros
 * never reach the engine's headers. Each function mirrors the POSIX inline of
 * the same name; where Windows has no equivalent notion (a uid for
 * `docker run --user`) the function says so through its return value, exactly
 * as the header documents.
 *
 * Paths are handled in the ANSI code page throughout (the `A` entry points and
 * the CRT), the same encoding the rest of the engine's narrow strings carry, and
 * every path this file RETURNS uses '/' separators so call sites that join with
 * "/" stay consistent.
 */

#ifndef _WIN32
#error "platform_win.cpp is built on Windows only"
#endif

#ifndef _WIN32_WINNT
#define _WIN32_WINNT 0x0A00
#endif
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#ifndef NOMINMAX
#define NOMINMAX
#endif

#include <winsock2.h>
#include <ws2tcpip.h>
#include <windows.h>

#include <direct.h>
#include <fcntl.h>
#include <io.h>
#include <sys/stat.h>
#include <sys/types.h>

#include <algorithm>
#include <cerrno>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

#include "line/util/platform.h"
#include "line/util/subprocess.h"

namespace line {
namespace platform {

namespace {

/** '\\' to '/', in place. */
std::string forward_slashes(std::string s) {
    for (std::size_t i = 0; i < s.size(); ++i)
        if (s[i] == '\\') s[i] = '/';
    return s;
}

/** Drop trailing separators, keeping a drive root ("C:/") and "/" intact. */
std::string strip_trailing_sep(std::string s) {
    while (s.size() > 1 && (s.back() == '/' || s.back() == '\\')) {
        if (s.size() == 3 && s[1] == ':') break;
        s.pop_back();
    }
    return s;
}

bool stat64_of(const std::string& p, struct _stat64& st) {
    if (p.empty()) return false;
    const std::string q = strip_trailing_sep(p);
    return ::_stat64(q.c_str(), &st) == 0;
}

/** Winsock is initialised once per process, on first use, and never torn down. */
void ensure_winsock() {
    struct Init {
        Init() {
            WSADATA data;
            ::WSAStartup(MAKEWORD(2, 2), &data);
        }
    };
    static Init once;
    (void)once;
}

/** The characters a temp-name template's XXXXXX is filled from. */
const char* temp_alphabet() { return "abcdefghijklmnopqrstuvwxyz0123456789"; }

/**
 * Fill the trailing XXXXXX of `tmpl` from a per-call generator. The seed mixes
 * the clock, the process id and the attempt number; uniqueness is enforced by
 * the exclusive create, not by the name.
 */
bool fill_template(std::string& name, const std::string& tmpl, unsigned long long& state) {
    const std::size_t n = tmpl.size();
    if (n < 6 || tmpl.compare(n - 6, 6, "XXXXXX") != 0) return false;
    name = tmpl;
    const char* abc = temp_alphabet();
    for (std::size_t i = n - 6; i < n; ++i) {
        state = state * 6364136223846793005ULL + 1442695040888963407ULL;
        name[i] = abc[(state >> 33) % 36];
    }
    return true;
}

unsigned long long temp_seed() {
    return (static_cast<unsigned long long>(::GetTickCount64()) << 16) ^
           static_cast<unsigned long long>(::GetCurrentProcessId()) ^
           reinterpret_cast<unsigned long long>(&temp_seed);
}

/**
 * Connect `s` to `ai` within `millis` (not positive: no bound) with a
 * non-blocking connect and select(). select() and not WSAPoll: WSAPoll did not
 * report a refused connect at all before Windows 10 2004.
 */
bool connect_within(SOCKET s, const struct addrinfo* ai, int millis, int& err) {
    u_long nb = 1;
    ::ioctlsocket(s, FIONBIO, &nb);
    bool ok = false;
    err = 0;
    if (::connect(s, ai->ai_addr, static_cast<int>(ai->ai_addrlen)) == 0) {
        ok = true;
    } else {
        err = ::WSAGetLastError();
        if (err == WSAEWOULDBLOCK) {
            fd_set wset, eset;
            FD_ZERO(&wset);
            FD_ZERO(&eset);
            FD_SET(s, &wset);
            FD_SET(s, &eset);
            struct timeval tv;
            tv.tv_sec = millis / 1000;
            tv.tv_usec = (millis % 1000) * 1000;
            const int pr = ::select(0, nullptr, &wset, &eset, millis > 0 ? &tv : nullptr);
            if (pr > 0) {
                int soerr = 0;
                int len = sizeof(soerr);
                ::getsockopt(s, SOL_SOCKET, SO_ERROR, reinterpret_cast<char*>(&soerr), &len);
                if (soerr == 0 && FD_ISSET(s, &wset) && !FD_ISSET(s, &eset)) {
                    ok = true;
                    err = 0;
                } else {
                    err = soerr != 0 ? soerr : WSAECONNREFUSED;
                }
            } else if (pr == 0) {
                err = WSAETIMEDOUT;
            } else {
                err = ::WSAGetLastError();
            }
        }
    }
    nb = 0;
    ::ioctlsocket(s, FIONBIO, &nb);
    return ok;
}

void set_timeouts_ms(SOCKET s, DWORD ms) {
    ::setsockopt(s, SOL_SOCKET, SO_RCVTIMEO, reinterpret_cast<const char*>(&ms), sizeof(ms));
    ::setsockopt(s, SOL_SOCKET, SO_SNDTIMEO, reinterpret_cast<const char*>(&ms), sizeof(ms));
}

}  // namespace

char path_list_separator() { return ';'; }
const char* null_device() { return "NUL"; }
const char* exe_suffix() { return ".exe"; }

std::string temp_root() {
    const char* base = std::getenv("TMPDIR");
    if (base && *base) return strip_trailing_sep(forward_slashes(base));
    char buf[MAX_PATH + 1];
    const DWORD n = ::GetTempPathA(sizeof(buf), buf);
    if (n > 0 && n < sizeof(buf)) return strip_trailing_sep(forward_slashes(std::string(buf, n)));
    return std::string(".");
}

std::string home_dir() {
    const char* h = std::getenv("HOME");
    if (h != nullptr && *h) return forward_slashes(h);
    const char* u = std::getenv("USERPROFILE");
    if (u != nullptr && *u) return forward_slashes(u);
    return std::string();
}

bool is_regular_file(const std::string& p) {
    struct _stat64 st;
    return stat64_of(p, st) && (st.st_mode & _S_IFREG) != 0;
}

bool is_directory(const std::string& p) {
    struct _stat64 st;
    return stat64_of(p, st) && (st.st_mode & _S_IFDIR) != 0;
}

/** Windows has no execute bit: anything that exists may be run (or entered). */
bool is_executable(const std::string& p) {
    struct _stat64 st;
    return stat64_of(p, st);
}

bool is_writable(const std::string& p) {
    return !p.empty() && ::_access(strip_trailing_sep(p).c_str(), 2) == 0;
}

bool stat_file(const std::string& p, FileStat& out) {
    struct _stat64 st;
    if (!stat64_of(p, st)) return false;
    out.size = static_cast<long long>(st.st_size);
    out.mtime = static_cast<long long>(st.st_mtime);
    out.is_dir = (st.st_mode & _S_IFDIR) != 0;
    out.is_reg = (st.st_mode & _S_IFREG) != 0;
    return true;
}

/**
 * The first `dir/name` on PATH that is a regular file, trying `name.exe` too
 * when `name` carries no extension, as cmd.exe resolves a bare command.
 */
std::string find_on_path(const std::string& name) {
    const char* raw = std::getenv("PATH");
    if (raw == nullptr) return std::string();
    const std::string path(raw);
    const std::size_t slash = name.find_last_of("/\\");
    const bool has_ext = name.find('.', slash == std::string::npos ? 0 : slash + 1) != std::string::npos;
    std::size_t b = 0;
    while (b <= path.size()) {
        const std::size_t e = path.find(';', b);
        std::string dir = path.substr(b, e == std::string::npos ? std::string::npos : e - b);
        if (dir.size() >= 2 && dir.front() == '"' && dir.back() == '"')
            dir = dir.substr(1, dir.size() - 2);
        const std::string base = forward_slashes(dir.empty() ? std::string(".") : dir) + "/" + name;
        if (is_regular_file(base)) return base;
        if (!has_ext && is_regular_file(base + ".exe")) return base + ".exe";
        if (e == std::string::npos) break;
        b = e + 1;
    }
    return std::string();
}

std::string self_exe_path() {
    std::vector<char> buf(MAX_PATH);
    for (int tries = 0; tries < 6; ++tries) {
        const DWORD n = ::GetModuleFileNameA(nullptr, &buf[0], static_cast<DWORD>(buf.size()));
        if (n == 0) return std::string();
        if (n < buf.size()) return forward_slashes(std::string(&buf[0], n));
        buf.resize(buf.size() * 2);
    }
    return std::string();
}

std::string current_dir() {
    char buf[4096];
    return ::_getcwd(buf, sizeof(buf)) != nullptr ? forward_slashes(buf) : std::string();
}

std::string host_sysname() { return "Windows"; }

std::string host_machine() {
    SYSTEM_INFO si;
    ::GetNativeSystemInfo(&si);
    switch (si.wProcessorArchitecture) {
        case PROCESSOR_ARCHITECTURE_AMD64: return "x86_64";
        case PROCESSOR_ARCHITECTURE_ARM64: return "aarch64";
        case PROCESSOR_ARCHITECTURE_INTEL: return "i686";
        default: return std::string();
    }
}

bool make_dir_or_exists(const std::string& path) {
    return ::_mkdir(path.c_str()) == 0 || errno == EEXIST;
}

std::string make_temp_dir(const std::string& tmpl) {
    unsigned long long state = temp_seed();
    std::string name;
    for (int attempt = 0; attempt < 100; ++attempt) {
        if (!fill_template(name, tmpl, state)) return std::string();
        if (::_mkdir(name.c_str()) == 0) return name;
        if (errno != EEXIST) return std::string();
    }
    return std::string();
}

int make_temp_file(std::string& tmpl) {
    unsigned long long state = temp_seed();
    std::string name;
    for (int attempt = 0; attempt < 100; ++attempt) {
        if (!fill_template(name, tmpl, state)) return -1;
        const int fd = ::_open(name.c_str(), _O_CREAT | _O_EXCL | _O_RDWR | _O_BINARY,
                               _S_IREAD | _S_IWRITE);
        if (fd >= 0) {
            tmpl = name;
            return fd;
        }
        if (errno != EEXIST) return -1;
    }
    return -1;
}

int dup_fd(int fd) { return ::_dup(fd); }
/** POSIX dup2 returns the new descriptor; the CRT's _dup2 returns 0. */
int dup2_fd(int from, int to) { return ::_dup2(from, to) == 0 ? to : -1; }
int close_fd(int fd) { return ::_close(fd); }

bool remove_file(const std::string& p) { return ::_unlink(p.c_str()) == 0; }

bool rename_replace(const std::string& from, const std::string& to) {
    return ::MoveFileExA(from.c_str(), to.c_str(),
                         MOVEFILE_REPLACE_EXISTING | MOVEFILE_COPY_ALLOWED) != 0;
}

/**
 * Remove a directory and everything under it. A directory junction or symlink
 * (a reparse point) is removed as an entry and NOT descended into, the Windows
 * form of lstat's "do not follow". A read-only file is made writable first,
 * since DeleteFile refuses it and unlink on POSIX would not care.
 */
void remove_tree(const std::string& dir) {
    WIN32_FIND_DATAA fd;
    const HANDLE h = ::FindFirstFileA((dir + "/*").c_str(), &fd);
    if (h != INVALID_HANDLE_VALUE) {
        do {
            const std::string n(fd.cFileName);
            if (n == "." || n == "..") continue;
            const std::string child = dir + "/" + n;
            const DWORD a = fd.dwFileAttributes;
            if ((a & FILE_ATTRIBUTE_DIRECTORY) != 0) {
                if ((a & FILE_ATTRIBUTE_REPARSE_POINT) != 0)
                    ::RemoveDirectoryA(child.c_str());
                else
                    remove_tree(child);
            } else {
                if ((a & FILE_ATTRIBUTE_READONLY) != 0)
                    ::SetFileAttributesA(child.c_str(), a & ~FILE_ATTRIBUTE_READONLY);
                ::DeleteFileA(child.c_str());
            }
        } while (::FindNextFileA(h, &fd));
        ::FindClose(h);
    }
    ::RemoveDirectoryA(dir.c_str());
}

long process_id() { return static_cast<long>(::GetCurrentProcessId()); }

long long free_disk_bytes(const std::string& path) {
    ULARGE_INTEGER avail;
    if (!::GetDiskFreeSpaceExA(path.c_str(), &avail, nullptr, nullptr)) return -1;
    const long long usable = static_cast<long long>(avail.QuadPart);
    return usable > 0 ? usable : -1;
}

double available_memory_bytes() {
    MEMORYSTATUSEX ms;
    ms.dwLength = sizeof(ms);
    if (!::GlobalMemoryStatusEx(&ms)) return -1.0;
    return ms.ullAvailPhys > 0 ? static_cast<double>(ms.ullAvailPhys) : -1.0;
}

long long monotonic_millis() { return static_cast<long long>(::GetTickCount64()); }

void sleep_millis(long millis) { ::Sleep(millis > 0 ? static_cast<DWORD>(millis) : 0); }

/** Docker Desktop maps the caller itself; there is no uid:gid to pass. */
bool docker_user_spec(std::string& out) {
    out.clear();
    return false;
}

}  // namespace platform

namespace util {
namespace {

/**
 * One argument quoted so CommandLineToArgvW and the CRT parse it back intact:
 * backslashes are literal except before a quote, where they are doubled.
 */
void append_quoted(std::string& cmd, const std::string& arg) {
    if (!arg.empty() && arg.find_first_of(" \t\n\v\"") == std::string::npos) {
        cmd += arg;
        return;
    }
    cmd += '"';
    for (std::size_t i = 0;; ++i) {
        std::size_t backslashes = 0;
        while (i < arg.size() && arg[i] == '\\') {
            ++i;
            ++backslashes;
        }
        if (i == arg.size()) {
            cmd.append(backslashes * 2, '\\');
            break;
        }
        if (arg[i] == '"') {
            cmd.append(backslashes * 2 + 1, '\\');
            cmd += '"';
        } else {
            cmd.append(backslashes, '\\');
            cmd += arg[i];
        }
    }
    cmd += '"';
}

std::string command_line(const std::vector<std::string>& argv) {
    std::string cmd;
    for (std::size_t i = 0; i < argv.size(); ++i) {
        if (i > 0) cmd += ' ';
        append_quoted(cmd, argv[i]);
    }
    return cmd;
}

/** An inheritable handle on NUL, for a standard stream the child must not have. */
HANDLE open_null(bool write) {
    SECURITY_ATTRIBUTES sa;
    sa.nLength = sizeof(sa);
    sa.lpSecurityDescriptor = nullptr;
    sa.bInheritHandle = TRUE;
    return ::CreateFileA("NUL", write ? GENERIC_WRITE : GENERIC_READ,
                         FILE_SHARE_READ | FILE_SHARE_WRITE, &sa, OPEN_EXISTING,
                         FILE_ATTRIBUTE_NORMAL, nullptr);
}

/** An inheritable duplicate of this process's standard handle, or NUL. */
HANDLE inheritable_std(DWORD which, bool write) {
    const HANDLE h = ::GetStdHandle(which);
    HANDLE dup = nullptr;
    if (h != nullptr && h != INVALID_HANDLE_VALUE &&
        ::DuplicateHandle(::GetCurrentProcess(), h, ::GetCurrentProcess(), &dup, 0, TRUE,
                          DUPLICATE_SAME_ACCESS))
        return dup;
    return open_null(write);
}

/**
 * CreateProcess with EXACTLY the three standard handles inherited. The explicit
 * handle list matters when two captures run on different threads: an ordinary
 * bInheritHandles=TRUE would hand each child the other's pipe write end, and
 * the first capture would then wait for EOF until the second child exited.
 */
bool start_child(const std::vector<std::string>& argv, HANDLE in, HANDLE out, HANDLE err,
                 PROCESS_INFORMATION& pi) {
    std::vector<HANDLE> list;
    const HANDLE three[3] = {in, out, err};
    for (int i = 0; i < 3; ++i) {
        bool seen = false;
        for (std::size_t j = 0; j < list.size(); ++j) seen = seen || list[j] == three[i];
        if (!seen) list.push_back(three[i]);
    }
    SIZE_T size = 0;
    ::InitializeProcThreadAttributeList(nullptr, 1, 0, &size);
    std::vector<unsigned char> attrbuf(size);
    LPPROC_THREAD_ATTRIBUTE_LIST attrs =
        reinterpret_cast<LPPROC_THREAD_ATTRIBUTE_LIST>(attrbuf.data());
    if (!::InitializeProcThreadAttributeList(attrs, 1, 0, &size)) return false;
    bool ok = ::UpdateProcThreadAttribute(attrs, 0, PROC_THREAD_ATTRIBUTE_HANDLE_LIST, &list[0],
                                          list.size() * sizeof(HANDLE), nullptr, nullptr) != 0;
    if (ok) {
        STARTUPINFOEXA si;
        std::memset(&si, 0, sizeof(si));
        si.StartupInfo.cb = sizeof(si);
        si.StartupInfo.dwFlags = STARTF_USESTDHANDLES;
        si.StartupInfo.hStdInput = in;
        si.StartupInfo.hStdOutput = out;
        si.StartupInfo.hStdError = err;
        si.lpAttributeList = attrs;
        std::string cmd = command_line(argv);
        std::vector<char> cmdbuf(cmd.begin(), cmd.end());
        cmdbuf.push_back('\0');
        std::memset(&pi, 0, sizeof(pi));
        ok = ::CreateProcessA(nullptr, &cmdbuf[0], nullptr, nullptr, TRUE,
                              EXTENDED_STARTUPINFO_PRESENT, nullptr, nullptr,
                              &si.StartupInfo, &pi) != 0;
    }
    ::DeleteProcThreadAttributeList(attrs);
    return ok;
}

int exit_code_of(HANDLE process) {
    DWORD code = 0;
    if (!::GetExitCodeProcess(process, &code)) return -1;
    return static_cast<int>(code);
}

}  // namespace

ProcResult capture(const std::vector<std::string>& argv, int timeoutSeconds, bool mergeStderr) {
    ProcResult r;
    if (argv.empty()) return r;

    SECURITY_ATTRIBUTES sa;
    sa.nLength = sizeof(sa);
    sa.lpSecurityDescriptor = nullptr;
    sa.bInheritHandle = TRUE;
    HANDLE rd = nullptr, wr = nullptr;
    if (!::CreatePipe(&rd, &wr, &sa, 0)) return r;
    ::SetHandleInformation(rd, HANDLE_FLAG_INHERIT, 0);

    const HANDLE in = open_null(false);
    const HANDLE err = mergeStderr ? wr : open_null(true);
    PROCESS_INFORMATION pi;
    const bool started = start_child(argv, in, wr, err, pi);
    ::CloseHandle(wr);
    if (in != INVALID_HANDLE_VALUE) ::CloseHandle(in);
    if (!mergeStderr && err != INVALID_HANDLE_VALUE) ::CloseHandle(err);
    if (!started) {
        // execvp failing in the POSIX child reports 127; keep the same signal.
        ::CloseHandle(rd);
        r.exitCode = 127;
        return r;
    }
    ::CloseHandle(pi.hThread);

    const long long deadline =
        timeoutSeconds > 0 ? platform::monotonic_millis() + timeoutSeconds * 1000LL : -1;
    char buf[4096];
    while (true) {
        long long left = -1;
        if (deadline >= 0) {
            left = deadline - platform::monotonic_millis();
            if (left <= 0) {
                r.timedOut = true;
                break;
            }
        }
        DWORD avail = 0;
        if (!::PeekNamedPipe(rd, nullptr, 0, nullptr, &avail, nullptr)) break;  // every writer gone: EOF
        if (avail > 0) {
            DWORD got = 0;
            const DWORD want = avail < sizeof(buf) ? avail : static_cast<DWORD>(sizeof(buf));
            if (!::ReadFile(rd, buf, want, &got, nullptr)) break;
            r.out.append(buf, static_cast<std::size_t>(got));
            continue;
        }
        // Nothing buffered: wait a little on the process rather than spin. The
        // loop still ends on EOF, not on exit, so output a grandchild holding
        // the pipe writes after the child is gone is read, as on POSIX.
        const DWORD nap = (left >= 0 && left < 20) ? static_cast<DWORD>(left) : 20;
        ::WaitForSingleObject(pi.hProcess, nap);
    }
    ::CloseHandle(rd);

    // The last writer can close the pipe before the process exits.
    while (!r.timedOut) {
        DWORD wait = INFINITE;
        if (deadline >= 0) {
            const long long left = deadline - platform::monotonic_millis();
            wait = left <= 0 ? 0 : static_cast<DWORD>(std::min<long long>(left, INFINITE - 1));
        }
        const DWORD state = ::WaitForSingleObject(pi.hProcess, wait);
        if (state != WAIT_TIMEOUT) {
            if (state == WAIT_OBJECT_0) r.exitCode = exit_code_of(pi.hProcess);
            ::CloseHandle(pi.hProcess);
            return r;
        }
        r.timedOut = platform::monotonic_millis() >= deadline;
    }
    ::TerminateProcess(pi.hProcess, 1);
    ::WaitForSingleObject(pi.hProcess, INFINITE);
    ::CloseHandle(pi.hProcess);
    return r;
}

int run_inherit(const std::vector<std::string>& argv) {
    if (argv.empty()) return -1;
    const HANDLE in = inheritable_std(STD_INPUT_HANDLE, false);
    const HANDLE out = inheritable_std(STD_OUTPUT_HANDLE, true);
    const HANDLE err = inheritable_std(STD_ERROR_HANDLE, true);
    PROCESS_INFORMATION pi;
    const bool started = start_child(argv, in, out, err, pi);
    const HANDLE mine[3] = {in, out, err};
    for (int i = 0; i < 3; ++i)
        if (mine[i] != nullptr && mine[i] != INVALID_HANDLE_VALUE) ::CloseHandle(mine[i]);
    if (!started) return 127;
    ::CloseHandle(pi.hThread);
    ::WaitForSingleObject(pi.hProcess, INFINITE);
    const int code = exit_code_of(pi.hProcess);
    ::CloseHandle(pi.hProcess);
    return code;
}

}  // namespace util

namespace platform {

/**
 * Start `argv` detached from this console with no standard streams, the
 * Windows form of the POSIX double fork. Like the POSIX version, success means
 * the process was started, not that the program it names did what was asked.
 */
bool spawn_detached(const std::vector<std::string>& argv) {
    if (argv.empty()) return false;
    std::string cmd = util::command_line(argv);
    std::vector<char> cmdbuf(cmd.begin(), cmd.end());
    cmdbuf.push_back('\0');
    STARTUPINFOA si;
    std::memset(&si, 0, sizeof(si));
    si.cb = sizeof(si);
    PROCESS_INFORMATION pi;
    std::memset(&pi, 0, sizeof(pi));
    if (!::CreateProcessA(nullptr, &cmdbuf[0], nullptr, nullptr, FALSE,
                          DETACHED_PROCESS | CREATE_NEW_PROCESS_GROUP, nullptr, nullptr, &si, &pi))
        return false;
    ::CloseHandle(pi.hThread);
    ::CloseHandle(pi.hProcess);
    return true;
}

socket_t tcp_connect(const std::string& host, int port, int connectMillis, ConnectFailure& why,
                     std::string& lastError) {
    ensure_winsock();
    why = ConnectFailure::None;
    struct addrinfo hints;
    std::memset(&hints, 0, sizeof(hints));
    hints.ai_family = AF_UNSPEC;
    hints.ai_socktype = SOCK_STREAM;
    struct addrinfo* res = nullptr;
    const std::string portStr = std::to_string(port);
    if (::getaddrinfo(host.c_str(), portStr.c_str(), &hints, &res) != 0 || res == nullptr) {
        why = ConnectFailure::Resolve;
        return kInvalidSocket;
    }
    SOCKET s = INVALID_SOCKET;
    lastError = "connection refused";
    for (struct addrinfo* ai = res; ai != nullptr; ai = ai->ai_next) {
        s = ::socket(ai->ai_family, ai->ai_socktype, ai->ai_protocol);
        if (s == INVALID_SOCKET) continue;
        int err = 0;
        if (connect_within(s, ai, connectMillis, err)) break;
        lastError = err == WSAETIMEDOUT ? std::string("connect timed out") : socket_error_text(err);
        ::closesocket(s);
        s = INVALID_SOCKET;
    }
    ::freeaddrinfo(res);
    if (s == INVALID_SOCKET) {
        why = ConnectFailure::Connect;
        return kInvalidSocket;
    }
    return static_cast<socket_t>(s);
}

void set_io_timeout(socket_t s, int millis) {
    if (millis <= 0) return;
    set_timeouts_ms(static_cast<SOCKET>(s), static_cast<DWORD>(millis));
}

/**
 * The I/O timeouts are set first, as on POSIX. Winsock does NOT bound a
 * blocking connect by SO_SNDTIMEO the way Linux does, so the connect is made
 * non-blocking under the same bound instead; zero leaves both unbounded.
 */
socket_t tcp_connect_blocking(const std::string& host, const std::string& port, double ioSeconds,
                              ConnectFailure& why) {
    ensure_winsock();
    why = ConnectFailure::None;
    struct addrinfo hints;
    std::memset(&hints, 0, sizeof(hints));
    hints.ai_family = AF_UNSPEC;
    hints.ai_socktype = SOCK_STREAM;
    struct addrinfo* res = nullptr;
    if (::getaddrinfo(host.c_str(), port.c_str(), &hints, &res) != 0 || res == nullptr) {
        why = ConnectFailure::Resolve;
        return kInvalidSocket;
    }
    const int ms = ioSeconds > 0 ? static_cast<int>(ioSeconds * 1000.0) : 0;
    SOCKET s = INVALID_SOCKET;
    for (struct addrinfo* ai = res; ai != nullptr; ai = ai->ai_next) {
        s = ::socket(ai->ai_family, ai->ai_socktype, ai->ai_protocol);
        if (s == INVALID_SOCKET) continue;
        if (ms > 0) set_timeouts_ms(s, static_cast<DWORD>(ms));
        int err = 0;
        if (connect_within(s, ai, ms, err)) break;
        ::closesocket(s);
        s = INVALID_SOCKET;
    }
    ::freeaddrinfo(res);
    if (s == INVALID_SOCKET) {
        why = ConnectFailure::Connect;
        return kInvalidSocket;
    }
    return static_cast<socket_t>(s);
}

/**
 * No SO_REUSEADDR here, on purpose: on Windows it lets a second socket STEAL a
 * port that is in active use, whereas the POSIX meaning (rebind past TIME_WAIT)
 * is already Winsock's default.
 */
socket_t tcp_listen_any(int port, int backlog, std::string& stage) {
    ensure_winsock();
    const SOCKET s = ::socket(AF_INET, SOCK_STREAM, 0);
    if (s == INVALID_SOCKET) {
        stage = "socket";
        return kInvalidSocket;
    }
    struct sockaddr_in addr;
    std::memset(&addr, 0, sizeof(addr));
    addr.sin_family = AF_INET;
    addr.sin_addr.s_addr = htonl(INADDR_ANY);
    addr.sin_port = htons(static_cast<u_short>(port));
    if (::bind(s, reinterpret_cast<struct sockaddr*>(&addr), sizeof(addr)) != 0) {
        ::closesocket(s);
        stage = "bind";
        return kInvalidSocket;
    }
    if (::listen(s, backlog) != 0) {
        ::closesocket(s);
        stage = "listen";
        return kInvalidSocket;
    }
    return static_cast<socket_t>(s);
}

socket_t tcp_accept(socket_t listener) {
    const SOCKET c = ::accept(static_cast<SOCKET>(listener), nullptr, nullptr);
    return c == INVALID_SOCKET ? kInvalidSocket : static_cast<socket_t>(c);
}

int free_loopback_port(std::string& stage) {
    ensure_winsock();
    const SOCKET s = ::socket(AF_INET, SOCK_STREAM, 0);
    if (s == INVALID_SOCKET) {
        stage = "socket";
        return -1;
    }
    struct sockaddr_in addr;
    std::memset(&addr, 0, sizeof(addr));
    addr.sin_family = AF_INET;
    addr.sin_addr.s_addr = htonl(INADDR_LOOPBACK);
    addr.sin_port = 0;
    if (::bind(s, reinterpret_cast<struct sockaddr*>(&addr), sizeof(addr)) != 0) {
        ::closesocket(s);
        stage = "bind";
        return -1;
    }
    int len = sizeof(addr);
    if (::getsockname(s, reinterpret_cast<struct sockaddr*>(&addr), &len) != 0) {
        ::closesocket(s);
        stage = "getsockname";
        return -1;
    }
    const int port = ntohs(addr.sin_port);
    ::closesocket(s);
    return port;
}

/** Winsock raises no SIGPIPE, so a plain send() is the MSG_NOSIGNAL send. */
long send_some(socket_t s, const char* p, std::size_t n) {
    const int k = static_cast<int>(n > 0x7fffffff ? 0x7fffffff : n);
    return static_cast<long>(::send(static_cast<SOCKET>(s), p, k, 0));
}

long recv_some(socket_t s, char* p, std::size_t n) {
    const int k = static_cast<int>(n > 0x7fffffff ? 0x7fffffff : n);
    return static_cast<long>(::recv(static_cast<SOCKET>(s), p, k, 0));
}

void close_socket(socket_t s) {
    if (s != kInvalidSocket) ::closesocket(static_cast<SOCKET>(s));
}

int last_socket_error() { return ::WSAGetLastError(); }
bool err_interrupted(int e) { return e == WSAEINTR; }
/** A Winsock receive timeout reports WSAETIMEDOUT where POSIX reports EAGAIN. */
bool err_timed_out(int e) { return e == WSAETIMEDOUT || e == WSAEWOULDBLOCK; }

std::string socket_error_text(int e) {
    char* msg = nullptr;
    const DWORD n = ::FormatMessageA(
        FORMAT_MESSAGE_ALLOCATE_BUFFER | FORMAT_MESSAGE_FROM_SYSTEM | FORMAT_MESSAGE_IGNORE_INSERTS,
        nullptr, static_cast<DWORD>(e), 0, reinterpret_cast<LPSTR>(&msg), 0, nullptr);
    std::string text = (n > 0 && msg != nullptr) ? std::string(msg, n) : std::string();
    if (msg != nullptr) ::LocalFree(msg);
    while (!text.empty() && (text.back() == '\r' || text.back() == '\n' || text.back() == ' ' ||
                             text.back() == '.'))
        text.pop_back();
    if (text.empty()) text = "socket error " + std::to_string(e);
    return text;
}

}  // namespace platform
}  // namespace line
