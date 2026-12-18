/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_UTIL_PLATFORM_H
#define LINE_UTIL_PLATFORM_H

/**
 * @file
 * @ingroup line_util
 * The operating-system services the engine uses, in one place.
 *
 * Every call that differs between POSIX and Windows goes through here: paths,
 * the environment, files and directories, temporary files, process identity,
 * host memory and disk, the monotonic clock and TCP sockets. The subprocess
 * layer (`subprocess.h`) is the one other place that branches on the platform.
 *
 * ON POSIX EVERYTHING IS INLINE AND IS THE CODE THE CALL SITES CARRIED BEFORE,
 * moved rather than rewritten, so a Linux or macOS build behaves exactly as it
 * did. ON WINDOWS THE SAME NAMES ARE ONLY DECLARED and are defined in
 * `src/util/platform_win.cpp` (the `line_mp_platform` library, which `line_mp`
 * links on WIN32 alone). That keeps `<windows.h>` and `<winsock2.h>` out of every
 * header: their macros (`min`, `max`, `ERROR`, `interface`, ...) collide with
 * names the engine uses, and a header-only library cannot contain them.
 *
 * Sockets are carried as `socket_t`, an intptr_t that holds a POSIX descriptor
 * or a Winsock SOCKET; `kInvalidSocket` is the failure value on both.
 */

#include <cstdint>
#include <string>
#include <vector>

#ifndef _WIN32
#include <cerrno>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>

#include <arpa/inet.h>
#include <dirent.h>
#include <fcntl.h>
#include <netdb.h>
#include <netinet/in.h>
#include <poll.h>
#include <sys/socket.h>
#include <sys/stat.h>
#include <sys/statvfs.h>
#include <sys/time.h>
#include <sys/types.h>
#include <sys/utsname.h>
#include <sys/wait.h>
#include <unistd.h>
#endif

namespace line {
namespace platform {

/** A TCP socket: a POSIX descriptor or a Winsock SOCKET. */
typedef std::intptr_t socket_t;
static const socket_t kInvalidSocket = -1;

/** What `stat_file` reports. */
struct FileStat {
    long long size = 0;   ///< bytes
    long long mtime = 0;  ///< seconds since the epoch
    bool is_dir = false;
    bool is_reg = false;
};

/** Why `tcp_connect` failed, so the caller keeps its own wording. */
enum class ConnectFailure { None, Resolve, Connect };

#ifdef _WIN32

char path_list_separator();
const char* null_device();
const char* exe_suffix();
std::string temp_root();
std::string home_dir();
bool is_regular_file(const std::string& p);
bool is_directory(const std::string& p);
bool is_executable(const std::string& p);
bool is_writable(const std::string& p);
bool stat_file(const std::string& p, FileStat& out);
std::string find_on_path(const std::string& name);
std::string self_exe_path();
std::string current_dir();
std::string host_sysname();
std::string host_machine();
bool make_dir_or_exists(const std::string& path);
std::string make_temp_dir(const std::string& tmpl);
int make_temp_file(std::string& tmpl);
int dup_fd(int fd);
int dup2_fd(int from, int to);
int close_fd(int fd);
bool remove_file(const std::string& p);
bool rename_replace(const std::string& from, const std::string& to);
void remove_tree(const std::string& dir);
long process_id();
long long free_disk_bytes(const std::string& path);
double available_memory_bytes();
long long monotonic_millis();
void sleep_millis(long millis);
bool docker_user_spec(std::string& out);
bool spawn_detached(const std::vector<std::string>& argv);

socket_t tcp_connect(const std::string& host, int port, int connectMillis,
                     ConnectFailure& why, std::string& lastError);
socket_t tcp_connect_blocking(const std::string& host, const std::string& port,
                              double ioSeconds, ConnectFailure& why);
socket_t tcp_listen_any(int port, int backlog, std::string& stage);
socket_t tcp_accept(socket_t listener);
int free_loopback_port(std::string& stage);
void set_io_timeout(socket_t s, int millis);
long send_some(socket_t s, const char* p, std::size_t n);
long recv_some(socket_t s, char* p, std::size_t n);
void close_socket(socket_t s);
int last_socket_error();
bool err_interrupted(int e);
bool err_timed_out(int e);
std::string socket_error_text(int e);

#else  // POSIX

inline char path_list_separator() { return ':'; }
inline const char* null_device() { return "/dev/null"; }
inline const char* exe_suffix() { return ""; }

/** TMPDIR, else /tmp. */
inline std::string temp_root() {
    const char* base = std::getenv("TMPDIR");
    return (base && *base) ? std::string(base) : std::string("/tmp");
}

/** HOME, or empty. */
inline std::string home_dir() {
    const char* h = std::getenv("HOME");
    return (h != nullptr && *h) ? std::string(h) : std::string();
}

inline bool is_regular_file(const std::string& p) {
    struct stat st;
    return !p.empty() && ::stat(p.c_str(), &st) == 0 && S_ISREG(st.st_mode);
}

inline bool is_directory(const std::string& p) {
    struct stat st;
    return !p.empty() && ::stat(p.c_str(), &st) == 0 && S_ISDIR(st.st_mode);
}

/** Exists and the caller may execute it (a directory with +x included, as access() says). */
inline bool is_executable(const std::string& p) {
    struct stat st;
    return !p.empty() && ::stat(p.c_str(), &st) == 0 && ::access(p.c_str(), X_OK) == 0;
}

inline bool is_writable(const std::string& p) {
    return !p.empty() && ::access(p.c_str(), W_OK) == 0;
}

inline bool stat_file(const std::string& p, FileStat& out) {
    struct stat st;
    if (p.empty() || ::stat(p.c_str(), &st) != 0) return false;
    out.size = static_cast<long long>(st.st_size);
    out.mtime = static_cast<long long>(st.st_mtime);
    out.is_dir = S_ISDIR(st.st_mode);
    out.is_reg = S_ISREG(st.st_mode);
    return true;
}

/** The first `dir/name` on PATH that is a regular executable file, or empty. */
inline std::string find_on_path(const std::string& name) {
    const char* raw = std::getenv("PATH");
    if (raw == nullptr) return std::string();
    const std::string path(raw);
    std::size_t b = 0;
    while (b <= path.size()) {
        const std::size_t e = path.find(':', b);
        const std::string dir = path.substr(b, e == std::string::npos ? std::string::npos : e - b);
        const std::string f = (dir.empty() ? std::string(".") : dir) + "/" + name;
        if (is_regular_file(f) && ::access(f.c_str(), X_OK) == 0) return f;
        if (e == std::string::npos) break;
        b = e + 1;
    }
    return std::string();
}

/** This executable's path, or empty when it cannot be read. */
inline std::string self_exe_path() {
    char buf[4096];
    const ssize_t n = ::readlink("/proc/self/exe", buf, sizeof(buf) - 1);
    if (n <= 0) return std::string();
    return std::string(buf, static_cast<std::size_t>(n));
}

inline std::string current_dir() {
    char buf[4096];
    return ::getcwd(buf, sizeof(buf)) != nullptr ? std::string(buf) : std::string();
}

/** `uname -s`, or empty. */
inline std::string host_sysname() {
    struct utsname u;
    return ::uname(&u) == 0 ? std::string(u.sysname) : std::string();
}

/** `uname -m`, or empty. */
inline std::string host_machine() {
    struct utsname u;
    return ::uname(&u) == 0 ? std::string(u.machine) : std::string();
}

/** mkdir 0700; an existing entry is success. */
inline bool make_dir_or_exists(const std::string& path) {
    return ::mkdir(path.c_str(), 0700) == 0 || errno == EEXIST;
}

/** mkdtemp on a template ending in XXXXXX; empty on failure. */
inline std::string make_temp_dir(const std::string& tmpl) {
    std::vector<char> buf(tmpl.begin(), tmpl.end());
    buf.push_back('\0');
    if (::mkdtemp(&buf[0]) == nullptr) return std::string();
    return std::string(&buf[0]);
}

/** mkstemp: replaces the XXXXXX in `tmpl` and returns an open descriptor, or -1. */
inline int make_temp_file(std::string& tmpl) {
    std::vector<char> buf(tmpl.begin(), tmpl.end());
    buf.push_back('\0');
    const int fd = ::mkstemp(&buf[0]);
    if (fd >= 0) tmpl.assign(&buf[0]);
    return fd;
}

inline int dup_fd(int fd) { return ::dup(fd); }
inline int dup2_fd(int from, int to) { return ::dup2(from, to); }
inline int close_fd(int fd) { return ::close(fd); }
inline bool remove_file(const std::string& p) { return ::unlink(p.c_str()) == 0; }
inline bool rename_replace(const std::string& from, const std::string& to) {
    return ::rename(from.c_str(), to.c_str()) == 0;
}

/** Remove a directory and everything under it, not following symlinks. */
inline void remove_tree(const std::string& dir) {
    DIR* d = ::opendir(dir.c_str());
    if (d != nullptr) {
        struct dirent* e;
        while ((e = ::readdir(d)) != nullptr) {
            const std::string n(e->d_name);
            if (n == "." || n == "..") continue;
            const std::string child = dir + "/" + n;
            struct stat st;
            if (::lstat(child.c_str(), &st) == 0 && S_ISDIR(st.st_mode))
                remove_tree(child);
            else
                ::unlink(child.c_str());
        }
        ::closedir(d);
    }
    ::rmdir(dir.c_str());
}

inline long process_id() { return static_cast<long>(::getpid()); }

/** Bytes available to this user on the filesystem holding `path`; -1 if unknown. */
inline long long free_disk_bytes(const std::string& path) {
    struct statvfs vfs;
    if (::statvfs(path.c_str(), &vfs) != 0) return -1;
    const long long usable =
        static_cast<long long>(vfs.f_bavail) * static_cast<long long>(vfs.f_frsize);
    return usable > 0 ? usable : -1;
}

/** Available physical memory in bytes; negative when the host cannot say. */
inline double available_memory_bytes() {
#if defined(_SC_AVPHYS_PAGES) && defined(_SC_PAGE_SIZE)
    const long pages = ::sysconf(_SC_AVPHYS_PAGES);
    const long page_size = ::sysconf(_SC_PAGE_SIZE);
    if (pages > 0 && page_size > 0)
        return static_cast<double>(pages) * static_cast<double>(page_size);
#endif
    return -1.0;
}

/** Milliseconds on the monotonic clock, for deadlines that survive a clock step. */
inline long long monotonic_millis() {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return static_cast<long long>(ts.tv_sec) * 1000LL + ts.tv_nsec / 1000000L;
}

inline void sleep_millis(long millis) {
    struct timespec ts;
    ts.tv_sec = millis / 1000;
    ts.tv_nsec = (millis % 1000) * 1000000L;
    ::nanosleep(&ts, nullptr);
}

/** "uid:gid" for `docker run --user`; false where the notion does not apply. */
inline bool docker_user_spec(std::string& out) {
    out = std::to_string(static_cast<unsigned long>(::getuid())) + ":" +
          std::to_string(static_cast<unsigned long>(::getgid()));
    return true;
}

/** Start `argv` detached (own session, std streams on /dev/null, double fork so no zombie). */
inline bool spawn_detached(const std::vector<std::string>& argv) {
    if (argv.empty()) return false;
    const pid_t pid = ::fork();
    if (pid < 0) return false;
    if (pid == 0) {
        ::setsid();
        if (::fork() != 0) ::_exit(0);
        const int devnull = ::open("/dev/null", O_RDWR);
        if (devnull >= 0) {
            ::dup2(devnull, STDIN_FILENO);
            ::dup2(devnull, STDOUT_FILENO);
            ::dup2(devnull, STDERR_FILENO);
            if (devnull > STDERR_FILENO) ::close(devnull);
        }
        std::vector<char*> raw;
        for (std::size_t i = 0; i < argv.size(); ++i)
            raw.push_back(const_cast<char*>(argv[i].c_str()));
        raw.push_back(nullptr);
        ::execvp(raw[0], &raw[0]);
        ::_exit(127);
    }
    int status = 0;
    ::waitpid(pid, &status, 0);
    return WIFEXITED(status) && WEXITSTATUS(status) == 0;
}

/**
 * Connect with a deadline on the connect itself: each resolved address is tried
 * non-blocking, then polled for writability, and SO_ERROR read back.
 * `lastError` is the reason the last address failed.
 */
inline socket_t tcp_connect(const std::string& host, int port, int connectMillis,
                            ConnectFailure& why, std::string& lastError) {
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
    int fd = -1;
    lastError = "connection refused";
    for (struct addrinfo* ai = res; ai != nullptr; ai = ai->ai_next) {
        fd = ::socket(ai->ai_family, ai->ai_socktype, ai->ai_protocol);
        if (fd < 0) continue;
        const int flags = ::fcntl(fd, F_GETFL, 0);
        ::fcntl(fd, F_SETFL, flags | O_NONBLOCK);
        int rc = ::connect(fd, ai->ai_addr, ai->ai_addrlen);
        if (rc != 0 && errno == EINPROGRESS) {
            struct pollfd pfd;
            pfd.fd = fd;
            pfd.events = POLLOUT;
            pfd.revents = 0;
            const int pr = ::poll(&pfd, 1, connectMillis > 0 ? connectMillis : -1);
            if (pr > 0) {
                int soerr = 0;
                socklen_t len = sizeof(soerr);
                if (::getsockopt(fd, SOL_SOCKET, SO_ERROR, &soerr, &len) == 0 && soerr == 0)
                    rc = 0;
                else
                    lastError = std::strerror(soerr);
            } else if (pr == 0) {
                lastError = "connect timed out";
                rc = -1;
            } else {
                lastError = std::strerror(errno);
                rc = -1;
            }
        } else if (rc != 0) {
            lastError = std::strerror(errno);
        }
        if (rc == 0) {
            ::fcntl(fd, F_SETFL, flags);
            break;
        }
        ::close(fd);
        fd = -1;
    }
    ::freeaddrinfo(res);
    if (fd < 0) why = ConnectFailure::Connect;
    return fd < 0 ? kInvalidSocket : static_cast<socket_t>(fd);
}

/** Set the receive and send timeouts; not positive leaves them as they are. */
inline void set_io_timeout(socket_t s, int millis) {
    if (millis <= 0) return;
    struct timeval tv;
    tv.tv_sec = millis / 1000;
    tv.tv_usec = (millis % 1000) * 1000;
    const int fd = static_cast<int>(s);
    ::setsockopt(fd, SOL_SOCKET, SO_RCVTIMEO, &tv, sizeof(tv));
    ::setsockopt(fd, SOL_SOCKET, SO_SNDTIMEO, &tv, sizeof(tv));
}

/**
 * Connect with the I/O timeouts set BEFORE a blocking connect, so they bound the
 * connect as well (Linux honours SO_SNDTIMEO there). `port` may be a service
 * name; `ioSeconds` of zero leaves the socket unbounded.
 */
inline socket_t tcp_connect_blocking(const std::string& host, const std::string& port,
                                     double ioSeconds, ConnectFailure& why) {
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
    int fd = -1;
    for (struct addrinfo* ai = res; ai != nullptr; ai = ai->ai_next) {
        fd = ::socket(ai->ai_family, ai->ai_socktype, ai->ai_protocol);
        if (fd < 0) continue;
        struct timeval tv;
        tv.tv_sec = static_cast<long>(ioSeconds);
        tv.tv_usec = static_cast<long>((ioSeconds - static_cast<double>(tv.tv_sec)) * 1e6);
        ::setsockopt(fd, SOL_SOCKET, SO_RCVTIMEO, &tv, sizeof(tv));
        ::setsockopt(fd, SOL_SOCKET, SO_SNDTIMEO, &tv, sizeof(tv));
        if (::connect(fd, ai->ai_addr, ai->ai_addrlen) == 0) break;
        ::close(fd);
        fd = -1;
    }
    ::freeaddrinfo(res);
    if (fd < 0) why = ConnectFailure::Connect;
    return fd < 0 ? kInvalidSocket : static_cast<socket_t>(fd);
}

/**
 * An IPv4 listener on every interface with SO_REUSEADDR. On failure returns
 * kInvalidSocket and names the step in `stage` ("socket", "bind" or "listen").
 */
inline socket_t tcp_listen_any(int port, int backlog, std::string& stage) {
    const int fd = ::socket(AF_INET, SOCK_STREAM, 0);
    if (fd < 0) {
        stage = "socket";
        return kInvalidSocket;
    }
    int yes = 1;
    ::setsockopt(fd, SOL_SOCKET, SO_REUSEADDR, &yes, sizeof(yes));
    struct sockaddr_in addr;
    std::memset(&addr, 0, sizeof(addr));
    addr.sin_family = AF_INET;
    addr.sin_addr.s_addr = htonl(INADDR_ANY);
    addr.sin_port = htons(static_cast<uint16_t>(port));
    if (::bind(fd, reinterpret_cast<struct sockaddr*>(&addr), sizeof(addr)) != 0) {
        ::close(fd);
        stage = "bind";
        return kInvalidSocket;
    }
    if (::listen(fd, backlog) != 0) {
        ::close(fd);
        stage = "listen";
        return kInvalidSocket;
    }
    return static_cast<socket_t>(fd);
}

inline socket_t tcp_accept(socket_t listener) {
    const int c = ::accept(static_cast<int>(listener), nullptr, nullptr);
    return c < 0 ? kInvalidSocket : static_cast<socket_t>(c);
}

/**
 * A loopback port the kernel reports free (bind port 0, read it back), or -1
 * with the failing step in `stage` ("socket", "bind" or "getsockname").
 */
inline int free_loopback_port(std::string& stage) {
    const int fd = ::socket(AF_INET, SOCK_STREAM, 0);
    if (fd < 0) {
        stage = "socket";
        return -1;
    }
    struct sockaddr_in addr;
    std::memset(&addr, 0, sizeof(addr));
    addr.sin_family = AF_INET;
    addr.sin_addr.s_addr = htonl(INADDR_LOOPBACK);
    addr.sin_port = 0;
    if (::bind(fd, reinterpret_cast<struct sockaddr*>(&addr), sizeof(addr)) != 0) {
        ::close(fd);
        stage = "bind";
        return -1;
    }
    socklen_t len = sizeof(addr);
    if (::getsockname(fd, reinterpret_cast<struct sockaddr*>(&addr), &len) != 0) {
        ::close(fd);
        stage = "getsockname";
        return -1;
    }
    const int port = ntohs(addr.sin_port);
    ::close(fd);
    return port;
}

/** send() without SIGPIPE; bytes sent or -1. */
inline long send_some(socket_t s, const char* p, std::size_t n) {
#ifdef MSG_NOSIGNAL
    const int flags = MSG_NOSIGNAL;
#else
    const int flags = 0;
#endif
    return static_cast<long>(::send(static_cast<int>(s), p, n, flags));
}

inline long recv_some(socket_t s, char* p, std::size_t n) {
    return static_cast<long>(::recv(static_cast<int>(s), p, n, 0));
}

inline void close_socket(socket_t s) {
    if (s != kInvalidSocket) ::close(static_cast<int>(s));
}

inline int last_socket_error() { return errno; }
inline bool err_interrupted(int e) { return e == EINTR; }
inline bool err_timed_out(int e) { return e == EAGAIN || e == EWOULDBLOCK; }
inline std::string socket_error_text(int e) { return std::strerror(e); }

#endif  // _WIN32

}  // namespace platform
}  // namespace line

#endif  // LINE_UTIL_PLATFORM_H
