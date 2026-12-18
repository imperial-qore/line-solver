/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.io;

import jline.GlobalConstants;

import java.io.BufferedReader;
import java.io.File;
import java.io.IOException;
import java.io.InputStreamReader;
import java.net.URI;
import java.nio.file.FileVisitResult;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.nio.file.SimpleFileVisitor;
import java.nio.file.StandardCopyOption;
import java.nio.file.attribute.BasicFileAttributes;
import java.util.concurrent.TimeUnit;

public final class SysUtils {
    private SysUtils() {}

    public static String getRootFolder() {
        try {
            URI uri = GlobalConstants.class.getProtectionDomain().getCodeSource().getLocation().toURI();
            return Paths.get(uri).getParent().toString();
        } catch (Exception e) {
            try {
                ClassLoader classLoader = Thread.currentThread().getContextClassLoader();
                java.net.URL resource = classLoader.getResource("jline/Scratch.class");
                if (resource != null) {
                    String path = resource.getPath();
                    if (path.contains(".jar!")) {
                        String jarPath = path.substring(0, path.indexOf(".jar!") + 4);
                        if (jarPath.startsWith("file:")) {
                            return Paths.get(jarPath.substring(5)).getParent().toString();
                        } else {
                            return Paths.get(jarPath).getParent().toString();
                        }
                    } else {
                        return Paths.get(path).getParent().getParent().getParent().toString();
                    }
                }
            } catch (java.nio.file.InvalidPathException | NullPointerException e2) {
                // best-effort probe: an unparseable path, or getParent() of a too-short one, falls to the next probe
            }
            try {
                String userDir = System.getProperty("user.dir");
                if (userDir != null) return userDir;
            } catch (SecurityException e3) {
                // user.dir not readable under this security manager; try the next probe
            }
            try {
                ClassLoader loader = Thread.currentThread().getContextClassLoader();
                if (loader == null) loader = ClassLoader.getSystemClassLoader();
                java.net.URL resource = loader.getResource("");
                if (resource != null) return Paths.get(resource.toURI()).toString();
            } catch (java.net.URISyntaxException | IllegalArgumentException
                     | java.nio.file.FileSystemNotFoundException | SecurityException e4) {
                // classpath root is not a file URI (e.g. inside a jar); fall back to user.dir below
            }
            String userDir = System.getProperty("user.dir");
            return (userDir != null) ? userDir : System.getProperty("java.io.tmpdir");
        }
    }

    public static String jlqnGetPath() {
        String rf = getRootFolder();
        String path;
        if (rf != null) {
            Path commonPath = Paths.get(rf, "common", "JLQN.jar");
            if (Files.exists(commonPath)) {
                path = commonPath.toString();
            } else {
                path = Paths.get(rf, "JLQN.jar").toString();
            }
        } else {
            String currentDir = System.getProperty("user.dir");
            if (currentDir == null) currentDir = System.getProperty("java.io.tmpdir");
            if (currentDir == null) currentDir = ".";
            Path commonPath = Paths.get(currentDir, "common", "JLQN.jar");
            if (Files.exists(commonPath)) {
                path = commonPath.toString();
            } else {
                path = Paths.get(currentDir, "JLQN.jar").toString();
            }
        }
        return jlqnGetPath(path);
    }

    public static String jlqnGetPath(String jlqnPath) {
        File jlqnFile = new File(jlqnPath);
        if (!jlqnFile.exists()) {
            System.out.println("\nJLQN GUI cannot be found. LINE will try to download the latest JLQN version (download approx. 50MB).");
            String m = "Y";
            if (m.equalsIgnoreCase("Y")) {
                System.out.println("Download started, please wait - this may take several minutes.");
                try {
                    java.net.URL url = new URI("https://github.com/imperial-qore/JLQN/raw/main/target/jlqn-singlejar.jar").toURL();
                    Files.copy(url.openStream(), jlqnFile.toPath(), StandardCopyOption.REPLACE_EXISTING);
                    System.out.println("Download completed. JLQN jar now located at: " + jlqnPath);
                } catch (Exception e) {
                    jlqnFile.delete();
                    e.printStackTrace();
                }
            } else {
                System.out.println("JLQN was not found. Please download it manually and place it in the root folder.");
            }
        }
        return jlqnPath;
    }

    /**
     * Directory holding the running jline.jar, or null when it cannot be
     * resolved (e.g. an exploded classpath with no code source).
     *
     * <p>This is the JAR's analogue of the anchor the other two codebases use:
     * MATLAB {@code jmtGetPath.m} walks up from {@code mfilename('fullpath')}
     * and native Python from {@code __file__}. Neither consults the working
     * directory, because the caller's cwd says nothing about where the
     * installation is.</p>
     *
     * @return the directory containing the running jar, or null
     */
    private static Path runningJarDir() {
        try {
            URI jarLocation = GlobalConstants.class.getProtectionDomain().getCodeSource().getLocation().toURI();
            Path jarPath = Paths.get(jarLocation);
            return Files.isDirectory(jarPath) ? jarPath : jarPath.getParent();
        } catch (Exception e) {
            return null;
        }
    }

    /** The JMT.jar under {@code dir} or {@code dir/common}, if one is really there. */
    private static Path jmtJarUnder(Path dir) {
        if (dir == null) {
            return null;
        }
        Path here = dir.resolve("JMT.jar");
        if (Files.isRegularFile(here)) {
            return here;
        }
        Path nested = dir.resolve("common").resolve("JMT.jar");
        return Files.isRegularFile(nested) ? nested : null;
    }

    /**
     * Resolves the Java launcher used to spawn a JVM tool (JMT, LDES).
     *
     * <p>Resolution order: {@code $LINE_JAVA}; {@code $JAVA_HOME/bin/java};
     * the JVM running this code ({@code java.home}); then the bare name
     * {@code java}, left to PATH. The {@code java.home} step matters where
     * PATH carries no java at all, which is the common case on Windows: a
     * process already inside a JVM always has one launcher it can name.</p>
     *
     * @return an absolute launcher path, or "java" when only PATH can answer
     */
    public static String javaLauncher() {
        String exeName = System.getProperty("os.name", "").startsWith("Windows") ? "java.exe" : "java";
        String override = System.getenv("LINE_JAVA");
        if (override != null && !override.trim().isEmpty() && new File(override.trim()).isFile()) {
            return override.trim();
        }
        String javaHome = System.getenv("JAVA_HOME");
        if (javaHome != null && !javaHome.trim().isEmpty()) {
            File cand = new File(new File(javaHome.trim(), "bin"), exeName);
            if (cand.isFile()) {
                return cand.getAbsolutePath();
            }
        }
        String runningHome = System.getProperty("java.home");
        if (runningHome != null && !runningHome.isEmpty()) {
            File cand = new File(new File(runningHome, "bin"), exeName);
            if (cand.isFile()) {
                return cand.getAbsolutePath();
            }
        }
        return "java";
    }

    /**
     * Locates {@code JMT.jar}.
     *
     * <p>Resolution order: {@code $LINE_JMT_JAR}; the directory of the running
     * jar and its ancestors; then the working directory and its ancestors;
     * then the per-user cache. A candidate counts only when {@code JMT.jar} is
     * actually in it. The walk used to accept the first ancestor merely NAMED
     * {@code common}, so an empty {@code python/common} shadowed the real
     * {@code common/} for every invocation whose cwd was under {@code python/}
     * and the CLI went off to download 50MB instead. See
     * {@code _kb/12-interfaces-and-docs.md}.</p>
     *
     * <p>When nothing is found the jar is downloaded, to the installation's
     * {@code common/} when that is writable and to the per-user cache when it
     * is not, so that a read-only or shared installation still works. Use
     * {@link #jmtFindPath()} to ask whether JMT is present without fetching
     * it.</p>
     *
     * @return the path of JMT.jar, existing where one was found
     */
    public static String jmtGetPath() {
        String found = jmtFindPath();
        if (found != null) {
            return found;
        }
        return jmtGetPath(jmtDownloadTarget().toString());
    }

    /**
     * Locates an existing {@code JMT.jar}, downloading nothing.
     *
     * <p>The search half of {@link #jmtGetPath()}, split out so that a caller
     * that only wants to KNOW whether JMT is installed -- the environment
     * check of {@code jline.cli.LineInstall} -- does not trigger the 50MB
     * fetch as a side effect of asking. MATLAB's {@code lineInstall} calls
     * {@code jmtGetPath} for this and does download; the question and the
     * acquisition are kept apart here.</p>
     *
     * @return the path of an existing JMT.jar, or null when there is none
     */
    public static String jmtFindPath() {
        String override = System.getenv("LINE_JMT_JAR");
        if (override != null && !override.trim().isEmpty()) {
            return new File(override.trim()).isFile() ? override.trim() : null;
        }

        for (Path dir = runningJarDir(); dir != null; dir = dir.getParent()) {
            Path found = jmtJarUnder(dir);
            if (found != null) {
                return found.toString();
            }
        }

        for (Path dir = workingDir(); dir != null; dir = dir.getParent()) {
            Path found = jmtJarUnder(dir);
            if (found != null) {
                return found.toString();
            }
        }

        Path cached = userCacheDir().resolve("JMT.jar");
        return Files.isRegularFile(cached) ? cached.toString() : null;
    }

    /** Per-path cache of {@link #jmtVersion(String)}, keyed by path, size and mtime. */
    private static final java.util.Map<String, String> JMT_VERSION_CACHE =
            new java.util.concurrent.ConcurrentHashMap<String, String>();

    /**
     * The JMT release a {@code JMT.jar} declares, or the empty string when it
     * declares none.
     *
     * <p>Read from the {@code jmt.version} line of
     * {@code jmt/common/globalsettings.conf} inside the jar, which every JMT
     * build carries (LINE's patched jar reports {@code 1.3.1-BETA2}, the stock
     * 1.5.0 release {@code 1.5.0}). The jar's {@code version.properties} is
     * pdfbox's and its maven {@code pom.properties} says {@code latest}, so
     * neither can be used. Cached per path, size and modification time.</p>
     *
     * @param jarPath path of the JMT.jar to inspect
     * @return the declared version string, or "" when unreadable
     */
    public static String jmtVersion(String jarPath) {
        if (jarPath == null) {
            return "";
        }
        File f = new File(jarPath);
        if (!f.isFile()) {
            return "";
        }
        String key = f.getAbsolutePath() + "|" + f.length() + "|" + f.lastModified();
        String cached = JMT_VERSION_CACHE.get(key);
        if (cached != null) {
            return cached;
        }
        String version = "";
        java.util.zip.ZipFile zf = null;
        try {
            zf = new java.util.zip.ZipFile(f);
            java.util.zip.ZipEntry e = zf.getEntry("jmt/common/globalsettings.conf");
            if (e != null) {
                BufferedReader br = new BufferedReader(new InputStreamReader(zf.getInputStream(e), "UTF-8"));
                String line;
                while ((line = br.readLine()) != null) {
                    String t = line.trim();
                    if (t.startsWith("jmt.version=")) {
                        version = t.substring("jmt.version=".length()).trim();
                        break;
                    }
                }
                br.close();
            }
        } catch (IOException ex) {
            version = "";
        } finally {
            if (zf != null) {
                try {
                    zf.close();
                } catch (IOException ignored) {
                    // nothing to release
                }
            }
        }
        JMT_VERSION_CACHE.put(key, version);
        return version;
    }

    /**
     * True when {@code version} is JMT 1.5.0 or later.
     *
     * <p>The numeric prefix is compared component by component, so
     * {@code 1.3.1-BETA2} is 1.3.1 and {@code 1.10.0} is later than 1.5.0. An
     * empty or unparseable version is treated as a release before 1.5.0, which
     * keeps the legacy code path for LINE's own patched JMT.</p>
     */
    public static boolean jmtIsAtLeast150(String version) {
        return jmtVersionCompare(version, new int[]{1, 5, 0}) >= 0;
    }

    /**
     * Compares the numeric prefix of a JMT version with {@code ref}; an
     * unparseable version compares as lower than any reference.
     */
    static int jmtVersionCompare(String version, int[] ref) {
        if (version == null) {
            return -1;
        }
        java.util.regex.Matcher m = java.util.regex.Pattern
                .compile("^\\s*(\\d+)(?:\\.(\\d+))?(?:\\.(\\d+))?").matcher(version);
        if (!m.find()) {
            return -1;
        }
        for (int i = 0; i < ref.length; i++) {
            String g = (i + 1 <= m.groupCount()) ? m.group(i + 1) : null;
            int v = (g == null) ? 0 : Integer.parseInt(g);
            if (v != ref[i]) {
                return v < ref[i] ? -1 : 1;
            }
        }
        return 0;
    }

    /** The working directory as an absolute path, falling back when unset. */
    private static Path workingDir() {
        String currentDir = System.getProperty("user.dir");
        if (currentDir == null) currentDir = System.getProperty("java.io.tmpdir");
        if (currentDir == null) currentDir = ".";
        return Paths.get(currentDir).toAbsolutePath();
    }

    /**
     * A per-user cache directory for artifacts LINE downloads.
     *
     * <p>{@code $XDG_CACHE_HOME/line}, or {@code ~/.cache/line}, or the system
     * temp dir when there is no home to speak of.</p>
     */
    private static Path userCacheDir() {
        String xdg = System.getenv("XDG_CACHE_HOME");
        if (xdg != null && !xdg.trim().isEmpty()) {
            return Paths.get(xdg.trim()).resolve("line");
        }
        String home = System.getProperty("user.home");
        if (home != null && !home.isEmpty() && !"?".equals(home)) {
            return Paths.get(home, ".cache", "line");
        }
        return systemTempDir().resolve("line");
    }

    /**
     * Where a missing {@code JMT.jar} should be downloaded to.
     *
     * <p>The installation's own {@code common/} when that directory can be
     * written, so that a normal install keeps JMT beside the JAR and one
     * download serves every later run. When it cannot -- a read-only
     * installation, or one shared between users, neither of which the caller
     * finds out about until the write fails -- the per-user cache instead.
     * Naming the target before the fetch is what lets the choice be made at
     * all: the old code named {@code common/JMT.jar} unconditionally and only
     * discovered the problem as a failed download.</p>
     */
    private static Path jmtDownloadTarget() {
        Path jarDir = runningJarDir();
        Path base = (jarDir != null) ? jarDir : workingDir();
        Path installed = "common".equals(String.valueOf(base.getFileName()))
                ? base.resolve("JMT.jar")
                : base.resolve("common").resolve("JMT.jar");
        Path parent = installed.getParent();
        try {
            if (parent != null) {
                if (!Files.isDirectory(parent)) {
                    Files.createDirectories(parent);
                }
                if (Files.isWritable(parent)) {
                    return installed;
                }
            }
        } catch (IOException e) {
            // fall through to the user cache
        }
        Path cache = userCacheDir();
        try {
            Files.createDirectories(cache);
        } catch (IOException e) {
            return installed;
        }
        return cache.resolve("JMT.jar");
    }

    public static String jmtGetPath(String jmtPath) {
        File jmtFile = new File(jmtPath);
        if (!jmtFile.exists()) {
            // LINE_JMT_DOWNLOAD=0 refuses the fetch, for unattended runs
            String consent = System.getenv("LINE_JMT_DOWNLOAD");
            if (consent != null && (consent.trim().equals("0") || consent.trim().equalsIgnoreCase("false"))) {
                System.out.println("\nJava Modelling Tools cannot be found at " + jmtPath
                        + " and LINE_JMT_DOWNLOAD forbids downloading it. Place JMT.jar there,"
                        + " or point LINE_JMT_JAR at an existing copy.");
                return jmtPath;
            }
            System.out.println("\nJava Modelling Tools cannot be found. LINE will try to download the latest JMT version (download approx. 50MB).");
            String m = "Y";
            if (m.equalsIgnoreCase("Y")) {
                System.out.println("Download started, please wait - this may take several minutes.");
                try {
                    java.net.URL url = new URI("https://line-solver.sourceforge.net/latest/JMT.jar").toURL();
                    Files.copy(url.openStream(), jmtFile.toPath(), StandardCopyOption.REPLACE_EXISTING);
                    System.out.println("Download completed. JMT.jar now located at: " + jmtPath);
                } catch (Exception e) {
                    System.out.println("Download failed. JMT.jar could not be saved at: " + jmtPath);
                    jmtFile.delete();
                    e.printStackTrace();
                }
            } else {
                System.out.println("JMT was not found. Please download it manually and place it in the root folder.");
            }
        }
        return jmtPath;
    }

    /**
     * Locates {@code line-viewer.jar}, as MATLAB {@code lineViewerGetPath.m} does:
     * in the installation's {@code common/} folder, refusing by name when it is
     * not there.
     *
     * <p>The search is the one {@link #jmtFindPath()} uses: the directory of the
     * running jar and its ancestors, then the working directory and its
     * ancestors, each tried as itself and as its {@code common/} child, and a
     * candidate counts only when the jar is really in it. Nothing is created:
     * the old code resolved {@code common} against the root folder, which for a
     * jar living IN {@code common/} is {@code common/common}, and created that
     * directory as a side effect of asking.</p>
     *
     * @return the path of an existing line-viewer.jar
     * @throws LineExternalException when no line-viewer.jar is found
     */
    public static String lineViewerGetPath() {
        for (Path dir = runningJarDir(); dir != null; dir = dir.getParent()) {
            Path found = fileUnder(dir, "line-viewer.jar");
            if (found != null) {
                return found.toString();
            }
        }
        for (Path dir = workingDir(); dir != null; dir = dir.getParent()) {
            Path found = fileUnder(dir, "line-viewer.jar");
            if (found != null) {
                return found.toString();
            }
        }
        Path jarDir = runningJarDir();
        Path base = (jarDir != null) ? jarDir : workingDir();
        Path expected = "common".equals(String.valueOf(base.getFileName()))
                ? base.resolve("line-viewer.jar")
                : base.resolve("common").resolve("line-viewer.jar");
        throw new LineExternalException(ErrorId.external("Java"), "line-viewer.jar not found at "
                + expected + ". Please build it and place it in the common folder.");
    }

    /** The file {@code name} under {@code dir} or {@code dir/common}, if one is really there. */
    private static Path fileUnder(Path dir, String name) {
        if (dir == null) {
            return null;
        }
        Path here = dir.resolve(name);
        if (Files.isRegularFile(here)) {
            return here;
        }
        Path nested = dir.resolve("common").resolve(name);
        return Files.isRegularFile(nested) ? nested : null;
    }

    public static String system(String cmd) {
        return system(cmd, 0L);
    }

    /**
     * Splits a command line into an argument vector, keeping a double-quoted
     * span together.
     *
     * <p>Splitting on whitespace alone tore apart every path with a space in
     * it, which on Windows is where both the JVM ({@code C:\Program
     * Files\...\java.exe}) and the model normally live.</p>
     *
     * @param cmd the command line
     * @return its arguments, with the quotes removed
     */
    public static java.util.List<String> splitCommand(String cmd) {
        java.util.List<String> argv = new java.util.ArrayList<String>();
        StringBuilder current = new StringBuilder();
        boolean quoted = false;
        boolean started = false;
        for (int i = 0; i < cmd.length(); i++) {
            char c = cmd.charAt(i);
            if (c == '"') {
                quoted = !quoted;
                started = true;
            } else if (!quoted && Character.isWhitespace(c)) {
                if (started) {
                    argv.add(current.toString());
                    current.setLength(0);
                    started = false;
                }
            } else {
                current.append(c);
                started = true;
            }
        }
        if (started) {
            argv.add(current.toString());
        }
        return argv;
    }

    public static String system(String cmd, long timeoutSeconds) {
        final StringBuilder output = new StringBuilder();
        final StringBuilder errorOutput = new StringBuilder();
        final Process process;
        try {
            process = new ProcessBuilder(splitCommand(cmd)).start();
        } catch (IOException e) {
            e.printStackTrace();
            return e.getMessage() == null ? "Failed to execute command" : e.getMessage();
        }

        Thread stdoutThread = new Thread(new Runnable() {
            public void run() {
                try {
                    BufferedReader reader = new BufferedReader(new InputStreamReader(process.getInputStream()));
                    try {
                        String line;
                        while ((line = reader.readLine()) != null) {
                            output.append(line).append('\n');
                        }
                    } finally {
                        reader.close();
                    }
                } catch (IOException e) {
                    // the pipe closes under us when a timed-out process is killed; the partial output stands
                }
            }
        });
        Thread stderrThread = new Thread(new Runnable() {
            public void run() {
                try {
                    BufferedReader reader = new BufferedReader(new InputStreamReader(process.getErrorStream()));
                    try {
                        String line;
                        while ((line = reader.readLine()) != null) {
                            errorOutput.append(line).append('\n');
                        }
                    } finally {
                        reader.close();
                    }
                } catch (IOException e) {
                    // the pipe closes under us when a timed-out process is killed; the partial output stands
                }
            }
        });

        stdoutThread.start();
        stderrThread.start();

        boolean completed;
        try {
            if (timeoutSeconds > 0) {
                completed = process.waitFor(timeoutSeconds, TimeUnit.SECONDS);
            } else {
                process.waitFor();
                completed = true;
            }
        } catch (InterruptedException ie) {
            Thread.currentThread().interrupt();
            return "Interrupted";
        }

        if (!completed) {
            process.destroyForcibly();
            // cleanup of a killed process: a close failure or an interrupt cannot change the TIMEOUT answer
            try { process.getInputStream().close(); } catch (IOException e) { /* already-dead pipe */ }
            try { process.getErrorStream().close(); } catch (IOException e) { /* already-dead pipe */ }
            try {
                process.waitFor(5, TimeUnit.SECONDS);
                stdoutThread.join(1000);
                stderrThread.join(1000);
            } catch (InterruptedException e) {
                Thread.currentThread().interrupt();
            }
            return "TIMEOUT: Command exceeded " + timeoutSeconds + "s limit";
        }

        try {
            stdoutThread.join();
            stderrThread.join();
        } catch (InterruptedException ie) {
            Thread.currentThread().interrupt();
        }

        int exitCode = process.exitValue();
        return (exitCode == 0) ? output.toString() : errorOutput.toString();
    }

    public static String lineTempName() throws IOException {
        return lineTempName("");
    }

    public static String lineTempName(String solverName) throws IOException {
        return lineTempName(solverName, false);
    }

    /**
     * The system temp directory, read rather than probed for.
     *
     * This used to be {@code Files.createTempFile("", ".tmp").getParent()}, which
     * answers the question by CREATING a file and never deleting it: one empty
     * {@code <random>.tmp} leaked into the temp dir on every staged model, and
     * 1372 of them had collected on one host. {@code java.io.tmpdir} is the
     * property that call consults anyway.
     */
    private static Path systemTempDir() {
        String tmp = System.getProperty("java.io.tmpdir");
        return Paths.get(tmp == null || tmp.isEmpty() ? "/tmp" : tmp);
    }

    /**
     * The per-user root for staging under the system temp dir:
     * {@code <tmp>/line_<user>}.
     *
     * The system temp dir is shared by every user of the machine, and the first
     * user to stage a model used to create {@code <tmp>/line_workspace} mode 755,
     * locking everyone else out of it: on picard02, a directory another user made
     * on 2026-11-15 failed every JMT case of the 2026-11-30 jar phase with
     * {@code AccessDeniedException}. A user-named parent cannot be claimed by
     * anyone else. MATLAB {@code lineTempName.m} and Python
     * {@code line_temp_name} resolve the same name.
     *
     * @return the per-user staging root, which need not exist yet
     */
    public static Path userTempRoot() {
        String user = System.getProperty("user.name");
        String safe = (user == null) ? "" : user.replaceAll("[^A-Za-z0-9._-]", "_");
        return systemTempDir().resolve("line_" + (safe.isEmpty() ? "user" : safe));
    }

    /**
     * As {@link #lineTempName(String)}, but when {@code mountable} is true the
     * workspace is rooted under {@code $HOME/.line} instead of the system temp
     * dir. Snap-confined Docker cannot bind-mount the system temp dir (typically
     * {@code /tmp}), so solvers that dispatch through Docker request a HOME-based,
     * mount-accessible location (mirrors the MATLAB {@code lineTempName}).
     */
    public static String lineTempName(String solverName, boolean mountable) throws IOException {
        Path baseRoot;
        // LINE_WORKSPACE_ROOT relocates every staged model. run-tests.sh sets it when
        // wrapping a solver in a container, so the staging dir is one the container
        // can bind-mount; no solver needs to know a container is involved.
        String envRoot = System.getenv("LINE_WORKSPACE_ROOT");
        if (envRoot != null && !envRoot.trim().isEmpty()) {
            baseRoot = Paths.get(envRoot.trim());
        } else if (mountable) {
            String home = System.getProperty("user.home");
            baseRoot = (home != null && !home.isEmpty())
                    ? Paths.get(home, ".line")
                    : userTempRoot();
        } else {
            baseRoot = userTempRoot();
        }
        // "line_workspace", not "workspace": MATLAB lineTempName.m, the C++
        // util/tempdir.h and the Python api/io/sysutils.py twin all resolve that
        // name, and JmtBackend already staged under it here. A bare "workspace"
        // under /tmp is also a name any user of a shared machine may own first,
        // which locks everyone else out of their own staging directory.
        Path workspacePath = baseRoot.resolve("line_workspace").resolve(solverName == null ? "" : solverName);
        if (!Files.exists(workspacePath)) Files.createDirectories(workspacePath);
        // "tmp_" for the same reason MATLAB lineTempName.m sets it: to mark the
        // directory as scratch. An empty prefix leaves a bare random long, which
        // names neither LINE nor a temp dir, so an orphan left behind by a killed
        // run (a SIGKILLed JVM runs no cleanup) is unattributable on sight.
        return Files.createTempDirectory(workspacePath, "tmp_").toString();
    }

    public static void removeDirectory(final Path dirPath) throws IOException {
        Files.walkFileTree(dirPath, new SimpleFileVisitor<Path>() {
            @Override
            public FileVisitResult visitFile(Path file, BasicFileAttributes attrs) throws IOException {
                Files.delete(file);
                return FileVisitResult.CONTINUE;
            }

            @Override
            public FileVisitResult postVisitDirectory(Path dir, IOException exc) throws IOException {
                Files.delete(dir);
                return FileVisitResult.CONTINUE;
            }
        });
    }
}
