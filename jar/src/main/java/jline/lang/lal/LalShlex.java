package jline.lang.lal;

import java.util.ArrayList;
import java.util.List;

/**
 * Port of Python {@code shlex.split(line, comments=True)} in POSIX mode, used
 * by the LAL declaration subset (network, layered, environment). Words are
 * separated by whitespace, single and double quotes group characters, a
 * backslash escapes the next character outside quotes (and only a backslash or
 * double quote inside double quotes), and {@code #} starts a comment that runs
 * to the end of the line.
 */
final class LalShlex {
    private LalShlex() {}

    static List<String> split(String line) {
        List<String> out = new ArrayList<String>();
        StringBuilder token = new StringBuilder();
        boolean inToken = false;
        boolean quoted = false;
        int n = line.length();
        int i = 0;
        while (i < n) {
            char c = line.charAt(i);
            if (c == '#') {
                break;
            } else if (Character.isWhitespace(c)) {
                if (inToken) {
                    out.add(token.toString());
                    token.setLength(0);
                    inToken = false;
                    quoted = false;
                }
                i++;
            } else if (c == '\\') {
                if (i + 1 >= n) throw new IllegalArgumentException("No escaped character");
                token.append(line.charAt(i + 1));
                inToken = true;
                i += 2;
            } else if (c == '\'' || c == '"') {
                int j = i + 1;
                boolean closed = false;
                while (j < n) {
                    char d = line.charAt(j);
                    if (d == c) { closed = true; break; }
                    if (c == '"' && d == '\\' && j + 1 < n
                            && (line.charAt(j + 1) == '"' || line.charAt(j + 1) == '\\')) {
                        token.append(line.charAt(j + 1));
                        j += 2;
                        continue;
                    }
                    if (c == '"' && d == '\\' && j + 1 >= n) {
                        throw new IllegalArgumentException("No escaped character");
                    }
                    token.append(d);
                    j++;
                }
                if (!closed) throw new IllegalArgumentException("No closing quotation");
                inToken = true;
                quoted = true;
                i = j + 1;
            } else {
                token.append(c);
                inToken = true;
                i++;
            }
        }
        if (inToken || quoted) out.add(token.toString());
        return out;
    }

    /** Splits text into (line number, words) rows, dropping empty rows. */
    static List<Object[]> rows(String text, boolean wrapErrors) {
        List<Object[]> rows = new ArrayList<Object[]>();
        String[] lines = text.split("\r\n|\r|\n", -1);
        int count = lines.length;
        // Python str.splitlines drops a trailing empty piece after a final newline.
        if (count > 0 && lines[count - 1].isEmpty()) count--;
        for (int k = 0; k < count; k++) {
            List<String> words;
            try {
                words = split(lines[k]);
            } catch (IllegalArgumentException e) {
                if (wrapErrors) throw new IllegalArgumentException("line " + (k + 1) + ": " + e.getMessage(), e);
                throw e;
            }
            if (!words.isEmpty()) rows.add(new Object[]{k + 1, words.toArray(new String[0])});
        }
        return rows;
    }

    /** Python {@code float(str)} with its error text. */
    static double toFloat(String token) {
        Double v = LalParser.pyFloat(token.trim());
        if (v == null) {
            throw new IllegalArgumentException("could not convert string to float: " + LalParser.pyRepr(token));
        }
        return v;
    }

    /** Python {@code int(str)} with its error text. */
    static int toInt(String token) {
        String t = token.trim().replace("_", "");
        try {
            return Integer.parseInt(t.startsWith("+") ? t.substring(1) : t);
        } catch (NumberFormatException e) {
            throw new IllegalArgumentException("invalid literal for int() with base 10: " + LalParser.pyRepr(token));
        }
    }

    /** Python {@code KeyError} text for a missing dictionary key. */
    static IllegalArgumentException keyError(String key) {
        return new IllegalArgumentException(LalParser.pyRepr(key));
    }

    /** Python {@code getattr(Enum, name)} on a LINE constant enum. */
    static <E extends Enum<E>> E enumAttr(Class<E> type, String name) {
        try {
            return Enum.valueOf(type, name);
        } catch (IllegalArgumentException e) {
            throw new IllegalArgumentException("type object '" + type.getSimpleName()
                    + "' has no attribute " + LalParser.pyRepr(name));
        }
    }
}
