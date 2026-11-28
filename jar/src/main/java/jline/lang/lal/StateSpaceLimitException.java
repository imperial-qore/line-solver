package jline.lang.lal;

/** Finite-state compilation exceeded a configured resource limit (Python {@code StateSpaceLimitError}). */
public class StateSpaceLimitException extends IllegalArgumentException {
    private static final long serialVersionUID = 1L;

    public StateSpaceLimitException(String message) {
        super(message);
    }
}
