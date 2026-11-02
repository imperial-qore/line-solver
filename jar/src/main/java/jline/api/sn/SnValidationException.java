/**
 * @file NetworkStruct Validation Exception
 *
 * @since LINE 3.0
 */
package jline.api.sn;

import java.util.Collections;
import java.util.List;

/**
 * Exception thrown when validation fails during NetworkStruct modification.
 * Carries {@code LINE:input:Model} (see {@link jline.io.ErrorId}).
 */
public class SnValidationException extends jline.io.LineInputException {
    private static final long serialVersionUID = 1L;
    private final List<String> errors;

    public SnValidationException(String message) {
        super(jline.io.ErrorId.input("Model"), message);
        this.errors = Collections.emptyList();
    }

    public SnValidationException(String message, List<String> errors) {
        super(jline.io.ErrorId.input("Model"), message);
        this.errors = errors == null ? Collections.<String>emptyList() : errors;
    }

    public List<String> getErrors() {
        return errors;
    }
}
