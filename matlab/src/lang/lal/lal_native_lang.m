function tf = lal_native_lang(options, defaults)
% TF = LAL_NATIVE_LANG(OPTIONS, DEFAULTS) true when OPTIONS.lang lets a LAL
% Composition be solved natively.
%
% A LAL composition is solved by the MATLAB LAL runners only; there is no
% Java, Python or C++ backend for it. Native Python refuses any lang other
% than its native 'python' with LINE:unsupported:Language, and the MATLAB
% twin of that native lang is 'matlab'. The solver's default lang
% (DEFAULTS.lang) is accepted as well: it follows the session-wide
% LINE_DEFAULT_LANG of a backend suite run, which the user did not request
% for this solver, and a composition solved under it is still solved here.
lang = char(options.lang);
tf = strcmp(lang, 'matlab') || strcmp(lang, char(defaults.lang));
end
