function s = lal_mam_int2str(x)
% S = LAL_MAM_INT2STR(X) decimal text of an integer-valued count, as
% Python's str(int) prints it (no exponent for large exact values).
if isinf(x)
    s = 'inf';
elseif x == round(x) && abs(x) < 2^53
    s = sprintf('%d', x);
else
    s = sprintf('%.17g', x);
end
end
