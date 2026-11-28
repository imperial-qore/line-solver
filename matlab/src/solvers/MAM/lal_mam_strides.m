function st = lal_mam_strides(sizes)
% ST = LAL_MAM_STRIDES(SIZES) row-major (last position fastest) strides of
% the Cartesian product enumerated by lal_cartesian: the 1-based row of the
% tuple t is 1 + (t - 1) * ST'.
sizes = reshape(sizes, 1, []);
st = ones(1, numel(sizes));
for j = numel(sizes) - 1:-1:1
    st(j) = st(j + 1) * sizes(j + 1);
end
end
