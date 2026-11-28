function [r, jst, s] = basDecode(sn, code)
% [R, JST, S] = BASDECODE(SN, CODE)
%
% Inverse of the true-BAS target code (State.basCodes): the held job's class
% R, the destination station JST it waits for and the class S it enters as,
% all 1-based.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

R = sn.nclasses;
c = code - 1;
r = mod(c, R) + 1;
c = floor(c / R);
s = mod(c, R) + 1;
jst = floor(c / R) + 1;
end
