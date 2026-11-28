function [f, en] = spn_fireable(net, m)
% [F, EN] = SPN_FIREABLE(NET, M)
% The events that may fire in marking M (a level row or column) under the GSPN
% rules LINE's simulator applies. An event is ENABLED (EN) when every input
% level holds at least its pre multiplicity and no inhibitor threshold is
% reached (m(p) >= Inh(p,e)). If some IMMEDIATE event is enabled the marking
% is vanishing and only the enabled immediate events of the highest firing
% priority may fire (a larger firingprio is more urgent); otherwise every
% enabled TIMED event may fire.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

m = m(:);
en = all(net.Pre <= m, 1) & ~any(net.Inh <= m, 1);
imm = en & net.immediate;
if any(imm)
    f = imm & (net.prio == max(net.prio(imm)));
else
    f = en;
end
end
