function MMAPr=mmap_timereverse(MMAP)
% the stationary phase law of the background chain D0 + D1, D1 = MMAP{2} being
% the aggregate of the marked blocks (map_prob; the JAR and Python use map_piq)
piq=map_prob({MMAP{1},MMAP{2}});
D=diag(piq);
for k=1:length(MMAP)
    MMAPr{k}=inv(D)*MMAP{k}'*D;
end
end
