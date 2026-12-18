%{ @file qbd_bmapbmap1.m
 %  @brief Computes QBD blocks for a BMAP/BMAP/1 queue
 %
 %  @author LINE Development Team
%}

%{
 % @brief Constructs QBD blocks for batch arrival/service queue
 %
 % @details
 % Computes the level transition blocks of a BMAP/MAP/1 queue: batch
 % arrivals, and a MAP service process with single departures (A_1 uses D1s
 % with no batch-size law, despite the name). A batch of size b raises the
 % level by b, so the chain is of M/G/1 type, with one up-block per batch size.
 %
 % @par Syntax:
 % @code
 % [A0, A_1, A1, B0, B1, A0bar] = qbd_bmapbmap1(MAPa, pbatcha, MAPs)
 % @endcode
 %
 % @par Parameters:
 % <table>
 % <tr><th>Name<th>Description
 % <tr><td>MAPa<td>Arrival process (MAP)
 % <tr><td>pbatcha<td>Probability distribution of batch sizes
 % <tr><td>MAPs<td>Service process (MAP)
 % </table>
 %
 % @par Returns:
 % <table>
 % <tr><th>Name<th>Description
 % <tr><td>A0<td>Local block D0a (+) D0s (no event)
 % <tr><td>A_1<td>Downward block I (x) D1s (service completion)
 % <tr><td>A1<td>Cell array, A1{b} = (D1a*pbatcha(b)) (x) I (batch of size b)
 % <tr><td>B0<td>Level-zero local block kron(D0a, I), as in qbd_mapmap1 (equal to A0bar)
 % <tr><td>B1<td>Cell array of level-zero up-blocks, equal to A1
 % <tr><td>A0bar<td>kron(D0a, I), the level-zero block used by qbd_mapmap1
 % </table>
%}
function [A0, A_1, A1, B0, B1, A0bar] = qbd_bmapbmap1(MAPa, pbatcha, MAPs)
na = length(MAPa{1});
ns = length(MAPs{1});
maxbatch = length(pbatcha);

for b=1:maxbatch
    A1{b} = kron(MAPa{2}*pbatcha(b),eye(ns));
end
A0 = krons(MAPa{1},MAPs{1});
A_1 = kron(eye(na),MAPs{2});
A0bar = kron(MAPa{1},eye(ns));
% Kronecker PRODUCT, as qbd_mapmap1's boundary block: with no job in service
% only the arrival phase moves, so every level-zero row of [B0, B1{:}] sums to 0
% (the Kronecker SUM krons used until 2026-12-05 added a spurious +1 per row).
B0 = kron(MAPa{1},eye(ns));
for b=1:maxbatch
    B1{b} = kron(MAPa{2}*pbatcha(b),eye(ns));
end

% first few levels of Q matrix
%Z = 0*B0;
%Q=[B0,cell2mat(B1),Z,Z,Z;
% A_1,A0,cell2mat(A1),Z,Z;
% Z,A_1,A0,cell2mat(A1),Z;
% Z,Z,A_1,A0,cell2mat(A1)];

end
