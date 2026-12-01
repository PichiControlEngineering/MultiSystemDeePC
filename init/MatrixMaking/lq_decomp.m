function [L,Q] = lq_decomp(X)
% Computes the LQ decomposition of a matrix
[U, R] = qr(X', 0);
L = R'; Q = U';
end