function [L11, L21, L22, L31, L32, L33, Q1, Q2, Q3] = splitLQ(X, T_ini, N)
    [L_decomp, Q_decomp] = LQdecomp(X);
    l_1 = 2*T_ini; l_2 = l_1 + N;
    
    %%%%%%%%%%%%%
    L11 = L_decomp(1:l_1,1:l_1);
    L21 = L_decomp(l_1+1:l_2, 1:l_1); L22 = L_decomp(l_1+1:l_2, l_1+1:l_2);
    L31 = L_decomp(l_2+1:end, 1:l_1); L32 = L_decomp(l_2+1:end, l_1+1:l_2); L33 = L_decomp(l_2+1:end, l_2+1:end);

    Q1 = Q_decomp(1:l_1,:); Q2 = Q_decomp(l_1+1:l_2,:); Q3 = Q_decomp(l_2+1:end,:); 
end

function [L,Q] = LQdecomp(X)
% Computes the LQ decomposition of a matrix
[U, R] = qr(X', 0);
L = R'; Q = U';
end
