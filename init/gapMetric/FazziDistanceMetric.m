function dist = FazziDistanceMetric(w1, w2, L, lag)
% BEHAVIORAL_DISTANCE_SISO Computes the behavioral distance between two SISO
% systems given observed trajectories, using principal angles (Fazzi & Markovsky 2023).

    [T1, q1] = size(w1);
    [T2, q2] = size(w2);
    assert(q1 == 2 && q2 == 2, 'Trajectories must be T x 2 (columns: [u, y]) for SISO.');
    
    if nargin < 4 || isempty(lag)
        lag = 2;
    end
    if nargin < 3 || isempty(L)
        L = floor(min(T1, T2) / 2);
    end

    %% Step 1: Extract kernel representations via left null space of Hankel matrices
    H1 = blkhank(w1, lag + 1, T1 - lag);  
    H2 = blkhank(w2, lag + 1, T2 - lag);

    % Use SVD instead of `null()` to handle noise
    % The approximate left nullspace corresponds to the smallest singular value.
    [U1, ~, ~] = svd(H1, 'econ');
    R1 = U1(:, end)'; 
    
    [U2, ~, ~] = svd(H2, 'econ');
    R2 = U2(:, end)'; 

    %% Step 2: Build transposed Toeplitz matrices TL(R)^T
    TL1_T = build_toeplitz_T(R1, lag, L, q1);
    TL2_T = build_toeplitz_T(R2, lag, L, q2);

    %% Steps 3-5: Principal angles via thin QR + SVD 
    [Q1, ~] = qr(TL1_T, "econ");
    [Q2, ~] = qr(TL2_T, "econ");

    sigma = svd(Q1' * Q2);
    sigma = min(sigma, 1);  % clamp numerical noise above 1
    theta = acos(sigma);
    dist  = norm(theta, 2);
end


function TL_T = build_toeplitz_T(R, lag, L, q)
% Builds the TRANSPOSE of the generalized Toeplitz matrix TL(R) from Lemma 2.
%
% R has size p x q*(lag+1), where coefficients are interleaved as:
%   R = [R0, R1, ..., R_ell],  each Ri is p x q
%
% TL(R) has size (L-lag)*p x L*q
% TL(R)^T has size L*q x (L-lag)*p

    p        = size(R, 1);
    num_rows = (L - lag) * p;
    num_cols = L * q;

    TL = zeros(num_rows, num_cols);

    % Extract p x q coefficient blocks R0, R1, ..., R_ell from R
    R_blocks = cell(lag + 1, 1);
    for k = 0:lag
        R_blocks{k+1} = R(:, k*q + 1 : (k+1)*q);
    end

    % Fill TL block by block (each block row is p rows, each block col is q cols)
    for i = 1:L - lag
        row_idx = (i-1)*p + 1 : i*p;
        for k = 0:lag
            col_idx = (i+k-1)*q + 1 : (i+k)*q;
            TL(row_idx, col_idx) = R_blocks{k+1};
        end
    end

    TL_T = TL';
end


function H = blkhank(w, s, cols)
% BLKHANK Build a block-Hankel matrix from a multi-variable trajectory w.
%
% INPUTS:
%   w    - T x q trajectory matrix
%   s    - number of block rows
%   cols - number of columns
%
% OUTPUT:
%   H    - (q*s) x cols block-Hankel matrix
%
% Each column j stacks w(j), w(j+1), ..., w(j+s-1) vertically.

    [~, q] = size(w);
    H = zeros(q * s, cols);

    for j = 1:cols
        for i = 1:s
            row_idx = (i-1)*q + 1 : i*q;
            H(row_idx, j) = w(j + i - 1, :)';
        end
    end
end