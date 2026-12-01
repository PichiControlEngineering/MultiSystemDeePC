function [U1, U2, S1, S2, V1, V2] = splitSVD(A, last_svd, varargin)
    % Split the SVD into 2 parts: a noise-free and a noise-based part.
    % Using varargin = "tol", you can split the svd for a specific
    % tolerance value

    [U, S, V] = svd(A);
    tol_u = last_svd >= 1:size(S,1);
    tol_v = last_svd >= 1:size(S,2);

    if ~isempty(varargin)
        if strcmpi(varargin{1}, "tol")
            tol_u = diag(S) > last_svd;
            tol_v = diag(S) > last_svd;
        end
    end
    
    U1 = U(:,tol_u); V1 = V(:,tol_v); S1 = S(tol_u,tol_v);
    U2 = U(:,~tol_u); V2 = V(:,~tol_v); S2 = S(~tol_u,~tol_v);
end