function delta_K = KoeningsGap(H1_or_w1, H2_or_w2, T_ini_rel, N_rel, svd_trunc_val)
% Implementation of the data-driven gap metric as described by Koenings
% H1: Hankel matrix of the first system (use traj2hankel.m for this)
% H2: Hankel matrix of the second system
% T_ini, N: initialization, and prediction horizon

%This algorithm is capable of processing both trajectories (if given as w =[2, T] vector) 
H = cell(2,1); % Initialize hankels as empty cell
w_list = {H1_or_w1, H2_or_w2};
if all([[size(H1_or_w1,1), size(H2_or_w2,1)] == 2, [size(H1_or_w1,2), size(H2_or_w2,2)] > 1,] )
    for i = 1:2
    [U_p, Y_p, U_f, Y_f]  = traj2Hankel(w_list{i}, T_ini_rel, N_rel);
    H{i} = [U_p; Y_p; U_f; Y_f];
    end
else
    H{1} = H1_or_w1;
    H{2} = H2_or_w2;
end

% Set the truncation value for the svd
if ~exist("svd_trunc_val", 'var')
    svd_trunc_val = T_ini_rel;
elseif isempty(svd_trunc_val)
    svd_trunc_val = T_ini_rel;
end

% Compute the first LQ decomposition
[~, ~, L22_nom, ~, L32_nom, ~, ~, ~, ~] = splitLQ(H{1}, T_ini_rel, N_rel);
L_U_f_nom = L32_nom*pinv(L22_nom);
I_d_f_nom = [eye(size(L_U_f_nom,2)); L_U_f_nom]; 
[I_d_f_nom_norm, ~, ~, ~, ~, ~] = splitSVD(I_d_f_nom, svd_trunc_val);
% [I_d_f_nom_norm, ~, ~, ~, ~, ~] = splitSVD(I_d_f_nom, 0.1, "tol");

% Compute the second LQ decomposition
[~, ~, L22_tilde, ~, L32_tilde, ~, ~, ~, ~] = splitLQ(H{2},T_ini_rel, N_rel);
L_U_f_tilde = L32_tilde*pinv(L22_tilde);
I_d_f_tilde = [eye(size(L_U_f_tilde,2)); L_U_f_tilde];
[I_d_f_tilde_norm, ~, ~, ~, ~, ~] = splitSVD(I_d_f_tilde, svd_trunc_val);
% [I_d_f_tilde_norm, ~, ~, ~, ~, ~] = splitSVD(I_d_f_tilde, 0.1, "tol");

% Compute the gap metric
delta_1 = norm(I_d_f_nom_norm - I_d_f_tilde_norm*I_d_f_tilde_norm'*I_d_f_nom_norm);
delta_2 = norm(I_d_f_tilde_norm - I_d_f_nom_norm*I_d_f_nom_norm'*I_d_f_tilde_norm);
delta_K = max([delta_2,delta_1]);
disp(delta_K)
end