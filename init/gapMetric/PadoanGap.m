function gap_metric = PadoanGap(w1, w2, l)
% % Padoan gap metric
svd_split_val = l;
if size(w1,2) ~= size(w1, 2)
    error('Trajectories must be equal length')
end
if 2*l > size(w1,2) - l + 1
    warning("The matrix must be wider than it is tall, decrease l to max: " + floor(size(w1,2)+1/3))
end
[U1_tilde, ~, ~, ~, ~, ~] = splitSVD(traj2Hankel(w1, l), svd_split_val);
[U1, U_2, ~, ~, ~, ~] = splitSVD(traj2Hankel(w2, l), svd_split_val);

% gap_metric = norm(U1*U1' - U1_tilde*U1_tilde');
gap_metric = norm(U1_tilde'*U_2);

end