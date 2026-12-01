function [Phi, Gamma] = PredictMat(N,A,B,C, D)
%outputs a Nx1 cell Phi, and a NxN cell Gamma, corresponding to the prediction matrices of the system A,B
% Construct a time-varying A and B matrix

if ~exist("C", "var")
    C = 1;
    zeros_size = size(B);
else
    zeros_size = 1;
end

if ~exist("D","var")
    D = 0;
end
% constructing Gamma
    for i = 1:N
        Phi{i,1} = C*A^i; % constructing the phi matrix    
        for j = 1:N
            if j - i > 0
            Gamma{i,j} = zeros(zeros_size)';
            else
            Gamma{i,j} = C*A^(i-j)*B;
            end
        end
    end 
    Phi = cell2mat(Phi);  
    Gamma = cell2mat(Gamma) + D.*eye(N);

end