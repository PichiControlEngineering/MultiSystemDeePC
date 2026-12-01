function matrixStruct = SaveControllerData(HankelMat,T_ini, N, Q,R,Ts,Ts_ctrl, qp_opt, u_bounds, y_bounds, IOscale, U_diff)
    %This function creates the optimization parameters used in the DeePCcontroller function
    %Mainly used for clarity
    % Extract submatrices from H_sum

    nu = 1; ny = 1; %we assume a SISO setting
    width = size(HankelMat,2);

    if length(R) == 2
        R_dU = R(2);
        R = R(1);
    else
        R_dU = 0;
    end

    if ~exist("Ts","var")
        Ts = 1;
    end
    if ~exist("Ts_ctrl","var") 
        Ts_ctrl = Ts;
    end

    if ~exist('qp_opt', "var") && ~isempty("qp_opt")
        qp_opt = optimoptions("quadprog", "MaxIterations", 1e4,"ConstraintTolerance", 1e-10, 'Display','off');
    end

    if ~exist('u_bounds', "var") || isempty(u_bounds) || all(u_bounds == 0)
        u_bounds = [0, 0];
    end

    if ~exist('y_bounds', "var") || isempty(y_bounds) || all(y_bounds == 0)
        y_bounds = [0, 0];
    end
    
    if ~exist('IOscale', "var") || isempty(y_bounds)
        IOscale = [1 1];
    end

    
    T_ini_rel = round(T_ini/Ts_ctrl); % Relative T_ini (amount of indices)
    N_rel = round(N/Ts_ctrl);         % Relative N
    
    U_p = HankelMat(1:(T_ini_rel * nu), 1:width);
    Y_p = HankelMat((T_ini_rel * nu + 1):(T_ini_rel * (nu+ny)), 1:width);
    U_f = HankelMat((T_ini_rel * (nu + ny) + 1):((T_ini_rel + N_rel) * nu + T_ini_rel * ny), 1:width);
    Y_f = HankelMat((T_ini_rel + N_rel) * nu + T_ini_rel * ny + 1:end, 1:width);
    
    if ~exist('U_diff', "var") || isempty(U_diff) || length(R) > 1
        U_diff = [U_f(1:N_rel-1,:) - U_f(2:N_rel,:); zeros(1, size(U_f,2))];
    else
        U_diff = zeros(size(U_f));
    end

    %constructing quadratic problem matrices
    Hessian = (Y_f' * Y_f * Q) + (U_f' * U_f * R);
    % f_pre_r = - 2 * Q * Y_f;
    f_pre_r = - 2 * Q * Y_f;

    % Equality constraints
    H_p = [U_p; Y_p];
    
    matrixStruct = struct('H',Hessian,'f',f_pre_r,'H_p',H_p,'U_f',U_f,'Y_f',Y_f,...
        'Q',Q,'R',R, 'R_dU', R_dU, 'Ts', Ts, 'qp_opt', qp_opt, 'T_ini', T_ini, 'N', N, ...
        'u_bounds', u_bounds, 'y_bounds', y_bounds, 'IOscale', IOscale, 'U_diff', U_diff);
end