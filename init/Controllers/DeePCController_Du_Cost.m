function [u, y, g, quadprog_optval] = DeePCController_Du_Cost(y, u, t, T_ini, N, DataStruct, r, lambda_g, lambda_y, u_bounds, y_bounds, uInactive, Ts_ctrl)
% The DeePC controller employs an online optimization based on data from a
% "data-gathering" step. 
% rng('shuffle')

%optional inputs
if ~exist("r", "var")
r = @(t) 0;
end

if ~exist("lambda_g","var")
lambda_g = 0;
end

if ~exist("lambda_y","var")
lambda_y = [];
end

if ~exist("y_bounds","var")
    y_bounds = [];
end

if ~exist("u_bounds","var")
    u_bounds = [];
end

if exist("uInactive","var")
    if ~isempty(uInactive)
        if strcmpi(uInactive,'Fixed')
            rng(t)
        else
            error("set variable to uInactive 'PRBSinputs', or leave empty")
        end
    end
end

% Extract the data properties from H = createMatrices()
    f_pre_r = DataStruct.f;
    H_p = DataStruct.H_p;
    U_f = DataStruct.U_f;
    Y_f = DataStruct.Y_f;
    R_dU = DataStruct.R_dU;

    if isfield(DataStruct, 'Ts')
        Ts = DataStruct.Ts;
    else 
        Ts = 1;
    end
    if ~exist("Ts_ctrl", "var")
        Ts_ctrl = Ts;
    end
    H = DataStruct.H;
    
    l = size(U_f, 2);
    fs = round(1/Ts);
    if t < T_ini
        % Before DeePC is triggered
        u = 0;
        y = 0;
        g=zeros(l,1);
        quadprog_optval = NaN;
    else
        if exist("Ts_ctrl", "var")
            if mod(t, Ts_ctrl) ~= 0
                u = u(round(t/Ts)-1);
                y = 0;
                return
            end
        end
        % Constructing r matrix
        d_t = 0:Ts_ctrl:N-Ts_ctrl;
        r_mat = r(t+d_t)';

        f = (r_mat'*f_pre_r)';
        
        % Implement a special procedure on t = T_ini, where we append 1
        % zero to the l_ini vector
        if t == T_ini
            y_ini = [0, y(:, round((t-T_ini+Ts_ctrl:Ts_ctrl:t-Ts_ctrl).*fs))];
            u_ini = [0, u(:, round((t-T_ini+Ts_ctrl:Ts_ctrl:t-Ts_ctrl).*fs))];
        else
            %regular procedure
            y_ini = y(:, round((t-T_ini:Ts_ctrl:t-Ts_ctrl).*fs));
            u_ini = u(:, round((t-T_ini:Ts_ctrl:t-Ts_ctrl).*fs));
        end

        l_ini = [u_ini'; y_ini'];
        
        U_diff = [U_f(1:N-1,:) - U_f(2:N,:); zeros(1, l)];
        W = 2*(H + eye(size(H)).*lambda_g + R_dU.*U_diff'*U_diff);

        % OPTIONAL: ADD SAFETY CONSTRAINTS
        A_ineq = [];
        b_ineq = [];
        
        if ~isempty(u_bounds)
            A_ineq = [-U_f; U_f];
            b_ineq = repmat([-u_bounds(1); u_bounds(2)], round(N/Ts_ctrl), 1);
        end
        
        if ~isempty(y_bounds)
            A_ineq = [A_ineq; -Y_f; Y_f]; 
            b_ineq = [b_ineq; repmat([-y_bounds(1); y_bounds(2)], round(N/Ts_ctrl),1)];
        end

        %If the slack variable is given, define slack variable problem
        quadprogopts = DataStruct.qp_opt;
        if isempty(lambda_y)
            % Start regular optimalization
            [g,quadprog_optval,exitflag] = quadprog(W,f,A_ineq,b_ineq,H_p,l_ini,[],[],[],quadprogopts);
        else
            % QP with slack variable
            slack_var_mat = eye(round(T_ini/Ts_ctrl)).*lambda_y;
            W_slack = blkdiag(W,slack_var_mat);
            H_slack = [H_p, [zeros(size(H_p,1) - round(T_ini/Ts_ctrl), round(T_ini/Ts_ctrl)); eye(round(T_ini/Ts_ctrl))]];
            f_slack = [f; zeros(size(slack_var_mat,1),1)]; 
            A_ineq_slack = [A_ineq, zeros(size(A_ineq,1),size(slack_var_mat,1))];
            % Start slack variable optimalization
            [g_slack,quadprog_optval,exitflag] = quadprog(W_slack,f_slack,A_ineq_slack,b_ineq, H_slack,l_ini,[],[],[],quadprogopts);
            g = g_slack(1:end-round(T_ini/Ts_ctrl)); % Extract g
            slack_var = g_slack(end-round(T_ini/Ts_ctrl):end);
        end
        
        if exitflag ~= 1
            % g = W \ (H_p'*inv(H_p * inv(W) * H_p')*(l_ini + H_p / W * f)-f);
            % warning('Innacurate problem, impossible to draw conclusions')
            quadprog_optval = NaN;
        end

        % Predict control input and output
        u_predicted = U_f * g;
        u = u_predicted(1);

        y_predicted = Y_f * g;
        y = y_predicted(1);
    end
end 