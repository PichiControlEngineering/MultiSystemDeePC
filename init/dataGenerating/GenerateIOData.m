function varargout = GenerateIOData(sys_list, T, x_init, u_in)
    %% Generate the federated (and regular) datasets 
    
    % Defining inputs
    N_systems = length(sys_list);
    y_d_list = zeros(N_systems, T);

    if ~exist('u_in', 'var')
        u_randomSignal = randn(1,T);
        u_d_list = repmat(u_randomSignal, [size(sys_list,1),1]);
    else
        u_d_list = u_in;
    end

    if ~exist('x_init', 'var')
        x_init = zeros(size(sys_list{1}.B));
    elseif x_init ~= zeros(size(sys_list{1}.B))
        warning("For generating your federated dataset, you HAVE to set x_init to zeros, you might want to reconsider...")
    end
   
    for i_sys = 1:N_systems
        u_in = @(x, u, t) u_d_list(i_sys, round(t));

        system_i = sys_list{i_sys};
        A_i = system_i.A; B_i = system_i.B; C_i = system_i.C;
        [x_d, u_d] = stepStates(x_init, T, A_i, B_i, 1, 0, u_in);
        y_d_list(i_sys,:) = C_i*x_d;
        u_d_list(i_sys,:) = u_d;
    end

    % Handle variable outputs
    if nargout == 1
        varargout{1} = y_d_list;
    elseif nargout == 2
        varargout{1} = y_d_list;
        varargout{2} = u_d_list;
    else
        error('Usage: y = GenerateIOData(...), or [y,u] = GenerateIOData(...)');
    end
end
