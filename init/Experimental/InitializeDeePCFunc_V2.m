%% RUN THIS SCRIPT BEFORE RUNNING "DeePCSimulation.slx"
function [DataStruct, varargout] = InitializeDeePCFunc_V2(Pato_List, Ts_ctrl_sl, l, Q, R, IOscale, fedOrReg, t_points, p_points, epsilon, SNR_artificial)
    disp('Loading initial information for the controller...')
    [dataPath] = convertCharsToStrings(findFolder("Section 9 - Experimental Results"));
        
    if ~exist("t_points",'var') || ~exist("p_points", "var")
        t_points = [0, 1];
        p_points = [0, 0];
    end
    
    if ~exist("epsilon", "var")
        epsilon = 8e-3;
    elseif isempty(epsilon)
        epsilon = 8e-3; % Default value for epsilon if not provided
    end

    if ~exist("SNR_artificial", "var")
        SNR_artificial = "None";
    end

    if nargout>1
    [~, ~, pos_table] = minimumJerkTrajectory(t_points, p_points,0);
    varargout{1} = pos_table; %acc_table;
    end

    %% MODEL PARAMETERS   
    T_ini = l*Ts_ctrl_sl;
    rho = l*Ts_ctrl_sl;
    N = l*Ts_ctrl_sl;
    T = 3*(rho+N);
    
    u_bounds = []; 
    y_bounds = [];
    
    %% Prompt the user: Does the Federated or regular algorithm have to be used?
    if isempty(fedOrReg)
    answer = questdlg('Do you want to use the Regular or Federated algorithm to generate Hankels?', ...
                      ['DeePC Type selection, Pato #', num2str(Pato_List(1))], ...
                      'Federated', 'Regular', 'Regular');  % Default is 'No'
    elseif strcmpi(fedOrReg, "federated") || strcmpi(fedOrReg, "fed")
        answer = 'Federated';
    elseif strcmpi(fedOrReg, "regular") || strcmpi(fedOrReg, "reg") || isscalar(Pato_List)
        answer = 'Regular';
    elseif strcmpi(fedOrReg, "federated Gap") || strcmpi(fedOrReg, "fedgap")
        answer = 'FedGap';
    else
        error("no valid option given for fedOrReg, supply either 'fed', 'reg', 'FedGap' or leave empty!")
    end
    
    % Handle response
    if strcmp(answer, 'Regular')
        % Code to run if user selects No
        disp('Generating Regular Hankel');
        Pato_List = Pato_List(1);
    elseif strcmp(answer, 'Federated')
        % Handle case where dialog is closed without a choice
        disp('Generating Federated Hankel matrices');
    end
    
    %% Generate Hankels Before running algorithm
    y_d_list = zeros(length(Pato_List),1000); % Only outputs vary, so these are put in a list
    for i = 1:length(Pato_List)

        load(dataPath + "\Experiment Data\" + num2str(Pato_List(i)) + "\PatoResp2_" + num2str(1/Ts_ctrl_sl) + "Hz.mat", 'data')
       % Get signal names
        signalNames = data.getElementNames;
        idx_u   = find(strcmp(signalNames, 'u'));
        idx_y   = find(strcmp(signalNames, 'y1'));

        y_dat = addNoise([data{idx_y}.Values.Data], SNR_artificial); % Possibillity of adding artificial noise. Off by default
        y_d_list(i,:) = y_dat(1:Ts_ctrl_sl/1e-3:4000)';
        if i == 1
            u_dat = [data{idx_u}.Values.Data];
            u_d = u_dat(1:Ts_ctrl_sl/1e-3:4000)';
        end
    end
    
    if strcmp(answer, 'Regular')
        % The regular procedure
        y_d = y_d_list;

    elseif strcmp(answer, 'Federated')
        % The Federated DeePC procedure
        y_d = mean(y_d_list,1);

    elseif strcmp(answer, 'FedGap')
        KGap = zeros(length(Pato_List),1);
        y_d_NOM = y_d_list(1,:);
        for i = 1:length(Pato_List)
            KGap(i) = KoeningsGap([u_d; y_d_list(i,:)], [u_d; y_d_NOM], 50, 50);
        end

        weights = 1./(KGap+epsilon); % Best weight now is 8e-2
        % weights = (KGap+0.1);
        weights = weights ./ sum(weights);
        y_d = weights'*y_d_list;  
        disp("used weights are: "+ weights)
    end
    
    % To retain feasibility in the IO scale, we want the norm of u to be of the same order
    if strcmpi(IOscale, 'norm')
        IOscale = [norm(u_d), norm(y_d)];
    end
    u_d_s = u_d(1:int16(T/4e-3)) ./ IOscale(1);
    y_d_s = y_d(1:int16(T/4e-3)) ./  IOscale(2);
    
    [U_p, Y_p, U_f, Y_f] = traj2Hankel([u_d_s; y_d_s], T_ini/Ts_ctrl_sl, N/Ts_ctrl_sl);
    DataStruct = SaveControllerData([U_p; Y_p; U_f; Y_f], T_ini, N, Q, R, 1e-3, Ts_ctrl_sl, [], u_bounds, y_bounds, IOscale);
    
    % Add the dU Cost penalization before controller construction
    if any(size(R) > 1) % If R is given as a 2x1, it will be interpreted as ([R, ΔR])
        U_diff = [U_f(1:l-1,:) - U_f(2:l,:); zeros(1, size(U_p,2))];
        H_pre_Du = DataStruct.H;
        DataStruct.H = H_pre_Du + R(2).*(U_diff'*U_diff);
    end
    % Turn of qp_opt (it bugs out in SL-realtime
    DataStruct.qp_opt = 0;    
    disp('Controller info loaded, compiling SL model...')
end
%==========================================================================================================================
% Gets the folder one level up.  If startingFolder is a filename with an extension it gets the containing folder and the child folder is null.
% Returns null for both if the folder does not exist, and it's not a filename either.
function [parentFolder, childFolder] = GetParentFolder(startingFolder)
parentFolder = []; % Initialize
childFolder = []; 
try
	if isfolder(startingFolder)
		[parentFolder, childFolder, ext] = fileparts(startingFolder);
		% Need to append extension for rare cases where deepest folder has a dot in the name.
		childFolder = [childFolder, ext];
	elseif isfile(startingFolder)
		% It's a filename, not a folder.  Need to change otherwise childFolder will be returned as the base file name.
		[parentFolder, childFolder, ext] = fileparts(startingFolder);
		childFolder = []; % No child folder since it's a filename, not a folder name.
	end
catch ME
	message = sprintf('Error in GetParentFolder():\n%s', ME.message);
	uiwait(msgbox(message));
end
return; % from GetParentFolder
end