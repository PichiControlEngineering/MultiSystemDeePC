function [accelStruct, varargout] = minimumJerkTrajectory(timePoints, posPoints, plot_on)
    % minimumJerkTrajectory(timePoints, posPoints)
    % Computes and plots minimum jerk trajectory through waypoints.
    % Also returns a structure usable in Simulink's "From Workspace" block.
    %
    % Output:
    % - accelStruct: struct with time and acceleration values
    
    if length(timePoints) ~= length(posPoints)
        error('Time and position vectors must be the same length.');
    elseif length(timePoints) < 3
        error('At least 3 points are required.');
    end
    
    if ~exist("plot_on","var")
        plot_on = 0;
    end
    timeRes = 1e-3;  % resolution
    t_full = [];
    x_full = [];
    v_full = [];
    a_full = [];

    for i = 1:length(timePoints)-1
        t0 = timePoints(i);
        tf = timePoints(i+1);
        p0 = posPoints(i);
        pf = posPoints(i+1);
        v0 = 0; vf = 0;
        a0 = 0; af = 0;

        t = t0:timeRes:tf-timeRes;
        tau = (t - t0) / (tf - t0);
        T = tf - t0;

        a = p0;
        b = v0*T;
        c = 0.5*a0*T^2;
        d = 10*(pf - p0) - 6*v0*T - 1.5*a0*T^2 - 4*vf*T - 0.5*af*T^2;
        e = -15*(pf - p0) + 8*v0*T + 1.5*a0*T^2 + 7*vf*T + af*T^2;
        f = 6*(pf - p0) - 3*v0*T - 0.5*a0*T^2 - 3*vf*T - 0.5*af*T^2;

        x = a + b*tau + c*tau.^2 + d*tau.^3 + e*tau.^4 + f*tau.^5;
        v = (b + 2*c*tau + 3*d*tau.^2 + 4*e*tau.^3 + 5*f*tau.^4) / T;
        acc = (2*c + 6*d*tau + 12*e*tau.^2 + 20*f*tau.^3) / T^2;

        t_full = [t_full, t];
        x_full = [x_full, x];
        v_full = [v_full, v];
        a_full = [a_full, acc];
    end
    
    if plot_on == 1
    % Plot results
    figure;
    subplot(3,1,1);
    plot(t_full, x_full, 'b', 'LineWidth', 2); grid on;
    title('Minimum Jerk Position Profile'); ylabel('Position');

    subplot(3,1,2);
    plot(t_full, v_full, 'r', 'LineWidth', 2); grid on;
    title('Velocity Profile'); ylabel('Velocity');

    subplot(3,1,3);
    plot(t_full, a_full, 'g', 'LineWidth', 2); grid on;
    title('Acceleration Profile'); ylabel('Acceleration');
    xlabel('Time');
    end
    
    % Create struct for Simulink
    accelStruct.time = t_full';
    accelStruct.signals.values = a_full';
    accelStruct.signals.dimensions = 1;

    % Create struct for Simulink
    velStruct.time = t_full';
    velStruct.signals.values = v_full';
    velStruct.signals.dimensions = 1;

    % Create struct for Simulink
    posStruct.time = t_full';
    posStruct.signals.values = x_full';
    posStruct.signals.dimensions = 1;
    

    if nargout ~= 1
        if nargout ~= 3
        error('This function requires either 1 output (acc_table), or 3 outputs (acc, vel, pos)')
        end
        varargout{1} = velStruct;
        varargout{2} = posStruct;
    end
end
