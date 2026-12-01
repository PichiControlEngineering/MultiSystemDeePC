function y = squarewave(x, duty)
%SQUAREWAVE Generate a square wave.
%
%   y = squarewave(x)
%       Generates a 50% duty cycle square wave with period 2*pi.
%
%   y = squarewave(x, duty)
%       Generates a square wave with duty cycle in percent (0–100).
%
%   Inputs:
%       x    - Input values (radians). Can be scalar, vector, or matrix.
%       duty - Duty cycle percentage (default = 50)
%
%   Output:
%       y    - Square wave output (-1 or +1), same size as x

    if nargin < 2
        duty = 50; % Default duty cycle
    end

    % Wrap x to one period [0, 2*pi)
    x_mod = mod(x, 2*pi);

    % Compute threshold based on duty cycle
    threshold = duty/100 * 2*pi;

    % Preallocate output
    y = -ones(size(x));

    % Assign +1 where within duty cycle portion
    y(x_mod < threshold) = 1;

end
