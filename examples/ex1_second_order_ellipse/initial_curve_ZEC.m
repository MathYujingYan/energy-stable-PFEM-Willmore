
function X0 = initial_curve_ZEC(N,shape)
% Initial closed curve, counter-clockwise.
theta = 2*pi*(0:N-1)'/N;
switch lower(shape)
    case {'ellipse','ellips'}
        % x^2/2 + y^2 = 1
        X0 = [sqrt(2)*cos(theta), sin(theta)];
    case {'ellipse2'}
        X0 = [sqrt(4)*cos(theta),1*sin(theta)];
        
    case {'3fold','threefold','3-fold'}
        r = 1 + (1/15)*cos(3*theta);
        X0 = [r.*cos(theta), r.*sin(theta)];
    otherwise
        error('Unknown shape. Use ''ellipse'' or ''3fold''.');
end
end
