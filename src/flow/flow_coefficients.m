function [w, d, planar] = flow_coefficients(Du)
% Flow coefficients 'w = curl(u)/2' and 'd' from strain rate.
% Uses Du(i,j) = du_j/dx_i convention, with either 2x2 (xz) or 3x3 input.
    [n, m] = size(Du);
    assert(n == m && (n==2||n==3), 'flow_coefficients:size', ...
        'Du must be 2x2 (xz) or 3x3.');
    planar = (n == 2);
    if planar, tmp = zeros(3,3); tmp([1 3], [1 3]) = Du; Du = tmp; end
    W = 0.5*(Du-Du');
    D = 0.5*(Du+Du')-trace(Du)/3*eye(3);
    w = [W(2,3), -W(1,3), W(1,2)];
    d = sqrt(pi/15)*[2*D(1,2), 2*D(2,3), sqrt(3)*D(3,3), ...
                     2*D(1,3), D(1,1)-D(2,2)];
end