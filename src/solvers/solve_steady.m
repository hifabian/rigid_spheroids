function [psi, info] = solve_steady(flow, Dr, beta, varargin)
%% Solve single steady Fokker-Planck equation:
%
%       0 = ( -Dr*L^2 - W + beta*SE ) b,   b_{0,0} = 1 / sqrt(4 pi)
%
% Input
%   flow:   FlowInterface object (constant flow)
%   Dr:     Rotational diffusion coefficient (1 for nondimensional Du)
%   beta:   Bretherton parameter
%
%   'Lmax'      (default flow.Lmax):  Maximum (even) l used
%   'Ladaptive' (default false):      Double l until the l=2 coefficients
%                                     change by less than 'threshold'
%   'Lstart'    (default 16):         Initial (even) l when adaptive
%   'threshold' (default 1e-6):       Relative change of l=2 coefficients
%
% Output
%   psi:    Full-basis coefficients, length idx(Lused, Lused, Lused)
%   info:   Struct with fields Lused, err (last relative change; NaN if
%           not adaptive), converged

    parser = inputParser;
    addParameter(parser, 'Lmax', flow.Lmax);
    addParameter(parser, 'Ladaptive', false);
    addParameter(parser, 'Lstart', 16);
    addParameter(parser, 'threshold', 1e-6);

    parse(parser, varargin{:});
    opt = parser.Results;

    assert(flow.isConstant, 'solve_steady:unsteadyFlow', ...
        'solve_steady needs a constant velocity gradient.');
    assert(mod(opt.Lmax, 2) == 0 && opt.Lmax >= 2 && opt.Lmax <= flow.Lmax, ...
        'solve_steady:Lmax', 'Lmax must be even, >= 2 and <= %d.', flow.Lmax);
    assert(mod(opt.Lstart, 2) == 0 && opt.Lstart >= 2, ...
        'solve_steady:Lstart', 'Lstart must be even and >= 2.');

    ndof = @(L) nnz(flow.L2 <= L*(L+1));
    nmax = ndof(opt.Lmax);
    k = 1:nmax;
    A = -Dr*spdiags(flow.L2,0,nmax,nmax) - flow.W(k,k) + beta*flow.SE(k,k);
    b00 = 1/sqrt(4*pi);
    l2 = find(flow.L2(k) == 6);  % l=2 terms
 
    if ~opt.Ladaptive
        L = opt.Lmax;
        b = solve_system(A, ndof(L), b00);
        err = NaN; converged = true;
    else
        L = min(opt.Lstart, opt.Lmax);
        b = solve_system(A, ndof(L), b00);
        err = Inf; converged = false;
        while L < opt.Lmax
            L = min(2*L, opt.Lmax);
            bref = b;
            b = solve_system(A, ndof(L), b00);
            err = norm(b(l2)-bref(l2));
            if err <= max(norm(b(l2))*opt.threshold, 1e-14)
                converged = true;
                break
            end
        end
        if ~converged
            warning('solve_steady:notConverged', ...
                'Threshold %g not reached at Lmax = %d (err = %g).', ...
                opt.threshold, L, err);
        end
        err = err/max(norm(b(l2)), realmin);
    end

    psi = to_full_basis(b, flow.I(1:numel(b)), idx(L,L,L));
    info = struct();
    info.Lused = L; info.err = err; info.converged = converged;

end

function b = solve_system(A, n, b00)
    b = [b00; -A(2:n,2:n) \ (A(2:n,1)*b00)];
end