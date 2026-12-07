function [t, psi] = solve_unsteady(flow, Dr, beta, psi0, tspan, varargin)
%% Solve single unsteady Fokker-Planck equation:
%
%   db/dt = ( -Dr*L^2 - W + beta*SE ) b,   
%   b(t=t0) = b(t0), b_{0,0} = 1 / sqrt(4 pi)
%
% Input
%   flow:   FlowInterface object (transient flow)
%   Dr:     Rotational diffusion coefficient (1 for nondimensional Du)
%   beta:   Bretherton parameter
%   psi0:   Initial state in spectral space
%   tspan:  Output times (or [t0 tf] for all solver steps)
%
%   'RelTol' (1e-6), 'AbsTol' (1e-10): ode15s tolerances
%   'Lout'   ([]):  return only l <= Lout (e.g. 2 for Q, 4 for stress)
%
% Output
%   t:                               times (column)
%   psi:  numel(t) x idx(L0,L0,L0)  full-basis coefficients (or up to Lout)

    parser = inputParser;
    addParameter(parser, 'RelTol', 1e-6);
    addParameter(parser, 'AbsTol', 1e-10);
    addParameter(parser, 'Lout', []);
    parse(parser, varargin{:});
    opt = parser.Results;

    n0 = numel(psi0);
    Lmax0 = lmdx(n0);
    assert(idx(Lmax0,Lmax0,Lmax0) == n0 && mod(Lmax0, 2) == 0, 'solve_unsteady:psi0', ...
        'psi0 must be a full-basis vector of length idx(L,L,L).');
    assert(Lmax0 <= flow.Lmax, 'solve_unsteady:Lmax', ...
        'psi0 has L = %d, but flow only provides Lmax = %d.', Lmax0, flow.Lmax);
    flow = flow.truncate(Lmax0);

    J = setdiff(1:n0, flow.I);
    assert(norm(psi0(J)) <= 1e-12*norm(psi0), 'solve_unsteady:notPlanar', ...
        'psi0 is not quasi-planar: use the 3x3 velocity gradient.');

    f = @(t, y) flow.apply(t, y, Dr, beta);
    if flow.isConstant
        jac = flow.jacobian(0, Dr, beta);
    else
        jac = @(t, y) flow.jacobian(t, Dr, beta);
    end
    opts = odeset('Jacobian', jac, ...
                  'RelTol', opt.RelTol, ...
                  'AbsTol', opt.AbsTol);

    % Implicit method to handle stiffness from exponentials
    [t, y] = ode15s(f, tspan, psi0(flow.I), opts);

    psi = to_full_basis(y, flow.I, n0);
    if ~isempty(opt.Lout)
        psi = psi(:, 1:idx(opt.Lout, opt.Lout, opt.Lout));
    end
end