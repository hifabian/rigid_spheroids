function result = fp_steady(Du0, Dr, beta, varargin)
%% Steady Fokker-Planck solver for rod suspensions.
%
%   result = fp_steady(Du0, Dr, beta)                     monodisperse
%   result = fp_steady(Du0, Dr, beta, 'weights', weights) polydisperse
%   result = fp_steady(..., 'rates', rates)               rate sweep
%   result = fp_steady(..., 'psi', true)                  for initial state
%
% For one or several rates, `Du = rate * Du0`.
% Order matrix Q is stored as `Q = [qx2, qy2, qz2, qxqy, qyqz, qzqx]`.
%
% Input
%   Du0:    Velocity gradient (Du(i,j) = du_j/dx_i), 2x2 (xz) or 3x3
%   Dr:     Rotational diffusion coefficient(s), scalar or one per node
%   beta:   Bretherton parameter(s), scalar or one per node
%
%   'weights'   (required if numel(Dr) > 1): quadrature weights (sum 1)
%   'rates'     (default 1):        Multipliers of Du0
%   'psi'       (default false):    Return the coefficient vectors
%   'Lout'      (default []):       With 'psi': keep only l <= Lout (e.g. 2
%                                   for Q, 4 for stress); Q is always
%                                   computed from the full solution. Do not
%                                   use for initial states of fp_unsteady,
%                                   which run at the L of psi.
%   'Lmax'      (default 2048):     Set smaller if not adaptive
%   'Ladaptive' (default true),     Passed on to solve_steady
%   'Lstart'    (default 16),       ...
%   'threshold' (default 1e-6):     ...
%   'store'     (default true):     Passed on to build_operators 
%   'verbose'   (default false)
%
% Output
%   result.Q:          n_rates x 6           weighted average of Q
%   result.Qrod:       n_rates x n_rods x 6  per rod
%   result.Pe:         n_rates x n_rods      rate_i / Dr_j
%   result.L:          n_rates x n_rods      Lused per solve
%   result.converged:  n_rates x n_rods
%   result.psi:        n_rates x n_rods cell (only if 'psi', true), each
%                      idx(L,L,L) x 1 with L = min(Lout, Lused)
%   result.input:      Du0, Dr, beta, rates, weights, Lout

    parser = inputParser;
    addParameter(parser,   'weights', []);
    addParameter(parser,     'rates', 1);
    addParameter(parser,       'psi', false);
    addParameter(parser,      'Lout', []);
    addParameter(parser,      'Lmax', 2048);
    addParameter(parser, 'Ladaptive', true);
    addParameter(parser,    'Lstart', 16);
    addParameter(parser, 'threshold', 1e-6);
    addParameter(parser,     'store', true);
    addParameter(parser,   'verbose', false);

    parse(parser, varargin{:});
    opt = parser.Results;

    % Input validation (assert)
    assert(isnumeric(Du0), 'fp_steady:Du0', ...
        'Du0 must be a constant gradient; use fp_unsteady for Du(t).');
    nrod = numel(Dr);
    assert(nrod >= 1 && all(Dr(:) > 0 & isfinite(Dr(:))), 'fp_steady:Dr', ...
        'Dr must be positive and finite.');
    if isscalar(beta), beta = repmat(beta, 1, nrod); end
    assert(numel(beta) == nrod, 'fp_steady:beta', ...
        'beta must be scalar or have one entry per node (%d).', nrod);
    if isempty(opt.weights)
        assert(nrod == 1, 'fp_steady:weights', ...
            'Quadrature weights are required for %d nodes.', nrod);
        w = 1;
    else
        w = opt.weights;
        assert(numel(w) == nrod, 'fp_steady:weights', ...
            'weights has %d weights for %d nodes.', numel(w), nrod);
        assert(abs(sum(w) - 1) < 1e-10, 'fp_steady:weights', ...
            'Quadrature weights must sum to 1 (sum = %g).', sum(w));
    end
    rates = opt.rates(:).';
    assert(all(isfinite(rates)), 'fp_steady:rates', ...
        'rates must be finite.');
    if ~isempty(opt.Lout)
        assert(isscalar(opt.Lout) && mod(opt.Lout, 2) == 0 && opt.Lout >= 0, ...
            'fp_steady:Lout', 'Lout must be an even, non-negative scalar.');
    end

    % Operators
    ops = build_operators(opt.Lmax, ...
        'store', opt.store, 'verbose', opt.verbose);
    flow = FlowInterface(Du0, ops);
    solver_opt = {'Lmax', opt.Lmax, 'Ladaptive', opt.Ladaptive, ...
                  'threshold', opt.threshold};

    % Solve
    nrate = numel(rates);
    [~, order] = sort(abs(rates));
    Qrod = zeros(nrate, nrod, 6);
    Lused = zeros(nrate, nrod);
    conv = false(nrate, nrod);
    if opt.psi, psi_all = cell(nrate, nrod); end

    for j = 1:nrod
        Lstart = opt.Lstart;
        for i = order
            flow.rate = rates(i);
            [psi, info] = solve_steady(flow, Dr(j), beta(j), ...
                                       solver_opt{:}, ...
                                       'Lstart', Lstart);
            Qrod(i,j,:) = order_matrix(psi);
            Lused(i,j) = info.Lused;
            conv(i,j) = info.converged;
            if opt.psi
                if ~isempty(opt.Lout) && opt.Lout < info.Lused
                    psi = psi(1:idx(opt.Lout, opt.Lout, opt.Lout));
                end
                psi_all{i,j} = psi;
            end
            Lstart = max(16, 2*floor(info.Lused/4));
            if opt.verbose
                fprintf('rod %d/%d, rate %g (Pe = %g): L = %d\n', ...
                    j, nrod, rates(i), rates(i)/Dr(j), info.Lused);
            end
        end
    end

    % Output
    result = struct();
    result.Q = reshape(sum(Qrod .* reshape(w, 1, nrod), 2), nrate, 6);
    result.Qrod = Qrod;
    result.Pe = rates(:)./Dr(:).';
    result.L = Lused;
    result.converged = conv;
    if opt.psi, result.psi = psi_all; end
    result.input = struct('Du0', Du0, 'Dr', Dr, 'beta', beta, ...
                          'rates', rates, 'weights', w, 'Lout', opt.Lout);
end