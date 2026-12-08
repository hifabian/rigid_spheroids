function result = fp_unsteady(Du, res0, t, varargin)
%% Transient Fokker-Planck solver for rod suspensions.
%
% TODO: observables as an input (automatic, using psi_full)
%
% Lmax is, by default, taken from `res0.psi`, which may be too small if
% chosen adaptively for a weak flow. Either fix `Lmax` with `Ladaptive,
% false` in `fp_steady()` or set `Lmin`. The latter uses zero paddings.
%
% Input
%   Du:     Velocity gradient (Du(i,j) = du_j/dx_i), 2x2 (xz) or 3x3,
%           either constant or function of time
%   res0:   Initial state from fp_steady(..., 'psi', true, 'rates', 1)
%   t:      Output times
%
%   'RelTol' (1e-6), 'AbsTol' (1e-10): ode15s tolerances
%   'Lout'   ([]):              Return only l <= Lout (e.g. 2 for Q, 4 for stress)
%   'Lmin'   ([]):              Mininum Lmax, using zero paddings on input
%   'psi'    (default false):   Return the coefficient vectors
%   'store'     (default true): Passed on to build_operators
%   'verbose'   (default false)
%
% Output
%   result.t:        n_times x 1             times (column)
%   result.Q:        n_times x 6             weighted average of Q
%   result.Qrod:     n_times x n_rods x 6    per rod
%   result.Du:       n_times x n x n         where n = 2 or 3
%   result.L:        1 x n_rods              Lused per solve
%   result.psi:      1 x n_rods cell         (only if 'psi', true)
%   result.input:    Du, tspan, RelTol, AbsTol, Lout, L
%   <...>.initial:   res0.input

    parser = inputParser;
    addParameter(parser,  'RelTol', 1e-6);
    addParameter(parser,  'AbsTol', 1e-10);
    addParameter(parser,    'Lout', []);
    addParameter(parser,    'Lmin', []);
    addParameter(parser,     'psi', false);
    addParameter(parser,   'store', true);
    addParameter(parser, 'verbose', false);

    parse(parser, varargin{:});
    opt = parser.Results;

    % Input validation (assert)
    assert(numel(t) >= 3 && all(diff(t) > 0), 'fp_unsteady:t', ...
        't must contain at least 3 increasing output times.');
    assert(isfield(res0, 'psi') && ~isempty(res0.psi), 'fp_unsteady:res0', ...
        'res0 has no coefficients: call fp_steady(..., ''psi'', true).');
    assert(size(res0.psi, 1) == 1, 'fp_unsteady:res0', ...
        'res0 must come from a single rate (got %d).', size(res0.psi, 1));
    if ~isempty(opt.Lmin)
        assert(mod(opt.Lmin, 2) == 0 && opt.Lmin >= 0, 'fp_unsteady:Lmin', ...
            'Lmin must be even and non-negative.');
    end
    if ~isempty(opt.Lout)
        assert(mod(opt.Lout, 2) == 0 && opt.Lout >= 0, 'fp_unsteady:Lout', ...
            'Lout must be even and non-negative.');
    end

    t = t(:);
    Dr = res0.input.Dr(:).';
    beta = res0.input.beta(:).';
    nrod = numel(Dr);
    w = res0.input.weights(:);

    % Initial states
    psi0 = res0.psi(1, :);
    L = zeros(1, nrod);
    for j = 1:nrod
        n0 = numel(psi0{j});
        Lmax0 = lmdx(n0);
        L(j) = Lmax0;
        if ~isempty(opt.Lmin) && opt.Lmin > Lmax0
            L(j) = opt.Lmin;
            psi0{j} = [psi0{j}(:); zeros(idx(L(j), L(j), L(j)) - n0, 1)];
        end
    end

    % Operators
    ops = build_operators(max(L), ...
        'store', opt.store, 'verbose', opt.verbose);
    flow = FlowInterface(Du, ops);

    % Solve
    nt = numel(t);
    Qrod = zeros(nt, nrod, 6);
    if opt.psi, psi_all = cell(1, nrod); end
    for j = 1:nrod
        % L needed: 2 for Q, Lout (or everything) for returned psi
        if opt.psi && isempty(opt.Lout)
            lout = L(j);
        elseif opt.psi
            lout = min(max(opt.Lout, 2), L(j));
        else
            lout = min(2, L(j));
        end

        try
            [~, psi] = solve_unsteady(flow, Dr(j), beta(j), psi0{j}, t, ...
                'RelTol', opt.RelTol, 'AbsTol', opt.AbsTol, 'lout', lout);
        catch err
            id = err.identifier;
            if isempty(id), id = 'fp_unsteady:rod'; end
            ME = MException(id, 'Rod %d of %d: %s', j, nrod, err.message);
            throw(addCause(ME, err));
        end

        for k = 1:nt
            Qrod(k, j, :) = order_matrix(psi(k, :).');
        end

        if opt.psi
            if ~isempty(opt.Lout) && opt.Lout < lout
                psi = psi(:, 1:idx(opt.Lout, opt.Lout, opt.Lout));
            end
            psi_all{j} = psi;
        end
        if opt.verbose
            fprintf('rod %d/%d: L = %d, Dr = %g, beta = %g\n', ...
                j, nrod, L(j), Dr(j), beta(j));
        end
    end

    % Output
    if isnumeric(Du)
        Dut = repmat(reshape(Du, [1 size(Du)]), nt, 1, 1);
    else
        n = size(Du(t(1)), 1);
        Dut = zeros(nt, n, n);
        for k = 1:nt
            Dut(k, :, :) = Du(t(k));
        end
    end

    result = struct();
    result.t = t;
    result.Q = reshape(sum(Qrod .* reshape(w, 1, nrod), 2), nt, 6);
    result.Qrod = Qrod;
    result.Du = Dut;
    result.L = L;
    if opt.psi, result.psi = psi_all; end
    result.input = struct('Du', {Du}, 't', t, 'RelTol', opt.RelTol, ...
        'AbsTol', opt.AbsTol, 'Lout', opt.Lout, 'Lmin', opt.Lmin, 'L', L);
    result.input.initial = res0.input;
end