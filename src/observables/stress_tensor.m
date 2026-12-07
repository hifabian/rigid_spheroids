function S = stress_tensor(psi, Du, Pe, varargin)
% Particle stress of a dilute suspension of slender rods (Doi-Edwards form)
%
%   sigma_p / (n kT) = Ce * (<qq> - I/3) + Cv * Pe * <qqqq> : E
%
% with Ce = 3 (Brownian/elastic) and Cv = 1/2 (viscous, = n zeta_r/2 with
% zeta_r = kT/D_r). D_r only enters through Pe.
%
% Input
%   psi: n x min(15)       Spectral coefficients, one state per row (a
%                          vector is one state); only uses l <= 4.
%        or cell (...)     Cell of coefficient vectors (e.g. result.psi
%                          of fp_steady), each with at least 15 entries;
%                          lengths may differ.
%   Du:  2x2 or 3x3        Dimensionless velocity gradient, scaled by the
%                          same rate as Pe (only symmetric part matters).
%   Pe:  scalar or one per state
%                          Peclet number, Pe = rate(s) / D_r. For a cell
%                          psi, Pe is matched element-wise (column-major),
%                          so Pe may have the same size as the cell.
%
%   'Celastic'  (default 3):    Prefactor of the elastic term
%   'Cviscous'  (default 1/2):  Prefactor of the viscous term
%   'normalize' (default true): Divide moments by int(psi) = sqrt(4 pi) b00
%
% Output
%   S: n x 6 or (...) x 6   stress in units of 'nkT', where viscous
%                           contributions in 'nkT/D_r' follows as 'S/Pe'
%                           ([sxx, syy, szz, sxy, syz, szx]). A cell psi
%                           keeps its layout: an (a x 1) or (1 x a) cell
%                           gives a x 6, an (a x b) cell a x b x 6.

    parser = inputParser;
    addParameter(parser,  'Celastic', 3);
    addParameter(parser,  'Cviscous', 1/2);
    addParameter(parser, 'normalize', true);

    parse(parser, varargin{:});
    opt = parser.Results;

    Ce = opt.Celastic;
    Cv = opt.Cviscous;

    [nr, nc] = size(Du);
    assert(nr == nc && (nr==2||nr==3), 'stress_tensor:size', ...
        'Du must be 2x2 (xz) or 3x3.');
    planar = (nr == 2);
    if planar, tmp = zeros(3,3); tmp([1 3], [1 3]) = Du; Du = tmp; end
    n4 = idx(4, 4, 4);  % l <= 4 prefix (15 entries)
    % States as rows of an n x 15 matrix
    outsize = [];
    if iscell(psi)
        outsize = size(psi);
        psi = cellfun(@(p) l4_row(p, n4), psi(:), 'UniformOutput', false);
        psi = vertcat(psi{:});
    elseif isvector(psi)
        psi = psi(:).';
    end
    assert(size(psi, 2) >= n4, 'stress_tensor:Lmax', ...
        'Need coefficients up to l = 4 (%d entries) for the fourth moment.', n4);
    assert(isscalar(Pe) || numel(Pe) == size(psi, 1), 'stress_tensor:Pe', ...
        'Pe must be a scalar or have one entry per state (%d), got %d.', ...
        size(psi, 1), numel(Pe));

    % Quadrature on the sphere, exact for psi truncated to l <= 4 times
    % polynomials of degree <= 4. Fixed band limit, so the grid is cached.
    persistent u wq Y
    if isempty(Y)
        [x, wx] = gauss_legendre(8);
        nphi = 16;
        phi = (0:nphi-1) * 2*pi/nphi;
        [X, PHI] = ndgrid(x, phi);
        wq = kron(ones(nphi,1), wx(:)) * (2*pi/nphi);
        X = X(:); PHI = PHI(:);
        st = sqrt(1 - X.^2);
        u = [st.*cos(PHI), st.*sin(PHI), X];
        % Real orthonormal SH without Condon-Shortley phase, l = 0, 2, 4,
        % m = -l..l (cos for m >= 0, sin for m < 0), in idx order
        Y = zeros(numel(X), n4);
        for l = [0 2 4]
            P = legendre(l, X.');  % includes (-1)^m: removed below
            for m = -l:l
                k = abs(m);
                N = (-1)^k * sqrt((2*l+1)/(4*pi) * factorial(l-k)/factorial(l+k));
                if m == 0
                    Y(:, idx(l,m,4)) = N * P(1,:).';
                elseif m > 0
                    Y(:, idx(l,m,4)) = sqrt(2) * N * P(k+1,:).' .* cos(k*PHI);
                else
                    Y(:, idx(l,m,4)) = sqrt(2) * N * P(k+1,:).' .* sin(k*PHI);
                end
            end
        end
    end
    psi_g = psi(:, 1:n4) * Y.';  % n x Ng, psi on the grid
    if opt.normalize
        Z = psi_g * wq;
    else
        Z = ones(size(psi_g,1), 1);
    end
    E = (Du + Du.')/2;
    s = sum((u*E).*u, 2);  % q.E.q on the grid
    pairs = [1 1; 2 2; 3 3; 1 2; 2 3; 3 1];
    S = zeros(size(psi_g,1), 6);
    for p = 1:6
        i = pairs(p,1); j = pairs(p,2);
        f = u(:,i).*u(:,j);
        M2 = (psi_g * (wq.*f)) ./ Z;            % <q_i q_j>
        M4E = (psi_g * (wq.*f.*s)) ./ Z;        % <q_i q_j q_k q_l> E_kl
        S(:,p) = Ce*(M2 - (i==j)/3) + Cv*Pe(:).*M4E;
    end

    % Cell input: restore its layout (an a x b cell gives a x b x 6)
    if ~isempty(outsize) && all(outsize > 1)
        S = reshape(S, [outsize, 6]);
    end
end

function row = l4_row(p, n4)
% First n4 coefficients of one state, as a row
    assert(isnumeric(p) && isvector(p) && numel(p) >= n4, 'stress_tensor:Lmax', ...
        'Each cell of psi needs coefficients up to l = 4 (%d entries).', n4);
    row = reshape(p(1:n4), 1, n4);
end

function [x, w] = gauss_legendre(n)
% Golub-Welsch
    b = (1:n-1) ./ sqrt(4*(1:n-1).^2 - 1);
    [V, D] = eig(diag(b,1) + diag(b,-1));
    [x, k] = sort(diag(D));
    w = 2*V(1,k).^2;
end