function S = stress_tensor(psi_coeffs, Pe, gradv, varargin)
% Particle stress of a dilute suspension of slender rods (Doi-Edwards form)
%
%   sigma_p / (n kT) = Ce * (<qq> - I/3) + Cv * Pe * <qqqq> : E
%
% with Ce = 3 (Brownian/elastic) and Cv = 1/2 (viscous, = n zeta_r/2 with
% zeta_r = kT/D_r). D_r only enters through Pe.
%
% Input
%   psi_coeffs: Full-basis spectral coefficients (real SH without
%               Condon-Shortley phase, idx ordering), as a vector or as an
%               (Nt x Ncoeff) matrix (one row per time step). Only l <= 4
%               is used, i.e. the first idx(4,4,4) = 15 entries.
%   Pe:         Peclet number, Pe = rate / D_r
%   Du:         3x3 dimensionless velocity gradient, scaled by the same
%               rate as Pe.
%
%   'type'      (default 'none'): output frame; 'none' is the
%               computational frame, 'xy' swaps y <-> z (planar xy
%               flows computed in the xz-plane), as in order_matrix.
%               gradv is given in the computational frame.
%   'Celastic'  (default 3):   prefactor of the elastic term
%   'Cviscous'  (default 1/2): prefactor of the viscous term
%   'normalize' (default true): divide moments by int(psi) = sqrt(4 pi) b00
%
% Output
%   S: stress in units of n kT, as (Nt x 6) [sxx, syy, szz, sxy, syz, szx]
%      Viscosity contributions in units of n kT / D_r follow as S / Pe.
    parser = inputParser;
    addParameter(parser, 'type', 'none');
    addParameter(parser, 'Celastic', 3);
    addParameter(parser, 'Cviscous', 1/2);
    addParameter(parser, 'normalize', true);
    parse(parser, varargin{:});
    Ce = parser.Results.Celastic;
    Cv = parser.Results.Cviscous;

    if isvector(psi_coeffs)
        psi_coeffs = psi_coeffs(:).';
    end
    n4 = idx(4, 4, 4);                         % l <= 4 prefix (15 entries)
    assert(size(psi_coeffs, 2) >= n4, 'stress_tensor:Lmax', ...
        'Need coefficients up to l = 4 (%d entries) for the fourth moment.', n4);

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
            P = legendre(l, X.');               % includes (-1)^m: removed below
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

    psi_g = psi_coeffs(:, 1:n4) * Y.';          % Nt x Ng, psi on the grid

    if parser.Results.normalize
        Z = psi_g * wq;
    else
        Z = ones(size(psi_g,1), 1);
    end

    E = (gradv + gradv.')/2;
    s = sum((u*E).*u, 2);                       % q.E.q on the grid

    pairs = [1 1; 2 2; 3 3; 1 2; 2 3; 3 1];
    S = zeros(size(psi_g,1), 6);
    for p = 1:6
        i = pairs(p,1); j = pairs(p,2);
        f = u(:,i).*u(:,j);
        M2 = (psi_g * (wq.*f)) ./ Z;            % <q_i q_j>
        M4E = (psi_g * (wq.*f.*s)) ./ Z;        % <q_i q_j q_k q_l> E_kl
        S(:,p) = Ce*(M2 - (i==j)/3) + Cv*Pe*M4E;
    end

    % Output frame (computed after the contraction, so gradv stays in the
    % computational frame)
    switch parser.Results.type
        case 'none'
        case 'xy'
            % y <-> z: [xx yy zz xy yz zx] -> [xx zz yy xz zy yx]
            S = S(:, [1 3 2 6 5 4]);
        otherwise
            error('stress_tensor:type', 'Unsupported output frame ''%s''.', ...
                parser.Results.type);
    end
end

function [x, w] = gauss_legendre(n)
% Golub-Welsch
    b = (1:n-1) ./ sqrt(4*(1:n-1).^2 - 1);
    [V, D] = eig(diag(b,1) + diag(b,-1));
    [x, k] = sort(diag(D));
    w = 2*V(1,k).^2;
end