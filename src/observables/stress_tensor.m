function S = stress_tensor(psi_coeffs, Pe, gradv, varargin)
% Particle stress of a dilute suspension of slender rods (Doi-Edwards form)
%
%   sigma_p / (n kT) = Ce * (<qq> - I/3) + Cv * Pe * <qqqq> : E
%
% with Ce = 3 (Brownian/elastic) and Cv = 1/2 (viscous, = n zeta_r/2 with
% zeta_r = kT/D_r). D_r only enters through Pe.
%
% Input
%   psi_coeffs: Spectral coefficients (same basis as order_matrix), as a
%               vector or as an (Nt x Ncoeff) matrix (one row per time step).
%               Needs Lmax >= 4.
%   Pe:         Peclet number, Pe = rate / D_r
%   gradv:      3x3 dimensionless velocity gradient, gradv(i,j) = dv_i/dx_j,
%               scaled by the same rate used in Pe, and expressed in the
%               OUTPUT frame (i.e. after the 'xy' rotation if type = 'xy').
%   type ('xy' or 'xz'): Frame of the output, as in order_matrix
%   'Celastic'  (default 3):   prefactor of the elastic term
%   'Cviscous'  (default 1/2): prefactor of the viscous term
%   'normalize' (default true): divide moments by int(psi) = sqrt(4 pi) b00
% Output
%   S: stress in units of n kT, as (...)x6 matrix [sxx, syy, szz, sxy, syz, szx]
%      Viscosity contributions in units of n kT / D_r follow as S / Pe,
%      e.g. planar extensional viscosity eta_P1 = (S(:,1) - S(:,2)) / Pe
%      for gradv = diag([1 -1 0]).
    parser = inputParser;
    addParameter(parser, 'type', 'xy');
    addParameter(parser, 'Celastic', 3);
    addParameter(parser, 'Cviscous', 1/2);
    addParameter(parser, 'normalize', true);
    parse(parser, varargin{:});
    type = parser.Results.type;
    Ce = parser.Results.Celastic;
    Cv = parser.Results.Cviscous;

    if isvector(psi_coeffs)
        psi_coeffs = psi_coeffs(:).';
    end
    Lmax = (size(psi_coeffs,2)^0.5-1)*2;
    if Lmax < 4
        error('Need Lmax >= 4 for the fourth moment.');
    end

    % Quadrature on the sphere, exact for the band-limited integrands here
    % (psi truncated to l <= 4 times polynomials of degree <= 4).
    % The grid and basis depend on nothing but the fixed band limit, so cache it.
    persistent u_c wq Y lm
    if isempty(Y)
        [x, wx] = gauss_legendre(8);
        nphi = 16;
        phi = (0:nphi-1) * 2*pi/nphi;
        [X, PHI] = ndgrid(x, phi);
        wq = kron(ones(nphi,1), wx(:)) * (2*pi/nphi);
        X = X(:); PHI = PHI(:);
        st = sqrt(1 - X.^2);
        u_c = [st.*cos(PHI), st.*sin(PHI), X];

        % Real orthonormal spherical harmonics with Condon-Shortley phase,
        % cos(m phi) part only, l = 0, 2, 4 (matches order_matrix's formulas)
        lm = [];
        Y = [];
        for l = [0 2 4]
            P = legendre(l, X.');           % (l+1) x Ng, includes (-1)^m
            for m = 0:l
                N = sqrt((2*l+1)/(4*pi) * factorial(l-m)/factorial(l+m));
                if m == 0
                    Y(:, end+1) = N * P(1,:).';
                else
                    Y(:, end+1) = sqrt(2) * N * P(m+1,:).' .* cos(m*PHI);
                end
                lm(end+1, :) = [l m];
            end
        end
    end

    cols = zeros(1, size(lm,1));
    for k = 1:size(lm,1)
        cols(k) = idx(lm(k,1), lm(k,2), Lmax);
    end
    psi_g = psi_coeffs(:, cols) * Y.';       % Nt x Ng, psi on the grid

    if parser.Results.normalize
        Z = psi_g * wq;
    else
        Z = ones(size(psi_g,1), 1);
    end

    % Rotate orientation vectors into the output frame
    if strcmp(type, 'xz')
        u = u_c;
    elseif strcmp(type, 'xy')
        u = u_c(:, [1 3 2]);                  % same y <-> z swap as order_matrix
    else
        error('Unsupported shear type.');
    end

    E = (gradv + gradv.')/2;
    s = sum((u*E).*u, 2);                     % q.E.q on the grid

    pairs = [1 1; 2 2; 3 3; 1 2; 2 3; 3 1];
    S = zeros(size(psi_g,1), 6);
    for p = 1:6
        i = pairs(p,1); j = pairs(p,2);
        f = u(:,i).*u(:,j);
        M2 = (psi_g * (wq.*f)) ./ Z;          % <q_i q_j>
        M4E = (psi_g * (wq.*f.*s)) ./ Z;      % <q_i q_j q_k q_l> E_kl
        S(:,p) = Ce*(M2 - (i==j)/3) + Cv*Pe*M4E;
    end
end

function [x, w] = gauss_legendre(n)
% Golub-Welsch
    b = (1:n-1) ./ sqrt(4*(1:n-1).^2 - 1);
    [V, D] = eig(diag(b,1) + diag(b,-1));
    [x, k] = sort(diag(D));
    w = 2*V(1,k).^2;
end