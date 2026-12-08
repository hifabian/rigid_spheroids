function psixy = to_real_space(psi_coeff, THETA, CHI, Lrecon, threshold)
% Real space from spectral decomposition.
%
%   psi(theta, chi) = sum_{l,m} b_{l,m} Y_{l,m}(theta, chi)
%
% with real spherical harmonics without Condon-Shortley phase (cos for
% m >= 0, sin for m < 0), in idx order.
%
% Input
%   psi_coeff:  Spectral coefficients (row or column vector, idx ordering)
%   THETA, CHI: Polar and azimuthal angles (arrays of equal size, e.g.
%               from meshgrid); theta from +z, chi from +x in the xy-plane
%   Lrecon:     Use l <= Lrecon (even). If Lrecon <= 0, use all
%               coefficients with |b_{l,m}| > threshold instead.
%   threshold:  Only used if Lrecon <= 0
%
% Output
%   psixy:      psi at the given angles, size(THETA)
%
% The angles are separated: the Legendre part is evaluated once per
% distinct theta (stable recursion for fully normalized functions, all m
% at once) and the azimuthal part once per distinct chi. For a tensor
% grid (meshgrid/ndgrid) the cost is O(L^2 n_theta + L n_theta n_chi)
% instead of O(L^2 n_theta n_chi).
    assert(mod(Lrecon, 2) == 0, 'to_real_space:Lrecon', 'Lrecon must be even.');
    assert(isequal(size(THETA), size(CHI)), 'to_real_space:size', ...
        'THETA and CHI must have the same size.');

    b = psi_coeff(:);
    Lfull = lmdx(numel(b));
    if Lrecon > 0
        L = min(Lrecon, Lfull);
        b = b(1:idx(L, L, L));
    else
        L = Lfull;
        b(abs(b) <= threshold) = 0;
    end

    % Distinct angles; evaluated on their tensor product
    [th, ~, it] = unique(THETA(:));
    [ch, ~, ic] = unique(CHI(:));
    x = cos(th(:)).';                          % 1 x n_theta
    s = sin(th(:)).';

    % Legendre sums, m = 0..L (rows):
    %   Fc(m+1, :) = sum_l b_{l, m} Pbar_l^m(cos theta)   (cos terms)
    %   Fs(m+1, :) = sum_l b_{l,-m} Pbar_l^m(cos theta)   (sin terms)
    % Pbar_l^m = sqrt((l+1/2) (l-m)!/(l+m)!) P_l^m without Condon-Shortley
    % phase, by the standard three-term recursion in l (all m at once).
    nt = numel(th);
    Fc = zeros(L+1, nt);
    Fs = zeros(L+1, nt);
    P2 = zeros(L+1, nt);                       % Pbar_{l-2}^m
    P1 = zeros(L+1, nt);                       % Pbar_{l-1}^m
    for l = 0:L
        P = zeros(L+1, nt);
        if l == 0
            P(1, :) = 1/sqrt(2);
        else
            m = (0:l-2).';
            a = sqrt((4*l^2 - 1) ./ (l^2 - m.^2));
            c = sqrt(((l-1)^2 - m.^2) ./ (4*(l-1)^2 - 1));
            P(1:l-1, :) = a .* (x .* P1(1:l-1, :) - c .* P2(1:l-1, :));
            P(l, :)   = sqrt(2*l + 1) * x .* P1(l, :);              % m = l-1
            P(l+1, :) = sqrt((2*l + 1)/(2*l)) * s .* P1(l, :);      % m = l
        end
        if mod(l, 2) == 0
            i0 = idx(l, 0, L);
            Fc(1:l+1, :) = Fc(1:l+1, :) + b(i0 + (0:l)) .* P(1:l+1, :);
            Fs(2:l+1, :) = Fs(2:l+1, :) + b(i0 - (1:l)) .* P(2:l+1, :);
        end
        P2 = P1; P1 = P;
    end

    % Azimuthal synthesis: Y_{l,0} = Pbar/sqrt(2 pi),
    % Y_{l,m} = Pbar cos(m chi)/sqrt(pi), Y_{l,-m} = Pbar sin(m chi)/sqrt(pi)
    m = (0:L).';
    C = cos(m * ch(:).') / sqrt(pi);           % (L+1) x n_chi
    S = sin(m * ch(:).') / sqrt(pi);
    C(1, :) = 1/sqrt(2*pi);
    G = Fc.' * C + Fs.' * S;                   % n_theta x n_chi

    psixy = reshape(G(sub2ind(size(G), it, ic)), size(THETA));
end