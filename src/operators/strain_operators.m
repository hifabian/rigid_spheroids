function S = strain_operators(Lmax, iL)
% Build strain operators
%
%   S^{(2,m)} = 1/2(lambda_a-lambda_b+6) T^({2,m})
%
% using
%
%   T^({2,m})_{a,b} = <Y_a, Y_{2,m} Y_b>
%
% which is the integral with the multiplication operator M_{Y_{2,m}}.
%
% Note that Y_{2,m} can be generated from Y_{2,m'} using rotations,
% which is exploited here to avoid the evalutions of S^{(2,+/-1)}.
% This works since: 
%   iLk \circ M_f = M_{iLk(f)}.
%
% Input
%   Lmax: Maximum L for spectral basis (always all m >= 0 values)
%   iL:   Angular momentum operators
%
% Output
%   S:    Strain operators {S^{(2,m)}, m=-2,...,2}

    N = idx(Lmax, Lmax, Lmax);

    % S^{(2,0)} (z-unaxial extension)
    c20 = 3*sqrt(5/(16*pi));
    [i, j, v] = deal(zeros(1,3*N)); nz = 0;
    for l = 0:2:Lmax
        for m = -l:l
            i0 = idx(l, m, Lmax);
            i2 = idx(l+2, m, Lmax);

            i(nz+1) = i0; j(nz+1) = i0;
            v(nz+1) = c20*(3*(2*l^2+2*l-2*m^2-1) / (4*l^2+4*l-3)-1);
            nz = nz+1;

            if l+2 <= Lmax
                a = sqrt( ((l+1)^2-m^2)*((l+2)^2-m^2) ...
                          / ((2*l+1)*(2*l+3)^2*(2*l+5)) );
                i(nz+1) = i2; j(nz+1) = i0; v(nz+1) = 2*(l+3)*a*c20;
                i(nz+2) = i0; j(nz+2) = i2; v(nz+2) =    -2*l*a*c20;
                nz = nz+2;
            end
        end
    end
    keep = (v(1:nz)~=0);
    S20 = sparse(i(keep), j(keep), v(keep), N, N);

    % S^{(2,+-2)} (xy-planar extensions (+) and pure shear (-)):
    %   Y_{2, 2} = sqrt(15/(16 pi)) sin^2(theta) cos(2 chi)
    %   Y_{2,-2} = sqrt(15/(16 pi)) sin^2(theta) sin(2 chi)
    c22 = sqrt(15/(16*pi));
    f = @(la, lb) 0.5*(la*(la+1) - lb*(lb+1)) + 3;   % S-prefactor
    [ip, jp, vp] = deal(zeros(1,14*N)); np = 0;       % S^{(2, 2)}
    [im, jm, vm] = deal(zeros(1,14*N)); nm = 0;       % S^{(2,-2)}
    for l = 0:2:Lmax
        % |m| = k -> |m| = k+2, radial part <Theta_{l'}^{k+2}|sin^2|Theta_l^k>
        for k = 0:l
            R = [ sqrt((l+k+1)*(l+k+2)*(l+k+3)*(l+k+4) ...
                       / ((2*l+1)*(2*l+3)^2*(2*l+5))), ...
                 -2*sqrt((l-k)*(l-k-1)*(l+k+1)*(l+k+2)) ...
                       / ((2*l-1)*(2*l+3)), ...
                  sqrt((l-k)*(l-k-1)*(l-k-2)*(l-k-3) ...
                       / ((2*l-3)*(2*l-1)^2*(2*l+1))) ];
            h = 0.5;
            if k == 0
                h = sqrt(0.5);
            end
            lp = [l+2, l, l-2];
            for q = 1:3
                if lp(q) < k+2 || lp(q) > Lmax
                    continue
                end
                t  = c22*h*R(q);
                fu = f(lp(q), l); fd = f(l, lp(q));
                ca = idx(lp(q),  k+2,  Lmax); cb = idx(l,  k, Lmax);
                sa = idx(lp(q),-(k+2), Lmax);
                % S22: cos k -> cos k+2 (+t), sin k -> sin k+2 (+t)
                ip(np+1:np+2) = [ca cb]; jp(np+1:np+2) = [cb ca];
                vp(np+1:np+2) = t*[fu fd]; np = np+2;
                % S2m2: cos k -> sin k+2 (+t)
                im(nm+1:nm+2) = [sa cb]; jm(nm+1:nm+2) = [cb sa];
                vm(nm+1:nm+2) = t*[fu fd]; nm = nm+2;
                if k >= 1
                    sb = idx(l, -k, Lmax);
                    ip(np+1:np+2) = [sa sb]; jp(np+1:np+2) = [sb sa];
                    vp(np+1:np+2) = t*[fu fd]; np = np+2;
                    % S2m2: sin k -> cos k+2 (-t)
                    im(nm+1:nm+2) = [ca sb]; jm(nm+1:nm+2) = [sb ca];
                    vm(nm+1:nm+2) = -t*[fu fd]; nm = nm+2;
                end
            end
        end
        % |m| = 1 -> |m| = 1, radial part sin^2 = 1 - cos^2:
        %   S22:  cos -> cos (+1/2), sin -> sin (-1/2)
        %   S2m2: cos <-> sin (+1/2)
        if l >= 2
            c1 = idx(l, 1, Lmax); s1 = idx(l, -1, Lmax);
            Cd = (2*l^2+2*l-3)/((2*l-1)*(2*l+3));
            t = 3*c22*0.5*(1-Cd);                       % same l: f = 3
            ip(np+1:np+2) = [c1 s1]; jp(np+1:np+2) = [c1 s1];
            vp(np+1:np+2) = [t -t]; np = np+2;
            im(nm+1:nm+2) = [s1 c1]; jm(nm+1:nm+2) = [c1 s1];
            vm(nm+1:nm+2) = [t t];  nm = nm+2;
            if l+2 <= Lmax
                Co = sqrt(((l+1)^2-1)*((l+2)^2-1) ...
                          / ((2*l+1)*(2*l+3)^2*(2*l+5)));
                t  = -c22*0.5*Co;
                fu = f(l+2, l); fd = f(l, l+2);
                c1u = idx(l+2, 1, Lmax); s1u = idx(l+2, -1, Lmax);
                ip(np+1:np+4) = [c1u c1 s1u s1]; jp(np+1:np+4) = [c1 c1u s1 s1u];
                vp(np+1:np+4) = t*[fu fd -fu -fd]; np = np+4;
                im(nm+1:nm+4) = [s1u s1 c1u c1]; jm(nm+1:nm+4) = [c1 c1u s1 s1u];
                vm(nm+1:nm+4) = t*[fu fd fu fd]; nm = nm+4;
            end
        end
    end
    S22  = sparse(ip(1:np), jp(1:np), vp(1:np), N, N);
    S2m2 = sparse(im(1:nm), jm(1:nm), vm(1:nm), N, N);

    % remaining operators from commutators
    comm = @(A, B) A*B - B*A;
    S21 = -1/sqrt(3)*comm(iL{2}, S20);
    S2m1 = 1/sqrt(3)*comm(iL{1}, S20);

    S = {S2m2, S2m1, S20, S21, S22};

    % remove fill-in from cancellations in the commutators using the exact
    % selection rules of T^{(2,mu)}:
    %   |l_a - l_b| <= 2,
    %   |m_a| in { ||m_b| - |mu||, |m_b| + |mu| },
    %   s(m_a) s(m_b) s(mu) = +1 with s(m) = +1 (cosine, m >= 0), -1 (sine)
    lv = zeros(N,1); mv = zeros(N,1);
    for l = 0:2:Lmax
        k = idx(l,-l,Lmax):idx(l,l,Lmax);
        lv(k) = l; mv(k) = -l:l;
    end
    sgn = @(m) 1 - 2*(m < 0);
    for mu = -2:2
        [a, b, v] = find(S{mu+3});
        ma = abs(mv(a)); mb = abs(mv(b));
        keep = abs(lv(a) - lv(b)) <= 2 ...
             & (ma == abs(mb - abs(mu)) | ma == mb + abs(mu)) ...
             & sgn(mv(a)).*sgn(mv(b))*sgn(mu) == 1;
        S{mu+3} = sparse(a(keep), b(keep), v(keep), N, N);
    end
end

