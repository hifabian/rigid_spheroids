function [L2, iL] = angular_momentum(Lmax)
% Build angular momentum operators
%
%   L2 = |L|^2
%   iL = {iLx, iLy, iLz}
%
% Note that L2 is built as a vector instead. Use '.*' for multiplication.
%
% Input
%   Lmax: Maximum L for spectral basis (always all m >= 0 values)
%
% Output
%   L2:   L2 operator as a vector
%   iL:   Angular momentum operators {iLx, iLy, iLz}

    N = idx(Lmax, Lmax, Lmax);

    % L^2
    v = zeros(N,1);
    for l = 0:2:Lmax
        for m = -l:l
            v(idx(l,m,Lmax)) = l*(l+1);
        end
    end
    L2 = v;

    % iLx, iLy, iLz
    [ix, jx, vx] = deal(zeros(1,4*N)); nx = 0;
    [iy, jy, vy] = deal(zeros(1,4*N)); ny = 0;
    [iz, jz, vz] = deal(zeros(1,2*N)); nz = 0;
    for l = 2:2:Lmax
        for m = 0:l-1
            a = 0.5*sqrt((l-m)*(l+m+1)); % L_+ prefactor
            if m == 0, a = sqrt(2)*a; end

            c0 = idx(l,     m,Lmax); % cosine m
            c1 = idx(l,   m+1,Lmax); % cosine m+1
            s1 = idx(l,-(m+1),Lmax); % sine m+1

            % iLx: c_m <->  s_{m+1}
            ix(nx+1:nx+2) = [c0, s1]; jx(nx+1:nx+2) = [s1, c0];
            vx(nx+1:nx+2) = [-a, a]; nx = nx+2;
            % iLy: c_m <->  c_{m+1}
            iy(ny+1:ny+2) = [c0, c1]; jy(ny+1:ny+2) = [c1, c0];
            vy(ny+1:ny+2) = [a, -a]; ny = ny+2;
            % iLz: c_{m+1} <->  s_{m+1}
            iz(nz+1:nz+2) = [c1, s1]; jz(nz+1:nz+2) = [s1, c1];
            vz(nz+1:nz+2) = [m+1, -(m+1)]; nz = nz+2;

            if m > 0
                s0 = idx(l, -m, Lmax); % sine m
                % iLx: s_m <->  c_{m+1}
                ix(nx+1:nx+2) = [s0, c1]; jx(nx+1:nx+2) = [c1, s0];
                vx(nx+1:nx+2) = [a, -a]; nx = nx+2;
                % iLy: s_m <->  s_{m+1}
                iy(ny+1:ny+2) = [s0, s1]; jy(ny+1:ny+2) = [s1, s0];
                vy(ny+1:ny+2) = [a, -a]; ny = ny+2;
            end
        end
    end
    iLx = sparse(ix(1:nx), jx(1:nx), vx(1:nx), N, N);
    iLy = sparse(iy(1:ny), jy(1:ny), vy(1:ny), N, N);
    iLz = sparse(iz(1:nz), jz(1:nz), vz(1:nz), N, N);

    iL = {iLx, iLy, iLz};
end