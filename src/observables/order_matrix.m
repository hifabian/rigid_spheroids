function Q = order_matrix(psi)
% Create order matrix as a vector.
%
% Input, psi: Spectral coefficients (vector or ... x idx(Lmax,Lmax,Lmax))
% Output, Q:  ... x 6  Order matrix [qx2, qy2, qz2, qxqy, qyqz, qzqx]

    if isvector(psi)
        Lmax = lmdx(length(psi));
        b20 = psi(idx(2,0,Lmax));
        b21 = psi(idx(2,1,Lmax));
        b22 = psi(idx(2,2,Lmax));
        b2m1 = psi(idx(2,-1,Lmax));
        b2m2 = psi(idx(2,-2,Lmax));
    else
        Lmax = lmdx(size(psi,2));
        b20 = psi(:,idx(2,0,Lmax));
        b21 = psi(:,idx(2,1,Lmax));
        b22 = psi(:,idx(2,2,Lmax));
        b2m1 = psi(:,idx(2,-1,Lmax));
        b2m2 = psi(:,idx(2,-2,Lmax));
    end

    % Q = <q \otimes q>
    qx2 = sqrt(4*pi/45)*(3^0.5*b22-b20);
    qy2 = -sqrt(4*pi/45)*(3^0.5*b22+b20);
    qz2 = 2*sqrt(4*pi/45)*b20;
    qxqy = sqrt(4*pi/15)*b2m2;
    qyqz = sqrt(4*pi/15)*b2m1;
    qzqx = sqrt(4*pi/15)*b21;

    Q = [qx2, qy2, qz2, qxqy, qyqz, qzqx];
end

