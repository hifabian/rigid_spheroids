function I = plane_indices(Lmax)
% Indices of the xz-planar invariant subspace: cosine-type harmonics
% (m >= 0), in basis order. Nested in l, so truncation is a prefix of I.
    I = zeros(1, idx(Lmax, Lmax, Lmax)); n = 0;
    for l = 0:2:Lmax
        I(n+1:n+l+1) = idx(l,0,Lmax):idx(l,l,Lmax);
        n = n + l + 1;
    end
    I = I(1:n);
end