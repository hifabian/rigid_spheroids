function psi = to_full_basis(psi_I, I, N)
% Expand coefficients on the index subset I to the full basis (length N).
%
%   column vector (numel(I) x 1)  ->  N x 1
%   time series   (nt x numel(I)) ->  nt x N   (rows = times)
%
% A time series with a single coefficient is indistinguishable from a
% column vector and is not supported.
    k = numel(I);
    assert(all(I >= 1 & I <= N & I == round(I)), ...
        'to_full_basis:indices', 'Indices must be integers in 1..N.');
    if iscolumn(psi_I)
        assert(numel(psi_I) == k, 'to_full_basis:size', ...
            'Column vector has %d entries, I has %d.', numel(psi_I), k);
        psi = zeros(N, 1);  psi(I) = psi_I;
    else
        assert(size(psi_I, 2) == k, 'to_full_basis:size', ...
            'Time series has %d columns, I has %d.', size(psi_I, 2), k);
        psi = zeros(size(psi_I, 1), N);  psi(:, I) = psi_I;
    end
end