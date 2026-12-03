classdef TestToFullBasis < matlab.unittest.TestCase
% Tests for to_full_basis.m
    methods (Test)
        function testColumnVector(tc)
            I = [1 3 4 7]; v = [1; 2; 3; 4];
            psi = to_full_basis(v, I, 8);
            tc.verifyEqual(psi, [1; 0; 2; 3; 0; 0; 4; 0]);
        end

        function testTimeSeries(tc)
            I = [1 3 4]; v = [1 2 3; 4 5 6];       % rows = times
            psi = to_full_basis(v, I, 5);
            tc.verifyEqual(psi, [1 0 2 3 0; 4 0 5 6 0]);
        end

        function testSingleTime(tc)
            % One time step is a 1 x k row and must stay a row
            psi = to_full_basis([1 2], [2 4], 4);
            tc.verifyEqual(psi, [0 1 0 2]);
        end

        function testRoundTrip(tc)
            rng(1); N = 20; I = sort(randperm(N, 9));
            v = randn(9, 1); p = to_full_basis(v, I, N);
            tc.verifyEqual(p(I), v);
            V = randn(5, 9); P = to_full_basis(V, I, N);
            tc.verifyEqual(P(:, I), V);
            tc.verifyEqual(nnz(P(:, setdiff(1:N, I))), 0);
        end

        function testIdentityIndexSet(tc)
            v = (1:6)';
            tc.verifyEqual(to_full_basis(v, 1:6, 6), v);
        end

        function testPlanarExpansion(tc)
            % Expanding on plane_indices puts zeros exactly at m < 0
            L = 8; N = idx(L, L, L); I = plane_indices(L);
            psi = to_full_basis(ones(numel(I), 1), I, N);
            for l = 0:2:L
                tc.verifyEqual(psi(idx(l,-l,L):idx(l,-1,L)), zeros(l,1));
                tc.verifyEqual(psi(idx(l,0,L):idx(l,l,L)), ones(l+1,1));
            end
        end

        function testSizeMismatch(tc)
            tc.verifyError(@() to_full_basis((1:3)', [1 2], 5), ...
                'to_full_basis:size');
            tc.verifyError(@() to_full_basis(ones(4, 3), [1 2], 5), ...
                'to_full_basis:size');
            % transposed time series is caught, not silently scattered
            tc.verifyError(@() to_full_basis(ones(3, 2), [1 2 3], 5), ...
                'to_full_basis:size');
        end

        function testInvalidIndices(tc)
            tc.verifyError(@() to_full_basis([1; 2], [0 2], 5), ...
                'to_full_basis:indices');
            tc.verifyError(@() to_full_basis([1; 2], [2 6], 5), ...
                'to_full_basis:indices');
        end
    end
end