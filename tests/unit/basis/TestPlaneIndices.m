classdef TestPlaneIndices < matlab.unittest.TestCase
% Tests for plane_indices.m: cosine-type (m >= 0) harmonics, the invariant
% subspace of flows in the xz-plane (symmetry y -> -y).
    properties
        Lmax = 16;
    end

    methods (Test)
        function testSize(tc)
            % sum over even l of (l+1) = (Lmax/2 + 1)^2
            tc.verifyNumElements(plane_indices(tc.Lmax), (tc.Lmax/2 + 1)^2);
        end

        function testExactlyNonNegativeM(tc)
            L = tc.Lmax; N = idx(L, L, L);
            mv = zeros(1, N);
            for l = 0:2:L
                mv(idx(l,-l,L):idx(l,l,L)) = -l:l;
            end
            tc.verifyEqual(plane_indices(L), find(mv >= 0));
        end

        function testSortedAndUnique(tc)
            I = plane_indices(tc.Lmax);
            tc.verifyTrue(all(diff(I) > 0));
        end

        function testNestedInL(tc)
            % Truncation to a smaller L is a prefix
            Ls = tc.Lmax - 6; Is = plane_indices(Ls); I = plane_indices(tc.Lmax);
            tc.verifyEqual(I(1:numel(Is)), Is);
        end

        function testPlanarPositions(tc)
            % Position within I equals the planar-branch ordering
            % 1 + l^2/4 + m (m >= 0)
            L = tc.Lmax; I = plane_indices(L);
            for l = 0:2:L
                for m = 0:l
                    tc.verifyEqual(I(1 + l^2/4 + m), idx(l, m, L));
                end
            end
        end

        function testInvariantUnderXZFlow(tc)
            % Operators of an xz-flow (iLy, S^{(2,0)}, S^{(2,1)}, S^{(2,2)})
            % do not couple I to its complement; the others do
            L = tc.Lmax; N = idx(L, L, L);
            [~, iLx, iLy, iLz] = angular_momentum(L);
            S = strain_operators(L, iLx, iLy, iLz);
            I = plane_indices(L); J = setdiff(1:N, I);
            for A = {iLy, S{3}, S{4}, S{5}}
                tc.verifyEqual(nnz(A{1}(J, I)) + nnz(A{1}(I, J)), 0);
            end
            for A = {iLx, iLz, S{1}, S{2}}
                tc.verifyGreaterThan(nnz(A{1}(J, I)), 0);
            end
        end
    end
end