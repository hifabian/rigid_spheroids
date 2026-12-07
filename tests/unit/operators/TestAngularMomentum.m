classdef TestAngularMomentum < matlab.unittest.TestCase
% Tests for angular_momentum.m
% The algebraic identities below hold exactly at any truncation, since 
% all i*L_k are block-diagonal in l.
    properties
        Lmax = 24;
        L2; iLx; iLy; iLz;
    end

    methods (TestMethodSetup)
        function buildMatrices(tc)
            [tc.L2, iL] = angular_momentum(tc.Lmax);
            tc.iLx = iL{1}; tc.iLy = iL{2}; tc.iLz = iL{3};
        end
    end

    methods (Test)
        function testSize(tc)
            N = idx(tc.Lmax, tc.Lmax, tc.Lmax);
            tc.verifySize(tc.iLx, [N N]);
            tc.verifySize(tc.iLy, [N N]);
            tc.verifySize(tc.iLz, [N N]);
        end

        function testAntisymmetric(tc)
            tc.verifyEqual(norm(tc.iLx + tc.iLx', 'fro'), 0, 'AbsTol', 1e-12);
            tc.verifyEqual(norm(tc.iLy + tc.iLy', 'fro'), 0, 'AbsTol', 1e-12);
            tc.verifyEqual(norm(tc.iLz + tc.iLz', 'fro'), 0, 'AbsTol', 1e-12);
        end

        function testCommutators(tc)
            % [iL_x, iL_y] = -iL_z (cyclic)
            comm = @(A, B) A*B - B*A;
            tol = 1e-12*norm(tc.iLz, 'fro');
            tc.verifyLessThan(norm(comm(tc.iLx, tc.iLy) + tc.iLz, 'fro'), tol);
            tc.verifyLessThan(norm(comm(tc.iLy, tc.iLz) + tc.iLx, 'fro'), tol);
            tc.verifyLessThan(norm(comm(tc.iLz, tc.iLx) + tc.iLy, 'fro'), tol);
        end

        function testCasimir(tc)
            % iLx^2 + iLy^2 + iLz^2 = -L^2 = -diag(l(l+1))
            C = tc.iLx^2 + tc.iLy^2 + tc.iLz^2;
            tc.verifyLessThan(norm(C + diag(tc.L2), 'fro'), ...
                1e-12*norm(tc.L2, 'fro'));
        end

        function testL2Actions(tc)
            % Cartesian check on the l=2 block:
            %   iLy Y20 = -sqrt3 Y21,       iLx Y20 = sqrt3 Y2-1,
            %   iLy Y21 = sqrt3 Y20 - Y22,  iLz Y22 = -2 Y2-2
            L = tc.Lmax; 
            e = @(m) full(sparse(idx(2,m,L), 1, 1, idx(L,L,L), 1));
            tc.verifyEqual(full(tc.iLy*e(0)), -sqrt(3)*e(1), 'AbsTol', 1e-12);
            tc.verifyEqual(full(tc.iLx*e(0)),  sqrt(3)*e(-1), 'AbsTol', 1e-12);
            tc.verifyEqual(full(tc.iLy*e(1)), ...
                sqrt(3)*e(0) - e(2), 'AbsTol', 1e-12);
            tc.verifyEqual(full(tc.iLz*e(2)), -2*e(-2), 'AbsTol', 1e-12);
        end

        function testIsotropicNullspace(tc)
            % Rotations annihilate the constant Y_00
            L = tc.Lmax;
            tc.verifyEqual(nnz(tc.iLx(:,1)) + nnz(tc.iLy(:,1)) ...
                + nnz(tc.iLz(:,1)), 0);
            tc.verifyEqual(nnz(tc.iLx(1,:)) + nnz(tc.iLy(1,:)) ...
                + nnz(tc.iLz(1,:)), 0);
            tc.verifyEqual(idx(0,0,L), 1);
        end

        function testTruncationNested(tc)
            % Leading block of a larger Lmax equals the smaller Lmax
            Ls = tc.Lmax - 6; Ns = idx(Ls, Ls, Ls);
            [~, s] = angular_momentum(Ls);
            sx = s{1}; sy = s{2}; sz = s{3};
            tc.verifyEqual(full(tc.iLx(1:Ns,1:Ns)), full(sx), 'AbsTol', 1e-14);
            tc.verifyEqual(full(tc.iLy(1:Ns,1:Ns)), full(sy), 'AbsTol', 1e-14);
            tc.verifyEqual(full(tc.iLz(1:Ns,1:Ns)), full(sz), 'AbsTol', 1e-14);
        end
    end
end