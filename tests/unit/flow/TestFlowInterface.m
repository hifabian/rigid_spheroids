classdef TestFlowInterface < matlab.unittest.TestCase
% Tests for FlowInterface.m
    properties
        Lmax = 8;
        ops; N; tol = 1e-12;
        Du3 = [0 0.4 1.1; -0.3 0.2 0.7; 0.5 -0.6 -0.2];   % traceless
        Du2 = [0.3 0; 1.2 -0.3];                            % xz-plane
    end

    methods (TestClassSetup)
        function buildOps(tc)
            L = tc.Lmax; tc.N = idx(L, L, L);
            [~, iL] = angular_momentum(L);
            L2 = zeros(tc.N, 1);
            for l = 0:2:L
                L2(idx(l,-l,L):idx(l,l,L)) = l*(l+1);
            end
            tc.ops = struct('Lmax', L, 'L2', L2, ...
                'iL', {iL}, ...
                'S', {strain_operators(L, iL)});
        end
    end

    methods (Test)
        function testConstantFull(tc)
            f = FlowInterface(tc.Du3, tc.ops);
            tc.verifyTrue(f.isConstant);
            tc.verifyEqual(f.I, 1:tc.N);
            tc.verifyEqual(f.L2, tc.ops.L2);
            [W, SE] = f.matrices();
            [Wr, SEr] = tc.reference(tc.Du3);
            tc.verifyLessThan(norm(full(W - Wr), 'fro'), tc.tol);
            tc.verifyLessThan(norm(full(SE - SEr), 'fro'), tc.tol);
        end

        function testConstantPlanarIsSubblock(tc)
            % 2x2 input: I = plane_indices, matrices = sub-blocks of the
            % full operators for the embedded 3x3 gradient
            D3 = zeros(3); D3([1 3], [1 3]) = tc.Du2;
            f2 = FlowInterface(tc.Du2, tc.ops);
            f3 = FlowInterface(D3, tc.ops);
            I = plane_indices(tc.Lmax);
            tc.verifyEqual(f2.I, I);
            tc.verifyEqual(f2.L2, tc.ops.L2(I));
            [W2, SE2] = f2.matrices(); [W3, SE3] = f3.matrices();
            tc.verifyLessThan(norm(full(W2 - W3(I,I)), 'fro'), tc.tol);
            tc.verifyLessThan(norm(full(SE2 - SE3(I,I)), 'fro'), tc.tol);
        end

        function testApplyConstant(tc)
            f = FlowInterface(tc.Du3, tc.ops);
            [W, SE] = f.matrices();
            x = randn(tc.N, 1); Dr = 0.7; beta = 0.85;
            A = -Dr*spdiags(f.L2, 0, tc.N, tc.N) - W + beta*SE;
            tc.verifyEqual(f.apply(0, x, Dr, beta), A*x, 'AbsTol', tc.tol);
        end

        function testTimeDependentMatchesFrozen(tc)
            % At each t, Du(t) behaves like the constant gradient Du(t)
            Du = @(t) tc.Du3*cos(t) + [0 t 0; 0 0 0; 0 0 0];
            f = FlowInterface(Du, tc.ops);
            tc.verifyFalse(f.isConstant);
            x = randn(tc.N, 1); Dr = 1.3; beta = 0.6;
            for t = [0 0.4 2.1]
                g = FlowInterface(Du(t), tc.ops);
                [W, SE] = f.matrices(t); [Wg, SEg] = g.matrices();
                tc.verifyLessThan(norm(full(W - Wg), 'fro'), tc.tol);
                tc.verifyLessThan(norm(full(SE - SEg), 'fro'), tc.tol);
                tc.verifyEqual(f.apply(t, x, Dr, beta), ...
                    g.apply(t, x, Dr, beta), 'AbsTol', tc.tol);
            end
        end

        function testTimeDependentPlanar(tc)
            Du = @(t) tc.Du2*(1 + t);
            f = FlowInterface(Du, tc.ops);
            tc.verifyEqual(f.I, plane_indices(tc.Lmax));
            x = randn(numel(f.I), 1);
            g = FlowInterface(Du(0.5), tc.ops);
            tc.verifyEqual(f.apply(0.5, x, 1, 0.9), g.apply(0.5, x, 1, 0.9), ...
                'AbsTol', tc.tol);
        end

        function testProbabilityConserved(tc)
            % Row (0,0) of the full operator vanishes: d b_00/dt = 0
            f = FlowInterface(tc.Du3, tc.ops);
            for k = 1:3
                y = f.apply(0, randn(tc.N, 1), 0.9, 0.8);
                tc.verifyEqual(y(1), 0, 'AbsTol', tc.tol);
            end
        end

        function testIsotropicResponse(tc)
            % Acting on Y_00: only the strain responds, with
            % beta*6/sqrt(4 pi) d_{2,m} in the l=2 entries
            beta = 0.75; [~, d] = flow_coefficients(tc.Du3);
            f = FlowInterface(tc.Du3, tc.ops);
            e = zeros(tc.N, 1); e(1) = 1;
            y = f.apply(0, e, 1.0, beta);
            l2 = arrayfun(@(m) idx(2, m, tc.Lmax), -2:2);
            tc.verifyEqual(y(l2), beta*6/sqrt(4*pi)*d(:), 'AbsTol', tc.tol);
            y(l2) = 0;
            tc.verifyEqual(norm(y), 0, 'AbsTol', tc.tol);
        end

        function testRotationConservesNorm(tc)
            % Pure rotation (beta = 0, Dr = 0): W antisymmetric, so
            % x' * (db/dt) = 0 for every x
            f = FlowInterface(tc.Du3, tc.ops);
            for k = 1:3
                x = randn(tc.N, 1);
                tc.verifyEqual(x'*f.apply(0, x, 0, 0), 0, 'AbsTol', tc.tol);
            end
        end
    end

    methods (Access = private)
        function [W, SE] = reference(tc, Du)
            [w, d] = flow_coefficients(Du);
            W = sparse(tc.N, tc.N); SE = sparse(tc.N, tc.N);
            for k = 1:3, W  = W  + w(k)*tc.ops.iL{k}; end
            for m = 1:5, SE = SE + d(m)*tc.ops.S{m};  end
        end
    end

    methods (Static, Access = private)
        function D = switchSize(t, D2, D3)
            if t == 0, D = D2; else, D = D3; end
        end
    end
end