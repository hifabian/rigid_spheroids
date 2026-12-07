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

    methods (TestMethodSetup)
        function seed(~)
            rng(1);
        end
    end

    methods (Test)
        function testConstantFull(tc)
            f = FlowInterface(tc.Du3, tc.ops);
            tc.verifyTrue(f.isConstant);
            tc.verifyEqual(f.I, 1:tc.N);
            tc.verifyEqual(f.L2, tc.ops.L2);
            tc.verifyEqual(f.rate, 1);
            [Wr, SEr] = tc.reference(tc.Du3);
            tc.verifyLessThan(norm(full(f.W - Wr), 'fro'), tc.tol);
            tc.verifyLessThan(norm(full(f.SE - SEr), 'fro'), tc.tol);
        end

        function testConstantPlanarIsSubblock(tc)
            % 2x2 input: I = plane_indices, operators = sub-blocks of the
            % full operators for the embedded 3x3 gradient
            D3 = zeros(3); D3([1 3], [1 3]) = tc.Du2;
            f2 = FlowInterface(tc.Du2, tc.ops);
            f3 = FlowInterface(D3, tc.ops);
            I = plane_indices(tc.Lmax);
            tc.verifyEqual(f2.I, I);
            tc.verifyEqual(f2.L2, tc.ops.L2(I));
            tc.verifyLessThan(norm(full(f2.W - f3.W(I,I)), 'fro'), tc.tol);
            tc.verifyLessThan(norm(full(f2.SE - f3.SE(I,I)), 'fro'), tc.tol);
            A2 = f2.jacobian(0, 1.2, 0.8); A3 = f3.jacobian(0, 1.2, 0.8);
            tc.verifyLessThan(norm(full(A2 - A3(I,I)), 'fro'), tc.tol);
        end

        function testApplyConstant(tc)
            % apply against an independently assembled operator
            f = FlowInterface(tc.Du3, tc.ops);
            [Wr, SEr] = tc.reference(tc.Du3);
            x = randn(tc.N, 1); Dr = 0.7; beta = 0.85;
            A = -Dr*spdiags(tc.ops.L2, 0, tc.N, tc.N) - Wr + beta*SEr;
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
                tc.verifyLessThan(norm(full(f.jacobian(t, Dr, beta) ...
                    - g.jacobian(t, Dr, beta)), 'fro'), tc.tol);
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

        function testRateScaling(tc)
            % flow.rate = r behaves like the gradient r*Du0, in both
            % apply and jacobian, constant and time-dependent
            r = 2.7; x = randn(tc.N, 1); Dr = 0.9; beta = 0.8;
            f = FlowInterface(tc.Du3, tc.ops); f.rate = r;
            g = FlowInterface(r*tc.Du3, tc.ops);
            tc.verifyEqual(f.apply(0, x, Dr, beta), g.apply(0, x, Dr, beta), ...
                'AbsTol', tc.tol);
            tc.verifyLessThan(norm(full(f.jacobian(0, Dr, beta) ...
                - g.jacobian(0, Dr, beta)), 'fro'), tc.tol);
            ft = FlowInterface(@(t) tc.Du3*cos(t), tc.ops); ft.rate = r;
            gt = FlowInterface(@(t) r*tc.Du3*cos(t), tc.ops);
            tc.verifyEqual(ft.apply(0.3, x, Dr, beta), ...
                gt.apply(0.3, x, Dr, beta), 'AbsTol', tc.tol);
            tc.verifyLessThan(norm(full(ft.jacobian(0.3, Dr, beta) ...
                - gt.jacobian(0.3, Dr, beta)), 'fro'), tc.tol);
        end

        function testZeroRateIsDiffusion(tc)
            f = FlowInterface(tc.Du3, tc.ops); f.rate = 0;
            A = f.jacobian(0, 1.4, 0.9);
            tc.verifyEqual(full(A), full(-1.4*spdiags(tc.ops.L2, 0, tc.N, tc.N)));
        end

        function testJacobianMatchesApply(tc)
            % Both public entry points describe the same operator
            x = randn(tc.N, 1); Dr = 1.1; beta = 0.7;
            for f = {FlowInterface(tc.Du3, tc.ops), ...
                     FlowInterface(@(t) tc.Du3*(1+t), tc.ops)}
                fl = f{1}; fl.rate = 1.9;
                tc.verifyEqual(fl.jacobian(0.4, Dr, beta)*x, ...
                    fl.apply(0.4, x, Dr, beta), 'AbsTol', tc.tol);
            end
        end

        function testJacobianLeadingBlock(tc)
            f = FlowInterface(tc.Du3, tc.ops); n = idx(4, 4, tc.Lmax);
            A = f.jacobian(0, 1, 0.9); An = f.jacobian(0, 1, 0.9, n);
            tc.verifyEqual(full(An), full(A(1:n, 1:n)));
        end

        function testRateValidation(tc)
            % Non-finite rates are rejected by the property validators
            % (any error class, to be robust across releases)
            f = FlowInterface(tc.Du3, tc.ops);
            tc.verifyError(@() tc.setRate(f, Inf), ?MException);
            tc.verifyError(@() tc.setRate(f, [1 2]), ?MException);
        end

        function testNegativeRateReversesFlow(tc)
            r = -2.5; x = randn(tc.N, 1); Dr = 0.9; beta = 0.8;
            f = FlowInterface(tc.Du3, tc.ops); f.rate = r;
            g = FlowInterface(r*tc.Du3, tc.ops);
            tc.verifyEqual(f.apply(0, x, Dr, beta), g.apply(0, x, Dr, beta), ...
                'AbsTol', tc.tol);
            tc.verifyLessThan(norm(full(f.jacobian(0, Dr, beta) ...
                - g.jacobian(0, Dr, beta)), 'fro'), tc.tol);
        end

        function testTruncateReturnsCopy(tc)
            f = FlowInterface(tc.Du3, tc.ops);
            g = f.truncate(4);
            tc.verifyEqual(f.Lmax, tc.Lmax);
            tc.verifyEqual(numel(f.L2), tc.N);
            tc.verifyEqual(g.Lmax, 4);
            tc.verifyEqual(numel(g.L2), idx(4, 4, 4));
            tc.verifyEqual(full(g.W), full(f.W(1:numel(g.L2), 1:numel(g.L2))));
        end
    end

    methods (Access = private)
        function [W, SE] = reference(tc, Du)
            [w, d] = flow_coefficients(Du);
            W = sparse(tc.N, tc.N); SE = sparse(tc.N, tc.N);
            for k = 1:3, W  = W  + w(k)*tc.ops.iL{k}; end
            for m = 1:5, SE = SE + d(m)*tc.ops.S{m};  end
        end

        function setRate(~, f, r)
            f.rate = r;   % value class: only the local copy changes
        end
    end
end