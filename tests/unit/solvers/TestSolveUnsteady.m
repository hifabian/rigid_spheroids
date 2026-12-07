classdef TestSolveUnsteady < matlab.unittest.TestCase
% Tests for solve_unsteady.m
%
% Several tests use exact solutions: diffusion multiplies each l-block by
% exp(-Dr l(l+1) t), and a rotation about a fixed axis is exp(-G(t) W)
% with G(t) the integrated rate. Both commute (iL_k commutes with L^2),
% so for beta = 0:
%   b(t) = exp(-Dr*Lambda*t) * expm(-G(t)*W) * b0.
    properties
        Lmax = 12;
        ops; N;
        beta = 0.9;
        Du3 = [0 0.4 1.1; -0.3 0.2 0.7; 0.5 -0.6 -0.2];   % traceless, 3D
        A3  = [0 1 -2; -1 0 0.5; 2 -0.5 0];               % pure rotation
        tol = struct('RelTol', 1e-7, 'AbsTol', 1e-11);   % ode15s; checks at 1e-7
    end

    methods (TestClassSetup)
        function buildOps(tc)
            tc.ops = build_operators(tc.Lmax, 'store', false, ...
                                     'alwaysread', false);
            tc.N = idx(tc.Lmax, tc.Lmax, tc.Lmax);
        end
    end

    methods (TestMethodSetup)
        function seed(~)
            rng(3);
        end
    end

    methods (Test)
        % ------------------------------------------------ output, invariants
        function testOutputShape(tc)
            psi0 = tc.steady(tc.Du3, 2, tc.Lmax);
            tspan = linspace(0, 1, 11);
            [t, psi] = solve_unsteady(FlowInterface(tc.Du3, tc.ops), 1, ...
                tc.beta, psi0, tspan);
            tc.verifySize(t, [11 1]);
            tc.verifySize(psi, [11 tc.N]);
            [~, psi2] = solve_unsteady(FlowInterface(tc.Du3, tc.ops), 1, ...
                tc.beta, psi0, tspan, 'Lout', 4);
            tc.verifySize(psi2, [11 idx(4, 4, 4)]);
            tc.verifyEqual(psi2, psi(:, 1:idx(4, 4, 4)));
        end

        function testRowVectorAccepted(tc)
            psi0 = tc.steady(tc.Du3, 2, tc.Lmax);
            f = FlowInterface(tc.Du3, tc.ops);
            [~, a] = solve_unsteady(f, 1, tc.beta, psi0,  [0 0.5 1]);
            [~, b] = solve_unsteady(f, 1, tc.beta, psi0', [0 0.5 1]);
            tc.verifyEqual(b, a);
        end

        function testNormalisationConserved(tc)
            psi0 = tc.isotropic(tc.Lmax);
            [~, psi] = solve_unsteady(FlowInterface(5*tc.Du3, tc.ops), 1, ...
                tc.beta, psi0, linspace(0, 2, 9));
            tc.verifyEqual(psi(:,1), repmat(1/sqrt(4*pi), 9, 1), 'AbsTol', 1e-14);
        end

        function testTruncationFollowsPsi0(tc)
            % L of the solve is the L of psi0, not flow.Lmax
            L0 = 6; psi0 = tc.steady(tc.Du3, 3, L0);
            [~, psi] = solve_unsteady(FlowInterface(tc.Du3, tc.ops), 1, ...
                tc.beta, psi0, [0 1]);
            tc.verifyEqual(size(psi, 2), idx(L0, L0, L0));
        end

        % ------------------------------------------------- exact solutions
        function testSteadyStateIsStationary(tc)
            % Starting from the steady state at the same truncation
            Pe = 4; psi0 = tc.steady(tc.Du3, Pe, tc.Lmax);
            f = FlowInterface(tc.Du3, tc.ops); f.rate = Pe;
            [~, psi] = solve_unsteady(f, 1, tc.beta, psi0, linspace(0, 3, 7), ...
                'RelTol', tc.tol.RelTol, 'AbsTol', tc.tol.AbsTol);
            tc.verifyLessThan(max(abs(psi - psi0.'), [], 'all'), 1e-7);
        end

        function testRelaxationWithoutFlow(tc)
            % Flow cessation: every l-block decays as exp(-Dr l(l+1) t)
            Dr = 0.7; psi0 = tc.steady(tc.Du3, 5, tc.Lmax);
            f = FlowInterface(tc.Du3, tc.ops); f.rate = 0;
            ts = [0 0.1 0.4 1.0];
            [t, psi] = solve_unsteady(f, Dr, tc.beta, psi0, ts, ...
                'RelTol', tc.tol.RelTol, 'AbsTol', tc.tol.AbsTol);
            exact = (exp(-Dr*tc.ops.L2(:)*t(:).') .* psi0(:)).';
            tc.verifyLessThan(max(abs(psi - exact), [], 'all'), 1e-7);
        end

        function testRotationAndDiffusionExact(tc)
            % beta = 0, constant rotation: b(t) = e^{-Dr Lambda t} e^{-t W} b0
            Dr = 0.3; b0 = tc.steady(tc.Du3, 3, tc.Lmax);  % anisotropic state
            f = FlowInterface(tc.A3, tc.ops);
            ts = [0 0.5 1.5];
            [t, psi] = solve_unsteady(f, Dr, 0, b0, ts, ...
                'RelTol', tc.tol.RelTol, 'AbsTol', tc.tol.AbsTol);
            W = full(f.W);
            for k = 1:numel(t)
                ex = exp(-Dr*tc.ops.L2(:)*t(k)) .* (expm(-t(k)*W)*b0(:));
                tc.verifyLessThan(norm(psi(k,:).' - ex, 'inf'), 1e-7);
            end
        end

        function testTimeDependentRotationExact(tc)
            % Du(t) = cos(t) A: rotation angle integrates to sin(t)
            Dr = 0.2; b0 = tc.steady(tc.Du3, 3, tc.Lmax);
            f = FlowInterface(@(t) cos(t)*tc.A3, tc.ops);
            fA = FlowInterface(tc.A3, tc.ops); W = full(fA.W);
            ts = [0 0.7 2.0 3.5];
            [t, psi] = solve_unsteady(f, Dr, 0, b0, ts, ...
                'RelTol', tc.tol.RelTol, 'AbsTol', tc.tol.AbsTol);
            for k = 1:numel(t)
                ex = exp(-Dr*tc.ops.L2(:)*t(k)) .* (expm(-sin(t(k))*W)*b0(:));
                tc.verifyLessThan(norm(psi(k,:).' - ex, 'inf'), 1e-7);
            end
        end

        function testApproachesSteadyState(tc)
            % Start-up from rest converges to solve_steady at the same L
            Pe = 3; psi0 = tc.isotropic(tc.Lmax);
            f = FlowInterface(tc.Du3, tc.ops); f.rate = Pe;
            [~, psi] = solve_unsteady(f, 1, tc.beta, psi0, [0 15 30], ...
                'RelTol', tc.tol.RelTol, 'AbsTol', tc.tol.AbsTol);
            tc.verifyLessThan(norm(psi(end,:).' - tc.steady(tc.Du3, Pe, tc.Lmax), ...
                'inf'), 1e-7);
        end

        % --------------------------------------------- consistency checks
        function testTimeDependentConstantMatchesConstant(tc)
            psi0 = tc.steady(tc.Du3, 2, tc.Lmax); ts = [0 0.5 1];
            [~, a] = solve_unsteady(FlowInterface(tc.Du3, tc.ops), 1, ...
                tc.beta, psi0, ts, 'RelTol', tc.tol.RelTol, 'AbsTol', tc.tol.AbsTol);
            [~, b] = solve_unsteady(FlowInterface(@(t) tc.Du3, tc.ops), 1, ...
                tc.beta, psi0, ts, 'RelTol', tc.tol.RelTol, 'AbsTol', tc.tol.AbsTol);
            tc.verifyLessThan(max(abs(a - b), [], 'all'), 1e-7);
        end

        function testRateEqualsScaledGradient(tc)
            r = 2.5; psi0 = tc.isotropic(tc.Lmax); ts = [0 0.5 1];
            f = FlowInterface(tc.Du3, tc.ops); f.rate = r;
            [~, a] = solve_unsteady(f, 1, tc.beta, psi0, ts, ...
                'RelTol', tc.tol.RelTol, 'AbsTol', tc.tol.AbsTol);
            [~, b] = solve_unsteady(FlowInterface(r*tc.Du3, tc.ops), 1, ...
                tc.beta, psi0, ts, 'RelTol', tc.tol.RelTol, 'AbsTol', tc.tol.AbsTol);
            tc.verifyLessThan(max(abs(a - b), [], 'all'), 1e-7);
        end

        function testPlanarMatchesFull(tc)
            % 2x2 (reduced basis) = embedded 3x3 (full basis)
            D2 = [0.3 0; 4.0 -0.3]; D3 = zeros(3); D3([1 3], [1 3]) = D2;
            psi0 = tc.isotropic(tc.Lmax); ts = [0 0.3 1];
            [~, a] = solve_unsteady(FlowInterface(D2, tc.ops), 1, tc.beta, ...
                psi0, ts, 'RelTol', tc.tol.RelTol, 'AbsTol', tc.tol.AbsTol);
            [~, b] = solve_unsteady(FlowInterface(D3, tc.ops), 1, tc.beta, ...
                psi0, ts, 'RelTol', tc.tol.RelTol, 'AbsTol', tc.tol.AbsTol);
            tc.verifyLessThan(max(abs(a - b), [], 'all'), 1e-7);
            J = setdiff(1:tc.N, plane_indices(tc.Lmax));
            tc.verifyEqual(a(:, J), zeros(numel(ts), numel(J)));
        end

        % ------------------------------------------------ input validation
        function testRejectsInvalidLength(tc)
            f = FlowInterface(tc.Du3, tc.ops);
            tc.verifyError(@() solve_unsteady(f, 1, tc.beta, ones(7,1), [0 1]), ...
                'solve_unsteady:psi0');
        end

        function testRejectsPsi0BeyondFlow(tc)
            big = FlowInterface(tc.Du3, tc.ops);
            small = big.truncate(4);
            psi0 = tc.isotropic(8);
            tc.verifyError(@() solve_unsteady(small, 1, tc.beta, psi0, [0 1]), ...
                'solve_unsteady:Lmax');
        end

        function testRejectsNonPlanarPsi0(tc)
            % psi0 from a 3D flow has m < 0 components
            psi0 = tc.steady(tc.Du3, 3, tc.Lmax);
            f2 = FlowInterface([0 0; 1 0], tc.ops);
            tc.verifyError(@() solve_unsteady(f2, 1, tc.beta, psi0, [0 1]), ...
                'solve_unsteady:notPlanar');
        end
    end

    methods (Access = private)
        function psi = steady(tc, Du, Pe, L)
            f = FlowInterface(Du, tc.ops); f.rate = Pe;
            psi = solve_steady(f, 1, tc.beta, 'Lmax', L, 'Ladaptive', false);
        end
    end

    methods (Static, Access = private)
        function psi = isotropic(L)
            psi = zeros(idx(L, L, L), 1);
            psi(1) = 1/sqrt(4*pi);
        end
    end
end