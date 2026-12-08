classdef TestSolveSteady < matlab.unittest.TestCase
% Tests for solve_steady.m
    properties
        Lmax = 24;
        ops; N;
        beta = 0.9;
        Du3 = [0 0.4 1.1; -0.3 0.2 0.7; 0.5 -0.6 -0.2];   % traceless, 3D
    end

    methods (TestClassSetup)
        function buildOps(tc)
            tc.ops = build_operators(tc.Lmax, 'store', false, ...
                                     'alwaysread', false);
            tc.N = idx(tc.Lmax, tc.Lmax, tc.Lmax);
        end
    end

    methods (Test)
        % ---------------------------------------------------- basic output
        function testOutputAndNormalisation(tc)
            [psi, info] = solve_steady(FlowInterface(tc.Du3, tc.ops), 1, tc.beta);
            tc.verifySize(psi, [tc.N 1]);
            tc.verifyEqual(sqrt(4*pi)*psi(1), 1, 'AbsTol', 1e-14);
            tc.verifyEqual(info.Lused, tc.Lmax);
            tc.verifyTrue(info.converged);
            tc.verifyTrue(isnan(info.err));
        end

        function testResidual(tc)
            % The returned coefficients solve the discrete steady system
            flow = FlowInterface(tc.Du3, tc.ops);
            psi = solve_steady(flow, 1.3, tc.beta);
            r = flow.apply(0, psi(flow.I), 1.3, tc.beta);
            tc.verifyLessThan(norm(r), 1e-12*norm(psi));
        end

        % ------------------------------------------------- physical limits
        function testNoFlowIsIsotropic(tc)
            psi = solve_steady(FlowInterface(zeros(3), tc.ops), 1, tc.beta);
            tc.verifyEqual(psi(2:end), zeros(tc.N-1, 1), 'AbsTol', 1e-15);
        end

        function testPureRotationIsIsotropic(tc)
            % A rigid rotation does not change the isotropic state
            A = [0 1 -2; -1 0 0.5; 2 -0.5 0];
            psi = solve_steady(FlowInterface(A, tc.ops), 1, tc.beta);
            tc.verifyEqual(psi(2:end), zeros(tc.N-1, 1), 'AbsTol', 1e-14);
        end

        function testSpheresDoNotAlign(tc)
            % beta = 0: only rotation acts, distribution stays isotropic
            psi = solve_steady(FlowInterface(tc.Du3, tc.ops), 1, 0);
            tc.verifyEqual(psi(2:end), zeros(tc.N-1, 1), 'AbsTol', 1e-14);
        end

        function testWeakFlowLimit(tc)
            % First order in Pe: psi_1 = (beta/Dr) phi psi_0, i.e.
            % b_{2,m} = beta d_{2,m} / (4 pi Dr)
            eps = 1e-5; Dr = 0.8;
            Du = eps*tc.Du3;
            [~, d] = flow_coefficients(Du);
            psi = solve_steady(FlowInterface(Du, tc.ops), Dr, tc.beta);
            b2 = psi(arrayfun(@(m) idx(2, m, tc.Lmax), -2:2));
            tc.verifyEqual(b2(:)', tc.beta*d/(4*pi*Dr), ...
                'RelTol', 10*eps*norm(tc.Du3));
        end

        % ------------------------------------------------------ symmetries
        function testDrScaling(tc)
            % Only Du/Dr matters
            a = 3.7;
            p1 = solve_steady(FlowInterface(tc.Du3, tc.ops), 1, tc.beta);
            p2 = solve_steady(FlowInterface(a*tc.Du3, tc.ops), a, tc.beta);
            tc.verifyEqual(p2, p1, 'AbsTol', 1e-13);
        end

        function testPlanarMatchesFull(tc)
            % 2x2 (reduced basis) = embedded 3x3 (full basis), m<0 zero
            D2 = [0.3 0; 4.0 -0.3]; D3 = zeros(3); D3([1 3], [1 3]) = D2;
            p2 = solve_steady(FlowInterface(D2, tc.ops), 1, tc.beta);
            p3 = solve_steady(FlowInterface(D3, tc.ops), 1, tc.beta);
            tc.verifyEqual(p2, p3, 'AbsTol', 1e-13);
            J = setdiff(1:tc.N, plane_indices(tc.Lmax));
            tc.verifyEqual(p2(J), zeros(numel(J), 1));
        end

        function testRotationEquivariance(tc)
            % Rotating the flow, Du -> R Du R', rotates the solution,
            % b -> U b, with U = expm(-alpha n.iL) and R the active
            % rotation by +alpha about n
            n = [1; -2; 0.5]; n = n/norm(n); a = 0.7;
            K = [0 -n(3) n(2); n(3) 0 -n(1); -n(2) n(1) 0];
            R = eye(3) + sin(a)*K + (1-cos(a))*K^2;
            G = n(1)*tc.ops.iL{1} + n(2)*tc.ops.iL{2} + n(3)*tc.ops.iL{3};
            U = expm(full(-a*G));
            p  = solve_steady(FlowInterface(tc.Du3, tc.ops), 1, tc.beta);
            pR = solve_steady(FlowInterface(R*tc.Du3*R', tc.ops), 1, tc.beta);
            tc.verifyEqual(pR, U*p, 'AbsTol', 1e-12);
        end

        % --------------------------------------------- truncation options
        function testLmaxOption(tc)
            % 'Lmax' equals building the operators at that Lmax
            Ls = 12;
            p = solve_steady(FlowInterface(tc.Du3, tc.ops), 1, tc.beta, ...
                'Lmax', Ls);
            ops_s = build_operators(Ls, 'store',false,'alwaysread',false);
            ps = solve_steady(FlowInterface(tc.Du3, ops_s), 1, tc.beta);
            tc.verifyEqual(p, ps, 'AbsTol', 1e-13);
        end

        function testAdaptiveConverges(tc)
            % Moderate flow: converges before Lmax (L = 4 -> 8 -> 16)
            flow = FlowInterface(3*tc.Du3, tc.ops);
            [pa, info] = solve_steady(flow, 1, tc.beta, ...
                'Ladaptive', true, 'Lstart', 4, 'threshold', 1e-6);
            tc.verifyTrue(info.converged);
            tc.verifyLessThanOrEqual(info.err, 1e-6);
            tc.verifyLessThan(info.Lused, tc.Lmax);
            tc.verifySize(pa, [idx(info.Lused, info.Lused, info.Lused) 1]);
            % l=2 part agrees with the fully resolved solution
            pf = solve_steady(flow, 1, tc.beta);
            tc.verifyEqual(pa(2:6), pf(2:6), 'RelTol', 1e-5);
        end

        function testAdaptiveNeedsMoreModesForStrongerFlow(tc)
            opts = {'Ladaptive', true, 'Lstart', 2, 'threshold', 1e-8};
            [~, weak]   = solve_steady(FlowInterface(0.1*tc.Du3, tc.ops), 1, tc.beta, opts{:});
            [~, strong] = solve_steady(FlowInterface(5*tc.Du3, tc.ops), 1, tc.beta, opts{:});
            tc.verifyLessThan(weak.Lused, strong.Lused);
        end

        function testAdaptiveNoFlow(tc)
            % No l=2 response: converged immediately, no division by zero
            [psi, info] = solve_steady(FlowInterface(zeros(3), tc.ops), 1, ...
                tc.beta, 'Ladaptive', true, 'Lstart', 4);
            tc.verifyTrue(info.converged);
            tc.verifyEqual(info.Lused, 8);
            tc.verifyEqual(psi(2:end), zeros(numel(psi)-1, 1));
        end

        function testAdaptiveNotConverged(tc)
            flow = FlowInterface(50*tc.Du3, tc.ops);
            f = @() solve_steady(flow, 1, tc.beta, 'Ladaptive', true, ...
                'Lstart', 4, 'Lmax', 8, 'threshold', 1e-12);
            tc.verifyWarning(f, 'solve_steady:notConverged');
            warning('off', 'solve_steady:notConverged');
            [~, info] = f();
            warning('on', 'solve_steady:notConverged');
            tc.verifyFalse(info.converged);
            tc.verifyEqual(info.Lused, 8);
        end

        function testAdaptiveLstartNotBelowLmax(tc)
            % Lstart >= Lmax: start at Lmax/2 and compare once, instead of
            % solving only at Lmax and reporting non-convergence
            flow = FlowInterface(tc.Du3, tc.ops);
            pf = solve_steady(flow, 1, tc.beta);
            for Ls = [tc.Lmax, 2*tc.Lmax]
                f = @() solve_steady(flow, 1, tc.beta, 'Ladaptive', true, ...
                    'Lstart', Ls, 'threshold', 1e-6);
                tc.verifyWarningFree(f);
                [p, info] = f();
                tc.verifyTrue(info.converged);
                tc.verifyEqual(info.Lused, tc.Lmax);
                tc.verifyLessThanOrEqual(info.err, 1e-6);
                tc.verifyEqual(p, pf, 'AbsTol', 1e-14);
            end
        end

        % ------------------------------------------------ input validation
        function testRejectsTimeDependentFlow(tc)
            flow = FlowInterface(@(t) tc.Du3*cos(t), tc.ops);
            tc.verifyError(@() solve_steady(flow, 1, tc.beta), ...
                'solve_steady:unsteadyFlow');
        end

        function testRejectsInvalidL(tc)
            flow = FlowInterface(tc.Du3, tc.ops);
            tc.verifyError(@() solve_steady(flow, 1, tc.beta, 'Lmax', 11), ...
                'solve_steady:Lmax');
            tc.verifyError(@() solve_steady(flow, 1, tc.beta, ...
                'Lmax', tc.Lmax + 2), 'solve_steady:Lmax');
            tc.verifyError(@() solve_steady(flow, 1, tc.beta, ...
                'Ladaptive', true, 'Lstart', 5), 'solve_steady:Lstart');
        end
    end
end