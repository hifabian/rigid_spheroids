classdef TestFpUnsteady < matlab.unittest.TestCase
% Tests for fp_unsteady.m
%
% The driver is checked against direct solve_unsteady calls, against
% exact results (relaxation without flow: Q decays as exp(-6 Dr t) per
% rod) and against fp_steady (initial and long-time states), and for its
% bookkeeping: polydisperse averaging, psi/Lout/Lmin, outputs and input
% validation.
%
% fp_unsteady builds its operators internally. All calls use
% 'store', false, and the class runs in a temporary folder, so no stored
% operator files are read ('alwaysread') and nothing is written.
    properties
        Lmax = 12;
        ops;
        beta = 0.9;
        Du3 = [0 0.4 1.1; -0.3 0.2 0.7; 0.5 -0.6 -0.2];   % traceless, 3D
        D0 = [0 0; 1 0];                                  % xz shear, rate 1
        D1 = [0 0; 4 0];                                  % xz shear, rate 4
        Dr = [0.5 1 2];
        w = [0.2 0.5 0.3];
        ode = {'RelTol', 1e-7, 'AbsTol', 1e-11};               % ode15s
        run = {'RelTol', 1e-7, 'AbsTol', 1e-11, 'store', false};  % driver
    end

    methods (TestClassSetup)
        function isolateAndBuild(tc)
            tc.applyFixture(matlab.unittest.fixtures.WorkingFolderFixture);
            tc.ops = build_operators(tc.Lmax, 'store', false, ...
                                     'alwaysread', false, 'verbose', false);
        end
    end

    methods (Test)
        % ----------------------------------------- against solve_unsteady
        function testMonodisperseMatchesSolveUnsteady(tc)
            res0 = tc.initial(tc.Du3, 0.8, []);
            t = linspace(0, 2, 9);
            Du = [0 0 2; 0 0 1; 0.5 0 0];
            r = fp_unsteady(Du, res0, t, tc.run{:});
            [~, psi] = solve_unsteady(FlowInterface(Du, tc.ops), 0.8, ...
                tc.beta, res0.psi{1}, t, tc.ode{:});
            tc.verifyEqual(r.Q, order_matrix(psi), 'AbsTol', 1e-12);
        end

        function testPolydisperseIsWeightedAverage(tc)
            % Q = sum_j w_j Q_j, and each Q_j is the kernel result
            res0 = tc.initial(tc.D0, tc.Dr, tc.w);
            t = linspace(0, 2, 9);
            r = fp_unsteady(tc.D1, res0, t, tc.run{:});
            Qavg = squeeze(sum(r.Qrod .* reshape(tc.w, 1, 3), 2));
            tc.verifyEqual(r.Q, Qavg, 'AbsTol', 1e-14);
            f = FlowInterface(tc.D1, tc.ops);
            for j = 1:3
                [~, psi] = solve_unsteady(f, tc.Dr(j), tc.beta, ...
                    res0.psi{1,j}, t, tc.ode{:});
                tc.verifyEqual(squeeze(r.Qrod(:,j,:)), order_matrix(psi), ...
                    'AbsTol', 1e-12);
            end
        end

        function testDegeneratePolydisperseMatchesMonodisperse(tc)
            t = linspace(0, 2, 9);
            rm = fp_unsteady(tc.D1, tc.initial(tc.D0, 1, []), t, tc.run{:});
            rp = fp_unsteady(tc.D1, tc.initial(tc.D0, [1 1 1], [1 1 1]/3), ...
                t, tc.run{:});
            tc.verifyEqual(rp.Q, rm.Q, 'AbsTol', 1e-12);
        end

        function testLengthDependenceChangesResult(tc)
            t = linspace(0, 2, 9);
            rm = fp_unsteady(tc.D1, tc.initial(tc.D0, 1, []), t, tc.run{:});
            rp = fp_unsteady(tc.D1, tc.initial(tc.D0, [0.5 1.5], [0.5 0.5]), ...
                t, tc.run{:});
            tc.verifyGreaterThan(max(abs(rp.Q(end,:) - rm.Q(end,:))), 1e-3);
        end

        % ---------------------------------------------- exact and limits
        function testInitialStateIsSteadyState(tc)
            res0 = tc.initial(tc.D0, tc.Dr, tc.w);
            r = fp_unsteady(tc.D1, res0, linspace(0, 1, 5), tc.run{:});
            tc.verifyEqual(r.Q(1,:), res0.Q, 'AbsTol', 1e-12);
        end

        function testSameFlowIsStationary(tc)
            res0 = tc.initial(tc.D0, tc.Dr, tc.w);
            r = fp_unsteady(tc.D0, res0, linspace(0, 3, 7), tc.run{:});
            tc.verifyEqual(r.Q, repmat(res0.Q, 7, 1), 'AbsTol', 1e-9);
        end

        function testRelaxationIsExponential(tc)
            % Without flow, every l = 2 coefficient decays as
            % exp(-6 Dr t), so Q_j(t) = Q_j(0) exp(-6 Dr_j t) per rod
            res0 = tc.initial(tc.Du3, tc.Dr, tc.w);
            t = linspace(0, 1, 6);
            r = fp_unsteady(zeros(3), res0, t, tc.run{:});
            Q0 = squeeze(res0.Qrod(1,:,:));                    % n_rods x 6
            for j = 1:3
                ex = exp(-6*tc.Dr(j)*t(:)) * Q0(j,:);
                tc.verifyEqual(squeeze(r.Qrod(:,j,:)), ex, 'AbsTol', 1e-8);
            end
        end

        function testLongTimeLimitMatchesFpSteady(tc)
            res0 = tc.initial(tc.D0, tc.Dr, tc.w);
            r = fp_unsteady(tc.D1, res0, [0 15 30], tc.run{:});
            rs = fp_steady(tc.D1, tc.Dr, tc.beta, 'weights', tc.w, ...
                'Lmax', tc.Lmax, 'Ladaptive', false, 'store', false);
            tc.verifyEqual(r.Q(end,:), rs.Q, 'AbsTol', 1e-8);
        end

        function testConstantFunctionMatchesConstant(tc)
            res0 = tc.initial(tc.D0, tc.Dr, tc.w);
            t = linspace(0, 2, 9);
            rc = fp_unsteady(tc.D1, res0, t, tc.run{:});
            rf = fp_unsteady(@(s) tc.D1, res0, t, tc.run{:});
            tc.verifyEqual(rf.Q, rc.Q, 'AbsTol', 1e-9);
        end

        % ------------------------------------------------------- outputs
        function testOutputSizesAndInput(tc)
            res0 = tc.initial(tc.D0, tc.Dr, tc.w);
            t = linspace(0, 1, 5);
            r = fp_unsteady(tc.D1, res0, t, tc.run{:});
            tc.verifySize(r.Q, [5 6]);
            tc.verifySize(r.Qrod, [5 3 6]);
            tc.verifySize(r.Du, [5 2 2]);
            tc.verifyEqual(r.L, tc.Lmax*[1 1 1]);
            tc.verifyFalse(isfield(r, 'psi'));
            tc.verifyEqual(r.input.Du, tc.D1);
            tc.verifyEqual(r.input.L, r.L);
            tc.verifyEqual(r.input.initial, res0.input);
        end

        function testTimesAreColumn(tc)
            res0 = tc.initial(tc.D0, 1, []);
            r = fp_unsteady(tc.D1, res0, linspace(0, 1, 5), tc.run{:});
            tc.verifySize(r.t, [5 1]);
            tc.verifyEqual(r.t, linspace(0, 1, 5).');
        end

        function testVelocityGradientPerTime(tc)
            res0 = tc.initial(tc.D0, 1, []);
            t = linspace(0, 1, 5);
            g = @(s) (1 + s)*tc.D1;
            r = fp_unsteady(g, res0, t, tc.run{:});
            for k = 1:5
                tc.verifyEqual(squeeze(r.Du(k,:,:)), g(t(k)));
            end
            rc = fp_unsteady(tc.D1, res0, t, tc.run{:});
            tc.verifyEqual(squeeze(rc.Du(3,:,:)), tc.D1);
        end

        function testPsiAndLout(tc)
            res0 = tc.initial(tc.D0, tc.Dr, tc.w);
            t = linspace(0, 1, 5);
            r  = fp_unsteady(tc.D1, res0, t, 'psi', true, tc.run{:});
            r4 = fp_unsteady(tc.D1, res0, t, 'psi', true, 'Lout', 4, tc.run{:});
            tc.verifySize(r.psi, [1 3]);
            tc.verifySize(r.psi{2}, [5 idx(tc.Lmax, tc.Lmax, tc.Lmax)]);
            tc.verifySize(r4.psi{2}, [5 idx(4, 4, 4)]);
            tc.verifyEqual(r4.psi{2}, r.psi{2}(:, 1:idx(4, 4, 4)), 'AbsTol', 1e-12);
            tc.verifyEqual(r4.Q, r.Q, 'AbsTol', 1e-12);
            tc.verifyEqual(r.Qrod(:,2,:), reshape(order_matrix(r.psi{2}), 5, 1, 6), ...
                'AbsTol', 1e-15);
        end

        function testLminPadsInitialState(tc)
            Lmin = 16;
            res0 = tc.initial(tc.D0, tc.Dr, tc.w);
            t = linspace(0, 1, 5);
            r = fp_unsteady(tc.D1, res0, t, 'Lmin', Lmin, tc.run{:});
            tc.verifyEqual(r.L, Lmin*[1 1 1]);
            tc.verifyEqual(r.Q(1,:), res0.Q, 'AbsTol', 1e-12);
            % same as padding by hand and calling the kernel
            ops16 = build_operators(Lmin, 'store', false, 'alwaysread', false, ...
                                    'verbose', false);
            psi0 = [res0.psi{1,2}; zeros(idx(Lmin, Lmin, Lmin) ...
                - numel(res0.psi{1,2}), 1)];
            [~, psi] = solve_unsteady(FlowInterface(tc.D1, ops16), tc.Dr(2), ...
                tc.beta, psi0, t, tc.ode{:});
            tc.verifyEqual(squeeze(r.Qrod(:,2,:)), order_matrix(psi), 'AbsTol', 1e-12);
        end

        function testLminBelowInitialKeepsL(tc)
            res0 = tc.initial(tc.D0, 1, []);
            r = fp_unsteady(tc.D1, res0, linspace(0, 1, 3), 'Lmin', 4, tc.run{:});
            tc.verifyEqual(r.L, tc.Lmax);
        end

        % ------------------------------------------ verbose and store
        function testQuietByDefault(tc)
            res0 = tc.initial(tc.D0, 1, []);
            out = evalc('fp_unsteady(tc.D1, res0, linspace(0, 1, 3), tc.run{:});');
            tc.verifyEmpty(strtrim(out));
        end

        function testVerbosePrints(tc)
            res0 = tc.initial(tc.D0, tc.Dr, tc.w);
            out = evalc(['fp_unsteady(tc.D1, res0, linspace(0, 1, 3), ' ...
                         'tc.run{:}, ''verbose'', true);']);
            tc.verifyNotEmpty(strfind(out, 'rod 3/3'));
        end

        % ------------------------------------------------ input validation
        function testRejectsTooFewTimes(tc)
            res0 = tc.initial(tc.D0, 1, []);
            tc.verifyError(@() fp_unsteady(tc.D1, res0, [0 1], tc.run{:}), 'fp_unsteady:t');
            tc.verifyError(@() fp_unsteady(tc.D1, res0, [0 2 1], tc.run{:}), 'fp_unsteady:t');
        end

        function testRejectsInvalidInitialState(tc)
            noPsi = fp_steady(tc.D0, 1, tc.beta, 'Lmax', tc.Lmax, ...
                'Ladaptive', false, 'store', false);
            sweep = fp_steady(tc.D0, 1, tc.beta, 'rates', [1 2], 'psi', true, ...
                'Lmax', tc.Lmax, 'Ladaptive', false, 'store', false);
            t = linspace(0, 1, 3);
            tc.verifyError(@() fp_unsteady(tc.D1, noPsi, t, tc.run{:}), 'fp_unsteady:res0');
            tc.verifyError(@() fp_unsteady(tc.D1, sweep, t, tc.run{:}), 'fp_unsteady:res0');
        end

        function testRejectsOddLminLout(tc)
            res0 = tc.initial(tc.D0, 1, []);
            t = linspace(0, 1, 3);
            tc.verifyError(@() fp_unsteady(tc.D1, res0, t, 'Lmin', 5, tc.run{:}), ...
                'fp_unsteady:Lmin');
            tc.verifyError(@() fp_unsteady(tc.D1, res0, t, 'psi', true, ...
                'Lout', 3, tc.run{:}), 'fp_unsteady:Lout');
        end

        function testRejectsNonPlanarInitialForPlanarFlow(tc)
            % res0 from a 3D flow has m < 0 parts; a 2x2 flow cannot use it
            res0 = tc.initial(tc.Du3, tc.Dr, tc.w);
            tc.verifyError(@() fp_unsteady(tc.D1, res0, linspace(0, 1, 3), tc.run{:}), ...
                'solve_unsteady:notPlanar');
        end

        function testErrorWithoutIdentifierIsRaised(tc)
            % An error without identifier (here from a user-supplied Du(t))
            % is re-raised as 'fp_unsteady:rod' with the original as cause,
            % instead of silently continuing
            res0 = tc.initial(tc.D0, 1, []);
            t = linspace(0, 1, 3);
            tc.verifyError(@() fp_unsteady(@failingGradient, res0, t, tc.run{:}), ...
                'fp_unsteady:rod');
            try
                fp_unsteady(@failingGradient, res0, t, tc.run{:});
            catch err
                tc.verifySubstring(err.message, 'Rod 1 of 1');
                tc.verifyNotEmpty(err.cause);
                tc.verifySubstring(err.cause{1}.message, 'no identifier');
            end
        end
    end

    methods (Access = private)
        function res0 = initial(tc, Du, Dr, w)
            % Steady initial state at the class truncation, with psi
            args = {'psi', true, 'Lmax', tc.Lmax, 'Ladaptive', false, ...
                    'store', false};
            if ~isempty(w), args = [args, {'weights', w}]; end
            res0 = fp_steady(Du, Dr, tc.beta, args{:});
        end
    end
end

function D = failingGradient(t)
% xz shear at rate 4 that fails without an error identifier for t > 0.2
    if t > 0.2
        error('Du(t) failed (no identifier)');
    end
    D = [0 0; 4 0];
end