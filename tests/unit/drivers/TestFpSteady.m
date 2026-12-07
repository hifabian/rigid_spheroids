classdef TestFpSteady < matlab.unittest.TestCase
% Tests for fp_steady.m
%
% The driver is checked against direct solve_steady calls (same
% operators, same truncation), and for its bookkeeping: rate sweeps,
% polydisperse averaging, per-node beta, outputs and input validation.
%
% fp_steady builds its operators internally. The class runs in a
% temporary folder, so no stored operator files are read or written.
    properties
        Lmax = 16;
        ops;
        fixed;      % non-adaptive, class truncation, no files
        beta = 0.9;
        Du3 = [0 0.4 1.1; -0.3 0.2 0.7; 0.5 -0.6 -0.2];   % traceless, 3D
        Du2 = [0.3 0; 2.0 -0.3];                          % xz-plane
    end

    methods (TestClassSetup)
        function isolateAndBuild(tc)
            tc.applyFixture(matlab.unittest.fixtures.WorkingFolderFixture);
            tc.ops = build_operators(tc.Lmax, 'store', false, ...
                                     'alwaysread', false, 'verbose', false);
            tc.fixed = {'Lmax', tc.Lmax, 'Ladaptive', false, 'store', false};
        end
    end

    methods (Test)
        % ------------------------------------------- against solve_steady
        function testMonodisperseMatchesSolveSteady(tc)
            Dr = 0.8; rate = 2.5;
            r = fp_steady(tc.Du3, Dr, tc.beta, 'rates', rate, tc.fixed{:});
            Qd = order_matrix(tc.direct(tc.Du3, rate, Dr, tc.beta));
            tc.verifyEqual(r.Q, Qd(:).', 'AbsTol', 1e-12);
        end

        function testAdaptiveMatchesSolveSteady(tc)
            % First (only) rate starts at 'Lstart', as solve_steady does
            L = 32; Dr = 1.2; rate = 6;
            r = fp_steady(tc.Du3, Dr, tc.beta, 'rates', rate, 'Lmax', L, ...
                'Ladaptive', true, 'Lstart', 16, 'threshold', 1e-8, ...
                'store', false);
            ops32 = build_operators(L, 'store', false, 'alwaysread', false, ...
                                    'verbose', false);
            f = FlowInterface(tc.Du3, ops32); f.rate = rate;
            [psi, info] = solve_steady(f, Dr, tc.beta, 'Lmax', L, ...
                'Ladaptive', true, 'Lstart', 16, 'threshold', 1e-8);
            Qd = order_matrix(psi);
            tc.verifyEqual(r.Q, Qd(:).', 'AbsTol', 1e-12);
            tc.verifyEqual(r.L, info.Lused);
            tc.verifyEqual(r.converged, info.converged);
        end

        % ------------------------------------------------------ rate sweep
        function testRateSweepMatchesSeparateCalls(tc)
            % Unsorted rates: results are returned in input order
            rates = [4 0.5 2]; Dr = 1.5;
            r = fp_steady(tc.Du3, Dr, tc.beta, 'rates', rates, tc.fixed{:});
            for i = 1:numel(rates)
                ri = fp_steady(tc.Du3, Dr, tc.beta, 'rates', rates(i), ...
                    tc.fixed{:});
                tc.verifyEqual(r.Q(i,:), ri.Q, 'AbsTol', 1e-12);
            end
            tc.verifyEqual(r.input.rates, rates);
        end

        function testAdaptiveRateSweep(tc)
            % Warm-started adaptive sweep agrees with the resolved solve
            L = 32; rates = [8 0.1 2]; Dr = 1;
            common = {'Lmax', L, 'store', false, 'rates', rates};
            ra = fp_steady(tc.Du3, Dr, tc.beta, common{:}, ...
                'Ladaptive', true, 'Lstart', 4, 'threshold', 1e-8);
            rf = fp_steady(tc.Du3, Dr, tc.beta, common{:}, 'Ladaptive', false);
            tc.verifyTrue(all(ra.converged(:)));
            tc.verifyEqual(ra.Q, rf.Q, 'AbsTol', 1e-7);
        end

        function testPecletNumbers(tc)
            rates = [0.5 3]; Dr = [0.5 1 2]; w = [0.2 0.5 0.3];
            r = fp_steady(tc.Du3, Dr, tc.beta, 'rates', rates, ...
                'weights', w, tc.fixed{:});
            tc.verifyEqual(r.Pe, rates(:) ./ Dr(:).', 'AbsTol', 1e-15);
        end

        % --------------------------------------------------- polydispersity
        function testPolydisperseIsWeightedAverage(tc)
            % Q = sum_j w_j Q_j, and each Q_j is the monodisperse result
            % for that node (Dr_j, beta_j)
            Dr = [0.5 1 2]; beta = [0.9 0.8 0.95]; w = [0.2 0.5 0.3];
            rates = [1 3];
            r = fp_steady(tc.Du3, Dr, beta, 'rates', rates, ...
                'weights', w, tc.fixed{:});
            Qavg = squeeze(sum(r.Qrod .* reshape(w, 1, 3), 2));
            tc.verifyEqual(r.Q, Qavg, 'AbsTol', 1e-14);
            for j = 1:3
                rj = fp_steady(tc.Du3, Dr(j), beta(j), 'rates', rates, ...
                    tc.fixed{:});
                tc.verifyEqual(squeeze(r.Qrod(:,j,:)), rj.Q, 'AbsTol', 1e-12);
            end
        end

        function testDegeneratePolydisperseMatchesMonodisperse(tc)
            Dr = 1.3;
            rm = fp_steady(tc.Du3, Dr, tc.beta, 'rates', [1 4], tc.fixed{:});
            rp = fp_steady(tc.Du3, Dr*[1 1 1], tc.beta, 'rates', [1 4], ...
                'weights', [1 1 1]/3, tc.fixed{:});
            tc.verifyEqual(rp.Q, rm.Q, 'AbsTol', 1e-12);
        end

        function testScalarBetaIsExpanded(tc)
            Dr = [0.5 2]; w = [0.4 0.6];
            r1 = fp_steady(tc.Du3, Dr, tc.beta, 'weights', w, tc.fixed{:});
            r2 = fp_steady(tc.Du3, Dr, tc.beta*[1 1], 'weights', w, tc.fixed{:});
            tc.verifyEqual(r1.Q, r2.Q);
            tc.verifyEqual(r1.input.beta, tc.beta*[1 1]);
        end

        function testLengthDependenceChangesResult(tc)
            % Genuinely different Dr must not reduce to the monodisperse Q
            rm = fp_steady(tc.Du3, 1, tc.beta, 'rates', 3, tc.fixed{:});
            rp = fp_steady(tc.Du3, [0.5 1 1.5], tc.beta, 'rates', 3, ...
                'weights', [0.25 0.5 0.25], tc.fixed{:});
            tc.verifyGreaterThan(max(abs(rp.Q - rm.Q)), 1e-3);
        end

        % ---------------------------------------------------- physics checks
        function testZeroFlowIsIsotropic(tc)
            r1 = fp_steady(zeros(3), 1, tc.beta, tc.fixed{:});
            r2 = fp_steady(tc.Du3, 1, tc.beta, 'rates', 0, tc.fixed{:});
            tc.verifyEqual(r1.Q, zeros(1, 6), 'AbsTol', 1e-14);
            tc.verifyEqual(r2.Q, zeros(1, 6), 'AbsTol', 1e-14);
        end

        function testOnlyRateOverDrMatters(tc)
            a = 3.7;
            r1 = fp_steady(tc.Du3, 1, tc.beta, 'rates', [1 2], tc.fixed{:});
            r2 = fp_steady(tc.Du3, a, tc.beta, 'rates', a*[1 2], tc.fixed{:});
            r3 = fp_steady(a*tc.Du3, a, tc.beta, 'rates', [1 2], tc.fixed{:});
            tc.verifyEqual(r2.Q, r1.Q, 'AbsTol', 1e-12);
            tc.verifyEqual(r3.Q, r1.Q, 'AbsTol', 1e-12);
        end

        function testPlanarMatchesFull(tc)
            D3 = zeros(3); D3([1 3], [1 3]) = tc.Du2;
            r2 = fp_steady(tc.Du2, 1, tc.beta, 'rates', [1 3], tc.fixed{:});
            r3 = fp_steady(D3, 1, tc.beta, 'rates', [1 3], tc.fixed{:});
            tc.verifyEqual(r2.Q, r3.Q, 'AbsTol', 1e-12);
            tc.verifyEqual(r2.Q(:, [4 5]), zeros(2, 2));   % qxqy = qyqz = 0
        end

        % ------------------------------------------------------- outputs
        function testOutputSizesAndInput(tc)
            rates = [1 2 3 4]; Dr = [0.5 2]; w = [0.3 0.7];
            r = fp_steady(tc.Du3, Dr, tc.beta, 'rates', rates, ...
                'weights', w, tc.fixed{:});
            tc.verifySize(r.Q, [4 6]);
            tc.verifySize(r.Qrod, [4 2 6]);
            tc.verifySize(r.Pe, [4 2]);
            tc.verifySize(r.L, [4 2]);
            tc.verifySize(r.converged, [4 2]);
            tc.verifyFalse(isfield(r, 'psi'));
            tc.verifyEqual(r.L, tc.Lmax*ones(4, 2));
            tc.verifyEqual(r.input.Du0, tc.Du3);
            tc.verifyEqual(r.input.Dr, Dr);
            tc.verifyEqual(r.input.rates, rates);
            tc.verifyEqual(r.input.weights, w);
        end

        function testPsiOutput(tc)
            Dr = [0.5 2]; w = [0.3 0.7];
            r = fp_steady(tc.Du3, Dr, tc.beta, 'rates', [1 3], ...
                'weights', w, 'psi', true, tc.fixed{:});
            tc.verifySize(r.psi, [2 2]);
            for i = 1:2
                for j = 1:2
                    psi = r.psi{i,j};
                    tc.verifySize(psi, [idx(tc.Lmax, tc.Lmax, tc.Lmax) 1]);
                    tc.verifyEqual(sqrt(4*pi)*psi(1), 1, 'AbsTol', 1e-14);
                    Q = order_matrix(psi);
                    tc.verifyEqual(squeeze(r.Qrod(i,j,:)), Q(:), 'AbsTol', 1e-15);
                end
            end
        end

        function testLoutTrimsPsi(tc)
            args = {'rates', [1 3], 'weights', [0.3 0.7], 'psi', true};
            full = fp_steady(tc.Du3, [0.5 2], tc.beta, args{:}, tc.fixed{:});
            cut  = fp_steady(tc.Du3, [0.5 2], tc.beta, args{:}, 'Lout', 4, ...
                tc.fixed{:});
            tc.verifySize(cut.psi{2,1}, [idx(4, 4, 4) 1]);
            tc.verifyEqual(cut.psi{2,1}, full.psi{2,1}(1:idx(4, 4, 4)));
            tc.verifyEqual(cut.Q, full.Q);                % Q from full solution
            tc.verifyEqual(cut.input.Lout, 4);
            big = fp_steady(tc.Du3, 1, tc.beta, 'psi', true, 'Lout', 2*tc.Lmax, ...
                tc.fixed{:});
            tc.verifySize(big.psi{1}, [idx(tc.Lmax, tc.Lmax, tc.Lmax) 1]);
        end

        % ------------------------------------------------ input validation
        function testRejectsTimeDependentFlow(tc)
            tc.verifyError(@() fp_steady(@(t) tc.Du3, 1, tc.beta, tc.fixed{:}), ...
                'fp_steady:Du0');
        end

        function testRejectsInvalidDr(tc)
            tc.verifyError(@() fp_steady(tc.Du3, 0, tc.beta, tc.fixed{:}), ...
                'fp_steady:Dr');
            tc.verifyError(@() fp_steady(tc.Du3, Inf, tc.beta, tc.fixed{:}), ...
                'fp_steady:Dr');
        end

        function testRejectsInvalidBeta(tc)
            tc.verifyError(@() fp_steady(tc.Du3, [1 2], [0.9 0.8 0.7], ...
                'weights', [0.5 0.5], tc.fixed{:}), 'fp_steady:beta');
        end

        function testRejectsInvalidWeights(tc)
            tc.verifyError(@() fp_steady(tc.Du3, [1 2], tc.beta, ...
                tc.fixed{:}), 'fp_steady:weights');                 % missing
            tc.verifyError(@() fp_steady(tc.Du3, [1 2], tc.beta, ...
                'weights', [1 0 0], tc.fixed{:}), 'fp_steady:weights');  % length
            tc.verifyError(@() fp_steady(tc.Du3, [1 2], tc.beta, ...
                'weights', [0.5 0.6], tc.fixed{:}), 'fp_steady:weights');% sum
        end

        function testRejectsNonFiniteRates(tc)
            tc.verifyError(@() fp_steady(tc.Du3, 1, tc.beta, ...
                'rates', [1 NaN], tc.fixed{:}), 'fp_steady:rates');
        end

        function testRejectsInvalidLout(tc)
            tc.verifyError(@() fp_steady(tc.Du3, 1, tc.beta, 'psi', true, ...
                'Lout', 3, tc.fixed{:}), 'fp_steady:Lout');
            tc.verifyError(@() fp_steady(tc.Du3, 1, tc.beta, 'Lout', [2 4], ...
                tc.fixed{:}), 'fp_steady:Lout');
        end
    end

    methods (Access = private)
        function psi = direct(tc, Du, rate, Dr, beta)
            f = FlowInterface(Du, tc.ops); f.rate = rate;
            psi = solve_steady(f, Dr, beta, 'Lmax', tc.Lmax, 'Ladaptive', false);
        end
    end
end