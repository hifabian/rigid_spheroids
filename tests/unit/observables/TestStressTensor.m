classdef TestStressTensor < matlab.unittest.TestCase
% Tests for stress_tensor.m (no solver involved)
%
%   sigma / (n kT) = Ce (<qq> - I/3) + Cv Pe <qqqq> : E
%
% Moments are checked against independent references:
%   - isotropic state:   <qqqq> : E = 2/15 E (E traceless)
%   - elastic part:      Ce * order_matrix(psi)
%   - axisymmetric psi:  1D integrals over z = cos(theta) with explicit
%                        Legendre polynomials (tests the l = 4 terms)
% and against symmetries (rotation about z, x <-> y swap), which mix all
% m of the l = 2 and l = 4 coefficients. Physical limits that need the
% solver are in TestStressLimits.
    properties
        Ce = 3;
        Cv = 1/2;
        b00 = 1/sqrt(4*pi);
        Du3 = [0 0.4 1.1; -0.3 0.2 0.7; 0.5 -0.6 -0.2];   % traceless, 3D
        Du2 = [0.3 0; 2.0 -0.3];                          % xz-plane
    end

    methods (Test)
        % ------------------------------------------------ isotropic state
        function testIsotropicNoFlowIsZero(tc)
            S = stress_tensor(tc.iso(), zeros(3), 5);
            tc.verifyEqual(S, zeros(1,6), 'AbsTol', 1e-14);
        end

        function testIsotropicViscousPart(tc)
            % <q_i q_j q_k q_l> = (d_ij d_kl + d_ik d_jl + d_il d_jk)/15
            % => <qqqq>:E = 2/15 E for traceless E; elastic part vanishes
            Pe = 2.5;
            S = stress_tensor(tc.iso(), tc.Du3, Pe);
            E = (tc.Du3 + tc.Du3.')/2;
            tc.verifyEqual(S, tc.Cv*Pe*2/15*tc.vec(E), 'AbsTol', 1e-14);
        end

        function testIsotropicTroutonRatios(tc)
            % Newtonian-like isotropic response: planar 4, uniaxial 3
            Pe = 1;
            S = stress_tensor(tc.iso(), [0 0; 1 0], Pe);
            eta = S(6)/Pe;
            S = stress_tensor(tc.iso(), [1 0; 0 -1], Pe);
            tc.verifyEqual((S(1) - S(3))/Pe/eta, 4, 'RelTol', 1e-13);
            S = stress_tensor(tc.iso(), diag([-0.5 -0.5 1]), Pe);
            tc.verifyEqual((S(3) - S(1))/Pe/eta, 3, 'RelTol', 1e-13);
        end

        % ------------------------------------------------- elastic part
        function testElasticMatchesOrderMatrix(tc)
            psi = tc.randPsi(3, 6, 1);
            S = stress_tensor(psi, zeros(3), 7);      % no flow: elastic only
            tc.verifyEqual(S, tc.Ce*order_matrix(psi), 'AbsTol', 1e-13);
        end

        function testElasticIndependentOfPe(tc)
            psi = tc.randPsi(1, 4, 2);
            Ce1 = {'Cviscous', 0};
            tc.verifyEqual(stress_tensor(psi, tc.Du3, 0.1, Ce1{:}), ...
                           stress_tensor(psi, tc.Du3, 100, Ce1{:}), 'AbsTol', 1e-14);
        end

        % ----------------------------------- fourth moment (independent)
        function testAxisymmetricUniaxial(tc)
            % psi(z) with l = 0, 2, 4 only; E = diag(-1/2, -1/2, 1)
            [avg, b] = tc.axisymmetric(0.08, 0.05);
            Pe = 1.7;
            S = stress_tensor(b, diag([-0.5 -0.5 1]), Pe);
            qEq = @(z) (3*z.^2 - 1)/2;
            x2 = @(z) (1 - z.^2)/2;                   % <x^2 | z>
            sxx = tc.Ce*(avg(x2) - 1/3) + tc.Cv*Pe*avg(@(z) x2(z).*qEq(z));
            szz = tc.Ce*(avg(@(z) z.^2) - 1/3) + tc.Cv*Pe*avg(@(z) z.^2.*qEq(z));
            tc.verifyEqual(S, [sxx sxx szz 0 0 0], 'AbsTol', 1e-13);
        end

        function testAxisymmetricPlanar(tc)
            % E = diag(1, 0, -1) is not axisymmetric: tests the split of
            % <x^4> = 3/8 <s^4> and <x^2 y^2> = 1/8 <s^4>, s^2 = 1 - z^2
            [avg, b] = tc.axisymmetric(-0.06, 0.04);
            Pe = 0.9;
            S = stress_tensor(b, [1 0; 0 -1], Pe);
            s4 = avg(@(z) (1 - z.^2).^2);
            s2z2 = avg(@(z) (1 - z.^2).*z.^2);
            z4 = avg(@(z) z.^4);
            x2 = avg(@(z) (1 - z.^2)/2);
            z2 = avg(@(z) z.^2);
            sxx = tc.Ce*(x2 - 1/3) + tc.Cv*Pe*(3/8*s4 - s2z2/2);
            syy = tc.Ce*(x2 - 1/3) + tc.Cv*Pe*(1/8*s4 - s2z2/2);
            szz = tc.Ce*(z2 - 1/3) + tc.Cv*Pe*(s2z2/2 - z4);
            tc.verifyEqual(S, [sxx syy szz 0 0 0], 'AbsTol', 1e-13);
        end

        % ---------------------------------------------------- symmetries
        function testRotationAboutZ(tc)
            % f'(q) = f(R' q):  (C, S)_m -> rotation by m*alpha
            psi = tc.randPsi(1, 4, 3);
            a = 0.7;
            R = [cos(a) -sin(a) 0; sin(a) cos(a) 0; 0 0 1];
            Pe = 1.3;
            S  = tc.mat(stress_tensor(psi, tc.Du3, Pe));
            Sr = tc.mat(stress_tensor(tc.rotateZ(psi, a), R*tc.Du3*R.', Pe));
            tc.verifyEqual(Sr, R*S*R.', 'AbsTol', 1e-13);
        end

        function testSwapXY(tc)
            % f'(q) = f(P q), P swaps x and y: phi -> pi/2 - phi
            psi = tc.randPsi(1, 4, 4);
            P = [0 1 0; 1 0 0; 0 0 1];
            Pe = 0.8;
            S  = tc.mat(stress_tensor(psi, tc.Du3, Pe));
            Sp = tc.mat(stress_tensor(tc.swapXY(psi), P*tc.Du3*P, Pe));
            tc.verifyEqual(Sp, P*S*P, 'AbsTol', 1e-13);
        end

        % -------------------------------------------- velocity gradient
        function testOnlySymmetricPartMatters(tc)
            psi = tc.randPsi(2, 4, 5);
            A = [0 1 -2; -1 0 0.5; 2 -0.5 0];             % antisymmetric
            S = stress_tensor(psi, tc.Du3, 2);
            tc.verifyEqual(stress_tensor(psi, tc.Du3.', 2), S, 'AbsTol', 1e-14);
            tc.verifyEqual(stress_tensor(psi, tc.Du3 + A, 2), S, 'AbsTol', 1e-14);
        end

        function testPlanarMatchesEmbedded(tc)
            psi = tc.randPsi(2, 4, 6);
            Du = zeros(3); Du([1 3], [1 3]) = tc.Du2;
            tc.verifyEqual(stress_tensor(psi, tc.Du2, 3), ...
                           stress_tensor(psi, Du, 3), 'AbsTol', 1e-15);
        end

        % ------------------------------------------------ Pe, prefactors
        function testLinearInPe(tc)
            psi = tc.randPsi(1, 4, 7);
            S0 = stress_tensor(psi, tc.Du3, 0);
            S1 = stress_tensor(psi, tc.Du3, 1);
            tc.verifyEqual(stress_tensor(psi, tc.Du3, 4.2), S0 + 4.2*(S1 - S0), ...
                'AbsTol', 1e-13);
        end

        function testPrefactors(tc)
            psi = tc.randPsi(1, 4, 8);
            Pe = 1.5;
            Se = stress_tensor(psi, tc.Du3, Pe, 'Celastic', 1, 'Cviscous', 0);
            Sv = stress_tensor(psi, tc.Du3, Pe, 'Celastic', 0, 'Cviscous', 1);
            tc.verifyEqual(stress_tensor(psi, tc.Du3, Pe), ...
                           tc.Ce*Se + tc.Cv*Sv, 'AbsTol', 1e-14);
            tc.verifyEqual(stress_tensor(psi, tc.Du3, Pe, 'Celastic', 2, 'Cviscous', 5), ...
                           2*Se + 5*Sv, 'AbsTol', 1e-14);
        end

        % ------------------------------------------------- normalization
        function testScaleInvariant(tc)
            psi = tc.randPsi(2, 4, 9);
            tc.verifyEqual(stress_tensor(2.5*psi, tc.Du3, 2), ...
                           stress_tensor(psi, tc.Du3, 2), 'AbsTol', 1e-14);
        end

        function testNormalizeOff(tc)
            % With int(psi) = 1 nothing changes; otherwise the moments
            % scale with c while the -I/3 does not
            psi = tc.randPsi(1, 4, 10);
            c = 1.7;
            S = stress_tensor(psi, tc.Du3, 2);
            tc.verifyEqual(stress_tensor(psi, tc.Du3, 2, 'normalize', false), S, ...
                'AbsTol', 1e-14);
            tc.verifyEqual(stress_tensor(c*psi, tc.Du3, 2, 'normalize', false), ...
                c*S + tc.Ce*(c - 1)/3*[1 1 1 0 0 0], 'AbsTol', 1e-14);
        end

        function testIgnoresHigherL(tc)
            psi = tc.randPsi(2, 8, 11);
            tc.verifyEqual(stress_tensor(psi, tc.Du3, 2), ...
                           stress_tensor(psi(:, 1:15), tc.Du3, 2), 'AbsTol', 0);
        end

        % --------------------------------------------------- input shapes
        function testRowAndColumnVector(tc)
            psi = tc.randPsi(1, 4, 12);
            S = stress_tensor(psi, tc.Du3, 2);
            tc.verifySize(S, [1 6]);
            tc.verifyEqual(stress_tensor(psi(:), tc.Du3, 2), S, 'AbsTol', 0);
        end

        function testMatrixRowsWithVectorPe(tc)
            psi = tc.randPsi(4, 4, 13);
            Pe = [0.5; 1; 2; 8];
            S = stress_tensor(psi, tc.Du3, Pe);
            tc.verifySize(S, [4 6]);
            for k = 1:4
                tc.verifyEqual(S(k,:), stress_tensor(psi(k,:), tc.Du3, Pe(k)), ...
                    'AbsTol', 1e-14);
            end
            % row or column Pe
            tc.verifyEqual(stress_tensor(psi, tc.Du3, Pe.'), S, 'AbsTol', 0);
        end

        function testScalarPeBroadcasts(tc)
            psi = tc.randPsi(3, 4, 14);
            tc.verifyEqual(stress_tensor(psi, tc.Du3, 2), ...
                           stress_tensor(psi, tc.Du3, [2 2 2]), 'AbsTol', 0);
        end

        function testCellColumnAndRow(tc)
            psi = tc.randPsi(3, 4, 15);
            C = {psi(1,:).'; psi(2,:).'; psi(3,:).'};     % column vectors
            Pe = [1 2 3];
            S = stress_tensor(psi, tc.Du3, Pe);
            tc.verifyEqual(stress_tensor(C, tc.Du3, Pe), S, 'AbsTol', 0);
            tc.verifyEqual(stress_tensor(C.', tc.Du3, Pe), S, 'AbsTol', 0);
        end

        function testCellMatrixLayout(tc)
            % n_rates x n_rods cell (fp_steady) -> n_rates x n_rods x 6,
            % Pe matched element-wise; entries may differ in length
            nr = 3; nb = 2;
            C = cell(nr, nb);
            Pe = (1:nr).' ./ [1 4];
            for i = 1:nr
                for j = 1:nb
                    C{i,j} = tc.randPsi(1, 4 + 2*(i + j > 3), 20 + 3*i + j).';
                end
            end
            S = stress_tensor(C, tc.Du2, Pe);
            tc.verifySize(S, [nr nb 6]);
            for i = 1:nr
                for j = 1:nb
                    tc.verifyEqual(reshape(S(i,j,:), 1, 6), ...
                        stress_tensor(C{i,j}, tc.Du2, Pe(i,j)), 'AbsTol', 1e-14);
                end
            end
        end

        % --------------------------------------------------------- errors
        function testRejectsBadDu(tc)
            psi = tc.iso();
            tc.verifyError(@() stress_tensor(psi, ones(2,3), 1), 'stress_tensor:size');
            tc.verifyError(@() stress_tensor(psi, eye(4), 1), 'stress_tensor:size');
        end

        function testRejectsShortPsi(tc)
            tc.verifyError(@() stress_tensor(ones(1,10), tc.Du3, 1), 'stress_tensor:Lmax');
            tc.verifyError(@() stress_tensor({tc.iso(), ones(6,1)}, tc.Du3, 1), ...
                'stress_tensor:Lmax');
        end

        function testRejectsPeLength(tc)
            psi = tc.randPsi(3, 4, 16);
            tc.verifyError(@() stress_tensor(psi, tc.Du3, [1 2]), 'stress_tensor:Pe');
            tc.verifyError(@() stress_tensor(num2cell(psi, 2), tc.Du3, ones(1,4)), ...
                'stress_tensor:Pe');
        end
    end

    methods (Access = private)
        function psi = iso(tc)
            psi = zeros(1, 15); psi(1) = tc.b00;
        end

        function psi = randPsi(tc, n, L, seed)
            % n random states up to l = L, normalized (b00 = 1/sqrt(4 pi))
            rng(seed);
            psi = 0.05*randn(n, idx(L, L, L));
            psi(:, 1) = tc.b00;
        end

        function [avg, b] = axisymmetric(tc, b20, b40)
            % psi = b00 Y00 + b20 Y20 + b40 Y40 and <g(z)> by 1D integrals
            b = zeros(1, 15);
            b(idx(0,0,4)) = tc.b00; b(idx(2,0,4)) = b20; b(idx(4,0,4)) = b40;
            P2 = @(z) (3*z.^2 - 1)/2;
            P4 = @(z) (35*z.^4 - 30*z.^2 + 3)/8;
            f = @(z) tc.b00/sqrt(4*pi) + b20*sqrt(5/(4*pi))*P2(z) ...
                   + b40*sqrt(9/(4*pi))*P4(z);
            Z = integral(f, -1, 1, 'AbsTol', 1e-15, 'RelTol', 1e-14);
            avg = @(g) integral(@(z) f(z).*g(z), -1, 1, ...
                                'AbsTol', 1e-15, 'RelTol', 1e-14) / Z;
        end
    end

    methods (Static, Access = private)
        function v = vec(A)
            v = [A(1,1) A(2,2) A(3,3) A(1,2) A(2,3) A(3,1)];
        end

        function A = mat(v)
            A = [v(1) v(4) v(6); v(4) v(2) v(5); v(6) v(5) v(3)];
        end

        function out = rotateZ(psi, a)
            % f(phi - a): C' = C cos(ma) - S sin(ma), S' = C sin(ma) + S cos(ma)
            L = lmdx(numel(psi)); out = psi;
            for l = 0:2:L
                for m = 1:l
                    c = psi(idx(l,m,L)); s = psi(idx(l,-m,L));
                    out(idx(l,m,L))  = c*cos(m*a) - s*sin(m*a);
                    out(idx(l,-m,L)) = c*sin(m*a) + s*cos(m*a);
                end
            end
        end

        function out = swapXY(psi)
            % f(pi/2 - phi): C' = C cos(m pi/2) + S sin(m pi/2),
            %                S' = C sin(m pi/2) - S cos(m pi/2)
            L = lmdx(numel(psi)); out = psi;
            for l = 0:2:L
                for m = 1:l
                    c = psi(idx(l,m,L)); s = psi(idx(l,-m,L));
                    cm = round(cos(m*pi/2)); sm = round(sin(m*pi/2));
                    out(idx(l,m,L))  = c*cm + s*sm;
                    out(idx(l,-m,L)) = c*sm - s*cm;
                end
            end
        end
    end
end