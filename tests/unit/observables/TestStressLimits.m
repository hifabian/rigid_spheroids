classdef TestStressLimits < matlab.unittest.TestCase
% Physical limits of stress_tensor applied to steady fp_steady solutions
%
% Units: stress in n kT, Pe = rate / Dr, viscosities S/Pe in n kT / Dr,
% normal stress coefficients N/Pe^2 in n kT / Dr^2. Flows (xz-plane):
%
%   shear       Du = [0 0; 1 0]           eta   = s_xz / Pe
%   planar      Du = [1 0; 0 -1]          eta_P = (s_xx - s_zz) / Pe
%   uniaxial    Du = diag(-1/2, -1/2, 1)  eta_U = (s_zz - s_xx) / Pe
%
% Weak flow (Pe -> 0), from psi = (1 + beta Pe q.E.q / 2)/(4 pi):
%   <qq> - I/3 = beta Pe E / 15,  <qqqq>:E = 2 E / 15
%   => eta0 = Ce beta / 30 + Cv / 15        (= 2/15 for rods)
%   => Trouton ratios eta_P/eta0 = 4, eta_U/eta0 = 3
%   rods: Psi1 = N1/Pe^2 = 1/30, N2/N1 = -1/7
%
% Strong extension (Pe -> inf, rods): Gaussian spread around the
% stretching axis with variances Dr/(rate * k) gives, for both planar
% and uniaxial extension,
%   eta_ext = Cv + (Ce - 4 Cv) / Pe + O(Pe^-2)  (= 1/2 + 1/Pe)
%
% fp_steady builds its operators internally. The class runs in a
% temporary folder, so no stored operator files are read or written.
    properties
        Ce = 3;
        Cv = 1/2;
        Dr = 2;     % rates = Pe * Dr, so Pe = rate/Dr is exercised
        fixed = {'Lmax', 32, 'Ladaptive', false, 'store', false, 'Lout', 4};
    end

    methods (TestClassSetup)
        function isolate(tc)
            tc.applyFixture(matlab.unittest.fixtures.WorkingFolderFixture);
        end
    end

    methods (Test)
        % --------------------------------------------------- weak flow
        function testZeroShearViscosity(tc)
            Pe = 1e-4;
            for beta = [1 0.5]
                S = tc.stress([0 0; 1 0], beta, Pe, tc.fixed);
                tc.verifyEqual(S(6)/Pe, tc.Ce*beta/30 + tc.Cv/15, 'RelTol', 1e-6);
            end
        end

        function testWeakFlowTroutonRatios(tc)
            Pe = 1e-4;
            for beta = [1 0.7]
                S = tc.stress([0 0; 1 0], beta, Pe, tc.fixed);
                eta = S(6)/Pe;
                S = tc.stress([1 0; 0 -1], beta, Pe, tc.fixed);
                tc.verifyEqual((S(1) - S(3))/Pe/eta, 4, 'RelTol', 1e-4);
                S = tc.stress(diag([-0.5 -0.5 1]), beta, Pe, tc.fixed);
                tc.verifyEqual((S(3) - S(1))/Pe/eta, 3, 'RelTol', 1e-4);
            end
        end

        function testWeakFlowNormalStresses(tc)
            % Rods: Psi1,0 = 1/30, N2/N1 = -1/7 (both O(Pe^2))
            Pe = 1e-3;
            S = tc.stress([0 0; 1 0], 1, Pe, tc.fixed);
            N1 = S(1) - S(3);                  % flow x, gradient z
            N2 = S(3) - S(2);                  % gradient z, vorticity y
            tc.verifyEqual(N1/Pe^2, 1/30, 'RelTol', 1e-4);
            tc.verifyEqual(N2/N1, -1/7, 'RelTol', 1e-4);
        end

        % ------------------------------------------------- strong flow
        function testStrongExtensionLimit(tc)
            % Pe*(eta_ext - Cv) -> Ce - 4 Cv; Richardson removes O(1/Pe)
            Pe = [30 100];
            opt = {'Lmax', 256, 'Ladaptive', true, 'threshold', 1e-10, ...
                   'store', false, 'Lout', 4};
            S = tc.stress([1 0; 0 -1], 1, Pe, opt);
            fP = Pe(:).*((S(:,1) - S(:,3))./Pe(:) - tc.Cv);
            S = tc.stress(diag([-0.5 -0.5 1]), 1, Pe, opt);
            fU = Pe(:).*((S(:,3) - S(:,1))./Pe(:) - tc.Cv);
            rich = @(f) (Pe(2)*f(2) - Pe(1)*f(1))/(Pe(2) - Pe(1));
            tc.verifyEqual(rich(fP), tc.Ce - 4*tc.Cv, 'AbsTol', 1e-2);
            tc.verifyEqual(rich(fU), tc.Ce - 4*tc.Cv, 'AbsTol', 1e-2);
        end

        function testShearThinningAndNormalStressSigns(tc)
            Pe = [1e-2 1 10 50];
            opt = {'Lmax', 256, 'Ladaptive', true, 'threshold', 1e-10, ...
                   'store', false, 'Lout', 4};
            S = tc.stress([0 0; 1 0], 1, Pe, opt);
            eta = S(:,6)./Pe(:);
            tc.verifyTrue(all(diff(eta) < 0), 'shear viscosity must decrease');
            tc.verifyTrue(all(S(:,1) - S(:,3) > 0), 'N1 must be positive');
            tc.verifyTrue(all(S(:,3) - S(:,2) < 0), 'N2 must be negative');
        end

        % --------------------------------------------------- covariance
        function testRotatedFlowIsCovariant(tc)
            % Du' = R Du R' gives psi(R' q) and S' = R S R'. The truncated
            % solution rotates exactly (rotations preserve l).
            Du = [0 0.4 1.1; -0.3 0.2 0.7; 0.5 -0.6 -0.2];
            [R, ~] = qr([1 2 0.5; -0.3 1 2; 0.7 -1 1]);
            R = R*det(R);                       % proper rotation
            S  = tc.mat(tc.stress(Du, 0.8, 2, tc.fixed));
            Sr = tc.mat(tc.stress(R*Du*R.', 0.8, 2, tc.fixed));
            tc.verifyEqual(Sr, R*S*R.', 'AbsTol', 1e-12);
        end
    end

    methods (Access = private)
        function S = stress(tc, Du, beta, Pe, opt)
            r = fp_steady(Du, tc.Dr, beta, 'rates', Pe*tc.Dr, 'psi', true, opt{:});
            S = stress_tensor(r.psi, Du, r.input.rates(:)/tc.Dr, ...
                              'Celastic', tc.Ce, 'Cviscous', tc.Cv);
        end
    end

    methods (Static, Access = private)
        function A = mat(v)
            A = [v(1) v(4) v(6); v(4) v(2) v(5); v(6) v(5) v(3)];
        end
    end
end