classdef TestToRealSpace < matlab.unittest.TestCase
% Tests for to_real_space.m (needs the harmonicY submodule in src/external)
    properties
        THETA; CHI;
    end

    methods (TestClassSetup)
        function setup(tc)
            tc.assumeEqual(exist('harmonicY', 'file'), 2, ...
                'harmonicY not on the path (git submodule update --init).');
            [tc.THETA, tc.CHI] = meshgrid(linspace(0, pi, 7), linspace(0, 2*pi, 9));
        end
    end

    methods (Test)
        function testIsotropic(tc)
            psi = zeros(idx(4, 4, 4), 1); psi(1) = 1/sqrt(4*pi);
            tc.verifyEqual(to_real_space(psi, tc.THETA, tc.CHI, 4, 0), ...
                ones(size(tc.THETA))/(4*pi), 'AbsTol', 1e-14);
        end

        function testThresholdBranch(tc)
            % Lrecon <= 0 drops coefficients at or below the threshold
            rng(4); psi = randn(idx(4, 4, 4), 1);
            psiCut = psi; psiCut(abs(psi) <= 0.5) = 0;
            tc.verifyEqual(to_real_space(psi, tc.THETA, tc.CHI, 0, 0.5), ...
                to_real_space(psiCut, tc.THETA, tc.CHI, 4, 0), 'AbsTol', 1e-12);
        end
    end
end