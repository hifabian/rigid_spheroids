classdef TestToRealSpace < matlab.unittest.TestCase
% Tests for to_real_space.m
%
% References are independent of the recursion used in to_real_space:
% a direct sum with MATLAB's (unnormalized) legendre for low l, and
% Parseval's identity (orthonormality) on a Gauss grid for high l.
    properties
        THETA; CHI;
    end

    methods (TestClassSetup)
        function setup(tc)
            [tc.THETA, tc.CHI] = meshgrid(linspace(0, pi, 7), linspace(0, 2*pi, 9));
        end
    end

    methods (Test)
        function testIsotropic(tc)
            psi = zeros(idx(4, 4, 4), 1); psi(1) = 1/sqrt(4*pi);
            tc.verifyEqual(to_real_space(psi, tc.THETA, tc.CHI, 4, 0), ...
                ones(size(tc.THETA))/(4*pi), 'AbsTol', 1e-14);
        end

        function testMatchesDirectSum(tc)
            L = 12; rng(1); b = randn(idx(L, L, L), 1);
            ref = TestToRealSpace.direct(b, tc.THETA, tc.CHI);
            tc.verifyEqual(to_real_space(b, tc.THETA, tc.CHI, L, 0), ref, ...
                'AbsTol', 1e-12);
        end

        function testScatteredPoints(tc)
            % Points that are not on a tensor grid
            L = 8; rng(2); b = randn(idx(L, L, L), 1);
            th = pi*rand(20, 1); ch = 2*pi*rand(20, 1);
            tc.verifyEqual(to_real_space(b, th, ch, L, 0), ...
                TestToRealSpace.direct(b, th, ch), 'AbsTol', 1e-12);
        end

        function testRowAndColumnVector(tc)
            rng(3); b = randn(idx(6, 6, 6), 1);
            tc.verifyEqual(to_real_space(b.', tc.THETA, tc.CHI, 6, 0), ...
                to_real_space(b, tc.THETA, tc.CHI, 6, 0), 'AbsTol', 0);
        end

        function testLreconTruncates(tc)
            rng(5); b = randn(idx(8, 8, 8), 1);
            bt = b; bt(idx(4, 4, 8)+1:end) = 0;
            tc.verifyEqual(to_real_space(b, tc.THETA, tc.CHI, 4, 0), ...
                to_real_space(bt, tc.THETA, tc.CHI, 8, 0), 'AbsTol', 1e-14);
        end

        function testThresholdBranch(tc)
            % Lrecon <= 0 drops coefficients at or below the threshold
            rng(4); psi = randn(idx(4, 4, 4), 1);
            psiCut = psi; psiCut(abs(psi) <= 0.5) = 0;
            tc.verifyEqual(to_real_space(psi, tc.THETA, tc.CHI, 0, 0.5), ...
                to_real_space(psiCut, tc.THETA, tc.CHI, 4, 0), 'AbsTol', 1e-12);
        end

        function testParsevalHighDegree(tc)
            % int psi^2 = sum b^2 for orthonormal harmonics, up to l = 256
            L = 256; rng(6); b = randn(idx(L, L, L), 1);
            nth = L + 2; nch = 2*L + 4;
            [x, w] = TestToRealSpace.gauss_legendre(nth);
            [T, C] = meshgrid(acos(x), (0:nch-1)*2*pi/nch);
            F = to_real_space(b, T, C, L, 0);
            I = sum(F.^2 * w(:)) * 2*pi/nch;
            tc.verifyEqual(I, sum(b.^2), 'RelTol', 1e-12);
        end

        function testRejectsOddLrecon(tc)
            tc.verifyError(@() to_real_space(1, 0, 0, 3, 0), 'to_real_space:Lrecon');
        end
    end

    methods (Static, Access = private)
        function F = direct(b, TH, CH)
            % Direct sum with unnormalized legendre (includes (-1)^m)
            L = lmdx(numel(b)); F = zeros(size(TH));
            for l = 0:2:L
                P = legendre(l, cos(TH(:)).');
                for m = -l:l
                    k = abs(m);
                    N = (-1)^k*sqrt((2*l+1)/(4*pi)*factorial(l-k)/factorial(l+k));
                    Y = N*P(k+1, :).';
                    if m > 0, Y = sqrt(2)*Y.*cos(k*CH(:)); end
                    if m < 0, Y = sqrt(2)*Y.*sin(k*CH(:)); end
                    F(:) = F(:) + b(idx(l, m, L))*Y;
                end
            end
        end

        function [x, w] = gauss_legendre(n)
            k = 1:n-1; bb = k./sqrt(4*k.^2 - 1);
            [V, D] = eig(diag(bb, 1) + diag(bb, -1));
            [x, i] = sort(diag(D)); w = 2*V(1, i).^2;
        end
    end
end