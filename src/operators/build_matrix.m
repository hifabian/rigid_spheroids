function [L2, iLx, iLy, iLz, S] = build_matrix(Lmax, varargin)
% Build matrix representations of operators:
%   L2 = |L|^2                      : negative Laplacian operator
%   iLk, k \in {x, y, z}            : angular momentum operators
%   S = {S^{(2,m)}, m = -2, ..., 2} : strain operators
%
% Input
%   Lmax:   Maximum L for spectral basis (always all m >= 0 values)
%
%   verbose (default=false):        Verbose output
%   store (default=true):           Store matrices
%   alwaysread (default=true):     Always read matrix if available

    parser = inputParser;
    addParameter(parser, 'verbose', true);
    addParameter(parser, 'store', true);
    addParameter(parser, 'alwaysread', true);
    parse(parser, varargin{:});
    verbose = parser.Results.verbose;
    store = parser.Results.store;
    alwaysread = parser.Results.alwaysread;

    if isfile("data/matrices_"+Lmax+".mat")
        if verbose
            disp('> FILE FOUND: Reading matrices from file');
        end
        load("data/matrices_"+Lmax+".mat", ...
            'L2', 'iLx', 'iLy', 'iLz', 'S');
        return;
    end

    if alwaysread && isfile("data/matrices_"+2048+".mat")
        if verbose
            disp('> FILE FOUND: Reading matrices from file (2048)');
        end
        load("data/matrices_"+2048+".mat", ...
             'L2', 'iLx', 'iLy', 'iLz', 'S');
        N = idx(Lmax, Lmax, Lmax);
        L2 = L2(1:N,1:N); iLz = iLz(1:N,1:N);
        iLx = iLx(1:N,1:N); iLy = iLy(1:N,1:N);
        for mu = -2:2, S{mu+3} = S{mu+3}(1:N,1:N); end
        return;
    end

    [L2, iLx, iLy, iLz] = angular_momentum(Lmax);
    S = strain_operators(Lmax, iLx, iLy, iLz);
    
    if store
        if verbose
            disp('> Saving file for matrices');
        end
        save("data/matrices_"+Lmax+".mat", ...
             'L2', 'iLx', 'iLy', 'iLz', 'S');
    end
end