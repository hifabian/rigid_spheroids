function ops = build_operators(Lmax, varargin)
% Build matrix representations of operators:
%
%   L2 = |L|^2                      : negative Laplacian operator
%   iLk, k \in {x, y, z}            : angular momentum operators
%   S = {S^{(2,m)}, m = -2, ..., 2} : strain operators
%
% Input
%   Lmax:   Maximum L for spectral basis (always all m >= 0 values)
%
%   verbose    (default=false):     Verbose output
%   store      (default=true):      Store matrices
%   alwaysread (default=true):      Always read matrix if available
%
% Output
%   ops.Lmax:   Maximum L for spectral basis
%   ops.L2:     L2 operator as a vector
%   ops.iL:     Angular momentum operators {iLx, iLy, iLz}
%   ops.S:      Strain operators {S^{(2,m)}, m=-2,...,2}

    dataPath = project_paths();

    parser = inputParser;
    addParameter(parser, 'verbose', false);
    addParameter(parser, 'store', true);
    addParameter(parser, 'alwaysread', true);
    parse(parser, varargin{:});
    verbose = parser.Results.verbose;
    store = parser.Results.store;
    alwaysread = parser.Results.alwaysread;

    if alwaysread && isfile(dataPath+"ops_"+Lmax+".mat")
        if verbose
            disp('> FILE FOUND: Reading matrices from file');
        end
        ops = load(dataPath+"ops_"+Lmax+".mat");
        return;
    end

    if alwaysread && Lmax <= 2048 && isfile(dataPath+"ops_"+2048+".mat")
        if verbose
            disp('> FILE FOUND: Reading matrices from file (2048)');
        end
        ops = load(dataPath+"ops_"+2048+".mat");
        N = idx(Lmax, Lmax, Lmax);
        ops.Lmax = Lmax;
        ops.L2 = ops.L2(1:N);
        for k = 1:3, ops.iL{k} = ops.iL{k}(1:N,1:N); end
        for mu = -2:2, ops.S{mu+3} = ops.S{mu+3}(1:N,1:N); end
        return;
    end

    [L2, iL] = angular_momentum(Lmax);
    S = strain_operators(Lmax, iL);

    ops  = struct();
    ops.Lmax = Lmax; ops.L2 = L2; ops.iL = iL; ops.S = S;
    
    if store
        if verbose
            disp('> Saving file for matrices');
        end
        save(dataPath+"ops_"+Lmax+".mat", '-struct', 'ops');
    end
end