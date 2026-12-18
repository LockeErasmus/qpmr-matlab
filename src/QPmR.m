function [R, Y] = QPmR(region, varargin)
% QPmR V3: Quasi-Polynomial Mapping based Rootfinder
%
%   [R, Y] = QPmR(Region, P, D)
%   [R, Y] = QPmR(Region, Fun)
%   [R, Y] = QPmR(Region, P, D, e, ds, gr)
%   [R, Y] = QPmR(Region, Fun, e, ds, gr)
%   [R, Y] = QPmR(..., 'Name', Value, ...)
%
%   QPmR computes all zeros of a quasi-polynomial in a rectangular region of
%   the complex plane by mapping zero-level curves and adaptively subdividing
%   the search region when needed.
%
%   Region must be a real vector of size 4 in the form:
%     Region = [real_min real_max imag_min imag_max]
%
%   Matrix-vector form:
%     P - N-by-M matrix of polynomial coefficients.
%         Each row corresponds to one delay term.
%         By default, coefficients are ordered from highest power to constant
%         term. Set 'powerOrder' to 'ascending' if coefficients are stored as
%         [a0 a1 ... a_n].
%     D - N-by-1 vector of delay values. Delays should be nonnegative and at
%         least one delay should be 0.
%
%   The quasi-polynomial is interpreted as
%     Q(s) = sum_k p_k(s) * exp(-D(k)*s)
%   where p_k(s) is defined by the coefficient row in P.
%
%   Function-handle form is also supported:
%     Fun - callable MATLAB function that evaluates the target function.
%   This mode is useful for general analytic functions, but for quasi-
%   polynomials the matrix-vector form is recommended.
%
%   Legacy positional arguments:
%     e  - target accuracy. If e = -1, the default is chosen automatically.
%     ds - grid step. If ds = -1, the step is chosen automatically.
%     gr - visualization flag. Use gr = 1 to enable plots; gr = 0 disables
%          visualization.
%
%   Name-value options:
%     'powerOrder'               - 'descending' (default) or 'ascending'
%     'verbose'                  - true/false, print progress information
%     'maxGridSize'              - grid memory threshold in bytes, default 64e6
%     'useNewtonMethod'          - true/false, enable Newton refinement
%     'newtonMethodMaxIter'      - maximum Newton iterations, default 20
%     'newtonMethodTol'          - Newton stopping tolerance, default 1e-6
%     'useMultiplicityHeuristic' - true/false, estimate root multiplicities
%     'searchMaxNodes'           - maximum number of tree nodes, default 100
%     'searchStrategy'           - 'BFS' (default) or 'DFS'
%
%   If Region is empty in matrix-vector mode, QPmR estimates the search region
%   automatically using the region heuristic.
%
%   Outputs:
%     R - computed zeros of the quasi-polynomial. NaN indicates failure.
%     Y - structure with summary information:
%         Y.zeros        - computed zeros
%         Y.zeros0       - initial zero estimates before Newton refinement
%         Y.multiplicity - estimated multiplicities of computed zeros
%         Y.function     - quasi-polynomial in function-handle form
%         Y.dfunction    - derivative in function-handle form
%         Y.region       - final search region
%         Y.solved_leafs - solved search nodes
%         Y.unsolved_leafs - unsolved search nodes
%         Y.ctx          - internal context used by the solver
%
%   For matrix-vector input, Y also contains delay-distribution-diagram data
%   used by the spectral visualization.
%
%   Example:
%     Region = [];
%     P = [1 0; 1 1; 0 1];
%     D = [0; 1; 2];
%     [R, Y] = QPmR(Region, P, D, -1, -1, 1, 'verbose', true);
%
% QPmR V3 (June 2026)
% Created by Adam Peichl and Tomas Vyhlidal, CTU in Prague.
% For more examples and documentation, see the QPmR GitHub repository:
% https://github.com/LockeErasmus/qpmr-matlab
% For the older versions of QPmR algorithm, see
% https://control.fs.cvut.cz/sw/qpmr

VERSION = '1.0.1'; % bump on every release, see CHANGELOG.md

% --- Parse arguments ---
% We want to keep compatibility such that everything that was running in
% previous version of QPmR version from 2012 should run in the same way
if isa(varargin{1}, 'function_handle')
    mode = "callable";
    func = varargin{1};
    % for function handle, region has to be specified
    if ~(isnumeric(region) && isreal(region) && isvector(region) && numel(region) == 4 && region(1) < region(2) && region(3) < region(4))
        error("In the case of function handle, region has to be defined as valid rectangle in complex plane")
    end
    rest = varargin(2:end);
elseif isnumeric(varargin{1}) && numel(varargin) >= 2 && isnumeric(varargin{2})
    mode = "matrix-vector";
    P = varargin{1};
    D = varargin{2}; D = D(:);
    if ~(isempty(region) || (isnumeric(region) && isreal(region) && isvector(region) && numel(region) == 4 && region(1) < region(2) && region(3) < region(4)) )
        error("Region has to be defined as valid rectangle in complex plane or empty vector to trigger region heuristic")
    end
    rest = varargin(3:end);
else
    error("Please consult documentation how to properly pass arguments to QPmR")
end

% We can now use input parser for the `rest` of varargin
input_parser = inputParser;

% Optional - 3 optional arguments identical to QPmR V2
addOptional(input_parser, 'e', -1, @(x) (x == -1) || (isreal(x) && isscalar(x) && x > 0) );
addOptional(input_parser, 'ds', -1, @(x) (x == -1) || (isreal(x) && isscalar(x) && x > 0) );
addOptional(input_parser, 'gr', 0, @(x) (x == 0) || (x == 1) );

% Additional keyword arguments specific to QPmR V3
addParameter(input_parser, 'powerOrder', 'descending', ...
    @(x) ischar(x) && any(strcmp(x, {'ascending', 'descending'})));
addParameter(input_parser, 'verbose', false, @(x) islogical(x) && isscalar(x));
addParameter(input_parser, 'maxGridSize', 64e6, @(x) isreal(x) && isscalar(x) && x >= 16e6);
addParameter(input_parser, 'useNewtonMethod', true, @(x) islogical(x) && isscalar(x));
addParameter(input_parser, 'newtonMethodMaxIter', 20, @(x) mod(x,1) == 0 && isscalar(x) && x > 0);
addParameter(input_parser, 'newtonMethodTol', 1e-6, @(x) isreal(x) && isscalar(x) && x > 1e-12);
addParameter(input_parser, 'useMultiplicityHeuristic', false, @(x) islogical(x) && isscalar(x));
addParameter(input_parser, 'searchMaxNodes', 100, @(x) mod(x,1) == 0 && isscalar(x) && x > 0)
addParameter(input_parser, 'searchStrategy', 'BFS', ...
    @(x) ischar(x) && any(strcmp(x, {'DFS', 'BFS'})));

% Parse `rest` of varargin
parse(input_parser, rest{:});

% --- Prepare logging function ---
verbose = input_parser.Results.verbose;
function log_func(msg)
    if verbose
        fprintf('%s\n', msg)
    end
end
log_func(sprintf('QPmR V3, version %s', VERSION));

region = region(:)'; % make sure row vector
ds = input_parser.Results.ds; % default -1
e = input_parser.Results.e; % default -1
gr = input_parser.Results.gr; % default 0

% --- Prepare context `ctx` ---
ctx = containers.Map();
ctx('mode') = mode;
ctx('maxGridSize') = input_parser.Results.maxGridSize;
ctx('useNewtonMethod') = input_parser.Results.useNewtonMethod;
ctx('newtonMethodMaxIter') = input_parser.Results.newtonMethodMaxIter;
ctx('newtonMethodTol') = input_parser.Results.newtonMethodTol;
ctx('useMultiplicityHeuristic') = input_parser.Results.useMultiplicityHeuristic;
ctx('log') = @log_func;
ctx('segments') = nan; % prepare field for segments = delay distribution diagram

if mode == "matrix-vector"
    % --- Unpack quasi-polynomial and preprocess ---
    D = D(:); % make sure delays is column vector
    if length(D) ~= size(P, 1)
        error('Number of delays (%d) has to match the number of rows of coeficients (%d).', length(D), size(P, 1));
    end
    if strcmp(input_parser.Results.powerOrder, 'descending')
        P = P(:, end:-1:1); % reverse the columns
    end

    % Preprocess: Compress QP such that only unique sorted delays
    [delays, ~, delays_idx] = unique(D);
    coefs = splitapply( @(rows) sum(rows, 1), P, delays_idx );
    % remove leading zero-columns
    last_nonzero_col = find(any(coefs, 1), 1, 'last');
    if isempty(last_nonzero_col)
        coefs = [];  % all columns are zero
        error('It seems defined quasi-polynomial is h(s)=0')
    else
        coefs = coefs(:, 1:last_nonzero_col);
    end
    delays = delays - min(delays); % multiply by exp(-s*tau_min)

    % Preprocess: Normalize by highest power coefficient (if several, the one with the smallest delay is used)
    norm_denum_ix = find(coefs(:, end), 1, 'first');
    coefs = coefs / coefs(norm_denum_ix, end);

    % Preprocess: Obtain analytical derivative QP
    % Prepare derivative QP
    [n, m] = size(coefs);
    coefs_prime = zeros(size(coefs));
    delays_prime = delays;
    coefs_prime(:, 1) = -delays .* coefs(:, 1);
    % Columns j = 1 to m-1
    for j = 2:m
        coefs_prime(:, j-1) = coefs_prime(:, j-1) + (j-1) * coefs(:, j);
        coefs_prime(:, j) = coefs_prime(:, j) - delays .* coefs(:, j);
    end

    % prepare functions
    f = @(s) eval_qp_array(coefs, delays, s);
    f_prime = @(s) eval_qp_array(coefs_prime, delays_prime, s);
    
    % Polynomial (single delay): region from Cauchy bound, |s| < 1 + max|a_i|
    if isempty(region) && numel(delays) == 1
        r = 1.1 * (1 + max([abs(coefs(1:end-1)), 0]));
        region = [-r, r, 0, r];
        log_func(sprintf('Polynomial detected, region set by Cauchy bound to [%g, %g, %g, %g]', region));
    end
    % Solve defaults for `ds`, `e` via heuristic
    if ds == -1
        ds = grid_heuristic(coefs, delays, region);
        log_func(sprintf('Initial grid step `ds = %g` determined via heuristic', ds));
    end
    if e == -1
        e = min( ds / 1e6, 1e-8); % in V1: e = ds/1e6
    end
    % Solve default for `region` via heuristic
    if isempty(region)
        log_func('Region was not specified, running heuristic (this can be expensive).');
        region = region_heuristic(ctx, coefs, delays, 100);
        log_func(sprintf('Region heuristic found region [%g, %g, %g, %g]', region));
        
        % It is possible, that \beta_{max} is very conservative, in such a
        %  case, we attempt to move it left via argument principle
        num_points_cutoff = 1e6; % TODO: milion points should be sufficient
        argp_num_points = max(round(2*(region(2) - region(1) + region(4) - region(3))/ds + 4), 1000);

        if argp_num_points > num_points_cutoff
            log_func(sprintf('Region heuristic found beta_max = %g, which is very conservative. Attempting to improve it via sliding argument principle check.', region(2)));
            % region is too large, attempt to lower it via sliding argument principle
            omega_num_points = 2 * (region(4) - region(3));
            if omega_num_points > 0.5 * num_points_cutoff
                % just give up and let user define region manually
                error('Region heuristic failed, found region is too large. Please pass it manually.')
            end
            % We can attempt to make progress
            beta_step = min((region(2) - region(1))*0.1, (num_points_cutoff - omega_num_points) * ds / 2);
            beta_strip = [region(2)-beta_step, region(2)];
            beta_strip_solved = false;
            for i=1:1:20 % max 20 iterations, should be enough to make significant progress
                log_func(sprintf('%5d | %6f', ...
                         i, region(2)));
                region(2) = beta_strip(2);
                argp_num_points = max(round(2*(region(2) - region(1) + region(4) - region(3))/ds + 4), 1000);
                if argp_num_points < 5 * num_points_cutoff % TODO, why 5, seems random
                    beta_strip_solved = true;
                    break % succesfull!
                end
                [gamma, gamma_prime, a, b] = contour_rectangle(beta_strip(1)-ds, beta_strip(2)+ds, region(3)-ds, region(4)+ds);
                n_argp = argument_principle(f, f_prime, gamma, gamma_prime, a, b, num_points_cutoff);
                if round(abs(real(n_argp))) == 0
                    % good, making progress
                    beta_strip = beta_strip - beta_step * 0.99; % 0.01 x overlap
                else
                    % attempt to half the beta strip, but this is already bad ...
                    beta_strip(1) = beta_strip(1) + (beta_strip(2) - beta_strip(1)) / 2;
                end                
            end
            if ~beta_strip_solved
                error('Region heuristic failed after %d iterations while trying to improve beta_max.', i)
            end
            
        end
    end
    % Fill context `ctx` fields
    ctx('e') = e;
    ctx('coefs') = coefs;
    ctx('delays') = delays;
    ctx('f') = f;
    ctx('f_prime') = f_prime;
    ctx('f_prime_numerical') =  @(s) (f(s+e) - f(s-e)) / e / 2;
else % mode == "function-handle"
    % prepare functions
    f = @(s) arrayfun(func, s); % ensure vectorized evaluation
    f_prime_numerical = @(s) (f(s+e) - f(s-e)) / 1e-8 / 2;
    
    % Region check - in function handle mode, region has to be defined
    if isempty(region)
        error("In the case of function handle, region has to be defined!")
    end
    % Solve defaults for `ds`, `e` via heuristic
    if ds == -1
        warning('Grid step `ds` should be manually defined for funtion handle mode!')
        num_ds = sqrt((ctx('maxGridSize') / 16) - 1);
        dsreal = (region(2) - region(1)) / num_ds;
        dsimag = (region(4) - region(3)) / num_ds;
        ds = max(dsreal, dsimag);
        log_func(sprintf('Initial grid step `ds = %g` determined via heuristic', ds));
    end
    if e == -1 % in V2: e = ds/1e6
        e = min( ds / 1e6, 1e-8);
    end
    
    % Fill context `ctx` fields
    ctx('e') = e;
    ctx('coefs') = [];
    ctx('delays') = [];
    ctx('f') = f;
    ctx('f_prime') = f_prime_numerical;
    ctx('f_prime_numerical') =  f_prime_numerical;
end

% --- tree search parameters ----
max_iterations = input_parser.Results.searchMaxNodes;
search_strategy = input_parser.Results.searchStrategy;

% initialize root node and leaf storage
nodes_to_process(1).region = region;
nodes_to_process(1).ds = ds;
leafs = [];

% === HEADER ===
log_func(sprintf('%5s |%5s | %12s | %12s | %12s | %12s | %12s | %4s | %4s | %6s | %10s |', ...
    'Iter', 'Queue', 'ds', 'Re_min', 'Re_max', 'Im_min', 'Im_max', 't[s]', 'N', 'Status', 'Message'))
log_func(sprintf('%s', repmat('-', 1, 125)))
for i=1:1:max_iterations
    if isempty(nodes_to_process)
        break; % algorithm succesfully finished
    end
    % pop node to solve from queue
    node = nodes_to_process(1);
    nodes_to_process(1) = [];
    
    tic;
    [node, new_nodes] = qpmr_node(ctx, node); % solve current node
    node.elapsed_time = toc;
    % add new nodes to solve if necessary
    if strcmp(search_strategy, 'DFS') % Depth first
        nodes_to_process = [new_nodes, nodes_to_process];
    else
        nodes_to_process = [nodes_to_process, new_nodes];
    end
    
    % save results
    if strcmp(node.status, 'SOLVED')
        leafs = [leafs , node];
    end
    
    % log progress
    log_func(sprintf('%5d |%5d | %12.4e | %12.4e | %12.4e | %12.4e | %12.4e | %3.2f | %4d | %6s | %10s |', ...
    i, numel(nodes_to_process), ...
    node.ds, node.region(1), node.region(2), node.region(3), node.region(4), ...
    node.elapsed_time, numel(node.roots), node.status, node.status_message));
end

% TODO: consider nice summary print after the quadtree search

% --- recover solution ---
if isempty(nodes_to_process) %  algorithm succesfull -> stack leaf.roots
    R = [leafs.roots];
else % algorithm failed -> keep V2 behaviour
    R = NaN;
end
if nargout > 1 % TODO - Y solution
    Y.zeros = [leafs.roots];
    Y.zeros0 = [leafs.roots0];

    Y.multiplicity = [leafs.multiplicity];
    
    Y.ctx = ctx;

    Y.function = ctx('f');
    Y.dfunction = ctx('f_prime');
    Y.region = region;

    Y.solved_leafs = leafs;
    Y.unsolved_leafs = nodes_to_process;
end

% --- delay distribution diagram analysis ---
if ~isfield(ctx, 'segments') || isnan(ctx('segments'))
    % wrapped in if statement to avoid double computation if delay
    % distribution diagram was already calculated inside region heuristic
    if mode == "matrix-vector" && numel(delays) > 1
        delay_distribution_diagram(ctx, coefs, delays);
    elseif mode == "matrix-vector" % polynomial (single delay): trivial diagram, one point (0, degree)
        ctx('segments') = [];
        ctx('alphas') = 0;
        ctx('degrees') = size(coefs, 2) - 1;
        ctx('mask') = true;
    else % mode == "function-handle"
        log_func('Delay distribution diagram is not supported in function handle mode, skipping analysis.')
        ctx('segments') = [];
        ctx('alphas') = [];
        ctx('degrees') = [];
        ctx('mask') = [];
    end
end

% --- plotting results ---
if gr == 1
    % GRAPH 0 - spectra and partly V3 solution progress (see line 823 V2)
    % whether solve was or was not succesfull, this plot can always be plotted
    figure();
    hold on;
    for i=1:numel(leafs)
        leaf = leafs(i);
        if strcmp(leaf.status_message, 'ARGP=0') % SOLVED, no zeros leaf is green
            % leaf was solved via argument principle check and we assume 0
            % roots in this rectangle
            leaf_region = leaf.region;
            fill([leaf_region(1) leaf_region(2) leaf_region(2) leaf_region(1)], ...
              [leaf_region(3) leaf_region(3) leaf_region(4) leaf_region(4)],  ...
              'green', ...
              'EdgeColor', 'none', ...
              'FaceAlpha', 0.2);
        else % SOLVED, zeros present -> just plot the location of zeros
            plot(real(leaf.roots), imag(leaf.roots), 'ko', ...
                'MarkerFaceColor',[0 0 0], 'MarkerSize', 2);
        end
    end
    % nodes that were not processed succesfully are colored red, this is
    % usefull, algorithm can be rerun focusing on these regions
    for i=1:numel(nodes_to_process)
        leaf_region = nodes_to_process(i).region;
        fill([leaf_region(1) leaf_region(2) leaf_region(2) leaf_region(1)], ...
          [leaf_region(3) leaf_region(3) leaf_region(4) leaf_region(4)],  ...
          'red', ...
          'EdgeColor', 'none', ...
          'FaceAlpha', 0.2);
    end
    title('Quasi-polynomial spectrum');
    xlabel('\Re(s)');
    ylabel('\Im(s)');
    axis(region);
    grid;

    % GRAPH 1 - delay distribution diagram - keep as close as possible to V2
    % unpack delay distribution from context
    segments = ctx('segments');
    alphas = ctx('alphas');
    degrees = ctx('degrees');
    mask = ctx('mask');
    
    figure();
    tiledlayout(3,1, 'TileSpacing','compact', 'Padding','compact')
    nexttile(1); hold on;
    plot(alphas(mask), degrees(mask));
    
    scatter(alphas(mask), degrees(mask), 'Marker', '+');
    scatter(alphas, degrees);
    title('Spectrum distribution diagram')    
    grid;

    nexttile([2, 1]);
    hold on;
    
    im_vec = linspace(0.01, region(4), 1000);
    for j = 1:length(segments)
        if any(strcmp(segments(j).type, {'retarded', 'advanced'}))
            w = segments(j).unique_abs_w;
            mu = segments(j).mu;
            for i=1:length(w)
                plot( -mu * log(im_vec ./ w(i) ), im_vec, 'r');
            end
        else % neutral -> plot bounds for vertical strip
            xline(segments(j).upper_bound, 'b');
            xline(segments(j).lower_bound, 'b');


        end
    end
    % graph 1 - roots 
    if isnan(R) % algorithm failed, partial results already in graph 0
    else
        plot(real(R), imag(R), 'ko', ...
             'MarkerFaceColor',[0 0 0], 'MarkerSize', 2);
    end
    title('Quasi-polynomial spectrum');
    xlabel('\Re(s)');
    ylabel('\Im(s)');
    axis(region);
    grid;    
end

end


function [node, unsolved_nodes] = qpmr_node(ctx, node)

% unpack node - things specific for this one node
region = node.region;
ds = node.ds;

% unpack ctx (context - "things" shared among all nodes)
f = ctx('f');
f_prime = ctx('f_prime');
f_prime_numerical = ctx('f_prime_numerical');
log_func = ctx('log');
e = ctx('e');

max_grid_size = ctx('maxGridSize');
use_newton_method = ctx('useNewtonMethod');
newton_method_max_iter = ctx('newtonMethodMaxIter');
newton_method_tol = ctx('newtonMethodTol');
use_multiplicity_heuristic = ctx('useMultiplicityHeuristic');

% Solve node
% ---------------------------------------
% Evaluate Rectangular argument principle
argp_num_points = max(round(2*(region(2) - region(1) + region(4) - region(3))/ds + 4), 1000);
[gamma, gamma_prime, a, b] = contour_rectangle(region(1)-ds, region(2)+ds, region(3)-ds, region(4)+ds);
n_argp1 = argument_principle(f, f_prime, gamma, gamma_prime, a, b, argp_num_points);

if round(abs(real(n_argp1))) == 0
    node.roots0 = [];
    node.roots = [];
    node.multiplicity = [];
    node.status = 'SOLVED';
    node.status_message = 'ARGP=0';
    unsolved_nodes = [];
    return;
end

% Expand region - same as in V2
bmin=region(1)-3*ds; bmax=region(2)+3*ds; % expand real bounds
wmin=region(3)-3*ds; wmax=region(4)+3*ds; % expand imag bounds

% Calculate size of the grid in memory assuming complex128 in [bytes]
grid_nbytes = ((bmax - bmin) / ds + 1) * ((wmax - wmin) / ds + 1) * 16;

% CASE: solve 4 sub-regions
if grid_nbytes > max_grid_size
    node.roots0 = [];
    node.roots = [];
    node.multiplicity = [];
    node.status = "FAILED";
    node.status_message = "GRID";
    
    % construct new nodes to solve (2x2 subregions)
    width = region(2) - region(1);
    height = region(4) - region(3);
    % subregion 1: left bottom
    unsolved_nodes(1).ds = ds;
    unsolved_nodes(1).region = [region(1), region(1) + 0.5*width, region(3), region(3) + 0.5*height];
    % subregion 2: left top
    unsolved_nodes(2).ds = ds;
    unsolved_nodes(2).region = [region(1), region(1) + 0.5*width, region(3) + 0.5*height + e, region(4)];
    % subregion 3: right bottom
    unsolved_nodes(3).ds = ds;
    unsolved_nodes(3).region = [region(1) + 0.5*width + e, region(2), region(3), region(3) + 0.5*height];
    % subregion 4: left top
    unsolved_nodes(4).ds = ds;
    unsolved_nodes(4).region = [region(1) + 0.5*width + e, region(2), region(3) + 0.5*height + e, region(4)]; 
    return;
end

% CASE: solve 1 region
beta = bmin:ds:bmax;
omega = wmin:ds:wmax;

% Map the quasipolynomial and obtain real 0-level contours
fval_grid = f(1j*omega(:) + beta);
size(fval_grid);
contours_real = contourc(beta, omega, real(fval_grid),[0 0]);
contour_z = contours_real(1,:) + 1j * contours_real(2,:);
imagval_contour_real = imag( f(contour_z) );

% find intersection as initial guess for roots
mask = ... % mask for initial zero guesses (possibly with duplicates)
    imagval_contour_real(2:end).*imagval_contour_real(1:end-1) <=0 & ...
    contours_real(1,2:end) >= bmin & ...
    contours_real(1,2:end) <= bmax & ...
    contours_real(2,2:end) >= wmin & ...
    contours_real(2,2:end) <= wmax & ...
    abs(contours_real(1,2:end) - contours_real(1,1:end-1)) < 2*ds & ...
    abs(contours_real(2,2:end) - contours_real(2,1:end-1)) < 2*ds;
% Rising EDGE detection (removing multiple root detection)
mask_fib = false(size(mask));
mask_fib([false, mask(2:end) & ~mask(1:end-1)]) = true; % first-in-block

% Obtain initial guess for zeros as contour intersection
roots0 = contours_real(1, mask_fib) + 1j*contours_real(2, mask_fib);

% multiplicity heuristic
if use_multiplicity_heuristic
    [roots0, roots_multiplicity] = cluster_roots(roots0, 2*ds);
else
    roots_multiplicity = ones(size(roots0));
end

% apply vector-based Newton to increase precision
roots = roots0;
newton_method_succesfull = false;

if use_newton_method && ~isempty(roots0)
    for i=1:1:newton_method_max_iter
        fval = f(roots);
        dfval = f_prime_numerical(roots);
        
        if any( abs(dfval) <= 1e-14 )
            break;
        end
        % newton_step = roots_multiplicity .* (fval ./ dfval);
        newton_step = fval ./ dfval;
        max_res = max(abs(newton_step));
        max_fval = max(abs(fval));
        roots = roots - newton_step;
        if (max_res < newton_method_tol) || (max_fval < newton_method_tol)
            newton_method_succesfull = true;
            break;
        end
        % log(sprintf('%d | MAX(|res|) = %f0.8', i, max_res));
    end
    % check if newton converged
    if ~newton_method_succesfull
        node.roots0 = roots0;
        node.roots = roots;
        node.multiplicity = roots_multiplicity;
        node.status = "FAILED";
        node.status_message = "NEWTON-TOL";
        unsolved_nodes(1).ds = ds / 2;
        unsolved_nodes(1).region = region;
        return;
    end
end

% filter out roots outside of region
if ~isempty(roots)
    mask = real(roots) >= region(1) & real(roots) <= region(2) & imag(roots) >= region(3) & imag(roots) <= region(4);
    roots = roots(mask);
    roots_multiplicity = roots_multiplicity(mask);
    % check for the "too large" newton corrections
    if use_newton_method
        if any(abs(roots0(mask) - roots) > 2*ds)
            node.roots0 = roots0;
            node.roots = roots;
            node.multiplicity = roots_multiplicity;
            node.status = "FAILED";
            node.status_message = "NEWTON-DS";
            unsolved_nodes(1).ds = ds / 2;
            unsolved_nodes(1).region = region;
            return;
        end
    end
end

% perform argument principle based check
n_expected = sum(roots_multiplicity);
if n_argp1 ~= n_expected
    % try slightly evaluating argument principle on slightly perturbed region
    [gamma, gamma_prime, a, b] = contour_rectangle(region(1)-0.9*ds, region(2)+0.9*ds, region(3)-0.9*ds, region(4)+0.9*ds);
    n_argp2 = argument_principle(f, f_prime, gamma, gamma_prime, a, b, argp_num_points);
    if n_argp2 ~= n_expected
        node.roots0 = roots0;
        node.roots = roots;
        node.multiplicity = roots_multiplicity;
        node.status = "FAILED";
        node.status_message = "ARGP";
        unsolved_nodes(1).ds = ds / 2;
        unsolved_nodes(1).region = region;
        return;
    end
end

% perform multiplicity heuristic check
if use_multiplicity_heuristic
    for i=1:1:numel(roots)
        expected_mult = roots_multiplicity(i);
        if expected_mult > 1 % Check only roots with multiplicity > 1
            [gamma, gamma_prime, a, b] = contour_circle(roots(i), ds/20);
            argp_m = argument_principle(f, f_prime, gamma, gamma_prime, a, b, max(round(2*pi/ds) + 1, 1000));
            if expected_mult ~= argp_m
                node.roots0 = roots0;
                node.roots = roots;
                node.multiplicity = roots_multiplicity;
                node.status = "FAILED";
                node.status_message = "MULTIPLICITY";
                unsolved_nodes(1).ds = ds / 2;
                unsolved_nodes(1).region = region;
                return
            end
        end
    end
end

% NODE SUCCESFULLY SOLVED - pack solution into node
node.roots0 = roots0;
node.roots = roots;
node.multiplicity = roots_multiplicity;
node.status = 'SOLVED';
node.status_message = 'QPMR';

unsolved_nodes = []; % node solved, return empty unsolved nodes (new jobs)
end

function ds = grid_heuristic(coefs, delays, region)
    tau_max = max(delays-min(delays));
    if tau_max == 0
        ds = (region(2) - region(1)) * (region(4) - region(3)) / 1000;
    else
        ds = pi / 10 / tau_max;
    end
end

function region = region_heuristic(ctx, coefs, delays, n)
    % n=50 ... number of imaginary contours =approx= number of zeros in region
    % assumption: delays are sorted in asceinding order, starting with 0
    % coefs are normalized by the highest power coefficient
   
    % Validate delays: expect at least two delays (including tau = 0)
    delays = delays(:);
    if isempty(delays) || numel(delays) < 2
        error('Region heuristic requires at least two delays (including tau=0). Provide delays vector with >= 2 elements.')
    end

    % Form Delay Distribution Diagram
    segments = delay_distribution_diagram(ctx, coefs, delays);

    % Obtain the Im_{max} bound, spectra is symetrical by real axis -> Im_{min} = 0 
    im_max = 2 * pi / delays(end) * n;

    % CASE 1: retarded quasi-polynomial
    if all(arrayfun(@(x) strcmp(x.type, 'retarded'), segments))
        % (1) polynomial associated with 0 delay has the highest degree
        % (2) no other polynomial has the same degree
        % -> we can use (retared) envelope for Re_max
        % -> we can use intersection between retarded chain asymptotes for Re_min
        spectral_norms = zeros(size(delays));
        spectral_norms(1) = norm( compan(flip(coefs(1, :))) ); % spectral norm of A_0
        for j=2:length(delays)
            spectral_norms(j) = norm(flip(coefs(j,:))); % for A_i other then A_0 -> euclidean norm of vector of coefs
        end
        % find crossing of envelope with real axis
        re_max = scalar_newton(...
            @(x) x - spectral_norms' * exp(-x*delays), ...
            @(x) 1 - (-delays .* spectral_norms)' * exp(-x*delays), ...
            0, 1e-6, 100);
        % find the MIN of all crossings of retarded chains with im_max
        re_min = Inf;
        for j=1:length(segments)
            seg = segments(j);
            for k=1:length(seg.unique_abs_w)
                c = -seg.mu * log(im_max / seg.unique_abs_w(k));
                if c < re_min
                    re_min = c;
                end
            end
        end
        region = [re_min - 0.1*abs(re_min), re_max, 0, im_max];
    % CASE 2: neutral quasi-polynomial with possibly retarded segments
    elseif all(ismember({segments.type}, {'retarded', 'neutral'}))
        % note: neutral segment is the last one
        neutral_segment = segments(end);

        % spectral norms
        spectral_norms = zeros(size(delays));
        spectral_norms(1) = norm( compan(flip(coefs(1, :))) ); % spectral norm of A_0
        for j=2:length(delays)
            spectral_norms(j) = norm(flip(coefs(j,:))); % for A_i other then A_0 -> euclidean norm of vector of coefs
        end
        
        % Re_{max} via envelope
        x0 = 0;
        x1 = scalar_newton(...
            @(x) x - spectral_norms' * exp(-x*delays), ...
            @(x) 1 - (-delays .* spectral_norms)' * exp(-x*delays), ...
            0, 1e-6, 100);
        re_max = scalar_secant(...
            @(x) x - neutral_part(neutral_segment.diff_coefs(:), neutral_segment.diff_delays(:), x, 10) * spectral_norms' * exp(-x*delays), ...
            x0, x1, 1e-6, 100);

        % Re_{min} via MIN of all crossings of retarded chains with im_max
        re_min = neutral_segment.lower_bound;
        for j=1:length(segments) - 1 % ignore last neutral segment
            seg = segments(j);
            for k=1:length(seg.unique_abs_w)
                c = -seg.mu * log(im_max / seg.unique_abs_w(k));
                if c < re_min
                    re_min = c;
                end
            end
        end
        region = [re_min - 0.1*abs(re_min), re_max , 0, im_max];
    else
        error("Region heuristic failed: Advanced segments detected in the quasi-polynomial delay distribution diagram. Please, provide explicitily provide region.")
    end
end

function segments = delay_distribution_diagram(ctx, coefs, delays)
    % assumes compressed sorted QP and at least 2 delays with delay(1) = 0;
    delays = delays(:);
    n = numel(delays);
    alphas = flip( delays(end) - delays); % now alpha0 = 0 - corresponds to tau_max
    idx_hp = max((coefs ~= 0) .* (1:size(coefs,2)), [], 2); % highest power index
    coefs_hp = flip(coefs(sub2ind(size(coefs), 1:size(coefs,1), idx_hp')))';
    degrees = flip(idx_hp) - 1;
    
    mask = false(size(alphas)); mask(1) = true; mask(end) = true;
    intervals = {}; intervals{1} = [1,n];
    while ~isempty(intervals)
        interval = intervals{end}; intervals(end) = []; % pop current one
        if interval(2) - interval(1) > 1 % interval with length < 1 is already solved
            % find the highest middle point and add two subintervals
            x1=alphas(interval(1)); y1 = degrees(interval(1)); % start [x,y]
            x2=alphas(interval(2)); y2 = degrees(interval(2)); % end [x,y]
            % calculate distance of all points from the LINE start --- end
            distance = ( (x2-x1)*(degrees(interval(1)+1:interval(2)-1)-y1) - (alphas(interval(1)+1:interval(2)-1)-x1)*(y2-y1) );
            if any(distance >= 0)
                [~, idx] = max(distance);
                idx = idx + interval(1);
                mask(idx) = true;
                intervals{end + 1} = [interval(1), idx];
                intervals{end + 1} = [idx, interval(2)];
            end
        end
    end

    % at this point, mask determines which points form concave envelope:
    % ENVELOPE := alphas(mask), degrees(mask)
    ix = 1:n;
    ix_masked = ix(mask);
    ix_start = ix_masked(1:end-1);
    ix_end = ix_masked(2:end);

    % connect segments with the same slope
    ix1 = ix_start(1); ix2 = ix_end(1);
    segments(1).mu = ( degrees(ix2) - degrees(ix1) ) / (alphas(ix2) - alphas(ix1) );
    segments(1).ix_start = ix1;
    segments(1).ix_end = ix2;
    for j=2:length(ix_start)
        ix1 = ix_start(j); ix2 = ix_end(j);
        slope = ( degrees(ix2) - degrees(ix1) ) / (alphas(ix2) - alphas(ix1) );
        if slope == segments(end).mu % point lies on the same line -> connect segments
            segments(end).ix_end = ix2;
        else % new segment
            segments(end+1).mu = slope;
            segments(end).ix_start = ix1;
            segments(end).ix_end = ix2;
        end
    end
    
    % solve each segment based on type
    for j=1:length(segments)
        ix1 = segments(j).ix_start; ix2 = segments(j).ix_end; % unpack start and end index
        if segments(j).mu > 0.0
            segments(j).type = 'retarded';
            prev_deg = -1;
            segment_poly = zeros(1,degrees(ix2) - degrees(ix1) + 1);
            for i=ix1:ix2
               if degrees(i) > prev_deg
                rel_degree = degrees(i) - degrees(ix1);
                segment_poly(rel_degree + 1) = coefs_hp(i);
               end
               prev_deg = degrees(i);
            end
            segments(j).poly = segment_poly; % [s^0, s^1, ...]
            segments(j).w = roots(segment_poly(end:-1:1))';
            segments(j).unique_abs_w = unique(abs(segments(j).w))';
        elseif segments(j).mu < 0.0
            segments(j).type = 'advanced';
            prev_deg = -1;
            segment_poly = zeros(1,degrees(ix1) - degrees(ix2) + 1);
            for i=ix2:-1:ix1
               if degrees(i) > prev_deg
                rel_degree = degrees(i) - degrees(ix1);
                segment_poly(rel_degree + 1) = coefs_hp(i);
               end
               prev_deg = degrees(i);
            end
            segments(j).poly = segment_poly; % [s^0, s^1, ...]
            segments(j).w = roots(segment_poly(end:-1:1))';
            segments(j).unique_abs_w = unique(abs(segments(j).w))';
        else % neutral segment
            segments(j).type = 'neutral';
            diff_coefs = flip(coefs_hp(ix1:ix2))';
            diff_alphas = flip(alphas(ix1:ix2))';
            diff_delays = diff_alphas(1) - diff_alphas;
            segments(j).diff_coefs = diff_coefs;
            segments(j).diff_alphas = diff_alphas;
            segments(j).diff_delays = diff_delays;
            segments(j).upper_bound = safe_upper_bound(diff_coefs(2:end), diff_delays(2:end), 0, 1e-6, 100);
            segments(j).lower_bound = -safe_upper_bound(diff_coefs(1:end-1)/diff_coefs(end), -diff_delays(1:end-1) + diff_delays(end), 0, 1e-6, 100);
        end
    end

    ctx('segments') = segments; % assign segments to context field to avoid double computation\
    ctx('alphas') = alphas;
    ctx('degrees') = degrees;
    ctx('mask') = mask;
end

function x = scalar_newton(f, df, x0, tol, maxit)
    % scalar version of Newton-Raphson
    x = x0;
    for k = 1:maxit
        dx = f(x) / df(x);
        x = x - dx;
        if abs(dx) < tol
            break;
        end
    end
end

function x = scalar_secant(f, x0, x1, tol, maxit)
    for k=1:maxit
        f0 = f(x0); f1 = f(x1);
        if abs(f1-f0) < 1e-12
            warning('Denominator too small — stopping.');
            break; % denominator too small
        end
        x2 = x1 - f1 * (x1 - x0) / (f1 - f0);
        if abs(x2 - x1) < tol
            x = x2;
            return;
        end
        x0 = x1; x1 = x2; % update points
    end
    warning('Maximum iterations reached without convergence.');
    x = x1;
end

function coef = neutral_part(p, delays, x, n)
    % assumes non-zero real column vector p at least 2 elements
    % column vector delays = [0, tau1, ...]
    % x complex scalar, n >> 0, n has to be even !!!
    
    % prepare vectors
    vec1 = p .* exp(-real(x) * delays);
    n_var = length(p) - 1;
        
    % grid over the interval [0,2*pi) without endpoint
    theta_grid = pi / n * (0:n-1);
    theta = ones(size(vec1));
    
    fval_star = Inf;
    for idx = 0:(n^n_var - 1)
        indices = mod(floor(idx ./ n.^(0:n_var-1)), n) + 1;
        theta(2:end) = theta_grid(indices);
        fval = abs (vec1' * exp(1j*theta));
        if fval < fval_star
            fval_star = fval;
        end
    end
    coef = 1 / fval_star;
end

function cd = safe_upper_bound(coefs, delays, cd0, tol, maxit)
    coefs_abs = abs(coefs(:));
    delays = delays(:);
    f = @(x) transpose(coefs_abs) * exp( -x * delays ) - 1;
    df = @(x) transpose(-delays .* coefs_abs) * exp( -x * delays );
    cd = cd0;
    for k = 1:maxit
        dx = f(cd) / df(cd);
        cd = cd - dx;
        if abs(dx) < tol
            break;
        end
    end
end

function result = eval_qp_array(coefs, delays, s)
    % evals QP defined via coefs and delays on given array s

    % ASSUME: delays are column vector
    % ASSUME: powers are [1, s, s^2, ...]    
    originalSize = size(s);
    z = s(:); % column vector
    memory = ones(numel(z), 1); % memory
    memory_exp = exp(-z * delays'); % precompute M_{i,j} = exp(-s_i * tau_j)
    result = (memory_exp * coefs(:, 1));
    for j=2:1:size(coefs, 2)
        memory = memory .* z;
        result = result + memory .* (memory_exp * coefs(:, j));
    end
    result = reshape(result, originalSize);
end

function [centers, multiplicity] = cluster_roots(x, eps)
    % note, roots should be row vector ?
    % assume roots is row vector
    n = numel(x);
    
    % --- Step 1: distance and adjacency matrix ---
    matrix = x.' - x;
    adjacency_mask = (abs(real(matrix)) < eps) & (abs(imag(matrix)) < eps);

    labels = -ones(1, n); % unclassified
    neighbors = cell(n,1);
    for i = 1:n
        neighbors{i} = find(adjacency_mask(i, :));
    end    
    % --- Step 2: cluster assignment ---
    cluster_id = 0;
    for i=1:n
        if labels(i) == -1 % not classified yet -> assign new cluster id
            cluster_id = cluster_id + 1;
            labels(i) = cluster_id;
            seeds = neighbors{i};

            seeds(seeds == i) = []; % remove self
            
            % assign the same new cluster id to all neighbours, ...
            while ~isempty(seeds)
                current = seeds(end);
                seeds(end) = []; % pop
                if labels(current) ~= -1
                    % Already classified (interconnected clusters)
                    % WARNING: clusters may not be fully isolated
                    continue
                end                
                labels(current) = cluster_id;
                unclassified = neighbors{current}(labels(neighbors{current}) == -1);
                seeds = [seeds, unclassified];
            end
        end
    end

    % --- Step 3: compute cluster centers and multiplicity ---
    centers = zeros(1, cluster_id);
    multiplicity = zeros(1, cluster_id);
    for i = 1:cluster_id
        cluster_mask = (labels == i);
        centers(i) = mean(x(cluster_mask));
        multiplicity(i) = sum(cluster_mask);
    end
end

%% Argument Principle
function n = argument_principle(f, f_prime, gamma, gamma_prime, a, b, num_points)
    t = linspace(a, b, num_points);
    z = gamma(t);
    dz = gamma_prime(t);
    fz = f(z);
    dfz = f_prime(z);

    tol = 1e-12;
    fz(abs(fz) < tol) = NaN;
    theta = unwrap(angle(fz));
    n = round( ( theta(end)-theta(1) ) / (2*pi) );
end

function z = gamma_vec_rect(t, x0, y0, width, height)
    t = t(:);  % ensure column vector
    z = zeros(size(t), 'like', 1+1i);

    mask1 = (0 <= t) & (t < 1);
    mask2 = (1 <= t) & (t < 2);
    mask3 = (2 <= t) & (t < 3);
    mask4 = (3 <= t) & (t <= 4);

    z(mask1) = x0 + (t(mask1) - 0) * width + 1i * y0;
    z(mask2) = x0 + width + 1i * (y0 + (t(mask2) - 1) * height);
    z(mask3) = x0 + width - (t(mask3) - 2) * width + 1i * (y0 + height);
    z(mask4) = x0 + 1i * (y0 + height - (t(mask4) - 3) * height);
end

function dz = gamma_prime_vec_rect(t, width, height)
    t = t(:);
    dz = zeros(size(t), 'like', 1+1i);
    
    dz((0 <= t) & (t < 1)) = width;
    dz((1 <= t) & (t < 2)) = 1i * height;
    dz((2 <= t) & (t < 3)) = -width;
    dz((3 <= t) & (t <= 4)) = -1i * height;
end

function [gamma, gamma_prime, a, b]=contour_rectangle(re_min, re_max, im_min, im_max)
    x0 = re_min;
    y0 = im_min;
    width = re_max - re_min;
    height = im_max - im_min;
    gamma = @(t) gamma_vec_rect(t, x0, y0, width, height);
    gamma_prime = @(t) gamma_prime_vec_rect(t, width, height);
    a = 0;
    b = 4;
end

function [gamma, gamma_prime, a, b]=contour_circle(center, radius)
    gamma = @(t) center + radius * exp(1j*t);
    gamma_prime = @(t) 1j * radius * exp(1j*t);
    a = 0;
    b = 2*pi;
end
