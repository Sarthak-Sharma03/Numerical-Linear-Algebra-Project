function experiment_6_grid2048_all
n = 2048;
folder = result_folder('experiment_6');
[T,H] = baseline(n,folder);
residual_figure(T,H,folder);
combined_results(folder);
end

function [T,H] = baseline(n,folder)
methods = {'CG','Jacobi','SSOR','IC0','MG_point','MG_line_x','MG_alt'};
cases = [1 0];
for e = [1e-2 1e-4 1e-8]
    for theta = [0 15 30 45]
        if n == 2048 && e == 1e-8 && theta >= 30
            continue
        end
        cases(end+1,:) = [e,theta];
    end
end
N = size(cases,1);
iterations = NaN(N,7); residual = iterations; setup = iterations; solve = iterations;
H = cell(N,7);
state = fullfile(folder,'baseline_state.mat');
if exist(state,'file')
    S = load(state);
    iterations = S.iterations; residual = S.residual;
    setup = S.setup; solve = S.solve; H = S.H;
end
spectralCases = cases;
spectralCases = [spectralCases;1e-8 30;1e-8 45];
maxSteps = 48;
spectralState = fullfile(folder,'spectra.mat');
spectra = cell(size(spectralCases,1),numel(methods));
mu = 4*sin(pi*(1:n-1)'/(2*n)).^2;
if exist(spectralState,'file')
    S = load(spectralState);
    if isequal(S.spectralCases,spectralCases) && isequal(S.methods,methods) && S.n == n && S.maxSteps == maxSteps
        spectra = S.spectra;
    end
end
for i = 1:size(spectralCases,1)
    needSolve = false(1,numel(methods));
    if i <= N
        needSolve = ~isfinite(iterations(i,:));
    end
    needSpectrum = cellfun(@isempty,spectra(i,:));
    if ~any(needSolve | needSpectrum)
        continue
    end
    e = spectralCases(i,1); theta = spectralCases(i,2);
    A = make_matrix(n,e,theta);
    if any(needSolve)
        b = ones(size(A,1),1);
    end
    for j = 1:numel(methods)
        if ~needSolve(j) && ~needSpectrum(j)
            continue
        end
        try
            timer = tic;
            M = preconditioner(A,n,methods{j});
            setupTime = toc(timer);
        catch problem
            warning('%s setup: %s',methods{j},problem.message);
            continue
        end
        if needSolve(j)
            try
                setup(i,j) = setupTime;
                timer = tic;
                [iterations(i,j),residual(i,j),history] = solve_pcg(A,b,M);
                solve(i,j) = toc(timer);
                if e == 1e-4 && theta == 45 && j >= 5
                    H{i,j} = history;
                end
                clear history
                fprintf('n=%d epsilon=%.0e theta=%d %s: %g iterations, residual %.3e, %.3f s\n',n,e,theta,methods{j},iterations(i,j),residual(i,j),setup(i,j)+solve(i,j));
            catch problem
                iterations(i,j) = NaN;
                warning('%s: %s',methods{j},problem.message);
            end
            save([state '.tmp.mat'],'iterations','residual','setup','solve','H');
            movefile([state '.tmp.mat'],state,'f');
        end
        if needSpectrum(j)
            try
                spectra{i,j} = spectral_probe(A,M,n,e,theta,methods{j},maxSteps);
                S = spectra{i,j};
                fprintf('n=%d epsilon=%.0e theta=%d %s: %s [%.6e, %.6e]\n',n,e,theta,methods{j},S.range_kind,S.lambda_min,S.lambda_max);
                save([spectralState '.tmp.mat'],'n','spectralCases','methods','spectra','mu','maxSteps');
                movefile([spectralState '.tmp.mat'],spectralState,'f');
            catch problem
                spectra{i,j} = [];
                warning('%s spectrum: %s',methods{j},problem.message);
            end
        end
        clear M
    end
    clear A b
end
R = write_spectral_ranges(n,spectralCases,methods,spectra,folder);
T = array2table([repmat(n,N,1),cases,iterations],'VariableNames',[{'n','epsilon','theta'},methods]);
writetable(T,fullfile(folder,'baseline_iterations.csv'));
rows = zeros(N*7,8);
for i = 1:N
    for j = 1:7
        rows(7*(i-1)+j,:) = [n,cases(i,:),j,iterations(i,j),residual(i,j),setup(i,j),solve(i,j)];
    end
end
D = array2table(rows,'VariableNames',{'n','epsilon','theta','method_index','iterations','true_residual','setup_seconds','solve_seconds'});
D.method = reshape(methods(D.method_index),[],1);
D.method_index = [];
D.total_seconds = D.setup_seconds+D.solve_seconds;
D.total_seconds(~isfinite(D.iterations)) = NaN;
D = [D,R(1:height(D),5:end)];
writetable(D,fullfile(folder,'baseline_details.csv'));
disp(T);
end

function residual_figure(T,H,folder)
i = find(T.epsilon==1e-4 & T.theta==45,1);
fig = figure; hold on
for j = 5:7
    h = H{i,j};
    if isempty(h) || ~isfinite(T{i,j+3})
        h = NaN;
    end
    semilogy(0:numel(h)-1,h,'LineWidth',1.4);
end
set(gca,'YScale','log');
xlabel('PCG iteration'); ylabel('Relative recursive residual');
legend('Point','X-line','Alternating','Location','best'); grid on
save_figure(fig,folder,'mg_residuals');
end

function combined_results(folder)
root = fileparts(folder);
grids = [256 512 1024 2048];
ratio = (1-1e-8)*pi^2./(8*1e-8*grids.^2);
T = table(grids',1./grids',ratio','VariableNames',{'n','h','grid_to_weak_diffusion_ratio'});
disp(T); writetable(T,fullfile(folder,'fourier_ratios.csv'));
iterations = cell(4,1); details = cell(4,1); ranges = cell(4,1);
for j = 1:4
    source = fullfile(root,sprintf('experiment_%d',j+2));
    a = fullfile(source,'baseline_iterations.csv');
    b = fullfile(source,'baseline_details.csv');
    if ~exist(a,'file') || ~exist(b,'file')
        return
    end
    iterations{j} = readtable(a);
    details{j} = readtable(b);
    spectralFile = fullfile(source,'spectral_ranges.csv');
    if exist(spectralFile,'file')
        ranges{j} = readtable(spectralFile);
    end
end
if all(~cellfun(@isempty,ranges))
    writetable(vertcat(ranges{:}),fullfile(folder,'all_spectral_ranges.csv'));
end
D = NaN(4,3,2);
for j = 1:4
    T = iterations{j};
    R = T(T.epsilon==1,:);
    D(j,:,1) = [R.MG_point,R.MG_line_x,R.MG_alt];
    R = T(T.epsilon==1e-4 & T.theta==45,:);
    D(j,:,2) = [R.MG_point,R.MG_line_x,R.MG_alt];
end
fig = figure;
for panel = 1:2
    subplot(1,2,panel);
    plot(1:4,D(:,:,panel),'-o','LineWidth',1.4);
    set(gca,'XTick',1:4,'XTickLabel',{'256','512','1024','2048'});
    xlabel('Grid intervals'); ylabel('MG-PCG iterations'); grid on
    legend('Point','X-line','Alternating','Location','best');
    if panel==1
        title('epsilon = 1');
    else
        title('epsilon = 10^{-4}, theta = 45 degrees');
    end
end
save_figure(fig,folder,'figure_6_scalability');
methods = {'MG_point','MG_line_x','MG_alt'};
iterationWins = zeros(3,1); timeWins = zeros(3,1);
complete = 0; timed = 0;
for j = 1:4
    T = iterations{j}; R = details{j};
    for i = 1:height(T)
        if any(~isfinite(T{i,4:10}))
            continue
        end
        k = T{i,8:10};
        complete = complete+1;
        iterationWins = iterationWins+(k(:)==min(k));
        seconds = NaN(3,1);
        for a = 1:3
            mask = R.epsilon==T.epsilon(i) & R.theta==T.theta(i) & strcmp(R.method,methods{a});
            seconds(a) = R.total_seconds(mask);
        end
        if all(isfinite(seconds))
            timed = timed+1;
            timeWins = timeWins+(seconds==min(seconds));
        end
    end
end
W = table(methods',iterationWins,timeWins,repmat(complete,3,1),repmat(timed,3,1), ...
    'VariableNames',{'method','iteration_wins_or_ties','time_wins_or_ties','complete_cases','timed_cases'});
disp(W); writetable(W,fullfile(folder,'mg_tradeoffs.csv'));
end

function A = make_matrix(n,epsilon,theta)
m = n-1;
angle = theta*pi/180;
a = cos(angle)^2 + epsilon*sin(angle)^2;
b = sin(angle)^2 + epsilon*cos(angle)^2;
c = (1-epsilon)*sin(angle)*cos(angle);
if epsilon == 1
    a = 1;
    b = 1;
    c = 0;
end
v = ones(m,1);
T = spdiags([-v,2*v,-v],[-1,0,1],m,m);
I = speye(m);
A = a*kron(I,T) + b*kron(T,I);
if c ~= 0
    D = spdiags([-v,zeros(m,1),v],[-1,0,1],m,m);
    A = A + (c/2)*kron(D,D);
end
end

function M = preconditioner(A,n,method)
switch method
    case 'CG'
        M = @(r) r;
    case 'Jacobi'
        d = full(diag(A));
        M = @(r) r./d;
    case 'SSOR'
        L = tril(A);
        U = L';
        d = full(diag(A));
        M = @(r) U\(d.*(L\r));
    case 'IC0'
        L = ichol(A,struct('type','nofill','michol','off','diagcomp',0));
        M = @(r) L'\(L\r);
    case {'MG_point','MG_line_x','MG_alt'}
        levels = build_mg(A,n-1,method);
        M = @(r) vcycle(levels,1,r,method);
end
end

function [k,relativeResidual,history] = solve_pcg(A,b,M)
tol = 1e-8;
maxIter = 250000;
x = zeros(size(b));
r = b;
bnorm = norm(b);
z = M(r);
rho = r'*z;
p = z;
if nargout > 2
    history = zeros(maxIter+1,1);
    history(1) = 1;
end
for k = 1:maxIter
    Ap = A*p;
    denominator = p'*Ap;
    if ~isfinite(rho) || rho <= 0 || ~isfinite(denominator) || denominator <= 0
        error('Nonpositive PCG curvature or preconditioned residual.');
    end
    alpha = rho/denominator;
    x = x + alpha*p;
    r = r - alpha*Ap;
    recursive = norm(r)/bnorm;
    if nargout > 2
        history(k+1) = recursive;
    end
    if mod(k,25) == 0 || recursive <= 10*tol || k == maxIter
        actual = b-A*x;
        relativeResidual = norm(actual)/bnorm;
        if relativeResidual <= tol
            break
        end
        if norm(actual-r) > 0.2*norm(actual)
            r = actual;
            z = M(r);
            rho = r'*z;
            p = z;
            continue
        end
    end
    z = M(r);
    nextRho = r'*z;
    if ~isfinite(nextRho) || nextRho <= 0
        error('Nonpositive updated preconditioned residual.');
    end
    p = z + (nextRho/rho)*p;
    rho = nextRho;
end
if nargout > 2
    history = history(1:k+1);
end
relativeResidual = norm(b-A*x)/bnorm;
if relativeResidual > tol || ~isfinite(relativeResidual)
    k = NaN;
end
end

function P = prolongation(m)
mc = (m-1)/2;
if mc < 1 || mc ~= floor(mc)
    error('Multigrid requires an odd interior dimension');
end
j = (1:mc)';
rows = [2*j-1,2*j,2*j+1];
cols = [j,j,j];
vals = repmat([.5,1,.5],mc,1);
L = sparse(rows(:),cols(:),vals(:),m,mc);
P = kron(L,L);
end

function v = matrix_diagonal(A,shift)
N = size(A,1);
v = zeros(N,1);
if shift < 0
    k = -shift;
    v(k+1:N) = full(diag(A,-k));
elseif shift > 0
    v(1:N-shift) = full(diag(A,shift));
else
    v = full(diag(A));
end
end

function F = line_factor(A,m,axis)
d = reshape(full(diag(A)),m,m);
if strcmp(axis,'x')
    low = reshape(matrix_diagonal(A,-1),m,m);
    crossLow = reshape(matrix_diagonal(A,-(m+1)),m,m);
    crossMid = reshape(matrix_diagonal(A,-m),m,m);
    crossHigh = reshape(matrix_diagonal(A,-(m-1)),m,m);
elseif strcmp(axis,'y')
    d = d.';
    low = reshape(matrix_diagonal(A,-m),m,m).';
    crossLow = reshape(matrix_diagonal(A,-(m+1)),m,m).';
    crossMid = reshape(matrix_diagonal(A,-1),m,m).';
    crossHigh = reshape(matrix_diagonal(A,m-1),m,m).';
else
    error('Unknown line orientation');
end
low(1,:) = 0;
crossLow(1,:) = 0;
crossHigh(end,:) = 0;
crossLow(:,1) = 0;
crossMid(:,1) = 0;
crossHigh(:,1) = 0;
pivots = d;
multipliers = zeros(m,m);
if any(pivots(1,:) <= 0)
    error('Nonpositive initial tridiagonal pivot');
end
for j = 2:m
    multipliers(j,:) = low(j,:)./pivots(j-1,:);
    pivots(j,:) = d(j,:) - multipliers(j,:).*low(j,:);
    if any(~isfinite(pivots(j,:)) | pivots(j,:) <= 0)
        error('Nonpositive line pivot');
    end
end
F = struct('m',m,'axis',axis,'pivots',pivots,'multipliers',multipliers,'lower',low,'crossLow',crossLow,'crossMid',crossMid,'crossHigh',crossHigh);
end

function z = line_solve(v,F,col)
m = F.m;
q = v;
for j = 2:m
    q(j) = q(j)-F.multipliers(j,col)*q(j-1);
end
z = zeros(m,1);
z(m) = q(m)/F.pivots(m,col);
for j = m-1:-1:1
    z(j) = (q(j)-F.lower(j+1,col)*z(j+1))/F.pivots(j,col);
end
end

function x = line_sweep(lev,r,x,F,forward)
m = F.m;
E = reshape(r-lev.A*x,m,m);
X = reshape(x,m,m);
if strcmp(F.axis,'y')
    E = E.';
    X = X.';
end
if forward
    for col = 1:m
        delta = line_solve(E(:,col),F,col);
        X(:,col) = X(:,col)+delta;
        if col < m
            E(:,col+1) = E(:,col+1) ...
                - F.crossLow(:,col+1).*[0;delta(1:end-1)] ...
                - F.crossMid(:,col+1).*delta ...
                - F.crossHigh(:,col+1).*[delta(2:end);0];
        end
    end
else
    for col = m:-1:1
        delta = line_solve(E(:,col),F,col);
        X(:,col) = X(:,col)+delta;
        if col > 1
            E(:,col-1) = E(:,col-1) ...
                - [F.crossLow(2:end,col).*delta(2:end);0] ...
                - F.crossMid(:,col).*delta ...
                - [0;F.crossHigh(1:end-1,col).*delta(1:end-1)];
        end
    end
end
if strcmp(F.axis,'y')
    X = X.';
end
x = X(:);
end

function levels = build_mg(A,m,mode)
levels = {};
while true
    lev = struct('A',A,'m',m);
    if m <= 3
        [L,p] = chol(full(A),'lower');
        if p ~= 0
            error('Coarse-grid Cholesky factorization failed');
        end
        lev.coarseL = L;
        levels{end+1} = lev;
        break;
    end
    if strcmp(mode,'MG_point')
        lev.lower = tril(A);
        lev.upper = lev.lower';
    elseif strcmp(mode,'MG_line_x')
        lev.lineX = line_factor(A,m,'x');
    elseif strcmp(mode,'MG_alt')
        lev.lineX = line_factor(A,m,'x');
        lev.lineY = line_factor(A,m,'y');
    else
        error('Unknown multigrid smoothing mode');
    end
    lev.P = prolongation(m);
    levels{end+1} = lev;
    A = lev.P'*A*lev.P;
    A = (A+A')/2;
    m = (m-1)/2;
end
end

function x = vcycle(levels,k,r,mode)
lev = levels{k};
if isfield(lev,'coarseL')
    x = lev.coarseL'\(lev.coarseL\r);
    return;
end
x = zeros(size(r));
if strcmp(mode,'MG_point')
    x = x + lev.lower\(r-lev.A*x);
elseif strcmp(mode,'MG_line_x')
    x = line_sweep(lev,r,x,lev.lineX,true);
else
    x = line_sweep(lev,r,x,lev.lineX,true);
    x = line_sweep(lev,r,x,lev.lineY,true);
end
rCoarse = lev.P'*(r-lev.A*x);
x = x + lev.P*vcycle(levels,k+1,rCoarse,mode);
if strcmp(mode,'MG_point')
    x = x + lev.upper\(r-lev.A*x);
elseif strcmp(mode,'MG_line_x')
    x = line_sweep(lev,r,x,lev.lineX,false);
else
    x = line_sweep(lev,r,x,lev.lineY,false);
    x = line_sweep(lev,r,x,lev.lineX,false);
end
end

function S = spectral_probe(A,M,n,epsilon,theta,method,maxSteps)
m = n-1;
stream = RandStream('mt19937ar','Seed',1729);
q = randn(stream,size(A,1),1);
aq = A*q;
s = sin(pi*(1:m)'/n);
s = reshape(s*s',[],1);
as = A*s;
q = q/sqrt(q'*aq) + s/sqrt(s'*as);
clear s as
aq = A*q;
scale = sqrt(q'*aq);
q = q/scale; aq = aq/scale;
previous = zeros(size(q));
betaPrevious = 0;
d = zeros(maxSteps,1); off = d;
for k = 1:maxSteps
    w = M(aq);
    d(k) = aq'*w;
    if ~isfinite(d(k)) || d(k) <= 0
        error('Nonpositive spectral projection.');
    end
    w = w-d(k)*q-betaPrevious*previous;
    aw = A*w;
    betaSquared = w'*aw;
    if ~isfinite(betaSquared) || betaSquared < 0
        error('Invalid Lanczos residual norm.');
    end
    off(k) = sqrt(betaSquared);
    if off(k) <= 100*eps(max(1,abs(d(k)))) || k == maxSteps
        break
    end
    previous = q;
    q = w/off(k); aq = aw/off(k);
    betaPrevious = off(k);
end
T = diag(d(1:k));
if k > 1
    T = T+diag(off(1:k-1),1)+diag(off(1:k-1),-1);
end
[V,D] = eig(T);
[values,order] = sort(diag(D));
if any(~isfinite(values)) || any(values<=0)
    error('Nonpositive Ritz value.');
end
residuals = off(k)*abs(V(end,order))';
S = struct('ritz_values',values,'ritz_residual_estimates',residuals, ...
    'lambda_min',values(1),'lambda_max',values(end),'range_kind','ritz_estimate');
if (theta == 0 || epsilon == 1) && (strcmp(method,'CG') || strcmp(method,'Jacobi'))
    S.lambda_min = (1+epsilon)*4*sin(pi/(2*n))^2;
    S.lambda_max = (1+epsilon)*4*cos(pi/(2*n))^2;
    if strcmp(method,'Jacobi')
        S.lambda_min = S.lambda_min/(2*(1+epsilon));
        S.lambda_max = S.lambda_max/(2*(1+epsilon));
    end
    S.range_kind = 'exact_aligned';
end
end

function R = write_spectral_ranges(n,cases,methods,spectra,folder)
N = size(cases,1)*numel(methods);
rows = NaN(N,12);
kinds = repmat({'not_computed'},N,1);
for i = 1:size(cases,1)
    for j = 1:numel(methods)
        index = numel(methods)*(i-1)+j;
        rows(index,1:4) = [n,cases(i,:),j];
        S = spectra{i,j};
        if isempty(S)
            continue
        end
        v = S.ritz_values; r = S.ritz_residual_estimates;
        rows(index,5:12) = [S.lambda_min,S.lambda_max,S.lambda_max/S.lambda_min, ...
            numel(v),v(1),v(end),r(1),r(end)];
        kinds{index} = S.range_kind;
    end
end
R = array2table(rows,'VariableNames',{'n','epsilon','theta','method_index', ...
    'lambda_min','lambda_max','spectral_condition_estimate','ritz_count', ...
    'ritz_min','ritz_max','ritz_min_residual_estimate','ritz_max_residual_estimate'});
R.method = reshape(methods(R.method_index),[],1);
R.method_index = [];
R.range_kind = kinds;
R = R(:,[1:3,12,4:11,13]);
allAngles = R;
for theta = [15 30 45]
    Q = R(R.epsilon==1,:);
    Q.theta(:) = theta;
    allAngles = [allAngles;Q];
end
writetable(allAngles,fullfile(folder,'spectral_ranges.csv'));
end

function folder = result_folder(name)
folder = fullfile(fileparts(mfilename('fullpath')),'results',name);
if ~exist(folder,'dir')
    mkdir(folder);
end
end

function save_figure(fig,folder,name)
savefig(fig,fullfile(folder,[name '.fig']));
print(fig,fullfile(folder,[name '.png']),'-dpng','-r150');
end
