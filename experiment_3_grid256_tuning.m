function experiment_3_grid256_tuning
n = 256;
folder = result_folder('experiment_3');
T = baseline(n,folder);
rotation_figures(T,folder);
tuning(n,folder);
tuning_timing(n,folder);
end

function T = baseline(n,folder)
methods = {'CG','Jacobi','SSOR','IC0','MG_point','MG_line_x','MG_alt'};
cases = [1 0];
for e = [1e-2 1e-4 1e-8]
    for theta = [0 15 30 45]
        cases(end+1,:) = [e,theta];
    end
end
N = size(cases,1);
iterations = NaN(N,7); residual = iterations; setup = iterations; solve = iterations;
state = fullfile(folder,'baseline_state.mat');
if exist(state,'file')
    S = load(state);
    iterations = S.iterations; residual = S.residual;
    setup = S.setup; solve = S.solve;
end
spectralCases = cases;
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
                [iterations(i,j),residual(i,j)] = solve_pcg(A,b,M);
                solve(i,j) = toc(timer);
                fprintf('n=%d epsilon=%.0e theta=%d %s: %g iterations, residual %.3e, %.3f s\n',n,e,theta,methods{j},iterations(i,j),residual(i,j),setup(i,j)+solve(i,j));
            catch problem
                iterations(i,j) = NaN;
                warning('%s: %s',methods{j},problem.message);
            end
            save([state '.tmp.mat'],'iterations','residual','setup','solve');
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

function frontier = tuning(n,folder)
[X,Y] = ndgrid(0:12,0:12);
pairs = sortrows([X(:),Y(:)],[1 2]);
pairs = pairs(any(pairs~=0,2),:);
cases = zeros(9,2);
i = 0;
for e = [1e-2 1e-4 1e-8]
    for theta = [15 30 45]
        i = i+1; cases(i,:) = [e,theta];
    end
end
iterations = NaN(9,168); residual = iterations;
state = fullfile(folder,'tuning_state.mat');
if exist(state,'file')
    S = load(state);
    iterations = S.iterations; residual = S.residual;
end
for i = 1:9
    if all(isfinite(iterations(i,:)))
        continue
    end
    e = cases(i,1); theta = cases(i,2);
    A = make_matrix(n,e,theta);
    b = ones(size(A,1),1);
    levels = build_mg(A,n-1,'MG_alt');
    for j = 1:168
        if isfinite(iterations(i,j))
            continue
        end
        nx = pairs(j,1); ny = pairs(j,2);
        M = @(r) vcycle(levels,1,r,'MG_alt',nx,ny);
        try
            [iterations(i,j),residual(i,j)] = solve_pcg(A,b,M);
            fprintf('n=%d epsilon=%.0e theta=%d (%d,%d): %g iterations, residual %.3e\n',n,e,theta,nx,ny,iterations(i,j),residual(i,j));
        catch problem
            iterations(i,j) = NaN;
            warning('Sweep pair (%d,%d): %s',nx,ny,problem.message);
        end
        clear M
        save([state '.tmp.mat'],'iterations','residual');
        movefile([state '.tmp.mat'],state,'f');
    end
    clear A b levels
end
rows = zeros(9*168,7);
best = NaN(9,8);
front = NaN(27,5);
for i = 1:9
    ix = (i-1)*168+(1:168);
    rows(ix,:) = [repmat([n,cases(i,:)],168,1),pairs,iterations(i,:)',residual(i,:)'];
    k = iterations(i,:)';
    good = isfinite(k) & residual(i,:)' <= 1e-8;
    base = k(pairs(:,1)==1 & pairs(:,2)==1);
    best(i,:) = [n,cases(i,:),base,NaN,NaN,NaN,sum(good)];
    if all(good)
        candidates = sortrows([k,sum(pairs,2),pairs],[1 2 3 4]);
        best(i,5:7) = [candidates(1,3:4),candidates(1,1)];
    end
    limits = [6 10 12];
    for j = 1:3
        limit = limits(j);
        allowed = all(pairs>=1 & pairs<=limit,2);
        value = NaN;
        if all(good(allowed))
            value = min(k(allowed));
        end
        front(3*(i-1)+j,:) = [n,cases(i,:),limit,value];
    end
end
T = array2table(rows,'VariableNames',{'n','epsilon','theta','nu_x','nu_y','iterations','true_residual'});
writetable(T,fullfile(folder,'tuning_all_pairs.csv'));
T = array2table(best,'VariableNames',{'n','epsilon','theta','iterations_at_1_1','best_nu_x','best_nu_y','fewest_iterations','successful_pairs'});
disp(T); writetable(T,fullfile(folder,'tuning_best.csv'));
frontier = array2table(front,'VariableNames',{'n','epsilon','theta','max_sweeps','fewest_iterations'});
writetable(frontier,fullfile(folder,'tuning_frontier.csv'));
end

function tuning_timing(n,folder)
pairs = [1 1;3 1;6 6];
rows = NaN(9,9);
q = 0;
for theta = [15 30 45]
    A = make_matrix(n,1e-4,theta);
    b = ones(size(A,1),1);
    for j = 1:3
        nx = pairs(j,1); ny = pairs(j,2);
        k = NaN(3,1); setup = k; solve = k; residual = k;
        for rep = 1:3
            try
                timer = tic;
                levels = build_mg(A,n-1,'MG_alt');
                M = @(r) vcycle(levels,1,r,'MG_alt',nx,ny);
                setup(rep) = toc(timer);
                timer = tic;
                [k(rep),residual(rep)] = solve_pcg(A,b,M);
                solve(rep) = toc(timer);
            catch problem
                warning('Timing run: %s',problem.message);
            end
            clear M levels
        end
        q = q+1;
        rows(q,:) = [n,1e-4,theta,nx,ny,median(k),median(setup),median(solve),median(setup+solve)];
        if any(~isfinite(k)) || any(residual>1e-8)
            rows(q,6:9) = NaN;
        end
    end
end
T = array2table(rows,'VariableNames',{'n','epsilon','theta','nu_x','nu_y','median_iterations','median_setup_seconds','median_solve_seconds','median_total_seconds'});
disp(T); writetable(T,fullfile(folder,'tuning_timing.csv'));
end

function rotation_figures(T,folder)
R = T(T.epsilon==1e-4,:);
fig = figure;
subplot(1,2,1);
plot(R.theta,R.MG_point,'-o','LineWidth',1.4);
xlabel('Angle (degrees)'); ylabel('PCG iterations'); title('Point smoother'); grid on
subplot(1,2,2);
plot(R.theta,R.MG_line_x,'-o',R.theta,R.MG_alt,'-s','LineWidth',1.4);
xlabel('Angle (degrees)'); ylabel('PCG iterations'); title('Line smoothers');
legend('X-line','Alternating','Location','best'); grid on
save_figure(fig,folder,'figure_4_rotation');
fig = figure; hold on
values = [1 1e-2 1e-4 1e-8];
for theta = [0 15 30 45]
    k = NaN(1,4);
    k(1) = T.CG(T.epsilon==1);
    for j = 2:4
        k(j) = T.CG(T.epsilon==values(j) & T.theta==theta);
    end
    plot(1:4,k,'-o','LineWidth',1.4);
end
set(gca,'XTick',1:4,'XTickLabel',{'1','10^{-2}','10^{-4}','10^{-8}'});
xlabel('Weak diffusion coefficient'); ylabel('CG iterations');
legend('0 degrees','15 degrees','30 degrees','45 degrees','Location','best'); grid on
save_figure(fig,folder,'figure_5_anisotropy');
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
        M = @(r) vcycle(levels,1,r,method,1,1);
end
end

function [k,relativeResidual] = solve_pcg(A,b,M)
tol = 1e-8;
maxIter = 250000;
x = zeros(size(b));
r = b;
bnorm = norm(b);
z = M(r);
rho = r'*z;
p = z;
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

function x = vcycle(levels,k,r,mode,nx,ny)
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
    for t = 1:nx
        x = line_sweep(lev,r,x,lev.lineX,true);
    end
    for t = 1:ny
        x = line_sweep(lev,r,x,lev.lineY,true);
    end
end
rCoarse = lev.P'*(r-lev.A*x);
x = x + lev.P*vcycle(levels,k+1,rCoarse,mode,nx,ny);
if strcmp(mode,'MG_point')
    x = x + lev.upper\(r-lev.A*x);
elseif strcmp(mode,'MG_line_x')
    x = line_sweep(lev,r,x,lev.lineX,false);
else
    for t = 1:ny
        x = line_sweep(lev,r,x,lev.lineY,false);
    end
    for t = 1:nx
        x = line_sweep(lev,r,x,lev.lineX,false);
    end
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
