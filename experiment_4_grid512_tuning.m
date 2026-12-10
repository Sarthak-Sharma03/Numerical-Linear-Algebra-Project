function experiment_4_grid512_tuning(options)
if nargin < 1
    options = struct();
end
if ~isfield(options,'outputDir') || isempty(options.outputDir)
    grid = 512;
    if isfield(options,'n')
        grid = options.n;
    end
    options.outputDir = fullfile(fileparts(mfilename('fullpath')),'RESULTS',sprintf('experiment_4_n%d',grid));
end
c = rotated_core('settings',4,options);
rotated_core('baseline',c);
rotated_core('tuning',c);
rotated_core('finish',c);
end

function varargout = rotated_core(action,varargin)
switch lower(action)
    case 'settings'
        varargout{1} = rr_settings(varargin{:});
    case 'carson'
        rr_carson(varargin{:});
    case 'bands'
        rr_bands(varargin{:});
    case 'baseline'
        rr_baseline(varargin{:});
    case 'tuning'
        rr_tuning(varargin{:});
    case 'finish'
        rr_finish(varargin{:});
    otherwise
        error('rotated:action','Unknown operation %s',action);
end
end

function c = rr_settings(experiment,overrides)
if nargin < 2 || isempty(overrides)
    overrides = struct();
end
if ~isstruct(overrides) || ~isscalar(overrides)
    error('rotated:options','Options must be a scalar struct');
end
sizes = [256 256 256 512 1024 2048];
if ~isscalar(experiment) || ~ismember(experiment,1:6)
    error('rotated:experiment','Experiment must be 1 through 6');
end
c = struct();
c.experiment = experiment;
c.n = sizes(experiment);
c.epsValues = [1 1e-2 1e-4 1e-8];
c.angles = [0 15 30 45];
c.methods = {'CG','Jacobi','SSOR','IC0','MG_point','MG_line_x','MG_alt'};
c.tol = 1e-8;
c.maxIter = 250000;
c.trueResidualEvery = 25;
c.energyEvery = 5;
if ismember(experiment,[1 2])
    c.energyEvery = 1;
end
c.checkpointEvery = 250;
c.progressEvery = 250;
c.restartDrift = 0.20;
c.caseTimeLimitSeconds = Inf;
c.sweepMax = 12;
c.timingPairs = [1 1;3 1;6 6];
c.timingRepeats = 3;
c.runTuning = ismember(experiment,[3 4]);
c.runTiming = ismember(experiment,[3 4]);
c.makePlots = true;
c.saveHistory = true;
c.saveTuningHistory = false;
c.saveRitz = ismember(experiment,[1 2]);
c.rotatedReference = true;
c.force = false;
c.outputDir = '';
c.version = 'rotated-reproduction-v3-clean-l2';
names = fieldnames(overrides);
for k = 1:numel(names)
    name = names{k};
    if ~isfield(c,name)
        error('rotated:options','Unknown option: %s',name);
    end
    c.(name) = overrides.(name);
end
if ~isscalar(c.n) || c.n < 8 || mod(c.n,2) ~= 0 || abs(log2(c.n)-round(log2(c.n))) > 1e-10
    error('rotated:grid','n must be a power of two, at least 8');
end
if ~isscalar(c.tol) || c.tol <= 0 || c.tol >= 1 || ~isfinite(c.tol)
    error('rotated:tolerance','Invalid tolerance');
end
if ~isscalar(c.sweepMax) || c.sweepMax < 1 || c.sweepMax ~= floor(c.sweepMax)
    error('rotated:sweeps','sweepMax must be a positive integer');
end
if ~isscalar(c.maxIter) || c.maxIter < 1 || c.maxIter ~= floor(c.maxIter)
    error('rotated:iterationLimit','Invalid maximum iteration count');
end
if any(c.epsValues <= 0 | c.epsValues > 1 | ~isfinite(c.epsValues))
    error('rotated:epsilon','All epsilon values must be in (0,1]');
end
if any(c.angles < 0 | c.angles > 45 | ~isfinite(c.angles))
    error('rotated:angles','Angles must lie between 0 and 45 degrees');
end
if c.timingRepeats < 1 || c.timingRepeats ~= floor(c.timingRepeats)
    error('rotated:repeats','timingRepeats must be a positive integer');
end
if isempty(c.epsValues) || isempty(c.angles) || isempty(c.methods)
    error('rotated:config','Experiment parameter lists cannot be empty');
end
if any(~isfinite([c.trueResidualEvery c.energyEvery c.checkpointEvery c.progressEvery])) || ...
        c.trueResidualEvery < 1 || c.energyEvery < 1 || ...
        c.checkpointEvery < 0 || c.progressEvery < 0 || ...
        any([c.trueResidualEvery c.energyEvery c.checkpointEvery c.progressEvery] ~= ...
            floor([c.trueResidualEvery c.energyEvery c.checkpointEvery c.progressEvery]))
    error('rotated:frequency','Invalid residual, energy, checkpoint or progress interval');
end
if ~isscalar(c.restartDrift) || ~isfinite(c.restartDrift) || c.restartDrift <= 0
    error('rotated:drift','Residual replacement threshold must be positive and finite');
end
if ~isscalar(c.caseTimeLimitSeconds) || c.caseTimeLimitSeconds <= 0 || ...
        isnan(c.caseTimeLimitSeconds)
    error('rotated:timeLimit','Case time limit must be positive or Inf');
end
if size(c.timingPairs,2) ~= 2 || any(c.timingPairs(:) < 0) || ...
        any(c.timingPairs(:) ~= floor(c.timingPairs(:))) || ...
        any(sum(c.timingPairs,2) == 0)
    error('rotated:timingPairs','Timing sweep pairs must be nonnegative integers and nonzero');
end
stamp = struct('version',c.version,'experiment',c.experiment,'n',c.n, ...
    'tolerance',c.tol,'epsilon',c.epsValues,'angles',c.angles, ...
    'methods',{c.methods},'trueResidualEvery',c.trueResidualEvery, ...
    'energyEvery',c.energyEvery,'restartDrift',c.restartDrift, ...
    'sweepMax',c.sweepMax,'saveHistory',c.saveHistory, ...
    'saveTuningHistory',c.saveTuningHistory,'rotatedReference',c.rotatedReference, ...
    'timingPairs',c.timingPairs);
c.signature = jsonencode(stamp);
root = fileparts(mfilename('fullpath'));
if isempty(c.outputDir)
    c.outputDir = fullfile(root,'RESULTS',sprintf('experiment_%d_n%d',experiment,c.n));
end
rr_mkdir(c.outputDir);
rr_mkdir(fullfile(c.outputDir,'runs'));
rr_mkdir(fullfile(c.outputDir,'figures'));
rr_mkdir(fullfile(c.outputDir,'logs'));
manifestFile = fullfile(c.outputDir,'manifest.mat');
if exist(manifestFile,'file')
    try
        S = load(manifestFile,'manifest');
        if ~isfield(S.manifest,'options') || ...
                ~isfield(S.manifest.options,'signature') || ...
                ~strcmp(S.manifest.options.signature,c.signature)
            error('rotated:changedConfiguration', ...
                'Different numerical settings were previously used here. Choose a fresh outputDir.');
        end
    catch problem
        error('rotated:manifest', ...
            'Cannot safely reuse results in this folder: %s',problem.message);
    end
end
manifest = struct('created',datestr(now,31),'matlab',version,'platform',computer,'options',c);
rr_save_atomic(fullfile(c.outputDir,'manifest.mat'),'manifest',manifest);
rr_log(c,sprintf('Experiment %d, n=%d, tolerance=%.2e',experiment,c.n,c.tol));
end

function rr_mkdir(p)
if ~exist(p,'dir')
    [ok,message] = mkdir(p);
    if ~ok
        error('rotated:mkdir','%s',message);
    end
end
end

function rr_log(c,message)
entry = sprintf('[%s] %s',datestr(now,'yyyy-mm-dd HH:MM:SS'),message);
fprintf('%s\n',entry);
if isfield(c,'outputDir')
    f = fopen(fullfile(c.outputDir,'logs','run.log'),'a');
    if f >= 0
        fprintf(f,'%s\n',entry);
        fclose(f);
    end
end
end

function rr_save_atomic(path,field,value)
folder = fileparts(path);
rr_mkdir(folder);
tmp = [path '.pending.mat'];
s = struct();
s.(field) = value;
save(tmp,'-struct','s','-v7.3');
[ok,message] = movefile(tmp,path,'f');
if ~ok
    error('rotated:save','%s',message);
end
end

function rr_write_table(path,t)
tmp = [path '.pending.csv'];
writetable(t,tmp);
[ok,message] = movefile(tmp,path,'f');
if ~ok
    error('rotated:csv','%s',message);
end
end

function [A,info] = rr_matrix(n,epsilon,theta)
if ~isscalar(n) || n < 4 || n ~= floor(n)
    error('rotated:grid','Invalid number of grid intervals');
end
if ~isscalar(epsilon) || epsilon <= 0 || epsilon > 1
    error('rotated:epsilon','Invalid anisotropy');
end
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
info = struct('n',n,'epsilon',epsilon,'theta',theta,'a',a,'b',b,'c',c,'h',1/n,'unknowns',m*m,'nonzeros',nnz(A));
end

function P = rr_prolong(m)
mc = (m-1)/2;
if mc < 1 || mc ~= floor(mc)
    error('rotated:coarsening','Multigrid requires an odd interior dimension');
end
j = (1:mc)';
rows = [2*j-1,2*j,2*j+1];
cols = [j,j,j];
vals = repmat([.5,1,.5],mc,1);
L = sparse(rows(:),cols(:),vals(:),m,mc);
P = kron(L,L);
end

function v = rr_offset(A,shift)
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

function F = rr_line_factor(A,m,axis)
d = reshape(full(diag(A)),m,m);
if strcmp(axis,'x')
    low = reshape(rr_offset(A,-1),m,m);
    crossLow = reshape(rr_offset(A,-(m+1)),m,m);
    crossMid = reshape(rr_offset(A,-m),m,m);
    crossHigh = reshape(rr_offset(A,-(m-1)),m,m);
elseif strcmp(axis,'y')
    d = d.';
    low = reshape(rr_offset(A,-m),m,m).';
    crossLow = reshape(rr_offset(A,-(m+1)),m,m).';
    crossMid = reshape(rr_offset(A,-1),m,m).';
    crossHigh = reshape(rr_offset(A,m-1),m,m).';
else
    error('rotated:axis','Unknown line orientation');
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
    error('rotated:linePivot','Nonpositive initial tridiagonal pivot');
end
for j = 2:m
    multipliers(j,:) = low(j,:)./pivots(j-1,:);
    pivots(j,:) = d(j,:) - multipliers(j,:).*low(j,:);
    if any(~isfinite(pivots(j,:)) | pivots(j,:) <= 0)
        error('rotated:linePivot','Nonpositive line pivot');
    end
end
F = struct('m',m,'axis',axis,'pivots',pivots,'multipliers',multipliers,'lower',low,'crossLow',crossLow,'crossMid',crossMid,'crossHigh',crossHigh);
end

function z = rr_line_solve(v,F,col)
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

function x = rr_line_sweep(lev,r,x,F,forward)
m = F.m;
E = reshape(r-lev.A*x,m,m);
X = reshape(x,m,m);
if strcmp(F.axis,'y')
    E = E.';
    X = X.';
end
if forward
    for col = 1:m
        delta = rr_line_solve(E(:,col),F,col);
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
        delta = rr_line_solve(E(:,col),F,col);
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

function levels = rr_build_mg(A,m,mode)
levels = {};
while true
    lev = struct('A',A,'m',m);
    if m <= 3
        [L,p] = chol(full(A),'lower');
        if p ~= 0
            error('rotated:coarse','Coarse-grid Cholesky factorization failed');
        end
        lev.coarseL = L;
        levels{end+1} = lev;
        break;
    end
    if strcmp(mode,'MG_point')
        lev.lower = tril(A);
        lev.upper = lev.lower';
    elseif strcmp(mode,'MG_line_x')
        lev.lineX = rr_line_factor(A,m,'x');
    elseif strcmp(mode,'MG_alt')
        lev.lineX = rr_line_factor(A,m,'x');
        lev.lineY = rr_line_factor(A,m,'y');
    else
        error('rotated:mgMode','Unknown multigrid smoothing mode');
    end
    lev.P = rr_prolong(m);
    levels{end+1} = lev;
    A = lev.P'*A*lev.P;
    A = (A+A')/2;
    m = (m-1)/2;
end
end

function x = rr_vcycle(levels,k,r,mode,nx,ny)
lev = levels{k};
if isfield(lev,'coarseL')
    x = lev.coarseL'\(lev.coarseL\r);
    return;
end
x = zeros(size(r));
if strcmp(mode,'MG_point')
    x = x + lev.lower\(r-lev.A*x);
elseif strcmp(mode,'MG_line_x')
    x = rr_line_sweep(lev,r,x,lev.lineX,true);
else
    for t = 1:nx
        x = rr_line_sweep(lev,r,x,lev.lineX,true);
    end
    for t = 1:ny
        x = rr_line_sweep(lev,r,x,lev.lineY,true);
    end
end
rCoarse = lev.P'*(r-lev.A*x);
x = x + lev.P*rr_vcycle(levels,k+1,rCoarse,mode,nx,ny);
if strcmp(mode,'MG_point')
    x = x + lev.upper\(r-lev.A*x);
elseif strcmp(mode,'MG_line_x')
    x = rr_line_sweep(lev,r,x,lev.lineX,false);
else
    for t = 1:ny
        x = rr_line_sweep(lev,r,x,lev.lineY,false);
    end
    for t = 1:nx
        x = rr_line_sweep(lev,r,x,lev.lineX,false);
    end
end
end

function p = rr_preconditioner(A,n,mode,nx,ny)
if nargin < 4
    nx = 1;
end
if nargin < 5
    ny = 1;
end
N = size(A,1);
p = struct('method',mode,'apply',[],'levels',0);
switch mode
    case 'CG'
        p.apply = @(r) r;
    case 'Jacobi'
        d = full(diag(A));
        p.apply = @(r) r./d;
    case 'SSOR'
        d = full(diag(A));
        L = tril(A);
        U = L';
        p.apply = @(r) U\(d.*(L\r));
    case 'IC0'
        opts = struct('type','nofill','michol','off','diagcomp',0);
        L = ichol(A,opts);
        if any(diag(L) <= 0)
            error('rotated:ichol','Incomplete Cholesky has nonpositive diagonal');
        end
        p.apply = @(r) L'\(L\r);
    case {'MG_point','MG_line_x','MG_alt'}
        levels = rr_build_mg(A,n-1,mode);
        p.apply = @(r) rr_vcycle(levels,1,r,mode,nx,ny);
        p.levels = numel(levels);
    otherwise
        error('rotated:method','Unknown method %s',mode);
end
if N ~= (n-1)^2
    error('rotated:dimension','Matrix dimension does not match the grid');
end
end

function Y = rr_dst1(X)
m = size(X,1);
n = m+1;
Z = zeros(2*n,size(X,2));
Z(2:n,:) = X;
Z(n+2:2*n,:) = -flipud(X);
F = fft(Z,[],1);
Y = -imag(F(2:n,:))/2;
end

function x = rr_aligned_reference(b,n,epsilon)
m = n-1;
mu = 2-2*cos(pi*(1:m)'/n);
lam = mu+epsilon*mu.';
B = reshape(b,m,m);
coef = rr_dst1(rr_dst1(B).').';
U = (4/n^2)*rr_dst1(rr_dst1(coef./lam).').';
x = U(:);
end

function x = rr_rotated_reference(A,b,n,c)
p = rr_preconditioner(A,n,'MG_alt',1,1);
[x,~,~,~] = pcg(A,b,1e-12,20000,p.apply);
rel = norm(b-A*x)/norm(b);
if rel > 5e-12
    [x,~,~,~] = pcg(A,b,1e-12,20000,p.apply,[],x);
    rel = norm(b-A*x)/norm(b);
end
if rel > 5e-12
    error('rotated:reference','High-accuracy rotated reference did not converge');
end
end

function h = rr_new_history()
fields = {'alpha','beta','rho','recursiveRel','trueRel','energyDrop','relativeEnergy','relativeL2','segment'};
h = struct();
for k = 1:numel(fields)
    h.(fields{k}) = NaN(1024,1);
end
end

function h = rr_grow_history(h,k)
if k <= numel(h.alpha)
    return;
end
fields = fieldnames(h);
N = 2*numel(h.alpha);
for j = 1:numel(fields)
    value = h.(fields{j});
    value(end+1:N,1) = NaN;
    h.(fields{j}) = value;
end
end

function [h,fields] = rr_trim_history(h,k)
fields = fieldnames(h);
for j = 1:numel(fields)
    values = h.(fields{j});
    h.(fields{j}) = values(1:k);
end
end

function [h,out] = rr_pcg(A,b,pre,c,reference,checkpoint)
timer = tic;
N = numel(b);
nb = norm(b);
if nb == 0
    error('rotated:rhs','The right-hand side must be nonzero');
end
refNorm = NaN;
refL2 = NaN;
if ~isempty(reference)
    if numel(reference) ~= N
        error('rotated:reference','Reference has the wrong dimension');
    end
    refNorm = sqrt(max(0,real(reference'*(A*reference))));
    refL2 = norm(reference,2);
    if ~isfinite(refNorm) || refNorm <= 0 || ~isfinite(refL2) || refL2 <= 0
        error('rotated:reference','Reference has an invalid energy norm');
    end
end
s = struct();
s.x = zeros(N,1);
s.r = b;
s.z = pre.apply(s.r);
s.rho = real(s.r'*s.z);
s.p = s.z;
s.k = 0;
s.segment = 1;
s.restarts = 0;
s.previousSeconds = 0;
s.h = rr_new_history();
s.method = pre.method;
s.version = c.version;
s.signature = c.signature;
s.tol = c.tol;
s.resumed = false;
if exist(checkpoint,'file') && ~c.force
    try
        data = load(checkpoint,'state');
        old = data.state;
        if isfield(old,'signature') && strcmp(old.signature,c.signature) && ...
                strcmp(old.version,c.version) && strcmp(old.method,pre.method) && ...
                isequal(old.tol,c.tol) && numel(old.x) == N
            s = old;
            s.resumed = true;
            rr_log(c,sprintf('Resumed %s at iteration %d',pre.method,s.k));
        end
    catch
    end
end
if ~isfinite(s.rho) || s.rho <= 0
    error('rotated:preconditioner','Nonpositive initial r^T M^{-1} r');
end
status = 'iteration_limit';
reason = 'Maximum iteration limit reached';
trueRel = norm(b-A*s.x)/nb;
lastEnergy = NaN;
lastL2 = NaN;
if ~isempty(reference)
    delta = reference-s.x;
    lastEnergy = sqrt(max(0,real(delta'*(A*delta))))/refNorm;
    lastL2 = norm(delta,2)/refL2;
end
if trueRel <= c.tol
    status = 'converged';
    reason = 'Verified true relative residual';
end
while strcmp(status,'iteration_limit') && s.k < c.maxIter
    k = s.k+1;
    s.h = rr_grow_history(s.h,k);
    Ap = A*s.p;
    den = real(s.p'*Ap);
    if ~isfinite(den) || den <= 0 || ~isfinite(s.rho) || s.rho <= 0
        status = 'breakdown';
        reason = 'Invalid PCG search direction or curvature';
        break;
    end
    alpha = s.rho/den;
    if ~isfinite(alpha) || alpha <= 0
        status = 'breakdown';
        reason = 'Invalid PCG step length';
        break;
    end
    s.x = s.x+alpha*s.p;
    s.r = s.r-alpha*Ap;
    recursive = norm(s.r)/nb;
    s.h.alpha(k) = alpha;
    s.h.rho(k) = s.rho;
    s.h.energyDrop(k) = alpha*s.rho;
    s.h.recursiveRel(k) = recursive;
    s.h.segment(k) = s.segment;
    doTrue = mod(k,c.trueResidualEvery) == 0 || recursive <= 10*c.tol || k == c.maxIter;
    doEnergy = ~isempty(reference) && (mod(k,c.energyEvery) == 0 || recursive <= 10*c.tol || k == c.maxIter);
    if doTrue
        rActual = b-A*s.x;
        trueRel = norm(rActual)/nb;
        s.h.trueRel(k) = trueRel;
    end
    if doEnergy
        delta = reference-s.x;
        lastEnergy = sqrt(max(0,real(delta'*(A*delta))))/refNorm;
        s.h.relativeEnergy(k) = lastEnergy;
        lastL2 = norm(delta,2)/refL2;
        s.h.relativeL2(k) = lastL2;
    end
    s.k = k;
    if doTrue && trueRel <= c.tol
        status = 'converged';
        reason = 'Verified true relative residual';
        break;
    end
    if doTrue && norm(rActual-s.r)/max(norm(rActual),realmin) > c.restartDrift
        s.r = rActual;
        s.z = pre.apply(s.r);
        s.rho = real(s.r'*s.z);
        s.p = s.z;
        s.restarts = s.restarts+1;
        s.segment = k+1;
        if ~isfinite(s.rho) || s.rho <= 0
            status = 'breakdown';
            reason = 'Residual replacement produced nonpositive r^T z';
            break;
        end
    else
        s.z = pre.apply(s.r);
        nextRho = real(s.r'*s.z);
        if ~isfinite(nextRho) || nextRho <= 0
            status = 'breakdown';
            reason = 'Invalid updated r^T M^{-1} r';
            break;
        end
        beta = nextRho/s.rho;
        if ~isfinite(beta) || beta < 0
            status = 'breakdown';
            reason = 'Invalid conjugacy coefficient';
            break;
        end
        s.h.beta(k) = beta;
        s.p = s.z+beta*s.p;
        s.rho = nextRho;
    end
    if c.checkpointEvery > 0 && mod(k,c.checkpointEvery) == 0
        copy = s;
        copy.previousSeconds = s.previousSeconds+toc(timer);
        rr_save_atomic(checkpoint,'state',copy);
    end
    if c.progressEvery > 0 && mod(k,c.progressEvery) == 0
        fprintf('  %-10s iteration %6d   recursive relres %.3e\n',pre.method,k,recursive);
    end
    if toc(timer) >= c.caseTimeLimitSeconds
        status = 'paused';
        reason = 'Configured case time limit reached';
    end
end
trueRel = norm(b-A*s.x)/nb;
if trueRel <= c.tol && ~strcmp(status,'breakdown')
    status = 'converged';
    reason = 'Verified true relative residual';
end
if ~isempty(reference) && s.k > 0
    delta = reference-s.x;
    lastEnergy = sqrt(max(0,real(delta'*(A*delta))))/refNorm;
    s.h.relativeEnergy(s.k) = lastEnergy;
    lastL2 = norm(delta,2)/refL2;
    s.h.relativeL2(s.k) = lastL2;
end
if s.k > 0
    s.h.trueRel(s.k) = trueRel;
end
if strcmp(status,'converged')
    if exist(checkpoint,'file')
        delete(checkpoint);
    end
else
    copy = s;
    copy.previousSeconds = s.previousSeconds+toc(timer);
    rr_save_atomic(checkpoint,'state',copy);
end
h = rr_trim_history(s.h,s.k);
out = struct('status',status,'reason',reason,'iterations',s.k,'trueRel',trueRel, ...
    'recursiveRel',norm(s.r)/nb,'relativeEnergy',lastEnergy, ...
    'relativeL2',lastL2,'solveSeconds', ...
    s.previousSeconds+toc(timer),'restarts',s.restarts,'resumed',s.resumed);
end

function key = rr_key(n,epsilon,theta,mode,nx,ny,rep,phase)
e = strrep(strrep(sprintf('%.0e',epsilon),'-','m'),'+','p');
key = sprintf('n%04d_e%s_t%02d_%s_x%d_y%d_r%d_%s',n,e,theta,mode,nx,ny,rep,phase);
end

function folder = rr_case_folder(c,n,epsilon,theta,mode,nx,ny,rep,phase)
folder = fullfile(c.outputDir,'runs',rr_key(n,epsilon,theta,mode,nx,ny,rep,phase));
end

function done = rr_done(c,n,epsilon,theta,mode,nx,ny,rep,phase)
folder = rr_case_folder(c,n,epsilon,theta,mode,nx,ny,rep,phase);
file = fullfile(folder,'summary.mat');
done = false;
if c.force || ~exist(file,'file')
    return;
end
try
    S = load(file,'result');
    r = S.result;
    done = isfield(r,'signature') && strcmp(r.signature,c.signature) && ...
        strcmp(r.version,c.version) && strcmp(r.status,'converged') && ...
        isfinite(r.true_relres) && r.true_relres <= c.tol && isequal(r.tolerance,c.tol);
catch
    done = false;
end
end

function result = rr_case(c,A,b,n,epsilon,theta,mode,nx,ny,rep,phase,reference,shared)
if nargin < 12
    reference = [];
end
if nargin < 13
    shared = [];
end
folder = rr_case_folder(c,n,epsilon,theta,mode,nx,ny,rep,phase);
rr_mkdir(folder);
summary = fullfile(folder,'summary.mat');
if rr_done(c,n,epsilon,theta,mode,nx,ny,rep,phase)
    S = load(summary,'result');
    result = S.result;
    return;
end
result = struct('version',c.version,'signature',c.signature,'experiment',c.experiment,'phase',phase,'n',n, ...
    'unknowns',size(A,1),'epsilon',epsilon,'theta',theta,'method',mode, ...
    'nu_x',nx,'nu_y',ny,'repeat',rep,'tolerance',c.tol,'status','not_started', ...
    'iterations',NaN,'attempt_iterations',NaN,'true_relres',NaN,'recursive_relres',NaN, ...
    'energy_error',NaN,'l2_error',NaN,'reference_relres',NaN,'setup_seconds',NaN,'solve_seconds',NaN,'total_seconds',NaN, ...
    'shared_setup',false,'restarts',NaN,'resumed',false,'message','','completed','');
try
    if isempty(shared)
        tSetup = tic;
        pre = rr_preconditioner(A,n,mode,nx,ny);
        result.setup_seconds = toc(tSetup);
    else
        pre = shared.preconditioner;
        result.setup_seconds = shared.setup_seconds;
        result.shared_setup = true;
    end
    result.status = 'running';
    if ~isempty(reference)
        result.reference_relres = norm(b-A*reference,2)/norm(b,2);
        if result.reference_relres > 1e-10
            error('rotated:reference','Reference solution residual is not sufficiently accurate');
        end
    end
    [history,stat] = rr_pcg(A,b,pre,c,reference,fullfile(folder,'checkpoint.mat'));
    result.status = stat.status;
    result.attempt_iterations = stat.iterations;
    if strcmp(stat.status,'converged')
        result.iterations = stat.iterations;
    end
    result.true_relres = stat.trueRel;
    result.recursive_relres = stat.recursiveRel;
    result.energy_error = stat.relativeEnergy;
    result.l2_error = stat.relativeL2;
    result.solve_seconds = stat.solveSeconds;
    if ~result.shared_setup && ~stat.resumed
        result.total_seconds = result.setup_seconds + result.solve_seconds;
    end
    result.restarts = stat.restarts;
    result.resumed = stat.resumed;
    result.message = stat.reason;
    saveThis = c.saveHistory && ~strcmp(phase,'tuning');
    saveThis = saveThis || (strcmp(phase,'tuning') && c.saveTuningHistory);
    if saveThis
        rr_save_atomic(fullfile(folder,'history.mat'),'history',history);
        rr_save_history_csv(folder,history);
        if c.saveRitz && any(strcmp(phase,{'carson','carson_rotated','band_comparison'}))
            rr_save_ritz(folder,history);
        end
    end
catch err
    result.status = 'error';
    result.message = err.message;
    rr_log(c,sprintf('ERROR %s: %s',rr_key(n,epsilon,theta,mode,nx,ny,rep,phase),err.message));
end
result.completed = datestr(now,31);
rr_save_atomic(summary,'result',result);
rr_log(c,sprintf('%s %s iter=%g true=%.3e solve=%.3fs', ...
    rr_key(n,epsilon,theta,mode,nx,ny,rep,phase),result.status, ...
    result.iterations,result.true_relres,result.solve_seconds));
end

function rr_save_history_csv(folder,h)
K = numel(h.alpha);
if K == 0
    return;
end
T = table((1:K)',h.alpha,h.beta,h.rho,h.recursiveRel,h.trueRel,h.energyDrop, ...
    h.relativeEnergy,h.relativeL2,h.segment, ...
    'VariableNames',{'iteration','alpha','beta','rTz','recursive_relres', ...
    'true_relres_sampled','energy_decrease','relative_A_error_reference_sampled', ...
    'relative_L2_error_reference_sampled','lanczos_segment'});
rr_write_table(fullfile(folder,'history.csv'),T);
end

function rr_save_ritz(folder,h)
K = numel(h.alpha);
if K == 0
    return;
end
marks = unique([1:min(K,12),20,30,50,75,100,150,200,min(250,K)]);
marks = marks(marks <= K);
rows = zeros(0,5);
for t = marks
    start = h.segment(t);
    if ~isfinite(start) || start < 1 || start > t
        continue;
    end
    aa = h.alpha(start:t);
    bb = h.beta(start:t-1);
    if any(~isfinite(aa) | aa <= 0) || any(~isfinite(bb) | bb < 0)
        continue;
    end
    d = 1./aa;
    for j = 2:numel(d)
        d(j) = d(j)+bb(j-1)/aa(j-1);
    end
    off = sqrt(bb)./aa(1:end-1);
    if numel(d) == 1
        Tr = d;
    else
        Tr = diag(d)+diag(off,1)+diag(off,-1);
    end
    eigsNow = eig(Tr);
    rows(end+1,:) = [t,start,numel(aa),min(eigsNow),max(eigsNow)];
end
if ~isempty(rows)
    T = array2table(rows,'VariableNames', ...
        {'iteration','segment_start','lanczos_dimension','ritz_min','ritz_max'});
    rr_write_table(fullfile(folder,'ritz_extremes.csv'),T);
end
end

function rr_l2_refinement(c)
if c.n < 16
    return;
end
grids = 2.^(4:round(log2(c.n)));
records = zeros(0,9);
for epsilon = c.epsValues
    previousError = NaN;
    previousN = NaN;
    for n = grids
        m = n-1;
        h = 1/n;
        [X,Y] = ndgrid((1:m)*h,(1:m)*h);
        uExact = sin(pi*X).*sin(2*pi*Y);
        uExact = uExact(:);
        rhs = (h^2)*(pi^2)*(1+4*epsilon)*uExact;
        A = rr_matrix(n,epsilon,0);
        uComputed = rr_aligned_reference(rhs,n,epsilon);
        absoluteL2 = h*norm(uComputed-uExact,2);
        relativeL2 = absoluteL2/(h*norm(uExact,2));
        trueResidual = norm(rhs-A*uComputed,2)/norm(rhs,2);
        order = NaN;
        if isfinite(previousError)
            order = log(previousError/absoluteL2)/log(n/previousN);
        end
        records(end+1,:) = [n,epsilon,0,h,absoluteL2,relativeL2,trueResidual,order, ...
            double(isnan(order) || (order > 1.8 && order < 2.2))];
        previousError = absoluteL2;
        previousN = n;
        clear A X Y rhs uComputed uExact;
    end
end
T = array2table(records,'VariableNames', ...
    {'n','epsilon','theta','h','absolute_L2_error','relative_L2_error', ...
    'true_relative_L2_residual','observed_order','second_order_observed'});
rr_write_table(fullfile(c.outputDir,'matrix_L2_grid_refinement.csv'),T);
end

function rr_carson(c)
n = c.n;
for epsilon = c.epsValues
    [A,~] = rr_matrix(n,epsilon,0);
    b = ones(size(A,1),1);
    reference = rr_aligned_reference(b,n,epsilon);
    rel = norm(b-A*reference)/norm(b);
    if rel > 5e-11
        error('rotated:reference','Aligned reference true residual %.3e',rel);
    end
    rr_case(c,A,b,n,epsilon,0,'CG',1,1,1,'carson',reference,[]);
    clear A b reference;
end
if c.rotatedReference
    epsilon = 1e-4;
    theta = 45;
    [A,~] = rr_matrix(n,epsilon,theta);
    b = ones(size(A,1),1);
    reference = rr_rotated_reference(A,b,n,c);
    rr_case(c,A,b,n,epsilon,theta,'CG',1,1,1,'carson_rotated',reference,[]);
    clear A b reference;
end
rr_l2_refinement(c);
rr_finish(c);
end

function rr_bands(c)
n = c.n;
m = n-1;
mu = 2-2*cos(pi*(1:m)'/n);
projected = sqrt(2/n)*rr_dst1(ones(m,1));
projected(2:2:end) = 0;
energyRows = zeros(0,7);
allWeights = [];
allLambda = [];
allEpsilon = [];
for epsilon = c.epsValues
    lambda = mu+epsilon*mu.';
    weights = ((projected.^2)*(projected.^2)')./lambda;
    [sortedLambda,perm] = sort(lambda(:));
    sortedWeights = weights(perm);
    share = sortedWeights/sum(sortedWeights);
    N = numel(share);
    cuts = round(N*[0 0.01 0.05 0.10 1]);
    fractions = zeros(1,4);
    for j = 1:4
        fractions(j) = 100*sum(share(cuts(j)+1:cuts(j+1)));
    end
    kappa = ((1+epsilon)*mu(end))/((1+epsilon)*mu(1));
    energyRows(end+1,:) = [n,epsilon,kappa,fractions];
    E = table((1:N)',sortedLambda,sortedWeights,share, ...
        'VariableNames',{'rank','eigenvalue','initial_energy_weight','normalized_energy_share'});
    label = strrep(strrep(sprintf('%.0e',epsilon),'-','m'),'+','p');
    rr_write_table(fullfile(c.outputDir,['aligned_spectrum_' label '.csv']),E);
    if epsilon == 1e-4
        allWeights = share;
        allLambda = sortedLambda;
        allEpsilon = epsilon;
    end
end
percent = array2table(energyRows,'VariableNames', ...
    {'n','epsilon','condition_number','smallest_1_percent','next_1_to_5_percent', ...
    'next_5_to_10_percent','largest_90_percent'});
rr_write_table(fullfile(c.outputDir,'eigenvalue_energy_concentration.csv'),percent);
if ~isempty(allWeights)
    N = numel(allWeights);
    weighted = table((1:N)',allLambda,allWeights,cumsum(allWeights), ...
        'VariableNames',{'rank','eigenvalue','normalized_weight','cumulative_weight'});
    label = strrep(strrep(sprintf('%.0e',allEpsilon),'-','m'),'+','p');
    rr_write_table(fullfile(c.outputDir,['weighted_spectrum_' label '.csv']),weighted);
end
for epsilon = [1e-4 1e-8]
    if ~ismember(epsilon,c.epsValues)
        continue;
    end
    A = rr_matrix(n,epsilon,0);
    b = ones(size(A,1),1);
    reference = rr_aligned_reference(b,n,epsilon);
    for method = {'CG','IC0','MG_line_x'}
        rr_case(c,A,b,n,epsilon,0,method{1},1,1,1,'band_comparison',reference,[]);
    end
    clear A b reference;
end
rr_l2_refinement(c);
rr_finish(c);
end

function rr_baseline(c)
n = c.n;
for epsilon = c.epsValues
    for theta = c.angles
        if epsilon == 1 && theta ~= 0
            continue;
        end
        pending = false;
        for j = 1:numel(c.methods)
            if ~rr_done(c,n,epsilon,theta,c.methods{j},1,1,1,'baseline')
                pending = true;
            end
        end
        if ~pending
            continue;
        end
        rr_log(c,sprintf('Baseline matrix n=%d epsilon=%.0e theta=%d',n,epsilon,theta));
        A = rr_matrix(n,epsilon,theta);
        b = ones(size(A,1),1);
        for j = 1:numel(c.methods)
            mode = c.methods{j};
            rr_case(c,A,b,n,epsilon,theta,mode,1,1,1,'baseline',[],[]);
        end
        clear A b;
        rr_export(c);
    end
end
rr_export(c);
end

function rr_tuning(c)
if ~c.runTuning
    return;
end
[X,Y] = ndgrid(0:c.sweepMax,0:c.sweepMax);
pairs = [X(:),Y(:)];
pairs = sortrows(pairs(any(pairs ~= 0,2),:),[1 2]);
rr_log(c,sprintf('Tuning domain contains %d sweep pairs per matrix',size(pairs,1)));
n = c.n;
for epsilon = c.epsValues
    if epsilon == 1
        continue;
    end
    for theta = c.angles
        if theta == 0
            continue;
        end
        pending = false;
        for j = 1:size(pairs,1)
            if ~rr_done(c,n,epsilon,theta,'MG_alt',pairs(j,1),pairs(j,2),1,'tuning')
                pending = true;
                break;
            end
        end
        if ~pending
            continue;
        end
        rr_log(c,sprintf('Tuning matrix n=%d epsilon=%.0e theta=%d',n,epsilon,theta));
        A = rr_matrix(n,epsilon,theta);
        b = ones(size(A,1),1);
        setupClock = tic;
        levels = rr_build_mg(A,n-1,'MG_alt');
        setup = toc(setupClock);
        for j = 1:size(pairs,1)
            nx = pairs(j,1);
            ny = pairs(j,2);
            if rr_done(c,n,epsilon,theta,'MG_alt',nx,ny,1,'tuning')
                continue;
            end
            pre = struct('method','MG_alt','apply', ...
                @(r) rr_vcycle(levels,1,r,'MG_alt',nx,ny));
            shared = struct('preconditioner',pre,'setup_seconds',setup);
            rr_case(c,A,b,n,epsilon,theta,'MG_alt',nx,ny,1,'tuning',[],shared);
        end
        clear A b levels;
        rr_export(c);
    end
end
if c.runTiming
    rr_timing(c);
end
rr_export(c);
end

function rr_timing(c)
n = c.n;
for epsilon = c.epsValues
    if epsilon == 1
        continue;
    end
    for theta = c.angles
        if theta == 0
            continue;
        end
        pending = false;
        for j = 1:size(c.timingPairs,1)
            for repetition = 1:c.timingRepeats
                nx = c.timingPairs(j,1);
                ny = c.timingPairs(j,2);
                if ~rr_done(c,n,epsilon,theta,'MG_alt',nx,ny,repetition,'timing')
                    pending = true;
                    break;
                end
            end
        end
        if ~pending
            continue;
        end
        rr_log(c,sprintf('Independent timing n=%d epsilon=%.0e theta=%d',n,epsilon,theta));
        A = rr_matrix(n,epsilon,theta);
        b = ones(size(A,1),1);
        for j = 1:size(c.timingPairs,1)
            nx = c.timingPairs(j,1);
            ny = c.timingPairs(j,2);
            for repetition = 1:c.timingRepeats
                rr_case(c,A,b,n,epsilon,theta,'MG_alt',nx,ny,repetition,'timing',[],[]);
            end
        end
        clear A b;
        rr_export(c);
    end
end
end

function T = rr_export(c)
files = dir(fullfile(c.outputDir,'runs','*','summary.mat'));
records = cell(numel(files),1);
count = 0;
for j = 1:numel(files)
    try
        data = load(fullfile(files(j).folder,files(j).name),'result');
        value = data.result;
        if isfield(value,'signature') && strcmp(value.signature,c.signature) && ...
                strcmp(value.version,c.version)
            count = count+1;
            records{count} = value;
        end
    catch
    end
end
if count == 0
    T = table();
    return;
end
all = vertcat(records{1:count});
T = struct2table(all);
T = sortrows(T,{'phase','epsilon','theta','method','nu_x','nu_y','repeat'});
rr_write_table(fullfile(c.outputDir,'all_runs.csv'),T);
if c.experiment == 1
    mask = strcmp(T.phase,'carson') | strcmp(T.phase,'carson_rotated');
    if any(mask)
        rr_write_table(fullfile(c.outputDir,'carson_iterations.csv'),T(mask,:));
        rr_write_table(fullfile(c.outputDir,'solver_L2_convergence.csv'), ...
            T(mask,{'n','epsilon','theta','method','iterations','true_relres','l2_error','energy_error','reference_relres'}));
    end
elseif c.experiment == 2
    mask = strcmp(T.phase,'band_comparison');
    if any(mask)
        rr_write_table(fullfile(c.outputDir,'band_comparison_iterations.csv'),T(mask,:));
        rr_write_table(fullfile(c.outputDir,'solver_L2_convergence.csv'), ...
            T(mask,{'n','epsilon','theta','method','iterations','true_relres','l2_error','energy_error','reference_relres'}));
    end
end
rr_export_baseline(c,T);
rr_export_tuning(c,T);
rr_export_timing(c,T);
end

function rr_export_baseline(c,T)
mask = strcmp(T.phase,'baseline');
if ~any(mask)
    return;
end
rr_write_table(fullfile(c.outputDir,'baseline_case_details.csv'),T(mask,:));
rows = zeros(0,4+numel(c.methods));
for epsilon = c.epsValues
    for theta = c.angles
        if epsilon == 1 && theta ~= 0
            continue;
        end
        values = NaN(1,numel(c.methods));
        for j = 1:numel(c.methods)
            ii = find(mask & T.epsilon == epsilon & T.theta == theta & ...
                strcmp(T.method,c.methods{j}) & strcmp(T.status,'converged'),1);
            if ~isempty(ii)
                values(j) = T.iterations(ii);
            end
        end
        rows(end+1,:) = [c.n,epsilon,theta,values,sum(isfinite(values))];
    end
end
names = [{'n','epsilon','theta'},c.methods,{'successful_methods'}];
tab = array2table(rows,'VariableNames',names);
rr_write_table(fullfile(c.outputDir,'baseline_iterations.csv'),tab);
end

function rr_export_tuning(c,T)
mask = strcmp(T.phase,'tuning');
if ~any(mask)
    return;
end
rr_write_table(fullfile(c.outputDir,'tuning_all_pairs.csv'),T(mask,:));
expected = (c.sweepMax+1)^2-1;
summary = zeros(0,11);
frontier = zeros(0,9);
for epsilon = c.epsValues
    if epsilon == 1
        continue;
    end
    for theta = c.angles
        if theta == 0
            continue;
        end
        chosen = mask & T.epsilon == epsilon & T.theta == theta & ...
            strcmp(T.status,'converged') & T.true_relres <= c.tol;
        j = find(chosen);
        count = numel(j);
        baseline = find(chosen & T.nu_x == 1 & T.nu_y == 1,1);
        baselineCount = NaN;
        if ~isempty(baseline)
            baselineCount = T.iterations(baseline);
        end
        bestX = NaN;
        bestY = NaN;
        bestK = NaN;
        if count > 0
            candidates = [T.iterations(j),T.nu_x(j)+T.nu_y(j),T.nu_x(j),T.nu_y(j)];
            candidates = sortrows(candidates,[1 2 3 4]);
            bestK = candidates(1,1);
            bestX = candidates(1,3);
            bestY = candidates(1,4);
        end
        summary(end+1,:) = [c.n,epsilon,theta,baselineCount,bestX,bestY, ...
            bestK,count,expected,double(count == expected),c.sweepMax];
        for limit = 1:c.sweepMax
            allowed = chosen & T.nu_x <= limit & T.nu_y <= limit;
            jj = find(allowed);
            current = NaN;
            pairX = NaN;
            pairY = NaN;
            if ~isempty(jj)
                candidates = [T.iterations(jj),T.nu_x(jj)+T.nu_y(jj),T.nu_x(jj),T.nu_y(jj)];
                candidates = sortrows(candidates,[1 2 3 4]);
                current = candidates(1,1);
                pairX = candidates(1,3);
                pairY = candidates(1,4);
            end
            needed = (limit+1)^2-1;
            frontier(end+1,:) = [c.n,epsilon,theta,limit,current,pairX,pairY,numel(jj), ...
                double(numel(jj) == needed)];
        end
    end
end
A = array2table(summary,'VariableNames',{'n','epsilon','theta','iterations_at_1_1', ...
    'best_nu_x','best_nu_y','best_measured_iterations','successful_pairs', ...
    'pairs_expected','complete_search','max_sweeps_tested'});
B = array2table(frontier,'VariableNames',{'n','epsilon','theta','max_sweeps_allowed', ...
    'best_measured_iterations','best_nu_x','best_nu_y','successful_pairs_within_limit', ...
    'complete_within_limit'});
rr_write_table(fullfile(c.outputDir,'tuning_best.csv'),A);
rr_write_table(fullfile(c.outputDir,'tuning_frontier.csv'),B);
end

function rr_export_timing(c,T)
mask = strcmp(T.phase,'timing');
if ~any(mask)
    return;
end
rr_write_table(fullfile(c.outputDir,'timing_individual_runs.csv'),T(mask,:));
rows = zeros(0,10);
for epsilon = c.epsValues
    if epsilon == 1
        continue;
    end
    for theta = c.angles
        if theta == 0
            continue;
        end
        for k = 1:size(c.timingPairs,1)
            nx = c.timingPairs(k,1);
            ny = c.timingPairs(k,2);
            use = mask & T.epsilon == epsilon & T.theta == theta & ...
                T.nu_x == nx & T.nu_y == ny & strcmp(T.status,'converged') & ...
                isfinite(T.total_seconds);
            j = find(use);
            medianSetup = NaN;
            medianSolve = NaN;
            medianTotal = NaN;
            medianIters = NaN;
            if ~isempty(j)
                medianSetup = median(T.setup_seconds(j));
                medianSolve = median(T.solve_seconds(j));
                medianTotal = median(T.total_seconds(j));
                medianIters = median(T.iterations(j));
            end
            rows(end+1,:) = [c.n,epsilon,theta,nx,ny,numel(j), ...
                medianIters,medianSetup,medianSolve,medianTotal];
        end
    end
end
S = array2table(rows,'VariableNames',{'n','epsilon','theta','nu_x','nu_y', ...
    'successful_repeats','median_iterations','median_setup_seconds', ...
    'median_solve_seconds','median_total_seconds'});
rr_write_table(fullfile(c.outputDir,'timing_summary.csv'),S);
end

function rr_finish(c)
rr_export(c);
if c.makePlots
    if c.experiment == 1
        plots = {@rr_plot_carson,@rr_plot_l2_solver,@rr_plot_l2_refinement};
    elseif c.experiment == 2
        plots = {@rr_plot_bands,@rr_plot_l2_solver,@rr_plot_l2_refinement};
    else
        plots = {@rr_plot_baseline,@rr_plot_grid_scalability};
        if ismember(c.experiment,[3 4]) && c.runTuning
            plots{end+1} = @rr_plot_tuning;
        end
        if c.experiment == 4 && c.runTuning
            plots{end+1} = @rr_plot_joint_tuning;
        end
    end
    for k = 1:numel(plots)
        try
            feval(plots{k},c);
        catch err
            rr_log(c,sprintf('Figure export failed (%s): %s',func2str(plots{k}),err.message));
        end
    end
end
if c.experiment >= 3
    k = pi;
    epsilon = 1e-8;
    ratio = (1-epsilon)*k^2/(8*epsilon*c.n^2);
    symbol = table(c.n,1/c.n,epsilon,k,ratio, ...
        'VariableNames',{'n','h','epsilon','wave_number','grid_term_to_weak_diffusion_ratio'});
    rr_write_table(fullfile(c.outputDir,'discrete_symbol_ratio.csv'),symbol);
end
rr_audit(c);
rr_log(c,sprintf('Results written under %s',c.outputDir));
end

function [h,has] = rr_load_history(c,n,epsilon,theta,method,nx,ny,rep,phase)
folder = rr_case_folder(c,n,epsilon,theta,method,nx,ny,rep,phase);
file = fullfile(folder,'history.mat');
has = false;
h = struct();
if ~exist(file,'file')
    return;
end
try
    D = load(file,'history');
    h = D.history;
    has = true;
catch
end
end

function rr_save_figure(fig,path)
set(fig,'Color','w');
[folder,name] = fileparts(path);
savefig(fig,fullfile(folder,[name '.fig']));
try
    exportgraphics(fig,path,'Resolution',220);
catch
    saveas(fig,path);
end
close(fig);
end

function rr_plot_l2_solver(c)
if c.experiment == 1
    epsilonSet = c.epsValues;
    methodSet = {'CG'};
    phase = 'carson';
    caption = 'CG convergence in Euclidean L2 norm';
    filename = 'figure_1_L2_convergence';
else
    epsilonSet = [1e-4 1e-8];
    methodSet = {'CG','IC0','MG_line_x'};
    phase = 'band_comparison';
    caption = 'CG and PCG convergence in Euclidean L2 norm';
    filename = 'figure_2_L2_convergence';
end
fig = figure('Visible','off','Position',[100 100 1200 530]);
labels = {};
for panel = 1:2
    subplot(1,2,panel);
    hold on;
    labels = {};
    for epsilon = epsilonSet
        if ~ismember(epsilon,c.epsValues)
            continue;
        end
        for j = 1:numel(methodSet)
            [h,ok] = rr_load_history(c,c.n,epsilon,0,methodSet{j},1,1,1,phase);
            if ~ok
                continue;
            end
            if panel == 1
                indices = find(isfinite(h.trueRel));
                values = h.trueRel(indices);
            else
                indices = find(isfinite(h.relativeL2));
                values = h.relativeL2(indices);
            end
            if isempty(indices)
                continue;
            end
            semilogy([0;indices],[1;max(values,realmin)],'LineWidth',1.35);
            labels{end+1} = sprintf('%s, epsilon = %.0e',methodSet{j},epsilon);
        end
    end
    xlabel('CG/PCG iteration k');
    if panel == 1
        ylabel('Recomputed ||b - Ax_k||_2 / ||b||_2');
    else
        ylabel('Reference-based ||x_k - x_*||_2 / ||x_*||_2');
    end
    grid on;
    if ~isempty(labels)
        legend(labels,'Location','northeast','Interpreter','none');
    end
end
sgtitle(caption);
rr_save_figure(fig,fullfile(c.outputDir,'figures',[filename '.png']));
end

function rr_plot_l2_refinement(c)
file = fullfile(c.outputDir,'matrix_L2_grid_refinement.csv');
if ~exist(file,'file')
    return;
end
T = readtable(file);
fig = figure('Visible','off','Position',[100 100 990 585]);
hold on;
labels = {};
for epsilon = c.epsValues
    rows = T(T.epsilon == epsilon,:);
    rows = sortrows(rows,'n');
    if isempty(rows)
        continue;
    end
    loglog(rows.h,rows.relative_L2_error,'-o','LineWidth',1.45);
    labels{end+1} = sprintf('epsilon = %.0e',epsilon);
end
if height(T) >= 2
    base = T(T.epsilon == c.epsValues(1),:);
    if height(base) >= 2
        h = base.h;
        scale = base.relative_L2_error(end)/(h(end)^2);
        loglog(h,scale*h.^2,'--k','LineWidth',1.3);
        labels{end+1} = 'O(h^2) reference';
    end
end
set(gca,'XDir','reverse');
xlabel('Grid spacing h = 1/n');
ylabel('Discrete relative L2 solution error');
title('Aligned nine-point discretization: L2 grid-refinement convergence');
if ~isempty(labels)
    legend(labels,'Location','southeast');
end
grid on;
rr_save_figure(fig,fullfile(c.outputDir,'figures','matrix_L2_grid_refinement.png'));
end

function rr_plot_carson(c)
fig = figure('Visible','off','Position',[100 100 1050 610]);
hold on;
labels = {};
for epsilon = c.epsValues
    [h,valid] = rr_load_history(c,c.n,epsilon,0,'CG',1,1,1,'carson');
    if ~valid
        continue;
    end
    ix = find(isfinite(h.relativeEnergy));
    semilogy([0;ix],[1;max(h.relativeEnergy(ix),realmin)],'LineWidth',1.45);
    labels{end+1} = sprintf('epsilon = %.0e',epsilon);
end
xlabel('CG iteration k');
ylabel('Relative A-norm error');
title(sprintf('CG convergence, n = %d, theta = 0 degrees',c.n));
if ~isempty(labels)
    legend(labels,'Location','northeast');
end
grid on;
rr_save_figure(fig,fullfile(c.outputDir,'figures','figure_1_carson_energy.png'));
[h,valid] = rr_load_history(c,c.n,1e-4,45,'CG',1,1,1,'carson_rotated');
if valid
    fig = figure('Visible','off','Position',[100 100 1050 610]);
    semilogy(0:numel(h.alpha),[1;max(h.recursiveRel,realmin)],'LineWidth',1.25);
    hold on;
    ix = find(isfinite(h.relativeEnergy));
    semilogy([0;ix],[1;max(h.relativeEnergy(ix),realmin)],'LineWidth',1.45);
    xlabel('CG iteration k');
    ylabel('Relative residual or energy error');
    title(sprintf('Residual versus energy error, n = %d, epsilon = 1e-4, theta = 45',c.n));
    legend({'Recursive residual','Reference-based A-norm error'},'Location','northeast');
    grid on;
    rr_save_figure(fig,fullfile(c.outputDir,'figures','figure_A_residual_vs_energy.png'));
    fig = figure('Visible','off','Position',[100 100 950 540]);
    hold on;
    ix = find(isfinite(h.trueRel));
    semilogy([0;ix],[1;max(h.trueRel(ix),realmin)],'LineWidth',1.35);
    iy = find(isfinite(h.relativeL2));
    semilogy([0;iy],[1;max(h.relativeL2(iy),realmin)],'LineWidth',1.45);
    xlabel('CG iteration k');
    ylabel('Relative Euclidean L2 norm');
    title(sprintf('Rotated matrix L2 convergence, n = %d, epsilon = 1e-4, theta = 45',c.n));
    legend({'True relative L2 residual','Relative L2 solution error'},'Location','northeast');
    grid on;
    rr_save_figure(fig,fullfile(c.outputDir,'figures','figure_A_rotated_L2_convergence.png'));
end
end

function rr_plot_bands(c)
if ismember(1e-2,c.epsValues) && ismember(1e-8,c.epsValues)
    labels = [1e-2 1e-8];
    edges = linspace(1.9,2.1,201);
    fig = figure('Visible','off','Position',[100 100 1120 440]);
    for j = 1:2
        epsilon = labels(j);
        label = strrep(strrep(sprintf('%.0e',epsilon),'-','m'),'+','p');
        source = readtable(fullfile(c.outputDir,['aligned_spectrum_' label '.csv']));
        count = histcounts(source.eigenvalue,edges);
        subplot(1,2,j);
        bar((edges(1:end-1)+edges(2:end))/2,count,1,'FaceColor',[.35 .47 .64],'EdgeColor','none');
        xlim([1.9 2.1]);
        xlabel('Eigenvalue');
        ylabel('Number of eigenvalues');
        title(sprintf('epsilon = %.0e',epsilon));
        grid on;
    end
    rr_save_figure(fig,fullfile(c.outputDir,'figures','figure_2_eigenvalue_bands.png'));
end
if ismember(1e-4,c.epsValues)
    W = readtable(fullfile(c.outputDir,'weighted_spectrum_1em04.csv'));
    fig = figure('Visible','off','Position',[100 100 960 570]);
    plot(100*(1:height(W))'/height(W),100*W.cumulative_weight,'LineWidth',1.75);
    hold on;
    xline(1,'--');
    xlabel('Smallest eigenvalues included (% of spectrum)');
    ylabel('Cumulative initial squared A-error (%)');
    title(sprintf('Spectral energy concentration, n = %d, epsilon = 1e-4',c.n));
    xlim([0 10]);
    ylim([0 101]);
    grid on;
    rr_save_figure(fig,fullfile(c.outputDir,'figures','initial_energy_concentration.png'));
end
M = {'CG','IC0','MG_line_x'};
data = NaN(3,2);
for j = 1:3
    for k = 1:2
        epsilon = [1e-4 1e-8];
        folder = rr_case_folder(c,c.n,epsilon(k),0,M{j},1,1,1,'band_comparison');
        file = fullfile(folder,'summary.mat');
        if exist(file,'file')
            D = load(file,'result');
            if strcmp(D.result.status,'converged')
                data(j,k) = D.result.iterations;
            end
        end
    end
end
if any(isfinite(data(:)))
    fig = figure('Visible','off','Position',[100 100 920 570]);
    bar(data);
    set(gca,'YScale','log','XTick',1:3,'XTickLabel',{'CG','IC(0)-PCG','X-line MG-PCG'});
    legend({'epsilon = 1e-4','epsilon = 1e-8'},'Location','northeast');
    ylabel('Iterations to verified relative residual 1e-8');
    title('Natural spectral bands versus preconditioning');
    grid on;
    rr_save_figure(fig,fullfile(c.outputDir,'figures','figure_3_bands_vs_preconditioning.png'));
end
end

function rr_plot_baseline(c)
file = fullfile(c.outputDir,'baseline_iterations.csv');
if ~exist(file,'file')
    return;
end
T = readtable(file);
rows = T(T.epsilon == 1e-4,:);
if height(rows) > 0
    fig = figure('Visible','off','Position',[100 100 1130 430]);
    subplot(1,2,1);
    plot(rows.theta,rows.MG_point,'-o','LineWidth',1.45);
    xlabel('Rotation angle (degrees)');
    ylabel('PCG iterations');
    title('Point smoother');
    grid on;
    subplot(1,2,2);
    plot(rows.theta,rows.MG_line_x,'-o','LineWidth',1.45);
    hold on;
    plot(rows.theta,rows.MG_alt,'-s','LineWidth',1.45);
    xlabel('Rotation angle (degrees)');
    ylabel('PCG iterations');
    title('Line smoothers');
    legend({'X-line','Alternating lines'},'Location','northwest');
    grid on;
    rr_save_figure(fig,fullfile(c.outputDir,'figures','rotation_mg_comparison.png'));
end
fig = figure('Visible','off','Position',[100 100 980 580]);
labels = {};
for method = {'MG_point','MG_line_x','MG_alt'}
    [h,has] = rr_load_history(c,c.n,1e-4,45,method{1},1,1,1,'baseline');
    if has
        semilogy([0;(1:numel(h.alpha))'],[1;max(h.recursiveRel,realmin)],'LineWidth',1.45);
        hold on;
        labels{end+1} = method{1};
    end
end
if ~isempty(labels)
    xlabel('PCG iteration k');
    ylabel('Relative recursive residual');
    title(sprintf('Multigrid-PCG residuals, n = %d, epsilon = 1e-4, theta = 45',c.n));
    legend(labels,'Location','northeast');
    grid on;
    rr_save_figure(fig,fullfile(c.outputDir,'figures','mg_residuals_e1em04_t45.png'));
else
    close(fig);
end
if c.n == 256
    fig = figure('Visible','off','Position',[100 100 930 555]);
    for theta = c.angles
        xs = NaN(size(c.epsValues));
        for j = 1:numel(c.epsValues)
            e = c.epsValues(j);
            keyTheta = theta;
            if e == 1
                keyTheta = 0;
            end
            idx = find(T.epsilon == e & T.theta == keyTheta,1);
            if ~isempty(idx)
                xs(j) = T.CG(idx);
            end
        end
        semilogx(c.epsValues,xs,'-o','LineWidth',1.35);
        hold on;
    end
    set(gca,'XDir','reverse');
    xlabel('Weak diffusion coefficient epsilon');
    ylabel('CG iterations');
    legend(arrayfun(@(a)sprintf('%d degrees',a),c.angles,'UniformOutput',false), ...
        'Location','northwest');
    title('CG sensitivity to anisotropy and rotation');
    grid on;
    rr_save_figure(fig,fullfile(c.outputDir,'figures','cg_epsilon_angle_comparison.png'));
end
end

function rr_plot_tuning(c)
file = fullfile(c.outputDir,'tuning_frontier.csv');
if ~exist(file,'file')
    return;
end
T = readtable(file);
T = T(T.epsilon == 1e-4 & T.complete_within_limit == 1,:);
if height(T) == 0
    return;
end
fig = figure('Visible','off','Position',[100 100 960 575]);
hold on;
labels = {};
for theta = [15 30 45]
    rows = T(T.theta == theta,:);
    if isempty(rows)
        continue;
    end
    rows = sortrows(rows,'max_sweeps_allowed');
    plot(rows.max_sweeps_allowed,rows.best_measured_iterations,'-o','LineWidth',1.45);
    labels{end+1} = sprintf('%d degrees',theta);
end
xlabel('Largest number of sweeps allowed in each direction');
ylabel('Fewest PCG iterations among measured pairs');
title(sprintf('Directional-sweep tuning, n = %d, epsilon = 1e-4',c.n));
if ~isempty(labels)
    legend(labels,'Location','northeast');
end
grid on;
rr_save_figure(fig,fullfile(c.outputDir,'figures','figure_7_tuning_frontier.png'));
file = fullfile(c.outputDir,'timing_summary.csv');
if exist(file,'file')
    T = readtable(file);
    T = T(T.epsilon == 1e-4,:);
    if ~isempty(T)
        fig = figure('Visible','off','Position',[100 100 970 565]);
        angles = [15 30 45];
        times = NaN(numel(angles),size(c.timingPairs,1));
        for j = 1:numel(angles)
            for k = 1:size(c.timingPairs,1)
                idx = find(T.theta == angles(j) & T.nu_x == c.timingPairs(k,1) & ...
                    T.nu_y == c.timingPairs(k,2),1);
                if ~isempty(idx)
                    times(j,k) = T.median_total_seconds(idx);
                end
            end
        end
        bar(angles,times,'grouped');
        xlabel('Rotation angle (degrees)');
        ylabel('Median setup + solve time (seconds)');
        labels = arrayfun(@(k)sprintf('(%d,%d)',c.timingPairs(k,1),c.timingPairs(k,2)), ...
            1:size(c.timingPairs,1),'UniformOutput',false);
        legend(labels,'Location','northwest');
        title(sprintf('Measured tuning cost, n = %d, epsilon = 1e-4',c.n));
        grid on;
        rr_save_figure(fig,fullfile(c.outputDir,'figures','tuning_cost.png'));
    end
end
end

function rr_plot_grid_scalability(c)
root = fileparts(c.outputDir);
sizes = [256 512 1024 2048];
D = NaN(4,3,3);
for j = 1:4
    file = fullfile(root,sprintf('experiment_%d_n%d',j+2,sizes(j)),'baseline_iterations.csv');
    if ~exist(file,'file')
        continue;
    end
    T = readtable(file);
    configs = [1 0;1e-4 45;1e-8 0];
    for setting = 1:3
        i = find(T.epsilon == configs(setting,1) & T.theta == configs(setting,2),1);
        if ~isempty(i)
            D(j,:,setting) = [T.MG_point(i),T.MG_line_x(i),T.MG_alt(i)];
        end
    end
end
if sum(isfinite(D(:,1,1))) < 2
    return;
end
fig = figure('Visible','off','Position',[100 100 1120 440]);
labels = {'Point','X-line','Alternating'};
for setting = 1:2
    subplot(1,2,setting);
    hold on;
    for method = 1:3
        plot(sizes,D(:,method,setting),'-o','LineWidth',1.4);
    end
    xlabel('Grid intervals n');
    ylabel('PCG iterations');
    set(gca,'XTick',sizes);
    if setting == 1
        title('Isotropic epsilon = 1');
    else
        title('Rotated epsilon = 1e-4, theta = 45');
    end
    legend(labels,'Location','northwest');
    grid on;
end
rr_save_figure(fig,fullfile(c.outputDir,'figures','grid_scalability.png'));
fig = figure('Visible','off','Position',[100 100 930 560]);
hold on;
for method = 1:3
    semilogy(sizes,D(:,method,3),'-o','LineWidth',1.45);
end
xlabel('Grid intervals n');
ylabel('PCG iterations');
set(gca,'XTick',sizes);
title('Extreme aligned anisotropy, epsilon = 1e-8');
legend(labels,'Location','northwest');
grid on;
rr_save_figure(fig,fullfile(c.outputDir,'figures','aligned_scalability.png'));
end

function rr_plot_joint_tuning(c)
if c.n ~= 512 || c.sweepMax < 2
    return;
end
first = fullfile(fileparts(c.outputDir),'experiment_3_n256','tuning_frontier.csv');
second = fullfile(c.outputDir,'tuning_frontier.csv');
if ~exist(first,'file') || ~exist(second,'file')
    return;
end
sources = {first,second};
fig = figure('Visible','off','Position',[100 100 1190 485]);
for panel = 1:2
    T = readtable(sources{panel});
    T = T(T.epsilon == 1e-4 & T.complete_within_limit == 1,:);
    subplot(1,2,panel);
    hold on;
    labels = {};
    for theta = [15 30 45]
        R = T(T.theta == theta,:);
        if isempty(R)
            continue;
        end
        R = sortrows(R,'max_sweeps_allowed');
        plot(R.max_sweeps_allowed,R.best_measured_iterations,'-o','LineWidth',1.35);
        labels{end+1} = sprintf('%d degrees',theta);
    end
    xlabel('Largest sweeps allowed');
    ylabel('Fewest verified PCG iterations');
    title(sprintf('n = %d, epsilon = 1e-4',256*2^(panel-1)));
    if ~isempty(labels)
        legend(labels,'Location','northeast');
    end
    grid on;
    xlim([1 c.sweepMax]);
end
rr_save_figure(fig,fullfile(c.outputDir,'figures','figure_7_joint_256_512.png'));
end

function rr_audit(c)
T = rr_export(c);
phases = {};
expected = [];
if c.experiment == 1
    phases = {'carson'};
    expected = numel(c.epsValues);
    if c.rotatedReference
        phases{end+1} = 'carson_rotated';
        expected(end+1) = 1;
    end
elseif c.experiment == 2
    phases = {'band_comparison'};
    expected = 3*sum(ismember([1e-4 1e-8],c.epsValues));
else
    distinct = numel(c.epsValues)*numel(c.angles) - ...
        double(any(c.epsValues == 1))*(numel(c.angles)-1);
    phases = {'baseline'};
    expected = distinct*numel(c.methods);
    if c.runTuning && ismember(c.experiment,[3 4])
        nTuned = sum(c.epsValues ~= 1)*sum(c.angles ~= 0);
        phases{end+1} = 'tuning';
        expected(end+1) = nTuned*((c.sweepMax+1)^2-1);
        if c.runTiming
            phases{end+1} = 'timing';
            expected(end+1) = nTuned*size(c.timingPairs,1)*c.timingRepeats;
        end
    end
end
counts = zeros(size(expected));
for j = 1:numel(phases)
    if ~isempty(T)
        good = strcmp(T.phase,phases{j}) & strcmp(T.status,'converged') & ...
            isfinite(T.true_relres) & T.true_relres <= c.tol;
        counts(j) = sum(good);
    end
end
if c.experiment == 2
    nSpectra = 0;
    for epsilon = c.epsValues
        label = strrep(strrep(sprintf('%.0e',epsilon),'-','m'),'+','p');
        if exist(fullfile(c.outputDir,['aligned_spectrum_' label '.csv']),'file')
            nSpectra = nSpectra+1;
        end
    end
    phases{end+1} = 'analytical_spectra';
    expected(end+1) = numel(c.epsValues);
    counts(end+1) = nSpectra;
end
if ismember(c.experiment,[1 2]) && c.n >= 16
    refFile = fullfile(c.outputDir,'matrix_L2_grid_refinement.csv');
    refExpected = numel(c.epsValues)*(round(log2(c.n))-3);
    refCount = 0;
    if exist(refFile,'file')
        try
            refData = readtable(refFile);
            refCount = sum(isfinite(refData.relative_L2_error) & ...
                isfinite(refData.true_relative_L2_residual) & ...
                refData.true_relative_L2_residual <= 1e-10 & ...
                refData.second_order_observed == 1);
        catch
            refCount = 0;
        end
    end
    phases{end+1} = 'L2_grid_refinement';
    expected(end+1) = refExpected;
    counts(end+1) = refCount;
end
phase = phases(:);
expected = expected(:);
converged = counts(:);
missing = max(0,expected-converged);
complete = missing == 0;
A = table(phase,expected,converged,missing,complete);
rr_write_table(fullfile(c.outputDir,'completion_audit.csv'),A);
figurePaths = {};
if c.makePlots
    if c.experiment == 1
        figurePaths = {'figure_1_carson_energy','figure_1_L2_convergence','matrix_L2_grid_refinement'};
        if c.rotatedReference
            figurePaths{end+1} = 'figure_A_residual_vs_energy';
            figurePaths{end+1} = 'figure_A_rotated_L2_convergence';
        end
    elseif c.experiment == 2
        figurePaths = {'figure_2_L2_convergence','matrix_L2_grid_refinement'};
        if all(ismember([1e-2 1e-8],c.epsValues))
            figurePaths{end+1} = 'figure_2_eigenvalue_bands';
        end
        if any(c.epsValues == 1e-4)
            figurePaths{end+1} = 'initial_energy_concentration';
        end
        if all(ismember([1e-4 1e-8],c.epsValues))
            figurePaths{end+1} = 'figure_3_bands_vs_preconditioning';
        end
    else
        figurePaths = {'rotation_mg_comparison','mg_residuals_e1em04_t45'};
        if c.experiment == 3
            figurePaths{end+1} = 'cg_epsilon_angle_comparison';
        end
        if c.runTuning && ismember(c.experiment,[3 4])
            figurePaths{end+1} = 'figure_7_tuning_frontier';
            if c.runTiming
                figurePaths{end+1} = 'tuning_cost';
            end
            if c.experiment == 4 && c.n == 512 && c.sweepMax >= 2
                figurePaths{end+1} = 'figure_7_joint_256_512';
            end
        end
        if c.experiment >= 4
            figurePaths{end+1} = 'grid_scalability';
            figurePaths{end+1} = 'aligned_scalability';
        end
    end
end
fid = fopen(fullfile(c.outputDir,'RUN_STATUS.txt'),'w');
if fid < 0
    error('rotated:audit','Cannot write experiment status file');
end
fprintf(fid,'Experiment %d, grid n = %d\n',c.experiment,c.n);
fprintf(fid,'Numerical calculations: %d/%d verified converged\n',sum(converged),sum(expected));
for k = 1:numel(phases)
    fprintf(fid,'%s: %d/%d complete\n',phases{k},converged(k),expected(k));
end
figDone = 0;
for k = 1:numel(figurePaths)
    name = figurePaths{k};
    png = exist(fullfile(c.outputDir,'figures',[name '.png']),'file') ~= 0;
    fig = exist(fullfile(c.outputDir,'figures',[name '.fig']),'file') ~= 0;
    if png && fig
        figDone = figDone+1;
    else
        fprintf(fid,'Missing figure export: %s (PNG=%d, FIG=%d)\n',name,png,fig);
    end
end
fprintf(fid,'Figures: %d/%d required PNG + FIG pairs\n',figDone,numel(figurePaths));
if all(complete) && figDone == numel(figurePaths)
    fprintf(fid,'STATUS: COMPLETE\n');
else
    fprintf(fid,'STATUS: INCOMPLETE; missing, failed or not-yet-exported cases remain.\n');
end
fclose(fid);
rr_log(c,sprintf('Audit: %d/%d converged calculations, %d/%d figure pairs', ...
    sum(converged),sum(expected),figDone,numel(figurePaths)));
end
