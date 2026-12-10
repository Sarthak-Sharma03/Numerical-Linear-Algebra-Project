function experiment_2_banding_energy
n = 256;
folder = result_folder('experiment_2');
m = n-1;
mu = 2-2*cos(pi*(1:m)'/n);
epsValues = [1 1e-2 1e-4 1e-8];
projected = sqrt(2/n)*sum(sin(pi*(1:m)'*(1:m)/n),2);
projected(2:2:end) = 0;
rows = zeros(4,6);
alignedEigenvalues = cell(numel(epsValues),1);
for j = 1:numel(epsValues)
    e = epsValues(j);
    lambda = mu+e*mu';
    alignedEigenvalues{j} = sort(lambda(:));
    weights = ((projected.^2)*(projected.^2)')./lambda;
    [~,order] = sort(lambda(:));
    weights = weights(order)/sum(weights(:));
    cuts = round(m^2*[0 .01 .05 .10 1]);
    fractions = zeros(1,4);
    for k = 1:4
        fractions(k) = 100*sum(weights(cuts(k)+1:cuts(k+1)));
    end
    rows(j,:) = [e,mu(end)/mu(1),fractions];
end
T = array2table(rows,'VariableNames',{'epsilon','condition_number','smallest_1_percent','next_1_to_5_percent','next_5_to_10_percent','largest_90_percent'});
disp(T); writetable(T,fullfile(folder,'energy_concentration.csv'));
save(fullfile(folder,'aligned_spectra.mat'),'n','epsValues','mu','alignedEigenvalues');
fig = figure;
edges = linspace(1.9,2.1,201);
values = [1e-2 1e-8];
for j = 1:2
    subplot(1,2,j);
    lambda = mu+values(j)*mu';
    histogram(lambda(:),edges); xlim([1.9 2.1]);
    xlabel('Eigenvalue'); ylabel('Number of eigenvalues');
    title(sprintf('epsilon = %.0e',values(j))); grid on
end
save_figure(fig,folder,'figure_2_eigenvalue_bands');
values = [1e-4 1e-8];
iterations = NaN(3,2);
rows = zeros(6,4);
methods = {'CG','IC0','MG_line_x'};
for j = 1:2
    e = values(j);
    A = make_matrix(n,e);
    b = ones(size(A,1),1);
    for k = 1:3
        switch k
            case 1
                M = @(r) r;
            case 2
                L = ichol(A,struct('type','nofill','michol','off','diagcomp',0));
                M = @(r) L'\(L\r);
            case 3
                levels = build_mg(A,n-1);
                M = @(r) vcycle(levels,1,r);
        end
        [count,residual] = solve_pcg(A,b,M);
        iterations(k,j) = count;
        rows(3*(j-1)+k,:) = [e,k,count,residual];
        clear M L levels
    end
end
T = array2table(rows,'VariableNames',{'epsilon','method_index','iterations','true_residual'});
T.method = reshape(methods(T.method_index),[],1);
T.method_index = [];
disp(T); writetable(T,fullfile(folder,'preconditioning_comparison.csv'));
fig = figure; bar(iterations);
set(gca,'YScale','log','XTick',1:3,'XTickLabel',{'CG','IC(0)-PCG','X-line MG-PCG'});
ylabel('Iterations'); legend('10^{-4}','10^{-8}','Location','best'); grid on
save_figure(fig,folder,'figure_3_preconditioning');
end

function A = make_matrix(n,e)
m = n-1;
v = ones(m,1);
T = spdiags([-v,2*v,-v],[-1,0,1],m,m);
I = speye(m);
A = kron(I,T)+e*kron(T,I);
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
k = -shift;
v(k+1:N) = full(diag(A,shift));
end

function F = line_factor(A,m)
d = reshape(full(diag(A)),m,m);
low = reshape(matrix_diagonal(A,-1),m,m);
crossLow = reshape(matrix_diagonal(A,-(m+1)),m,m);
crossMid = reshape(matrix_diagonal(A,-m),m,m);
crossHigh = reshape(matrix_diagonal(A,-(m-1)),m,m);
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
F = struct('m',m,'pivots',pivots,'multipliers',multipliers,'lower',low,'crossLow',crossLow,'crossMid',crossMid,'crossHigh',crossHigh);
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
x = X(:);
end

function levels = build_mg(A,m)
levels = {};
while true
    lev = struct('A',A,'m',m);
    if m <= 3
        lev.coarseL = chol(full(A),'lower');
        levels{end+1} = lev;
        break
    end
    lev.lineX = line_factor(A,m);
    lev.P = prolongation(m);
    levels{end+1} = lev;
    A = lev.P'*A*lev.P;
    A = (A+A')/2;
    m = (m-1)/2;
end
end

function x = vcycle(levels,k,r)
lev = levels{k};
if isfield(lev,'coarseL')
    x = lev.coarseL'\(lev.coarseL\r);
    return
end
x = line_sweep(lev,r,zeros(size(r)),lev.lineX,true);
x = x+lev.P*vcycle(levels,k+1,lev.P'*(r-lev.A*x));
x = line_sweep(lev,r,x,lev.lineX,false);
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
