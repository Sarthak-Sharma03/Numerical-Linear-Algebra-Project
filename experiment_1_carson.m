function experiment_1_carson
n = 256;
epsValues = [1 1e-2 1e-4 1e-8];
folder = result_folder('experiment_1');
results = zeros(5,6);
fig = figure;
hold on
for j = 1:numel(epsValues)
    e = epsValues(j);
    A = make_matrix(n,e,0);
    b = ones(size(A,1),1);
    reference = A\b;
    [k,residual,energy,l2,recursive] = cg_history(A,b,reference);
    results(j,:) = [e,0,k,residual,energy(end),l2(end)];
    semilogy(0:numel(energy)-1,energy,'LineWidth',1.4);
    fprintf('epsilon = %.0e, iterations = %g, residual = %.3e\n',e,k,residual);
    clear A reference
end
xlabel('CG iteration'); ylabel('Relative energy error');
legend('1','10^{-2}','10^{-4}','10^{-8}','Location','northeast');
set(gca,'YScale','log'); grid on
save_figure(fig,folder,'figure_1_energy');
A = make_matrix(n,1e-4,45);
b = ones(size(A,1),1);
reference = A\b;
[k,residual,energy,l2,recursive] = cg_history(A,b,reference);
results(5,:) = [1e-4,45,k,residual,energy(end),l2(end)];
fig = figure;
semilogy(0:numel(energy)-1,energy,0:numel(recursive)-1,recursive,'LineWidth',1.4);
xlabel('CG iteration'); ylabel('Relative residual or energy error');
legend('Energy error','Recursive residual','Location','northeast'); grid on
save_figure(fig,folder,'figure_A_residual_energy');
T = array2table(results,'VariableNames',{'epsilon','theta','iterations','true_residual','relative_energy_error','relative_L2_error'});
disp(T); writetable(T,fullfile(folder,'cg_results.csv'));
clear A reference
l2_refinement(folder,epsValues);
end

function [k,residual,energy,l2,recursive] = cg_history(A,b,reference)
tol = 1e-8;
maxIter = 250000;
nb = norm(b);
if norm(b-A*reference)/nb > 1e-10
    error('Reference solution is insufficiently accurate.');
end
x = zeros(size(b));
r = b;
p = r;
rho = r'*r;
energy = zeros(maxIter+1,1);
l2 = energy;
recursive = energy;
energy(1) = 1; l2(1) = 1; recursive(1) = 1;
initialEnergy = sqrt(reference'*(A*reference));
initialL2 = norm(reference);
for k = 1:maxIter
    Ap = A*p;
    denominator = p'*Ap;
    if ~isfinite(denominator) || denominator <= 0 || rho <= 0
        error('Invalid CG curvature or residual.');
    end
    alpha = rho/denominator;
    x = x+alpha*p;
    r = r-alpha*Ap;
    errorVector = reference-x;
    energy(k+1) = sqrt(max(0,errorVector'*(A*errorVector)))/initialEnergy;
    l2(k+1) = norm(errorVector)/initialL2;
    recursive(k+1) = norm(r)/nb;
    if mod(k,25) == 0 || recursive(k+1) <= 10*tol || k == maxIter
        actual = b-A*x;
        if norm(actual)/nb <= tol
            break
        end
        if norm(actual-r) > 0.2*norm(actual)
            r = actual; p = r; rho = r'*r;
            continue
        end
    end
    nextRho = r'*r;
    p = r+(nextRho/rho)*p;
    rho = nextRho;
end
residual = norm(b-A*x)/nb;
energy = energy(1:k+1); l2 = l2(1:k+1); recursive = recursive(1:k+1);
if residual > tol || ~isfinite(residual)
    error('CG did not reach the required true residual.');
end
end

function l2_refinement(folder,epsValues)
grids = [16 32 64 128 256];
rows = zeros(numel(grids)*numel(epsValues),5);
fig = figure; hold on
q = 0;
for e = epsValues
    errors = zeros(size(grids));
    for j = 1:numel(grids)
        n = grids(j); h = 1/n;
        [X,Y] = ndgrid((1:n-1)*h,(1:n-1)*h);
        exact = sin(pi*X).*sin(2*pi*Y);
        exact = exact(:);
        A = make_matrix(n,e,0);
        rhs = h^2*pi^2*(1+4*e)*exact;
        u = A\rhs;
        errors(j) = h*norm(u-exact);
        order = NaN;
        if j > 1
            order = log2(errors(j-1)/errors(j));
        end
        q = q+1;
        rows(q,:) = [n,e,errors(j),norm(rhs-A*u)/norm(rhs),order];
    end
    loglog(1./grids,errors,'-o','LineWidth',1.3);
end
set(gca,'XScale','log','YScale','log');
xlabel('Grid spacing h'); ylabel('Discrete L2 error');
legend('1','10^{-2}','10^{-4}','10^{-8}','Location','best'); grid on
save_figure(fig,folder,'L2_grid_refinement');
T = array2table(rows,'VariableNames',{'n','epsilon','L2_error','true_residual','observed_order'});
disp(T); writetable(T,fullfile(folder,'L2_grid_refinement.csv'));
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
