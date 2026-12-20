function report = check_solvers(root,out)
%CHECK_SOLVERS Compare independent recomputations with the stored grid values.
% The last column tests reproducibility on the same discretization.
read = @(p) readtable(fullfile(root,p),'TextType','string');
report = table();
m = brownian_moments();
ref = read('data/cell/moments.csv');
fields = {'m','EM2','varM','ETabs','Hprime','Gamma','kappa'};
compare("Brownian moments and renewal response",m{1,fields},ref{1,fields},1e-11);
raw = airy_series();
components = read('validation/moments/moments_components.csv');
assert(isequal(raw.K,components.K));
compare("Airy series components",raw{:,5:end},components{:,5:end},1e-11);
c = brownian_cell();
cells = read('data/cell/intercepts.csv');
v = cells(cells.shape=="cosine" & cells.a==32,:);
compare("Brownian cell at a=32",[c.rho c.Ca c.kappaA],[v.rho v.Ca v.kappaA],1e-10);

ou = ou_baseline();
history = read('data/ou/window_curve.csv');
r = sortrows(history(history.D==.025 & ismember(history.H,ou.H),:),'H');
compare("OU Volterra and crest means (h)",[ou.Rp ou.Rw ou.W],[r.Rp r.Rw r.directW],2e-10);
compare("Conditional wait (h)",[ou.B0 ou.B1],[r.B0 r.B1],2e-10);

response = static_response();
compare("Static threshold sensitivity (h/m)",response.G,r.G,1e-9);
f = read('data/ou/frequency.csv');
row = f(f.family=="base" & f.Omega==64 & f.H==16,:);
physical = brownian_cell(row.a);
compare("Finite-amplitude intercept",physical.rho,row.rho,1e-10);
predicted = response.G*sqrt(2*row.D*row.P)*(physical.beta-physical.rho);
compare("Cell prediction (h)",predicted,r.C,1e-9);
ctrl = pde_control('analytic');
controls = read('validation/pde/analytic_control_summary.csv');
a = sortrows(controls(controls.control=="moderate descent" & controls.level=="fine",:),'H');
compare("Moving-boundary analytic control (h)",ctrl.Rw,a.RPDE_h,5e-10);
compare("Closed-form restricted means (h)",ctrl.RwExact,a.RExact_h,5e-10);
pde = pde_control('physical');
q = read('data/pde/grid_forecast.csv');
compare("Moving-grid restricted means (h)",pde.Rw,q.new_h(1:2),5e-10);
assert(isequal(pde.H,ou.H) && isequal(r.H,ou.H));
gamma = r.G(2)/r.G(1);
compare("Paired moving mean (h)",pde.Rw(2)-gamma*pde.Rw(1),q.new_h(3),5e-10);

folder = fullfile(out,'solvers');
if ~isfolder(folder), mkdir(folder); end
writetable(m,fullfile(folder,'moments.csv'));
writetable(c,fullfile(folder,'cell.csv'));
writetable(raw,fullfile(folder,'airy_series.csv'));
writetable(response,fullfile(folder,'static_response.csv'));
writetable(physical,fullfile(folder,'physical_cell.csv'));
writetable(ou,fullfile(folder,'ou.csv'));
writetable(ctrl,fullfile(folder,'analytic.csv'));
writetable(pde,fullfile(folder,'pde.csv'));
writetable(report,fullfile(out,'solver_checks.csv'));
disp(report);
assert(all(report.pass),'Numerical reproduction failed. See output/solver_checks.csv.');
    function compare(name,v,ref,tol)
        assert(~isempty(v) && isequal(size(v),size(ref)));
        err = max(abs(v(:)-ref(:)));
        ok = all(isfinite(v(:))) && all(isfinite(ref(:))) && err<=tol;
        report = [report;table(name,err,tol,ok,'VariableNames', ...
            {'calculation','maxAbsoluteDifference','tolerance','pass'})];
    end
end
