function checks = check_results(root,out)
%CHECK_RESULTS Recompute finite-window statistics from the stored histories.
% Tolerances below test arithmetic agreement. The discretization budgets
% for the physical observables are separate columns of the reference data.
read = @(p) readtable(fullfile(root,p),'TextType','string');
series = load(fullfile(root,'data','series.mat'));
windows = read('data/ou/window_curve.csv');
pairs = read('data/ou/paired_windows.csv');
brackets = read('data/ou/zero_brackets.csv');
cohorts = read('data/ou/cohorts.csv');
refl = read('data/ou/reflection.csv');
H = [16;32];
checks = table();
summary = table();

% Each history contains one continuous survival curve and one sequence of
% probabilities of surviving the successive crest checks.
for k = 1:numel(series.ou)
    u = series.ou(k);
    D = u.D;
    P = u.P;
    S = u.S;
    t = u.t;
    test("Time panels per period, D="+D,P/(t(2)-t(1))-1024,1e-10);
    % Recover the linear interpolant of first-hit density from its integrals.
    % The initial point lies strictly below the boundary, hence f(0)=0.
    f = zeros(size(t));
    twoAvg = -2*diff(S)./diff(t);
    for j=1:numel(twoAvg)
        f(j+1) = twoAvg(j)-f(j);
    end
    curves = windows(windows.D==D,:);
    w = sortrows(curves(ismember(curves.H,H),:),'H');
    assert(isequal(w.H,H));
    gamma = w.G(2)/w.G(1);
    pair = @(x) x(2)-gamma*x(1);
    for j=1:2
        h = H(j);
        id = " D="+D+", H="+h;
        peaks = u.tPeak(u.tPeak<h);
        cuts = [peaks;h];
        Rp = sum(diff(cuts).*u.Sp(1:numel(peaks)));
        [mass,first] = flux_moments(t,f,cuts);
        Rw = h*(1-mass(end))+first(end);
        direct = Rp-Rw;
        B0 = sum(cuts(2:end).*diff(mass)-diff(first));
        B1 = 0;
        for i=2:numel(peaks)
            time = h-peaks(i);
            n = floor(time/P);
            prob = u.entrySurvival(i-1,:);
            B1 = B1 + P*sum(prob(1:n)) + (time-n*P)*prob(n+1);
        end
        W = B0+B1;
        C = w.C(j);
        test("Crest mean and direct delay"+id,[Rp-w.Rp(j),Rw-w.Rw(j),direct-w.directW(j)],2e-10);
        test("First-hit decomposition"+id,[B0-w.B0(j),B1-w.B1(j),W-w.W(j)],2e-10);
        test("Residual identity"+id,W-C-w.E(j),2e-10);
        test("One-period bound"+id,max(0,B0-P*mass(end)),2e-10);
        r = refl(refl.D==D & refl.H==h,:);
        test("Reflected reward comparison"+id,(r.reconstructedW-W)-r.closure,2e-10);
        summary = [summary;table(D,h,Rp,Rw,direct,B0,B1,W,C,direct-C,W-C,W-direct, ...
            'VariableNames',{'D','H','Rp','Rw','directW','B0','B1','W','C','directE','E','closure'})]; %#ok<AGROW>
    end
    pr = pairs(pairs.D==D,:);
    test("Common displacement, D="+D,pair(w.C),1e-12);
    test("Paired delay, D="+D,[gamma-pr.gamma,pair(w.Rp)-pair(w.Rw)-pair(w.directW), ...
        pair(w.E)-pair(w.W),pr.LW_h-pair(w.W)],1e-12);
    test("Paired closure within budget, D="+D,max(0,abs(pair(w.W-w.directW))-pr.pairedProxy_h),0);
    c = cohorts(cohorts.D==D & cohorts.H1==16 & cohorts.H2==32,:);
    test("Change of observation window, D="+D,c.pre16_h+c.post16_h-c.newCell_h-diff(w.E),1e-12);
    b = brackets(brackets.D==D & brackets.margin==10,:);
    for side = ["left","right"]
        endpoint = curves(curves.H==b.(side+"_h"),:);
        test("Bracket "+side+", D="+D,~(abs(endpoint.E)>10*endpoint.errE && ...
            sign(endpoint.E)==sign(b.("E"+side)) && b.Eleft*b.Eright<0),0);
    end
end
writetable(summary,fullfile(out,'windows.csv'));

% The PDE prediction concerns the moving-boundary restricted mean Rw.
% Its sign in the delay Rp-Rw is reversed.
p = series.pde;
q = read('data/pde/grid_forecast.csv');
bud = read('validation/pde/method_budgets.csv');
s = read('validation/pde/residuals.csv');
cfg = jsondecode(fileread(fullfile(root,'validation','pde','forecast_parameters.json')));
gamma = p.G(2)/p.G(1);
project = @(x) [x(:);x(2)-gamma*x(1)];
R = zeros(2,1);
for j=1:2
    ix = p.t<H(j);
    R(j) = trapz([p.t(ix);H(j)],[p.S(ix);interp1(p.t,p.S,H(j))]);
end
test("PDE integral of survival",R-p.R,2e-11);
test("PDE and Volterra reference identity",p.WRefDirect-(p.Rp-R+p.R(1:2)-p.RwRef),2e-11);
test("Moving mean and paired delays",[project(R)-q.new_h; ...
    project(p.Rp)-project(R)-s.W_h; project(p.Rp-R-p.C)-s.E_h],3e-11);
test("Common absolute tolerance",q.target_h-.1*min(abs(p.ERefConditional)),1e-14);
test("Control-based forecast half-width",max(.05,max(abs(cfg.longControlRatio-.25),[],'all'))-cfg.halfWidthRatio,2e-14);
for j=1:height(q)
    expected = q.fine_h(j)+cfg.centerRatio*(q.fine_h(j)-q.coarse_h(j));
    id = " "+q.kind(j);
    test("Grid forecast"+id,[expected-q.predicted_h(j),expected-cfg.forecasts(j).predicted_h],1e-13);
    test("Forecast interval"+id,q.new_h(j)<q.lower_h(j) || q.new_h(j)>q.upper_h(j),0);
    total = bud.timeCarried_h(j)+bud.rawSpace_h(j)+bud.leftCarried_h(j)+bud.newInitial_h(j)+ ...
        bud.newGradient_h(j)+bud.movingReference_h(j)+bud.sharedGammaMethod_h(j);
    test("Cross-method budget"+id,total-q.combinedBudget_h(j),3e-14);
end
test("Reported absolute resolution flags",any(q.combinedBudget_h<=q.target_h) || any(q.absoluteResolved),0);
test("Residual sign and relative resolution",any((abs(s.E_h)>s.etaE_h)~=[true;false;true]) || ...
    any((s.etaE_h<=.1*abs(s.E_h))~=[false;false;true]),0);
quality = read('validation/pde/grid_diagnostics.csv');
coarse = quality(quality.level=="space",:);
test("Coarse grid flux discrepancy above threshold",coarse.independentFluxMassDefect<=.001,0);
fine = read('validation/pde/refined_grid.csv');
test("Refined grid diagnostics",any(fine.value>fine.limit),0);

% Paired waveforms share the sampled OU chain at each frequency.
wv = read('data/waveform/waveform.csv');
wb = read('data/waveform/waveform_budget.csv');
for k=1:numel(series.wave)
    y = series.wave(k);
    v = wv(wv.Omega==y.Omega,:);
    b = wb(wb.Omega==y.Omega,:);
    assert(isequal(v.H,H) && isequal(b.H,H));
    for j=1:2
        h = H(j);
        id = " Omega="+y.Omega+", H="+h;
        [m1,v1] = flux_moments(y.t,y.fMod,h);
        [m2,v2] = flux_moments(y.t,y.fSine,h);
        r1 = h*(1-m1)+v1;
        r2 = h*(1-m2)+v2;
        dw = r2-r1;
        test("Waveform restricted means"+id,[r1-y.Rwave(j),r2-y.RwaveSine(j),y.Rpeak(j)-y.RpeakSine(j)],5e-11);
        test("Paired waveform difference"+id,dw-v.deltaW(j),5e-11);
        e = abs(b.dW768(j)-b.dW512(j))+abs(y.positive(j)-y.positiveSine(j)-v.deltaW(j));
        test("Waveform budget"+id,e-v.errDeltaW(j),1e-13);
        test("Waveform relative resolution flags"+id,e>.1*abs(dw) || v.errDeltaE(j)<=.1*abs(v.deltaE(j)),0);
    end
end

% Brownian amplitude a and OU frequency ratio Omega are distinct.
m = read('data/cell/moments.csv');
forecast = read('data/cell/prediction.csv');
cellData = read('data/cell/intercepts.csv');
test("Gaussian renewal coefficient",m.kappa+m.zetaPS*(m.ETabs-m.varM)/sqrt(2*pi),1e-12);
for j=1:height(cellData)
    v = cellData(j,:);
    quotient = (forecast.beta-v.rho-m.m*v.epsilon)/v.epsilon^2;
    test("Brownian quotient "+v.shape+", a="+v.a,quotient-v.kappaA,1e-11);
end
freq = read('data/ou/frequency.csv');
test("Outer residual normalization",freq.E./freq.GL2-freq.normalizedE,1e-12);
shift = read('data/ou/static_shift.csv');
z = shift(shift.D==.025 & shift.H==32,:);
test("Opposite signs of static forecast and 32 h residual", ...
    sign(z.shiftMinusCell)==sign(summary.E(summary.D==.025 & summary.H==32)),0);
pred = read('data/ou/prediction.csv');
u = read('data/ou/holdout.csv');
test("Prospective OU prediction",pred.forecast-u.forecast,1e-13);
test("Held-out OU delay and paired difference",any(abs(u.residual)+u.totalBudget>u.tolW) || ...
    any(abs(u.pairResidual)+u.pairBudget>u.tolPair),0);
writetable(checks,fullfile(out,'consistency.csv'));
fprintf('%d of %d consistency checks passed.\n',sum(checks.pass),height(checks));
if any(~checks.pass)
    disp(checks(~checks.pass,:));
    error('monitoring:check','See output/consistency.csv for numerical differences.');
end

    function test(name,value,tol)
        defect = max(abs(double(value(:))));
        ok = ~isempty(defect) && all(isfinite(value(:))) && defect<=tol;
        checks = [checks;table(string(name),defect,tol,ok, ...
            'VariableNames',{'test','defectOrMismatchFlag','tolerance','pass'})];
    end
end

function [mass,first] = flux_moments(t,f,h)
% Integrate f(s) and s*f(s) over each linear piece, including a partial last step.
t=t(:); f=f(:); h=h(:); dt=diff(t);
dF=dt.*(f(1:end-1)+f(2:end))/2;
dM=t(1:end-1).*dF+dt.^2.*(f(1:end-1)/6+f(2:end)/3);
F=[0;cumsum(dF)]; M=[0;cumsum(dM)];
mass=zeros(size(h)); first=mass;
for i=1:numel(h)
    j=min(numel(t)-1,find(t<=h(i),1,'last'));
    step=h(i)-t(j);
    slope=(f(j+1)-f(j))/dt(j);
    dm=f(j)*step+slope*step^2/2;
    mass(i)=F(j)+dm;
    first(i)=M(j)+t(j)*dm+step^2*(f(j)/2+slope*step/3);
end
end
