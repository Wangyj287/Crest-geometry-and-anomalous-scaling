function [T,history] = pde_control(problem)
%PDE_CONTROL Absorbing OU equation on a moving finite-volume mesh (Appendix D.3).
%   T = pde_control() solves the descending-wall control with an exact law.
%   T = pde_control('physical') solves the sinusoidal case in Fig. D.1 on
%   the finest spatial mesh. Both horizons use one survival curve.
%   [T,history] also returns the survival and cumulative boundary losses.
%
%   Time is in hours, water level in metres. Rw is the integral of survival.
%   RwSplit changes the initial point representation. RwGradient estimates
%   the integral from independent boundary derivatives. RwExact and the
%   exact-law comparisons are NaN for the sinusoidal boundary.

arguments
    problem (1,1) string {mustBeMember(problem,["analytic","physical"])} = "analytic"
end

p.lambda = 0.15;
p.D = 0.025;
p.y0 = 0;
p.b = 0.45;
p.omega = 64*p.lambda;
p.period = 2*pi/p.omega;
p.periodic = problem == "physical";
p.amplitude = 0.55;
p.slope = -0.35;
stepsPerPeriod = 1024;
if p.periodic
    H = [16;32];
    meshScale = 0.5;
else
    H = [1.5;3];
    meshScale = 1;
end

% The node at the right end tracks the wall. The left end stays fixed.
cuts = [-3.25,-0.25,0.25,p.b];
dx = [0.010,0.0025,0.000625]*meshScale;
x = [];
for k = 1:3
    n = round((cuts(k+1)-cuts(k))/dx(k));
    grid = linspace(cuts(k),cuts(k+1),n+1)';
    x = [x;grid(1:end-1)]; %#ok<AGROW>
end
x = [x;p.b];
z = min(max((x-0.05)/0.4,0),1);
shape = z.^2.*(3-2*z);

% Advance two initial conditions together. Both have unit mass and mean y0.
nodes = x(2:end-1);
[gap,i0] = min(abs(nodes-p.y0));
assert(gap<1e-12 && i0>1 && i0<numel(nodes));
mass = zeros(numel(nodes),2);
mass(i0,1) = 1;
mass([i0-1,i0+1],2) = [nodes(i0+1)-p.y0;p.y0-nodes(i0-1)] ...
    /(nodes(i0+1)-nodes(i0-1));
assert(max(abs(sum(mass)-1))<=1e-13 && max(abs(nodes'*mass-p.y0))<=1e-12);

dt = p.period/stepsPerPeriod;
t = (0:floor(H(end)/dt))'*dt;
if t(end)<H(end)-1e-12
    t = [t;H(end)];
else
    t(end) = H(end);
end
nt = numel(t);
operators = cell(stepsPerPeriod,1);
if p.periodic
    for k = 1:stepsPerPeriod
        operators{k} = stepOperator(p,(k-0.5)*dt,dt,0.5,x,shape);
    end
end

survival = zeros(nt,2);
survival(1,:) = sum(mass);
loss = zeros(nt,4);
gradientLoss = zeros(nt,4);
minDensity = 0;
maxNegativeMass = 0;
for j = 2:nt
    h = t(j)-t(j-1);
    % Four backward Euler substeps regularize the initial point mass.
    % All subsequent steps use midpoint geometry and Crank-Nicolson.
    if j==2
        ns = 4;
        theta = 1;
    else
        ns = 1;
        theta = 0.5;
    end
    lossStep = zeros(2);
    gradientStep = zeros(2);
    for k = 1:ns
        if p.periodic && j>2 && (j<nt || abs(h-dt)<=1e-10*dt)
            op = operators{1+mod(j-2,stepsPerPeriod)};
        else
            middle = t(j-1)+(k-0.5)*h/ns;
            op = stepOperator(p,middle,h/ns,theta,x,shape);
        end
        if theta==1
            updated = op.F\mass;
            m = updated;
        else
            updated = op.F\(op.R*mass);
            m = (mass+updated)/2;
        end
        flux = op.wall.*m([1 end],:);
        grad = [op.grad(1,:)*m([1 2],:);op.grad(2,:)*m([end end-1],:)];
        lossStep = lossStep+h*flux/ns;
        gradientStep = gradientStep+h*grad/ns;
        mass = updated;
        minDensity = min(minDensity,min(mass.*op.invVolume,[],'all'));
        maxNegativeMass = max(maxNegativeMass,max(sum(max(-mass,0),1)));
    end
    survival(j,:) = sum(mass);
    loss(j,:) = loss(j-1,:)+lossStep(:)';
    gradientLoss(j,:) = gradientLoss(j-1,:)+gradientStep(:)';
end

fromGradient = 1-gradientLoss(:,1)-gradientLoss(:,2);
balance = max(abs(survival+loss(:,[1,3])+loss(:,[2,4])-1),[],'all');
fluxDefect = max(abs(fromGradient-survival(:,1)));
increase = max([0;reshape(diff(survival),[],1)]);
% These checks concern positivity, conservation and flux consistency only.
assert(minDensity>=-2e-9 && maxNegativeMass<=2e-11,'Negative density or mass.');
assert(increase<=5e-12 && balance<=5e-10,'Mass or monotonicity check failed.');
assert(fluxDefect<=0.001,'Cumulative boundary gradient discrepancy exceeds 0.001.');

% Integrate the linear interpolant up to each deadline, including a partial step.
curves = [survival,fromGradient];
cumulative = cumtrapz(t,curves);
atH = interp1(t,curves,H,'linear');
R = zeros(numel(H),3);
for j = 1:numel(H)
    i = find(t<=H(j),1,'last');
    R(j,:) = cumulative(i,:)+(H(j)-t(i))*(curves(i,:)+atH(j,:))/2;
end
Rw = R(:,1);
RwSplit = R(:,2);
RwGradient = R(:,3);
S = atH(:,1);
RwExact = nan(size(H));
SExact = nan(size(H));
maxSurvivalError = nan(size(H));
if ~p.periodic
    SExact = survivalLaw(H,p);
    residual = abs(survival(:,1)-survivalLaw(t,p));
    for j = 1:numel(H)
        RwExact(j) = integral(@(u) survivalLaw(u,p),0,H(j), ...
            'AbsTol',3e-13,'RelTol',1e-12);
        hitProb = integral(@(u) hitDensity(u,p),0,H(j), ...
            'AbsTol',3e-13,'RelTol',1e-12);
        assert(abs(hitProb+SExact(j)-1)<1e-11,'Analytic flux closure failed.');
        maxSurvivalError(j) = max(residual(t<=H(j)));
    end
end
RwError = Rw-RwExact;
T = table(H,Rw,RwSplit,RwGradient,RwExact,RwError,S,SExact,maxSurvivalError);
if nargout>1
    history = struct('t',t,'S',survival(:,1),'leftLoss',loss(:,1), ...
        'rightLoss',loss(:,2),'SGradient',fromGradient,'nStates',numel(nodes), ...
        'massBalance',balance,'fluxDefect',fluxDefect,'maxMassIncrease',increase, ...
        'minDensity',minDensity,'maxNegativeMass',maxNegativeMass);
end
end

function op = stepOperator(p,t,h,theta,x,shape)
if p.periodic
    offset = 2*p.amplitude*sin(p.omega*t/2)^2;
    speed = p.amplitude*p.omega*sin(p.omega*t);
else
    [v,vp] = clockVariance(t,p);
    boundary = exp(-p.lambda*t)*(p.b+p.slope*v);
    offset = boundary-p.b;
    speed = -p.lambda*boundary+p.slope*exp(-p.lambda*t)*vp;
end
y = x+offset*shape;
dy = diff(y);
assert(all(dy>0),'Moving grid lost its ordering.');
mid = (y(1:end-1)+y(2:end))/2;
drift = -p.lambda*mid-speed*(shape(1:end-1)+shape(2:end))/2;
iv = 1./((dy(1:end-1)+dy(2:end))/2);

% Scharfetter-Gummel flux with drift relative to the moving faces.
Pe = drift.*dy/p.D;
B = ones(size(Pe));
nz = Pe~=0;
B(nz) = Pe(nz)./expm1(Pe(nz));
km = (p.D./dy).*B;
kp = km+drift;
assert(all(km>=0) && all(kp>=0),'Spatial generator lost positivity.');
n = numel(iv);
lo = kp(2:end-1).*iv(1:end-1);
hi = km(2:end-1).*iv(2:end);
diagonal = -(kp(2:end)+km(1:end-1)).*iv;
A = spdiags([[lo;0],diagonal,[0;hi]],-1:1,n,n);
I = speye(n);
op.F = decomposition(I-theta*h*A,'lu','CheckCondition',false);
op.R = I+(1-theta)*h*A;
op.invVolume = iv;
op.wall = [km(1)*iv(1);kp(end)*iv(end)];

% A separate one-sided quadratic derivative estimates each absorbing flux.
a = dy(1); b = dy(2); c = dy(end); d = dy(end-1);
op.grad = p.D*[(a+b)/(a*b)*iv(1),-a/(b*(a+b))*iv(2); ...
               (c+d)/(c*d)*iv(end),-c/(d*(c+d))*iv(end-1)];
end

function [v,vp] = clockVariance(t,p)
v = p.D/p.lambda*expm1(2*p.lambda*t);
vp = 2*p.D*exp(2*p.lambda*t);
end

function S = survivalLaw(t,p)
% In the OU integrating factor, the wall is affine in Brownian time v.
v = clockVariance(t,p);
v = v(t>0);
a = p.b-p.y0;
u = (a+p.slope*v)./sqrt(v);
z = (-a+p.slope*v)./sqrt(v);
S = ones(size(t));
S(t>0) = 0.5*(erfc(-u/sqrt(2))-exp(-2*a*p.slope)*erfc(-z/sqrt(2)));
end

function f = hitDensity(t,p)
[v,vp] = clockVariance(t,p);
v = v(t>0);
a = p.b-p.y0;
u = (a+p.slope*v)./sqrt(v);
f = zeros(size(t));
f(t>0) = vp(t>0).*a.*exp(-0.5*u.^2)./sqrt(2*pi*v.^3);
end
