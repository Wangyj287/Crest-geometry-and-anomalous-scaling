function T = ou_baseline()
%OU_BASELINE Compare continuous and crest-only observation over 16 and 32 h.
%   One OU law is propagated to the longer horizon. The deterministic signal
%   has a crest at time zero. All times are in hours and levels in metres.
%   W is the direct difference Rp - Rw. B0 and B1 independently reconstruct
%   it by conditioning on the continuous first hit. Their small discrepancy
%   is retained in the returned table as closure = B0 + B1 - W.
%
%   Method: second-kind Volterra product integration for first hits, then
%   exact Gaussian bin probabilities for the sampled OU chain. The state
%   within each bin is represented by its midpoint. Peak survival is not
%   renormalized. Peak memory for the lag-by-phase array is about 410 MB.

H = [16; 32];
D = 0.025;
lambda = 0.15;
A = 0.55;
b = 0.45;
y0 = 0;
Omega = 64;
P = 2*pi/(lambda*Omega);
N = 1024;                             % time intervals per period
dy = 0.00125;                         % crest-state bin width
assert(y0 < b)
[t,f] = first_hit(H(end),P,N,D,lambda,A,b,y0);
dt = diff(t);
M0 = [0 cumsum(dt.*(f(1:end-1)+f(2:end))/2)];
M1 = [0 cumsum(t(1:end-1).*diff(M0) + dt.^2.*(f(1:end-1)/6+f(2:end)/3))];

% The continuation arrays store K^j 1 and P times the preceding partial sum.
n = floor(H(end)/P);
ny = ceil((b-y0+8*sqrt(D/lambda))/dy);
edges = b+(-ny:0)*dy;
y = (edges(1:end-1)+edges(2:end))/2;
K = transition(y,P,edges,D,lambda);
survive = ones(ny,n+1);
accrued = zeros(ny,n+1);
for j = 1:n
    survive(:,j+1) = K*survive(:,j);
    accrued(:,j+1) = accrued(:,j)+P*survive(:,j);
end

% Integrate hit mass on each panel and propagate it to the following crest.
% Split the panel at the shorter deadline to use the same partition in both
% windows. Each row of entry retains the unconditional mass of missed paths.
phase = unique([0:1/N:1 mod(H(1),P)/P]);
mid = (phase(1:end-1)+phase(2:end))/2;
x = b+A*(1-cos(2*pi*mid));
atCrest = transition(x,P*(1-mid),edges,D,lambda);
flux = interp1(t,f,(0:n-1)'*P + phase*P,'linear');
hitMass = 0.5*(flux(:,1:end-1)+flux(:,2:end)).*(diff(phase)*P);
entry = hitMass*atCrest;

Rp = zeros(size(H)); Rw = Rp; B0 = Rp; B1 = Rp;
for j = 1:numel(H)
    k = floor(H(j)/P);
    tail = H(j)-k*P;
    cuts = unique([(0:k)*P H(j)]);

    % Integrate the piecewise linear hit density through arbitrary cuts.
    i = min(numel(t)-1, floor(cuts/(P/N))+1);
    s = cuts-t(i);
    slope = (f(i+1)-f(i))./(t(i+1)-t(i));
    inc = f(i).*s + slope.*s.^2/2;
    m0 = M0(i)+inc;
    m1 = M1(i)+t(i).*inc + f(i).*s.^2/2 + slope.*s.^3/3;
    Rw(j) = H(j)*(1-m0(end)) + m1(end);
    Rp(j) = interp1(y,accrued(:,k+1)+tail*survive(:,k+1),y0);

    % B0: wait until the next check or censoring. B1: continuation after
    % a missed check, including the actual fraction of the last period.
    B0(j) = sum(cuts(2:end).*diff(m0)-diff(m1));
    for r = 1:k
        v = accrued(:,k-r+1)+tail*survive(:,k-r+1);
        B1(j) = B1(j)+entry(r,:)*v;
    end
end
W = Rp-Rw;
closure = B0+B1-W;
T = table(H,Rp,Rw,W,B0,B1,closure);
end

function [t,f] = first_hit(H,P,N,D,lambda,A,b,y0)
% On a uniform grid, simultaneous shifts by P leave the kernel unchanged.
dt = P/N;
n = ceil(H/dt);
t = (0:n)*dt;
w = 2*pi/P;
level = b+A*(1-cos(w*t));
velocity = A*(w*sin(w*t));
acceleration = A*(w^2*cos(w*t));
u = t(2:end);
a = exp(-lambda*u);
v = (D/lambda)*(-expm1(-2*lambda*u));
delta = level(2:end)-a*y0;
source = 2*((lambda*level(2:end)-velocity(2:end))/2 - lambda*a*y0 + ...
    delta.*D.*a.^2./v).*exp(-delta.^2./(2*v))./sqrt(2*pi*v);

% Linear interpolation of the regular factor times the unknown density.
% The weights integrate the residual square-root factor exactly.
lag = 1:n;
weights = (4/15)*dt^1.5*((lag+1).^2.5-2*lag.^2.5+(lag-1).^2.5);
history = zeros(n,N);
diagonal = zeros(1,N);
for j = 1:N
    prev = b+A*(1-cos(2*pi*mod(j-lag,N)/N));
    z = level(j+1);
    delta = z-a.*prev;
    kernel = ((lambda*z-velocity(j+1))/2 - lambda*a.*prev + ...
        delta.*D.*a.^2./v).*exp(-delta.^2./(2*v))./sqrt(2*pi*v);
    history(:,j) = (2*weights.*kernel./sqrt(u))';
    limit = (lambda^2*z-acceleration(j+1))/(4*sqrt(4*pi*D));
    diagonal(j) = 1+2*(4/15)*dt^1.5*limit;
end
f = zeros(n+1,1);
for i = 1:n
    j = mod(i-1,N)+1;
    f(i+1) = (source(i)-history(1:i-1,j)'*f(i:-1:2))/diagonal(j);
end
f = f';
negMass = trapz(t,max(-f,0));
minSurvival = min(1-cumtrapz(t,f));
assert(all(isfinite(f)) && negMass < 1e-6 && minSurvival > -1e-7, ...
    'Invalid raw first-hit law: negative mass %g, minimum survival %g.', ...
    negMass,minSurvival)
end

function K = transition(x,lag,edges,D,lambda)
% Integrate the OU transition over each target bin, using the upper tail
% for positive standardized edges to avoid cancellation near unit CDF.
mu = exp(-lambda*lag).*x;
sd = sqrt((D/lambda)*(-expm1(-2*lambda*lag)));
if isscalar(sd), sd = repmat(sd,size(mu)); end
K = zeros(numel(mu),numel(edges)-1);
for k = 1:128:numel(mu)
    ix = k:min(k+127,numel(mu));
    z = (edges-mu(ix)')./sd(ix)';
    d = diff(0.5*erfc(-z/sqrt(2)),1,2);
    upper = z(:,1:end-1)>0;
    alt = -diff(0.5*erfc(z/sqrt(2)),1,2);
    d(upper) = alt(upper);
    K(ix,:) = d;
end
end
