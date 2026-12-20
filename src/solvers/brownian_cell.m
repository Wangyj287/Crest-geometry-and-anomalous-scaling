function T = brownian_cell(a,shape)
%BROWNIAN_CELL Periodic absorbing-boundary intercept in Brownian units.
%   T = brownian_cell() reproduces the sinusoidal a=32 point in Fig. 2.
%   T = brownian_cell(a,"curvature_matched") uses the second waveform.
%   a = A/(sigma*sqrt(P)). One period has duration and Brownian variance 1.
%   The constants m and kappa enter only after solving for the flux.
arguments
    a (1,1) double {mustBeFinite,mustBePositive} = 32
    shape (1,1) string {mustBeMember(shape,["cosine","curvature_matched"])} = "cosine"
end
% Full low-water to low-water interval for the OU examples. For large
% amplitudes the flux quadrature is restricted to a boundary height <= 9.
% This height cutoff is a numerical approximation. Convergence estimates
% for the reported amplitudes are given with the figure data.
if a < 32
    heightCutoff = 2*a;
    span = .5;
    panelsPerSide = 512;
    if shape == "curvature_matched", panelsPerSide = 256; end
    order = 24; spacing = .02; tailIndex = 96;
else
    heightCutoff = 9;
    span = fzero(@(s) a*wave(s,shape)-heightCutoff,[0 .5]);
    panelsPerSide = 768; spacing = .025;
    if a >= 512
        panelsPerSide = 1024; spacing = .0125;
    end
    order = 10; tailIndex = 32;
end

% Periodic heat-layer normal derivative. Separate the current period's
% singular image from the smooth sum over all earlier periods.
history = imageSum(heightCutoff,spacing,tailIndex);
t = linspace(-span,span,2*panelsPerSide+1)';
n = numel(t);
width = diff(t);
[z,w] = gauss01(order);
sourceNodes = t(1:end-1) + width.*z;
cols = max(1,min((1:n-1)'-1,n-3))+(0:3);
shift = (1:n-1)'-cols(:,1);
regular = cubic(shift+z);
K = zeros(n);
for i = 1:n
    s = sourceNodes;
    basis = regular;
    weights = width.*w;
    if i > 1
        % Squared distance to the target removes the integrable singularity.
        j = i-1;
        s(j,:) = t(i) - width(j)*z.^2;
        basis(j,:,:) = cubic(shift(j)+1-z.^2);
        weights(j,:) = 2*width(j)*z.*w;
    end
    lag = mod(t(i)-s,1);
    d = a*(wave(t(i),shape)-wave(s,shape));
    kernel = sign(d).*history(abs(d),lag) ...
        - d./(sqrt(2*pi)*lag.^1.5).*exp(-d.^2./(2*lag));
    coeff = squeeze(sum(weights.*kernel.*basis,2));
    K(i,:) = accumarray(cols(:),coeff(:),[n 1])';
end

% Unit incident flux. Integrate the computed flux without rescaling it.
flux = (eye(n)-K)\ones(n,1);
residualInf = norm(flux-1-K*flux,Inf);
values = sum(regular.*reshape(flux(cols),n-1,1,4),3);
dq = width.*w.*values;
mass = sum(dq,'all');
rho = sum(dq.*(a*wave(sourceNodes,shape)),'all');
assert(isfinite(rho) && abs(mass-1)<1e-6 && residualInf<1e-7, ...
    'Cell quadrature failed the mass or linear-system check.');

% Wiener-Hopf integral for the sampled intercept with analytic large-k tail.
B = 32;
beta = (-integral(@logRatio,0,B,'AbsTol',1e-11,'RelTol',1e-10) ...
    + (2*log(B)+2-log(2))/B)/pi;
M = brownian_moments();
m = M.m; kappa = M.kappa;
epsilon = (2*pi^2*a)^(-1/3);
Ca = (beta-rho)/epsilon;
kappaA = (Ca-m)/epsilon;
T = table(a,shape,rho,beta,epsilon,Ca,kappaA,m,kappa,mass,residualInf, ...
    panelsPerSide,order,heightCutoff,spacing,tailIndex);
end

function G = imageSum(height,step,N)
% Prior images 1,...,N-1 and the Euler-Maclaurin tail starting with N.
[d,u] = ndgrid(linspace(0,height,ceil(height/step)+1), ...
    linspace(0,1,ceil(1/step)+1));
history = zeros(size(d));
c = d.^2/2; factor = -d/sqrt(2*pi);
for k = 1:N-1
    v = k+u;
    history = history + factor.*exp(-c./v)./v.^1.5;
end
s = N+u; x = c./s; f = factor.*exp(-x)./s.^1.5;
p1 = x-1.5;
p3 = ((x-10.5).*x+26.25).*x-13.125;
history = history - erf(d./sqrt(2*s)) + f/2 ...
    - f.*p1./s/12 + f.*p3./s.^3/720;
G = griddedInterpolant(d,u,history,'spline','nearest');
end

function v = wave(s,shape)
v = 2*sin(pi*s).^2;
if shape=="curvature_matched", v = v+.1*v.^2.*(2-v); end
end

function b = cubic(x)
% Local Lagrange basis on nodes 0,1,2,3.
b = cat(3,-(x-1).*(x-2).*(x-3)/6, x.*(x-2).*(x-3)/2, ...
    -x.*(x-1).*(x-3)/2, x.*(x-1).*(x-2)/6);
end

function [x,w] = gauss01(n)
j = (1:n-1)'; b = j./sqrt(4*j.^2-1);
[U,D] = eig(diag(b,1)+diag(b,-1),'vector');
[d,idx] = sort(D);
x = (d'+1)/2; w = U(1,idx).^2;
end

function f = logRatio(x)
f = zeros(size(x));
k = abs(x)>1e-4;
f(~k) = -.25+x(~k).^2/96;
f(k) = log(-expm1(-x(k).^2/2)./(x(k).^2/2))./x(k).^2;
end
