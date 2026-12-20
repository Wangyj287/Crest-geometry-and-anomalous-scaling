function T = brownian_moments()
%BROWNIAN_MOMENTS Height and location moments for max_r (B(r) - r^2).
% The two halves of B are independent standard Brownian motions. Height
% and location are integrated separately, without a fitted cell input.
% See Appendix A.4 for the normalizations and Appendix D.1 for checks.

% One-sided height density for drift -r^2/2, then two-sided CDF F^2.
[y,wy,L] = panels(16);
[v,wv] = panels(30);
c = 2^(1/3);
f = c/pi * real(airy(c*y + 1i*v.') * (wv./airy(1i*v).^2));
panelMass = sum(reshape(wy.*f,8,[]),1);
F = reshape(L*reshape(f,8,[]) + [0 cumsum(panelMass(1:end-1))],[],1);
fBoth = 2*F.*f;
m = sum(wy.*y.*fBoth)/c;
EM2 = sum(wy.*y.^2.*fBoth)/c^2;
varM = EM2 - m^2;

% Location density for drift -r^2, using the positive half of the line.
[t,wt] = panels(7);
[u,wu] = panels(40);
gHat = c./airy(1i*2^(-1/3)*u);
phase = exp(1i*t*u.');
g1 = real(phase*(wu.*gHat))/pi;
g2 = real(conj(phase)*(wu.*gHat))/pi;
density = g1.*g2/2;
ETabs = 2*sum(wt.*t.*density);

% Gaussian renewal response. The integral gives zeta(3/2).
zetaPS = integral(@(x)4/sqrt(pi)*x.^2./expm1(x.^2),0,16,...
    'AbsTol',3e-14,'RelTol',1e-13);
Hprime = -zetaPS/(2*sqrt(pi));
Gamma = ETabs - varM;
kappa = sqrt(2)*Hprime*Gamma;
massError = max(abs([sum(wy.*f), sum(wy.*fBoth), 2*sum(wt.*density)] - 1));
assert(massError < 1e-10 && min(density) > -1e-12, ...
    'Check normalization of the height and location densities.');
T = table(m,EM2,varM,ETabs,Hprime,Gamma,kappa,massError);
end

function [x,w,L] = panels(limit)
% Eight-point Gauss quadrature per panel. L integrates the interpolating
% polynomial from the panel's left endpoint to each interior node.
step = .25;
j = (1:7)';
off = j./sqrt(4*j.^2-1);
[U,d] = eig(diag(off,1)+diag(off,-1),'vector');
[z,order] = sort(d);
centres = step/2:step:limit;
x = reshape(centres + step/2*z,[],1);
w = repmat(step*(U(1,order).^2)',numel(centres),1);
if nargout > 2
    powers = 0:7;
    L = step/2 * (((z.^(powers+1) - (-1).^(powers+1))./(powers+1))/(z.^powers));
end
end
