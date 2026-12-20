function [part,zdata] = airy_series()
% Each row is the literal partial sum of JLM (2.17), (2.18), (2.20), (2.21).
% The quadratic drift coefficient is 1/2. The final row supplies Table D.2.
cuts=[8;32;64;198;199;200;799;800;3199;3200;8191;8192;16383;16384];
order=12; panelWidth=1; xEnd=66;
nmax=max(cuts);
k=(1:nmax)';
a=-(1.5*pi*(k-0.25)).^(2/3);
for it=1:5
    a=a-airy(a)./airy(1,a);
end
r=-a;
ap=airy(1,a);
bi=airy(2,a);
g=airy(1,0)/airy(0);
% pi Hi(-r) - 1/r = int exp(-v)*expm1(-v^3/(3r^3)) dv / r.
% The same integral without cancellation also covers the small roots.
[v,sw]=gauss_panels(0,xEnd,panelWidth,order);
phi=zeros(nmax,1);
for j=1:numel(v)
    phi=phi+(sw(j)*exp(-v(j))).*expm1(-(v(j)./r).^3/3)./r;
end
hi=(phi+1./r)/pi;
c2=2^(1/3); c4=2^(4/3); c7=2^(7/3);
n0=-c2*g; m0=-(5/3)*c2*g;
nBi=c2*pi*a.*phi.*bi; nPhi=-c2*a.*phi.^2;
mBi=c4*pi*a.*phi.*bi; mPhi=-c4*(2/3)*a.*phi.^2;
mCube=2*c4*phi./a.^3; mSlope=2*c4*g*phi./a.^2;
cross=zeros(nmax,1);
for h=2:nmax
    jj=1:h-1;
    cross(h)=c7*phi(h)*sum(phi(jj)./(a(h)-a(jj)).^2);
end
nMean=1/(c2*3*airy(0))-pi/c2*cumsum(phi.*(bi-hi));
mMean=c2^2/(3*airy(0))-g^2/c2-cumsum(2*pi*phi.*bi-phi.^2)/c2;
components=cumsum([nBi,nPhi,mBi,mPhi,mCube,mSlope,cross],1);
leaves=components(cuts,:);
n2=n0+sum(leaves(:,1:2),2); m2=m0+sum(leaves(:,3:7),2);
rows=numel(cuts); cols=ones(rows,1);
part=table(cuts(:),cols*order,cols*panelWidth,cols*xEnd,nMean(cuts),mMean(cuts), ...
    cols*n0,leaves(:,1),leaves(:,2),n2,cols*m0,leaves(:,3),leaves(:,4), ...
    leaves(:,5),leaves(:,6),leaves(:,7),m2, ...
    'VariableNames',{'K','order','panelWidth','xEnd','EN','EM','N2_const','N2_Bi', ...
    'N2_phi2','EN2','M2_const','M2_Bi','M2_phi2','M2_cube','M2_slope','M2_triangle','EM2'});
zdata=table(k,a,phi,hi,ap,bi,cross);
end

function [x,w] = gauss_panels(a,b,maxWidth,order)
% Composite Gauss-Legendre quadrature on uniform panels no wider than maxWidth.
h=(1:order-1)'; beta=h./sqrt(4*h.^2-1);
[V,D]=eig(diag(beta,1)+diag(beta,-1),'vector');
[t,ii]=sort(D); weights=2*V(1,ii)'.^2;
n=ceil((b-a)/maxWidth);
edges=linspace(a,b,n+1);
half=diff(edges)/2;
x=reshape(t.*half+edges(1:end-1)+half,[],1);
w=reshape(weights.*half,[],1);
end
