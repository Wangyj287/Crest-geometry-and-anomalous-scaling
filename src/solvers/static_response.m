function T=static_response()
%STATIC_RESPONSE Static response at the two observation horizons in Fig. 4.
% Threshold derivative with initial physical height fixed. Time is in h.
p=struct('H',32,'lambda',.15,'D',.025,'b',.45,'y0',0);
dx=.00125; dt=.0025; db=.000625;
% Static OU backward RMST and inner normal derivative. Crank-Nicolson,
% two initial backward-Euler half steps for the boundary corner.
time=0:dt:p.H; R=zeros(numel(time),3); slope=zeros(size(time));
for run=1:3
 b=p.b+(run-2)*db; n=ceil((b-p.y0+9*sqrt(p.D/p.lambda))/dx);
 y=b+(-n:-1)'*dx; mu=-p.lambda*y;
 lo=p.D/dx^2-mu/(2*dx); hi=p.D/dx^2+mu/(2*dx);
 lo(1)=0; assert(min(hi)>0 && min(lo)>=0);
 L=spdiags(-lo-hi,0,n,n)+sparse(2:n,1:n-1,lo(2:end),n,n)+sparse(1:n-1,2:n,hi(1:end-1),n,n);
 fac=decomposition(speye(n)-dt*L/2,'lu'); plus=speye(n)+dt*L/2;
 u=zeros(n,1); near=find(y<=p.y0,1,'last'); frac=(p.y0-y(near))/dx;
 for j=2:numel(time)
   if j==2, u=fac\(u+dt/2); u=fac\(u+dt/2); else, u=fac\(plus*u+dt); end
   R(j,run)=u(near)*(1-frac)+u(near+1)*frac;
   if run==2, slope(j)=(4*u(end)-u(end-1))/(2*dx); end
 end
end
H=[16;32];
idx=1+round(H/dt);
G=(R(idx,3)-R(idx,1))/(2*db);
T=table(H,R(idx,2),G,slope(idx).','VariableNames',{'H','Rstatic','G','slope'});
end
