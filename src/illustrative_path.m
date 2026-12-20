function [whole,zoom,meta]=illustrative_path()
% Prespecified display rule selects a near-crest encounter missed at the next check.
D=.025; lambda=.15; b=.45; A=.55; y0=.30; P=2*pi/(lambda*64); N=2048; n=32*N;
dt=P/N; t=(0:n)'*dt; d=exp(-lambda*dt); v=sqrt(D*(-expm1(-2*lambda*dt))/lambda);
tide=A*cos(2*pi*t/P); bw=b+A-tide; checks=(1:N:n+1)'; ep=(2*pi^2*A/sqrt(2*D*P))^(-1/3);
for seed=1:5000
 stream=RandStream('mt19937ar','Seed',seed); y=[y0;filter(1,[1,-d],v*randn(stream,n,1),d*y0)];
 iw=find(y>=bw,1); jp=find(y(checks)>=b,1);
 if isempty(iw) || isempty(jp),continue;end
 next=1+ceil((iw-1)/N)*N; ip=checks(jp); lag=(next-iw)/N;
 if iw>N && lag>=.02 && lag<=.12 && ip>=next+N && ip<=next+3*N,break;end
end
assert(seed<5000); ic=1+floor((iw-1)/N)*N; iz=max(ic+1,iw-1);
tw=t(iz)+(t(iw)-t(iz))*(bw(iz)-y(iz))/((y(iw)-bw(iw))-(y(iz)-bw(iz)));
ip0=max(1,ic-floor(.08*N)); ip1=min(n+1,ip+ceil(.15*N)); ids=(ip0:ip1)';
full=table(t,y,bw,y+tide,repmat(b+A,n+1,1),mod((0:n)',N)==0,'VariableNames',{'t','Y','boundary','total','fixedThreshold','check'});
whole=full(ids,:); zoom=full(abs(t-t(next))<=.15*P,:);
zoom.minutes=60*(zoom.t-t(next));
meta=struct('seed',seed,'P',P,'lambda',lambda,'D',D,'A',A,'b',b,'y0',y0,'N',N,'eps',ep,'H',t(end),'tw',tw,'tp',t(ip),'tMiss',t(next),'Ymiss',y(next),'wp',b+A,'wTot',b+A,'pTot',y(ip)+A,'widthMin',60*P*ep^2,'yAtHit',interp1(t,y,tw),'waiting',t(ip)-tw);
end
