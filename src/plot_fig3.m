function plot_fig3(ax,bx,folder,dst,ouDir,m,s)
raw=readtable(fullfile(ouDir,'frequency.csv'),'TextType','string');
w=readtable(fullfile(dst,'waveform.csv')); series=["D=.025, 16 h","D=.025, 32 h","D=.040, 32 h","Quarter-cycle, 32 h","Modified, 32 h"];
C=[s.blue;s.orange;s.green;s.purple;s.black]; markers={'o','s','^','x','+'};styles={'-','--','-.',':','none'};rows=table;
for j=1:5
 if j<5
  if j==1,ids=raw.family=="base"&raw.H==16;
  elseif j==2,ids=raw.family=="base"&raw.H==32;
  elseif j==3,ids=raw.family=="second_D"&raw.H==32;
  else,ids=raw.family=="phase"&raw.phi==.25&raw.H==32; end
  v=sortrows(raw(ids,:),'Omega'); ep=(2*pi^2*v.a).^(-1/3); denom=v.GL2./ep;
  nW=v.W./denom; eW=(v.errW+abs(v.W).*v.errG./v.G)./denom;
  nE=v.normalizedE;eE=v.errE./v.GL2+abs(nE).*v.errG./v.G;
  sub=table(v.Omega,v.H,v.D,v.phi,ep,nW,eW,nE,eE,v.Ccell./denom,'VariableNames',{'Omega','H','D','phase','epsilon','normW','errW','normE','errE','Ca'});
 else
  v=w(w.H==32,:);sub=table(v.Omega,v.H,v.D,v.phi,v.epsilon,v.normW,v.errNormW,v.normE,v.errNormE,v.Ca,'VariableNames',rows.Properties.VariableNames(1:10));
 end
 sub.series=repmat(series(j),height(sub),1);rows=[rows;sub]; %#ok<AGROW>
 args={'Marker',markers{j},'LineStyle',styles{j},'Color',C(j,:),'MarkerSize',4.8+1.7*(j>=4),'LineWidth',.85,'CapSize',3};
 h(j)=errorbar(ax,sub.epsilon,sub.normW,sub.errW,args{:}); %#ok<AGROW>
 errorbar(bx,sub.Omega,sub.normE,sub.errE,args{:});
end
u=rows(rows.series==series(1),:); [~,ix]=sort(u.epsilon);hc=plot(ax,u.epsilon(ix),u.Ca(ix),'k:','LineWidth',1.15);
xmin=min(rows.epsilon)-.008;xmax=max(rows.epsilon)+.008;x=linspace(xmin,xmax,70)';
hp=plot(ax,x,m.m+m.kappa*x,'-','Color',[.50 .50 .50],'LineWidth',1);
xlim(ax,[xmin xmax]);ylim(ax,[.59,.815]);set(bx,'XScale','log','XTick',[32 64 128 256 512],'XTickLabel',{'32','64','128','256','512'});xlim(bx,[27 620]);yline(bx,0,':','Color',s.black);
xlabel(ax,'Crest scale  \epsilon');xlabel(bx,'Frequency ratio  \Omega');
ylabel(ax,'W_H / (G_H L_1)');ylabel(bx,'E_H / (G_H L_2)');
title(ax,'(a)  Normalized protocol delay','FontWeight','normal');title(bx,'(b)  External residual','FontWeight','normal');
ln=legend(ax,[hc,hp],{'Finite-a cell, D=.025','m + \kappa\epsilon'},'Box','off','FontSize',7,'Location','southwest');ln.ItemTokenSize=[14,8];
for j=1:5,k(j)=plot(bx,nan,nan,'Marker',markers{j},'Color',C(j,:),'LineStyle',styles{j},'MarkerSize',5);end %#ok<AGROW>
ln=legend(bx,k,series,'Box','off','FontSize',6.8,'Location','southeast','NumColumns',2);ln.ItemTokenSize=[12,8];
cols={'series','Omega','H','D','phase','epsilon'};ta=rows(:,cols);ta.ordinate=rows.normW;ta.proxy=rows.errW;
tc=ta(ta.series==series(1),:);tc.series(:)="finite-a cell";tc.ordinate=u.Ca;qi=raw.family=="base" & raw.H==16;refs=sortrows(raw(qi,:),'Omega');tc.proxy=refs.errRho./tc.epsilon;
th=tc(ones(numel(x),1),:);th.series(:)="two terms";th{:,2:5}=nan(numel(x),4);th.epsilon=x;th.ordinate=m.m+m.kappa*x;th.proxy=m.errM+m.errKappa*x;
write_panel(folder,"fig3a",[ta;tc;th],table2struct(m));tb=rows(:,cols);tb.ordinate=rows.normE;tb.proxy=rows.errE;write_panel(folder,"fig3b",tb,table2struct(m));
end
