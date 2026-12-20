function plot_fig4(ax,bx,folder,arc,s)
W=readtable(fullfile(arc,'window_curve.csv'));Z=readtable(fullfile(arc,'zero_brackets.csv'));Z=Z(Z.margin==10,:);C=readtable(fullfile(arc,'cohorts.csv'));C=C(C.H1==16 & C.H2==32,:);
D=[.025,.04]; colors=[s.blue;s.orange];styles={'-','--'}; signs=["old hits","new hits","cell growth","net change"];
ta=table;tb=table;
for i=1:2
 v=W(W.D==D(i)&W.H>=12,:); co=colors(i,:); ix=(1:3:height(v))';
 % Retain both bracket endpoints and H=16,32 in the plotted polyline.
 z=Z(Z.D==D(i),:);ix=unique([ix;find(ismembertol(v.H,[16;32;z.left_h;z.right_h],1e-10))]);
 v=v(ix,:); fill(ax,[v.H;flipud(v.H)],[v.E-v.errE;flipud(v.E+v.errE)],.80+.20*co,'EdgeColor','none','HandleVisibility','off');
 h(i)=plot(ax,v.H,v.E,styles{i},'Color',co,'LineWidth',1.25); %#ok<AGROW>
 plot(ax,[z.left_h z.right_h],[0 0],'-|','Color',co,'LineWidth',2,'MarkerSize',6);
 text(ax,mean([z.left_h z.right_h])+.55*(i==2),-.014*(3-i),sprintf('%.2f-%.2f',z.left_h,z.right_h),'FontSize',6.8,'Color',co,'HorizontalAlignment','center','VerticalAlignment','top');
 v.bracketLeft=repmat(z.left_h,height(v),1);v.bracketRight=repmat(z.right_h,height(v),1);ta=[ta;v]; %#ok<AGROW>
 c=C(C.D==D(i),:); vals=[c.pre16_h;c.post16_h;-c.newCell_h;c.gainE_h];errs=[c.errPre16;c.errPost16;c.errCell;c.errE];
 sub=table(repmat(D(i),4,1),signs',vals,errs,'VariableNames',{'D','component','hours','proxy'});tb=[tb;sub]; %#ok<AGROW>
 positions=(1:4)'+(i-1.5)*.34;
 face=co;if i==2,face=.45+.55*co;end
 bars(i)=bar(bx,positions,vals,.31,'FaceColor',face,'EdgeColor',s.black,'LineWidth',.4); %#ok<AGROW>
 errorbar(bx,positions,vals,errs,'.','Color',s.black,'CapSize',4,'LineWidth',.7);
end
yline(ax,0,':','Color',s.black); yline(bx,0,':','Color',s.black);
xlim(ax,[12 32.6]);ylabel(ax,'External residual  E_H  (h)');xlabel(ax,'Observation horizon  H  (h)');
title(ax,'(a)  Volterra sign brackets','FontWeight','normal');title(bx,'(b)  Extending follow-up from 16 to 32 h','FontWeight','normal');
legend(ax,h,{'D = 0.025','D = 0.040'},'Box','off','Location','northwest','FontSize',7);
set(bx,'XTick',1:4,'XTickLabel',{'Old hits','New hits','-Cell','Net'});xlim(bx,[.5,4.5]);ylabel(bx,'Contribution to  \DeltaE  (h)');
legend(bx,bars,{'D = 0.025','D = 0.040'},'Location','southwest','Box','off','FontSize',7);
meta=struct('zeroCriterion','opposite signs each larger than 10 times its pointwise proxy','frequency',64,'phase',0,'splitHour',16);
write_panel(folder,"fig4a",ta,meta);write_panel(folder,"fig4b",tb,meta);
end
