function plot_figD1(a,b,folder,source,s)
T=readtable(source,'TextType','string');
assert(isequal(T.kind,["16h";"32h";"pair"]));
marks={'o','s','^'}; colors=[s.blue;s.orange;s.green];
label={'16 h','32 h','Paired'};
for j=1:height(T)
    x=[1,2,3.2,3.9]+(j-2)*.066;
    y=[T.coarse_h(j),T.fine_h(j),T.predicted_h(j),T.new_h(j)]-T.reference_h(j);
    h(j)=plot(a,x([1,2,4]),y([1,2,4]),'-','Marker',marks{j},'Color',colors(j,:), ...
        'MarkerFaceColor',colors(j,:),'MarkerSize',4,'LineWidth',.9); %#ok<AGROW>
    errorbar(a,x(3),y(3),T.predicted_h(j)-T.lower_h(j),T.upper_h(j)-T.predicted_h(j), ...
        'Marker',marks{j},'LineStyle','none','MarkerFaceColor','white','Color',colors(j,:), ...
        'CapSize',5,'MarkerSize',4.4,'LineWidth',1);
end
yline(a,0,':','Color',s.gray);
set(a,'XTick',[1,2,3.2,3.9],'XTickLabel',{'Coarse','Fine','Forecast','New'},'XLim',[.7 4.25]);
ylim(a,[-.245 .022]);
ylabel(a,'Value minus Volterra reference (h)');title(a,'(a)  Held-out grid forecast','FontWeight','normal');
legend(a,h,label,'Location','southeast','Box','off','FontSize',7);
idx=1:3;
plot(b,idx-.065,abs(T.new_h-T.reference_h),'o','Color',s.black,'MarkerFaceColor','white','MarkerSize',5);
plot(b,idx+.065,T.combinedBudget_h,'s','Color',s.blue,'MarkerFaceColor',s.blue,'MarkerSize',5);
yline(b,T.target_h(1),'--','Color',s.orange);
set(b,'YScale','log','YLim',[.0013 .09],'YTick',[.002 .005 .01 .02 .05], ...
    'YTickLabel',{'0.002','0.005','0.01','0.02','0.05'},'XTick',idx,'XTickLabel',label,'XLim',[.65 3.35]);
ylabel(b,'Magnitude (h)');title(b,'(b)  Independent method comparison','FontWeight','normal');
lg=legend(b,{'Absolute method difference','Combined refinement budget','Resolution target'}, ...
    'Location','southoutside','FontSize',7,'Box','off');
lg.ItemTokenSize=[14 6];
meta=struct('observables',["R_w(16)","R_w(32)","L_R"],'rawMarkerFace',"filled", ...
    'forecastMarkerFace',"open",'target_h',T.target_h(1));
write_panel(folder,"figD1",T,meta)
end
