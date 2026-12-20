function plot_fig1(ax,bx,folder,s)
[t,z,m]=illustrative_path(); write_panel(folder,"fig1a",t,m);write_panel(folder,"fig1b",z,m);
xt=[t.t(1),t.t(end)]; ck=t.check; h1=plot(ax,t.t,t.total,'Color',s.blue,'LineWidth',.72);
h2=plot(ax,xt,[m.wp,m.wp],'--','Color',s.black); h3=plot(ax,t.t(ck),t.total(ck),'o','Color',s.black,'MarkerFaceColor','w','MarkerSize',4);
plot(ax,m.tw,m.wTot,'d','Color',s.orange,'MarkerFaceColor',s.orange,'MarkerSize',4,'HandleVisibility','off');
plot(ax,m.tp,m.pTot,'s','Color',s.green,'MarkerFaceColor',s.green,'MarkerSize',5.6,'HandleVisibility','off');
yr=ylim(ax); yl=[yr(1)-.18,max(yr(2),m.pTot+.23)];ylim(ax,yl); ybar=yl(1)+.09*diff(yl);
plot(ax,[m.tw m.tp],[ybar ybar],'-|','Color',s.black,'MarkerSize',4);
text(ax,(m.tw+m.tp)/2,ybar+.045*diff(yl),sprintf('extra wait %.2f h',m.waiting),'HorizontalAlignment','center','FontSize',7);
text(ax,m.tw,m.wp+.075,'\tau_w','Color',s.orange,'HorizontalAlignment','right','VerticalAlignment','bottom');
text(ax,m.tp,m.pTot+.075,'\tau_p','Color',s.green,'HorizontalAlignment','center','VerticalAlignment','bottom');
xlim(ax,xt);ylabel(ax,'Total water level (m)');xlabel(ax,'Time (h)');title(ax,'(a)  Illustrative OU realization','FontWeight','normal','HorizontalAlignment','center');
legend(ax,[h1,h2,h3],{'Water level','1.00 m threshold','Crest reading'},'Location','southoutside','NumColumns',3,'Box','off','FontSize',7);
h1=plot(bx,z.minutes,z.Y,'Color',s.blue,'LineWidth',.8);h2=plot(bx,z.minutes,z.boundary,'--','Color',s.black,'LineWidth',1.05);
plot(bx,60*(m.tw-m.tMiss),m.yAtHit,'d','Color',s.orange,'MarkerFaceColor',s.orange,'MarkerSize',4);
plot(bx,0,m.Ymiss,'o','Color',s.black,'MarkerFaceColor','w','MarkerSize',5);
xline(bx,0,':','Color',s.gray); xlim(bx,[z.minutes(1) z.minutes(end)]);
yr=ylim(bx); yl=[yr(1)-.045 yr(2)];ylim(bx,yl); ybar=yl(1)+.11*diff(yl);
plot(bx,[-m.widthMin/2 m.widthMin/2],[ybar ybar],'-|','Color',s.black,'MarkerSize',4);
text(bx,0,ybar+.025*diff(yl),'P\epsilon^2','HorizontalAlignment','center','VerticalAlignment','bottom','FontSize',7);
ylabel(bx,'Residual level (m)');xlabel(bx,'Time from missed crest (min)');title(bx,'(b)  Same encounter near the crest','FontWeight','normal');
ll=legend(bx,[h1 h2],{'OU residual','Moving boundary'},'Location','north','Box','off','FontSize',6.8);ll.ItemTokenSize=[12 8];
end
