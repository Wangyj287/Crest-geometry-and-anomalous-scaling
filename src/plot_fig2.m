function plot_fig2(ax,bx,folder,archive,m,s)
g=readtable(fullfile(archive,'intercepts.csv'),'TextType','string');
x=linspace(0,.123,121)'; pred=m.m+m.kappa*x; nanv=nan(size(x));
points=table(g.shape,g.a,g.epsilon,g.Ca,g.errC,'VariableNames',{'series','a','epsilon','ordinate','proxy'});
line1=table(repmat("theory",size(x)),nanv,x,pred,repmat(m.errM,size(x))+m.errKappa*x,'VariableNames',points.Properties.VariableNames);
meta=table2struct(m);write_panel(folder,"fig2a",[points;line1],meta);
points.ordinate=g.kappaA; points.proxy=g.errKappaA;line1.ordinate(:)=m.kappa;line1.proxy(:)=m.errKappa;
write_panel(folder,"fig2b",[points;line1],meta);
h0=plot(ax,x,pred,'--','Color',s.black);
yline(bx,m.kappa,'--','Color',s.black);
shapes=["cosine","curvature_matched"]; colors=[s.blue;s.orange]; marks={'o','+'};
for j=1:2
 ids=g.shape==shapes(j); args={'Marker',marks{j},'LineStyle','none','Color',colors(j,:),'MarkerSize',5-j/3,'LineWidth',.8,'CapSize',3};
 errorbar(ax,g.epsilon(ids),g.Ca(ids),g.errC(ids),args{:});
 h(j)=plot(ax,nan,nan,'Marker',marks{j},'LineStyle','none','Color',colors(j,:), ...
     'MarkerSize',5,'LineWidth',1); %#ok<AGROW>
 errorbar(bx,g.epsilon(ids),g.kappaA(ids),g.errKappaA(ids),args{:});
end
xlim(ax,[0,.123]);xlim(bx,[0,.123]);xlabel(ax,'Crest scale  \epsilon');xlabel(bx,'Crest scale  \epsilon');
ylabel(ax,'C_a = (\beta_S - \rho)/\epsilon');ylabel(bx,'(C_a - m)/\epsilon');
title(ax,'(a)  Far-field cell displacement','FontWeight','normal');
title(bx,'(b)  Finite-amplitude correction','FontWeight','normal');
legend(ax,[h(1),h(2),h0],{'Sinusoid','Matched curvature','m + \kappa\epsilon'},'Location','southwest','Box','off','FontSize',7);
text(bx,.008,m.kappa-.00008,'\kappa','Color',s.black,'VerticalAlignment','top');
end
