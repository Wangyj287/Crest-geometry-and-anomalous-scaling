function report=make_figures(root,out,figRoot,preview)
data=fullfile(root,'data');
panels=fullfile(out,'panels');
if ~isfolder(panels),mkdir(panels);end
for ext=["png","pdf","fig"]
    folder=fullfile(figRoot,ext);
    if ~isfolder(folder),mkdir(folder);end
end
cellDir=fullfile(data,'cell');outer=fullfile(data,'ou');
m=readtable(fullfile(cellDir,'moments.csv'));
s=struct('blue',[.03 .34 .55],'orange',[.77 .29 .06],'green',[.05 .43 .30], ...
    'purple',[.45 .25 .57],'black',[.15 .16 .17],'gray',[.43 .45 .47]);
visibility='off';
if preview,visibility='on';end
rows=cell(5,1);glyphs=table;
for j=1:5
    if j<=2, dims=[9.4 11.2]; layout=[2 1];else,dims=[18.2 8.4];layout=[1 2];end
    if j==5,dims=[18.2 9.6];end
    f=figure('Visible',visibility,'Color','white','Units','centimeters','Position',[1 1 dims], ...
        'DefaultAxesFontName','Arial','DefaultAxesFontSize',8,'DefaultTextFontName','Arial', ...
        'DefaultTextFontSize',8,'DefaultLegendFontSize',7,'DefaultAxesLineWidth',.65,'DefaultLineLineWidth',1);
    lay=tiledlayout(f,layout(1),layout(2),'TileSpacing','compact','Padding','compact');
    ax=nexttile(lay);bx=nexttile(lay);hold(ax,'on');hold(bx,'on');
    switch j
        case 1,plot_fig1(ax,bx,panels,s);
        case 2,plot_fig2(ax,bx,panels,cellDir,m,s);
        case 3,plot_fig3(ax,bx,panels,fullfile(data,'waveform'),outer,m,s);
        case 4,plot_fig4(ax,bx,panels,outer,s);
        case 5,plot_figD1(ax,bx,panels,fullfile(data,'pde','grid_forecast.csv'),s);
    end
    set([ax bx],'Box','off','TickDir','out','Layer','top','Color','white');
    drawnow; stem="fig"+j;
    if j==5, stem="figD1"; end
    png=fullfile(figRoot,'png',stem+".png");pdf=fullfile(figRoot,'pdf',stem+".pdf");editable=fullfile(figRoot,'fig',stem+".fig");
    options={'Units','centimeters','Width',dims(1),'Height',dims(2),'Padding','figure','BackgroundColor','white'};
    exportgraphics(f,png,'Resolution',600,options{:});
    exportgraphics(f,pdf,'ContentType','vector',options{:});savefig(f,editable);
    sz=imfinfo(png);dpi=2.54*[sz.Width,sz.Height]./dims;
    file=fopen(pdf,'r');pdfText=char(fread(file,Inf,'*uint8')');fclose(file);
    assert(startsWith(pdfText,'%PDF')&&isempty(regexp(pdfText,'/Subtype\s*/Image\b','once')));
    gf=openfig(editable,'invisible'); axesCount=numel(findall(gf,'Type','axes'));
    if j==2 || j==3
        if j==2,expected=["o","+"];else,expected=["o","square","^","x","+"];end
        axStored=findall(gf,'Type','axes');
        for axisID=1:numel(axStored)
            objs=findobj(axStored(axisID),'Type','errorbar');
            actual=string({objs.Marker});
            assert(isequal(sort(actual),sort(expected)));
            for k=1:numel(objs)
                assert(isequal(size(objs(k).YData),size(objs(k).YPositiveDelta)));
                row=table(stem,string(axStored(axisID).Title.String),string(objs(k).Marker), ...
                    numel(objs(k).XData),min(objs(k).YData),max(objs(k).YData), ...
                    'VariableNames',{'figure','panel','marker','pointCount','minY','maxY'});
                glyphs=[glyphs;row]; %#ok<AGROW>
            end
        end
    end
    close(gf);
    assert(axesCount==2 && all(abs(dpi-600)<2));
    rows{j}=table(stem,dims(1),dims(2),sz.Width,sz.Height,axesCount,true, ...
        'VariableNames',{'figure','width_cm','height_cm','pixelWidth','pixelHeight','axes','vectorPDF'});
    if ~preview,close(f);end
end
report=vertcat(rows{:});writetable(report,fullfile(out,'figure_checks.csv'));
writetable(glyphs,fullfile(out,'marker_checks.csv'));
end
