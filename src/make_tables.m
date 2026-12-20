function make_tables(root,out)
w=readtable(fullfile(root,'data','waveform','waveform.csv'));
assert(max(abs(w.W-w.cosineW-w.deltaW))<1e-12);
t1=w(:,{'Omega','H','W','cosineW','deltaW','errDeltaW'});
t1.budgetRoundedUp=ceil(t1.errDeltaW*1e7)/1e7;
writetable(t1,fullfile(out,'tableD1.csv'));
t=readtable(fullfile(root,'validation','moments','moments_components.csv'));
v=t(t.K==16384,:);assert(height(v)==1);
names=["constant";"Bi";"height-squared";"cube";"slope";"triangle";"raw partial sum"];
n=[v.N2_const;v.N2_Bi;v.N2_phi2;0;0;0;v.EN2];
m=[v.M2_const;v.M2_Bi;v.M2_phi2;v.M2_cube;v.M2_slope;v.M2_triangle;v.EM2];
assert(abs(sum(n(1:end-1))-n(end))<1e-12 && abs(sum(m(1:end-1))-m(end))<1e-12);
writetable(table(names,n,m,'VariableNames',{'term','ENhalfSquared','EMhalfSquared'}),fullfile(out,'tableD2.csv'));
fprintf('Reconstructed the four waveform rows and both seven-row columns of the moment table.\n');
end
