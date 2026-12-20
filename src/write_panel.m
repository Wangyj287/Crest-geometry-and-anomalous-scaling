function write_panel(dir,name,T,meta)
% CSV always contains every series that contributes mark coordinates. MAT also stores scalar annotations.
writetable(T,fullfile(dir,name+".csv"));save(fullfile(dir,name+".mat"),'T','meta');
end
