function run_study(task,preview)
%RUN_STUDY Reproduce the figures, tables and numerical comparisons.
%   run_study                 Tables, consistency checks and five figures.
%   run_study('check')        Tables and comparisons, without plotting.
%   run_study('figures',true) Rebuild figures and leave windows open.
%   run_study('solvers')      Solve selected Brownian, OU and PDE examples.
%   run_study('bounds')       Rational tail estimates (Symbolic Math Toolbox).
arguments
    task (1,1) string {mustBeMember(task,["all","check","figures","solvers","bounds"])} = "all"
    preview (1,1) logical = false
end
root = fileparts(mfilename('fullpath'));
out = fullfile(root,'output');
if ~isfolder(out), mkdir(out); end
savedPath = path;
restore = onCleanup(@() path(savedPath));
addpath(fullfile(root,'src'),fullfile(root,'src','solvers'));
if any(task==["all","check"])
    make_tables(root,out);
    check_results(root,out);
end
if any(task==["all","figures"])
    make_figures(root,out,fullfile(out,'figures'),preview);
    fprintf('Figures 1-4 and D.1 written to output/figures.\n');
end
if task=="solvers"
    check_solvers(root,out);
end
if task=="bounds"
    if isempty(which('sym'))
        error('monitoring:symbolic','The exact rational calculation requires Symbolic Math Toolbox.');
    end
    moment_bounds(out);
end
end
