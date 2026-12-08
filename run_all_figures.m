function run_all_figures(Tend)
% Run Figures 2-5; e.g. run_all_figures(0.002).
% Without Tend, use each figure's own default: Fig2=1, Fig3/Fig4=0.5.
% A supplied Tend overrides the end time for every simulation.
% Run simulation presented in manuscript Figures 2-5. 

    if nargin<1, Tend=[]; end
    if ~isempty(Tend)
        validateattributes(Tend,{'numeric'},{'real','scalar','finite','positive'});
    end
    root=fileparts(mfilename('fullpath'));
    run_simulation_script(fullfile(root,'graph'),'run_main.m',Tend);
end
