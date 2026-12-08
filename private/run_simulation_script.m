function run_simulation_script(folder,script_name,Tend)
% Isolate solver paths and the clear commands in original MATLAB scripts.
    previous_folder=pwd;
    previous_path=path;
    cleanup=onCleanup(@() restore_environment(previous_folder,previous_path));
    cd(folder);
    addpath(folder,'-begin');
    if nargin<3, Tend=[]; end
    execute_script(script_name,Tend);
end

function execute_script(script_name,Tend)
    driver_Tend=Tend; %#ok<NASGU>
    run(script_name);
end

function restore_environment(folder,search_path)
    cd(folder);
    path(search_path);
end
