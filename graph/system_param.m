%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% System parameters
%
% Input:
% p : structure containing parameter overrides.
%
% Output:
% p : completed parameter structure.
%
% Functionality:
% Fill missing physical and numerical parameters with defaults and
% check the discretization bounds.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function p=system_param(p)

    d=struct('N',200,'fem_n',64,'fem_layers',32,'dt',.001,'Tend',1, ...
        'output_interval',.01,'Htop',1,'X_left',-1,'X_right',1, ...
        'xi_n',1,'xi_tau',1,'zeta',1,'gam_SL',.4,'gam_SG',.8, ...
        'eps_L',5,'eps_G',1,'gam0',2,'CS',1,'kT',1,'DD',.1,'ubottom',2, ...
        'energy_diagnostics',false,'voltage_delta',.05,'AA',1,'homogeneous_ele_flag',1,'with_surfactant_flag',1, ...
        'save_each_output_mesh',false,'mesh_grading',2,'VOL',.25);
    names=fieldnames(d);
    for j=1:numel(names)
        if ~isfield(p,names{j}), p.(names{j})=d.(names{j}); end
    end
    assert(isscalar(p.voltage_delta) && isreal(p.voltage_delta) ...
        && isfinite(p.voltage_delta) && p.voltage_delta>0, ...
        'voltage_delta must be a finite positive scalar.');
    assert(p.N>=5 && p.fem_n>=8 && p.fem_layers>=2 && p.dt>0 ...
        && p.Tend>0 && p.output_interval>0,'Invalid discretization parameters.');
end
