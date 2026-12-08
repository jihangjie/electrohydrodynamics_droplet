%%%%%%%%%%%%%%%%%%%%%%%% 
% Numerical solver for the graph system in the paper
% Energetic variational formulation for 
% electrohydrodynamics of surfactant-laden droplets (2026)
% 
% by Hangjie Ji and Jian-Guo Liu
%
% 2026.6.5
%%%%%%%%%%%%%%%%%%%%%%%%

%%%%%%%%%%%%%%%%%%%%%%%%
% Input:
% param   : physical parameters and discretization overrides.
% out_dir : output folder (default: evolution_results beside this file).
%
% Output:
% run_result : parameters, snapshots, diagnostics, final FEM state,
%              last-step data, and output folder.
% Files      : MAT checkpoints, CSV diagnostics, out.dat, and out1.dat.
%
% Initialize the equilibrium profile and evolve the height, concentration,
% and contact points following the electrohydrodynamic graph system using 
% body-fitted grid for electrostatic problem.
%%%%%%%%%%%%%%%%%%%%%%%%

function run_result = graph_system_equilibriumIC(param,out_dir)

    if nargin<2, out_dir=fullfile(fileparts(mfilename('fullpath')),'evolution_results'); end
    if ~isfolder(out_dir), mkdir(out_dir); end
    param=system_param(param);
    param.transport_scheme='conservative_ALE_nodal_FV';
    param.folderName=out_dir;
    param.xa=-.5; 
    param.xb=.5; 
    param.tt=0;
    param.L=param.xb-param.xa; 
    param.dx=param.L/(param.N-1);
    if param.with_surfactant_flag == 1
        if ~isfield(param,'c_eq'), param.c_eq=.5; end
    else
        param.c_eq=0;
    end
    [H,C,param,equilibrium]=solve_equilibrium(param.VOL,param.c_eq,param);

    X=linspace(param.xa,param.xb,param.N)';
    save(fullfile(out_dir,'equilibrium_init.mat'),'H','C','X','param','equilibrium');
    mass0=trapz(X,C.*compute_g_from_H(H,param.dx));

    [Phi,TM,fem]=solve_laplace(X,H,C,param);
    Vtau=update_tangential_velocity(H,C,Phi,param);
    Vn=zeros(param.N,1);
    [xa_next,xb_next]=update_ctl(H,C,param);
    initial_contact_velocity=([xa_next;xb_next]-[param.xa;param.xb])/param.dt;
    [Vtau,Vn]=contact_endpoint_kinematics(H,Vtau,Vn,initial_contact_velocity,param);
    snapshots=make_snapshot(X,H,C,Phi,TM,Vtau,Vn,param);
    snapshots.forces=[]; % No IMEX height update or solved multiplier at t=0.
    save(fullfile(out_dir,'initial_fem.mat'),'fem','param','-v7.3');
    audit=audit_row(0,0,X,H,C,fem,param); 
    
    if param.energy_diagnostics
        energy=energy_diagnostic(X,H,C,fem,param,[]);
    end
    step=0;
    base_dt=param.dt;
    events=unique([0:param.output_interval:param.Tend,param.Tend]);
    for event=events(2:end)
        while param.tt<event
            step=step+1;
            next_time=min(param.tt+base_dt,event); param.dt=next_time-param.tt;
            oldX=X;
            old_weights=param.dx*ones(param.N,1);
            old_weights([1 end])=param.dx/2;
            transport.old_mass=old_weights.*C.*compute_g_from_H(H,param.dx);
            [xa,xb]=update_ctl(H,C,param);
            if xa<=param.X_left || xb>=param.X_right || xa>=xb
                error('graph_system_fem:ContactDomain','Contact points left the domain.');
            end
            Hold=interp_movingGrid(xa,xb,H,param);
            Cold=interp_movingGrid(xa,xb,C,param);
            if param.with_surfactant_flag
                check_concentration(Cold,param,'moving-grid remap');
            end
            param.xa=xa; 
            param.xb=xb; 
            param.L=xb-xa; 
            param.dx=param.L/(param.N-1);
            X=linspace(xa,xb,param.N)';
            transport.grid_velocity=(X-oldX)/param.dt;
            Phi_old=interp1(oldX,Phi,X,'linear','extrap');
            [stress_x,order]=sort(fem.interface_xy(:,1));
            
            TM_old=zeros(size(X));
            TM_old(2:end-1)=interp1(stress_x,fem.TM(order),X(2:end-1),'linear');
            if any(~isfinite(TM_old(2:end-1)))
                error('graph_system_fem:StressRemap', ...
                    'New interior nodes exceed resolved old interface; reduce dt or refine FEM.');
            end
            [H,lambda]=update_height(Hold,Cold,TM_old,param);
            if any(~isfinite(H)) || any(H(2:end-1)<=0) || any(H>=param.Htop)
                error('graph_system_fem:HeightBounds','Invalid height; reduce dt or inspect forcing.');
            end
            Vn=(H-Hold)./param.dt./compute_g_from_H(H,param.dx);
            [~,Vn]=contact_endpoint_kinematics(H,zeros(param.N,1),Vn, ...
                transport.grid_velocity([1 end]),param);
            if param.with_surfactant_flag
                C=update_concentration(H,Cold,Phi_old,Vn,param,transport);
            else
                C=zeros(param.N,1);
            end
            last_step=struct('Hold',Hold,'Cold',Cold,'Phi_old',Phi_old, ...
                'Vn',Vn,'dt',param.dt,'oldX',oldX,'newX',X, ...
                'TM_old',TM_old,'lambda',lambda,'transport',transport);
            forces=height_force_terms(Hold,H,Cold,TM_old,lambda,param);
            param.tt=next_time;
            [Phi,TM,fem]=solve_laplace(X,H,C,param);
            Vtau=update_tangential_velocity(H,C,Phi,param);
            [Vtau,Vn]=contact_endpoint_kinematics(H,Vtau,Vn, ...
                transport.grid_velocity([1 end]),param);
            if param.energy_diagnostics
                energy(end+1)=energy_diagnostic(X,H,C,fem,param,last_step); %#ok<AGROW>
            end
            audit(end+1,:)=audit_row(step,param.tt,X,H,C,fem,param); %#ok<AGROW>
            writematrix(audit,fullfile(out_dir,'audit_live.csv'));
        end
        snapshot=make_snapshot(X,H,C,Phi,TM,Vtau,Vn,param);
        snapshot.forces=forces;
        snapshots(end+1)=snapshot; %#ok<AGROW>
        fprintf('FEM evolution t=%.6g, xa=%.9g, xb=%.9g, mesh=%d, DOF=%d, mass drift=%+.4g%%\n', ...
            param.tt,param.xa,param.xb,step,size(fem.points,1), ...
            100*(audit(end,6)-mass0)/max(mass0,eps));
        save(fullfile(out_dir,'evolution.mat'),'snapshots','audit','param');
        if param.save_each_output_mesh
            save(fullfile(out_dir,sprintf('mesh_%06d.mat',step)),'fem','param','-v7.3');
        end
    end
    param.dt=base_dt; param.mesh_rebuilds=step+1;
    param.mass_initial=mass0; param.mass_final=audit(end,6);
    param.mass_relative_error=0;
    if mass0>0, param.mass_relative_error=(param.mass_final-mass0)/mass0; end
    audit_table=array2table(audit,'VariableNames',{'step','time','xa','xb','volume', ...
        'surface_mass','dofs','triangles','min_jacobian','electric_residual','core_jump_max','c_min','c_max','TM_interior_maxabs'});
    writetable(audit_table,fullfile(out_dir,'step_diagnostics.csv'));
    save(fullfile(out_dir,'final_fem.mat'),'fem','param','last_step','-v7.3');
    save(fullfile(out_dir,'evolution.mat'),'snapshots','audit','param');
    if abs(param.mass_relative_error)>1e-3
        warning('graph_system_fem:MassDrift', ...
            'Conservative ALE mass-balance error %.4g%%; inspect Newton convergence and diagnostics.',100*param.mass_relative_error);
    end
    run_result=struct('param',param,'snapshots',snapshots,'audit',audit_table, ...
        'final_fem',fem,'last_step',last_step,'out_dir',out_dir);
    if param.energy_diagnostics
        energy_table=struct2table(energy);
        writetable(energy_table,fullfile(out_dir,'energy_diagnostics.csv'));
        save(fullfile(out_dir,'energy_diagnostics.mat'),'energy_table');
        run_result.energy=energy_table;
    end
    write_outputs(run_result);
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Height force terms
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function f=height_force_terms(Hold,H,Cold,TM_old,lambda,p)
    rootg=compute_g_from_H(Hold,p.dx);
    curvature=zeros(size(H));
    curvature(2:end-1)=(H(3:end)-2*H(2:end-1)+H(1:end-2))/p.dx^2;
    capillary=gam_fun(Cold,p).*curvature./rootg.^2;
    maxwell=rootg.*TM_old; 
    constraint=lambda*rootg;
    rate=p.xi_n*(H-Hold)/p.dt;
    maxwell([1,end])=nan; 
    constraint([1,end])=nan; 
    rate([1,end])=nan;
    total=capillary+maxwell+constraint;
    residual=max(abs(total(2:end-1)-rate(2:end-1)));
    assert(residual<1e-7*max(1,max(abs(rate(2:end-1)))), ...
        'Saved height-force terms do not reproduce the height equation.');
    f=struct('capillary',capillary,'maxwell',maxwell,'constraint',constraint, ...
        'lambda',lambda,'sum',total,'height_rate',rate,'balance_residual',residual, ...
        'sqrt_g_used',rootg,'c_used',Cold,'TM_used',TM_old,'dt',p.dt);
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Output snapshot
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function s=make_snapshot(X,H,C,Phi,TM,Vtau,Vn,p)
    s=struct('time',p.tt,'x',X,'h',H,'c',C,'phi',Phi,'TM',TM, ...
        'Vtau',Vtau,'Vn',Vn);
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Step diagnostics
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function a=audit_row(step,time,X,H,C,fem,p)
    core=fem.interface_xy(:,1)>p.xa+.1*p.L & fem.interface_xy(:,1)<p.xb-.1*p.L;
    a=[step,time,p.xa,p.xb,trapz(X,H),trapz(X,C.*compute_g_from_H(H,p.dx)), ...
        size(fem.points,1),size(fem.triangles,1),fem.min_det,fem.residual, ...
        max(abs(fem.jump_error(core))),min(C),max(C),max(abs(fem.surface_TM(2:end-1)))];
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Update contact points
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [xa_new, xb_new] = update_ctl(H, C, param)
    xa = param.xa;
    xb = param.xb;
    dt = param.dt;
    N = param.N;
    dx = param.dx;
    dh1 = (-1.5*H(1)+2.0*H(2)-0.5*H(3))/dx;
    dhN = (0.5*H(N-2)-2.0*H(N-1)+1.5*H(N))/dx;

    g1 = sqrt(1+dh1^2);
    gN = sqrt(1+dhN^2);

    xa_new = xa + dt/param.zeta*(gam_fun(C(1),param)/g1 + param.gam_SL-param.gam_SG);
    xb_new = xb - dt/param.zeta*(gam_fun(C(N),param)/gN + param.gam_SL-param.gam_SG);

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Transfer to the moving grid
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function q = interp_movingGrid(xa_new, xb_new, qold, param)
    q = zeros(param.N,1);
    dx = param.dx;
    xa = param.xa;
    xb = param.xb;
    N = param.N;

    dx_new = (xb_new-xa_new)/(param.N-1);
    for i = 2:N-1
        q(i) = qold(i) + (qold(i+1)-qold(i-1))/(2*dx)*(xa_new-xa+ (i-1)*(dx_new-dx));
    end
    q(1) = qold(1) + (4*qold(2)-qold(3)-3*qold(1))/(2*dx)*(xa_new-xa); 
    q(N) = qold(N) + (-4*qold(N-1)+qold(N-2)+3*qold(N))/(2*dx)*(xb_new-xb);
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Update height
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [H, lamb] = update_height(Hold, C, TM, param)
    N = param.N;
    dx = param.dx;
    dt = param.dt;

    A = zeros(N+1, N+1);
    rhs = zeros(N+1, 1);

    % BC h = 0
    A(1,1) = 1; 
    
    % BC h = 0
    A(N,N) = 1; 
    
    % volume constraint
    A(N+1, 2:N-1) = 1.0;
    A(N+1, 1) = 0.5;
    A(N+1, N) = 0.5;
    
    rhs(N+1) = param.VOL / dx;

    
    % PDE centered at xi, i = 2, ... N-1
    for i = 2:N-1
        gi = sqrt(1+((Hold(i+1)-Hold(i-1))/(2.0*dx)).^2);
        gam_cc = gam_fun(C(i),param);
        alpha = gam_cc/dx/dx/gi/gi;
        A(i,i-1) = -alpha;
        A(i,i) = param.xi_n/dt + 2.0*alpha;
        A(i,i+1) = -alpha;
        A(i,N+1) = -gi;
        rhs(i) = param.xi_n/dt*Hold(i)+gi*TM(i);
    end
    
    H_lamb = A\rhs;
    H = H_lamb(1:N);
    lamb = H_lamb(N+1);

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Interior tangential velocity (endpoints use contact kinematics)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function Vtau = update_tangential_velocity(H, C, Phi, param)

    N = param.N;
    dx = param.dx;
    Vtau = zeros(N,1);
    if all(C == 0), return; end
    g = compute_g_from_H(H, dx);
    mu = mu_fun(C,param);

    for i = 2:N-1
        g_ihalfp = (g(i)+g(i+1))/2.0;
        g_ihalfm = (g(i)+g(i-1))/2.0;
        C_ihalfp = (C(i)+C(i+1))/2.0;
        C_ihalfm = (C(i)+C(i-1))/2.0;

        Vtau_ihalfp = -C_ihalfp/param.xi_tau/g_ihalfp * ...
            ((mu(i+1)-mu(i))/dx + param.AA*(Phi(i+1)-Phi(i))/dx);
        Vtau_ihalfm = -C_ihalfm/param.xi_tau/g_ihalfm * ...
            ((mu(i)-mu(i-1))/dx + param.AA*(Phi(i)-Phi(i-1))/dx);
        Vtau(i) = (Vtau_ihalfp+Vtau_ihalfm)/2.0;
    end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Implicit concentration solve
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function C = update_concentration(H, Cold, Phi, Vn, param, transport)

    N = param.N;
    maxIter = 60;
    tol = 1e-8;
    g = compute_g_from_H(H, param.dx);

    % Cold is an initial guess; old mass comes from the original grid.
    check_concentration(Cold,param,'moving-grid remap');
    C = Cold;
    lower = 0;
    upper = param.CS;

    for iter = 1:maxIter
        F = ale_surface_transport_residual(C,H,Phi,Vn,param,g,transport);
        fnorm = norm(F,inf);
        if isfinite(fnorm) && fnorm < tol
            return;
        end
        Jaco = zeros(N,N);
        for j = 1:N
            Cp = C;
            hFD = 1e-7*max(1,abs(C(j)));
            % Perturb toward the interior; never sample log outside (0,CS).
            if C(j) > param.CS/2
                hFD = -min(hFD,0.5*C(j));
            else
                hFD = min(hFD,0.5*(param.CS-C(j)));
            end
            Cp(j) = Cp(j)+hFD;
            Fp = ale_surface_transport_residual(Cp,H,Phi,Vn,param,g,transport);
            Jaco(:,j) = (Fp-F)/hFD;
        end
        dC = -Jaco\F;
        if ~isreal(dC) || any(~isfinite(dC))
            error('graph_system:NewtonDirection','Invalid Newton direction at t=%g.',param.tt);
        end
        % Fraction-to-boundary step followed by residual-decreasing backtracking.
        % Do not clip C: the accepted state must solve the original residual.
        step = 1;
        pos = dC > 0;
        neg = dC < 0;
        if any(pos)
            step = min(step,0.99*min((upper-C(pos))./dC(pos)));
        end
        if any(neg)
            step = min(step,0.99*min((lower-C(neg))./dC(neg)));
        end
        accepted = false;
        for backtrack = 1:50
            trial = C+step*dC;
            if all(trial > lower & trial < upper)
                Ft = ale_surface_transport_residual(trial,H,Phi,Vn,param,g,transport);
                trialnorm = norm(Ft,inf);
                if isreal(Ft) && isfinite(trialnorm) && ...
                        (trialnorm <= (1-1e-4*step)*fnorm || trialnorm < tol)
                    C = trial;
                    accepted = true;
                    break;
                end
            end
            step = step/2;
        end
        if ~accepted
            error('graph_system:NewtonLineSearch', ...
                'Concentration Newton line search failed at t=%g (residual=%g). Reduce dt.',param.tt,fnorm);
        end
    end
    F = ale_surface_transport_residual(C,H,Phi,Vn,param,g,transport);
    if ~isreal(F) || any(~isfinite(F)) || norm(F,inf) >= tol
        error('graph_system:NewtonConvergence', ...
            'Concentration solve failed at t=%g (residual=%g). Reduce dt.',param.tt,norm(F,inf));
    end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Concentration bounds
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function check_concentration(C,param,stage)
    if ~isreal(C) || any(~isfinite(C(:))) || any(C(:)<=0 | C(:)>=param.CS)
        error('graph_system:ConcentrationDomain', ...
            'Invalid concentration after %s at t=%g; require real 0<c<CS. Reduce dt.',stage,param.tt);
    end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Material endpoint kinematics
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [Vtau,Vn] = contact_endpoint_kinematics(H,Vtau,Vn,velocity,param)
    dx=param.dx;
    slope=[(-1.5*H(1)+2*H(2)-0.5*H(3))/dx; ...
        (1.5*H(end)-2*H(end-1)+0.5*H(end-2))/dx];
    metric=sqrt(1+slope.^2);
    Vtau([1 end])=velocity(:)./metric;
    Vn([1 end])=-velocity(:).*slope./metric;
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Surface tension
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function gam_cc = gam_fun(cc, param)

    gam0 = param.gam0;
    CS = param.CS;
    kT = param.kT;

    if ~isreal(cc) || any(~isfinite(cc(:))) || any(cc(:)<0 | cc(:)>=CS)
        error('graph_system:SurfaceTensionDomain','Surface tension requires real 0<=c<CS.');
    end

    gam_cc = gam0+CS*kT*log(1-cc/CS);
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Chemical potential
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function mu_cc = mu_fun(cc, param)
    CS = param.CS;
    kT = param.kT;

    check_concentration(cc,param,'chemical-potential evaluation');
    mu_cc = kT*log(cc./(CS-cc));

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Surface metric
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function g = compute_g_from_H(H, dx)

    N = length(H);
    g = zeros(N,1);

    for i = 2:N-1
        g(i) = sqrt(1 + ((H(i+1)-H(i-1))/(2.0*dx))^2);
    end

    g(1) = sqrt(1 + ((-1.5*H(1) + 2.0*H(2) - 0.5*H(3))/dx)^2);

    g(N) = sqrt(1 + ((0.5*H(N-2) - 2.0*H(N-1) + 1.5*H(N))/dx)^2);

end
