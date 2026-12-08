function test_ale_surface_transport()
% Transport-only algebraic checks. No PDE Toolbox or simulation is invoked.
    p=struct('N',17,'dx',1/16,'dt',0.1,'CS',1,'kT',1, ...
        'xi_tau',1,'AA',1,'DD',0.1);
    x=linspace(0,1,p.N)';
    weights=p.dx*ones(p.N,1); weights([1 end])=p.dx/2;
    C=0.4+0.05*sin(x); H=0.1*sin(pi*x); Phi=cos(x);
    rootg=sqrt(1+(0.1*pi*cos(pi*x)).^2);
    Vn=0.03*cos(x);
    transport.old_mass=weights.*(C+0.01).*rootg;
    transport.grid_velocity=0.02+0.03*x;
    [F,info]=ale_surface_transport_residual(C,H,Phi,Vn,p,rootg,transport);
    expected=(sum(weights.*C.*rootg)-sum(transport.old_mass))/p.dt;
    assert(abs(sum(weights.*F)-expected)<1e-11);
    assert(info.left_relative_flux==0 && info.right_relative_flux==0);

    % Rigidly translating flat surface, no diffusion: physical velocity
    % equals grid velocity. A constant concentration must be preserved.
    p.DD=0;
    C=0.4*ones(p.N,1); H=zeros(p.N,1); rootg=ones(p.N,1); Vn=H;
    speed=0.2;
    Phi=-p.xi_tau*speed*x/(p.AA*C(1));
    transport.old_mass=weights.*C;
    transport.grid_velocity=speed*ones(p.N,1);
    F=ale_surface_transport_residual(C,H,Phi,Vn,p,rootg,transport);
    assert(norm(F,inf)<1e-10);

    % Uniformly dilating flat interval: cell mass stays constant while
    % concentration changes inversely with length. This tests the dx factor
    % in Q, not just telescoping of interior fluxes.
    old_length=0.9; new_length=1.1;
    x=linspace(0,new_length,p.N)'; p.dx=new_length/(p.N-1);
    weights=p.dx*ones(p.N,1); weights([1 end])=p.dx/2;
    old_weights=old_length/new_length*weights;
    initial_c=0.4; C=initial_c*old_length/new_length*ones(p.N,1);
    alpha=(new_length-old_length)/(new_length*p.dt);
    transport.grid_velocity=alpha*x;
    transport.old_mass=old_weights*initial_c;
    Phi=-p.xi_tau*alpha*x.^2/(2*p.AA*C(1));
    [F,info]=ale_surface_transport_residual(C,H,Phi,Vn,p,rootg,transport);
    assert(norm(F,inf)<1e-10);
    assert(abs(info.mass_change)<1e-13);
    fprintf('PASS: telescoping mass balance, translation and interval dilation.\n');
end
