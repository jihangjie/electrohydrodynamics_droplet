function [F,info] = ale_surface_transport_residual(C,H,Phi,Vn,p,rootg,transport)
% Conservative nodal control volumes on the moving interval.
% Q_i = dx*weight_i*c_i*sqrt(g_i), weight=[1/2,1,...,1,1/2].
% Interior relative flux: c_up*(Vtau-Vn*h_x-w*sqrt(g)) + J.
% At the contact faces, enforce J=0 and zero relative advective flux using
% contact kinematics. Endpoint concentrations have half-cell mass balances,
% not extra pointwise concentration/chemical-potential boundary equations.
% transport.old_mass is the ORIGINAL old-grid cell mass, never Taylor-remapped.
    N=p.N; dx=p.dx; dt=p.dt;
    weights=dx*ones(N,1); weights([1 end])=dx/2;
    cf=0.5*(C(1:end-1)+C(2:end));
    gf=0.5*(rootg(1:end-1)+rootg(2:end));
    wf=0.5*(transport.grid_velocity(1:end-1)+transport.grid_velocity(2:end));
    vnf=0.5*(Vn(1:end-1)+Vn(2:end));
    hxf=diff(H)/dx;
    mu=p.kT*log(C./(p.CS-C));
    chemical_gradient=diff(mu)/dx+p.AA*diff(Phi)/dx;
    vt=-cf./(p.xi_tau*gf).*chemical_gradient;
    hf=0.5*(H(1:end-1)+H(2:end));
    mobility=hf.*p.DD/p.kT.*cf.*(p.CS-cf)/p.CS;
    J=-(hf.*p.DD.*diff(C)/dx+p.AA*mobility.*diff(Phi)/dx)./gf;
    relative_speed=vt-vnf.*hxf-wf.*gf;
    upwind=C(1:end-1);
    negative=relative_speed<0;
    right=C(2:end); upwind(negative)=right(negative);
    flux=zeros(N+1,1);
    flux(2:N)=upwind.*relative_speed+J;
    new_mass=weights.*C.*rootg;
    F=((new_mass-transport.old_mass)/dt+diff(flux))./weights;
    if nargout>1
        info=struct('old_mass',sum(transport.old_mass),'new_mass',sum(new_mass), ...
            'left_relative_flux',flux(1),'right_relative_flux',flux(end), ...
            'weighted_residual',sum(weights.*F), ...
            'mass_change',sum(new_mass)-sum(transport.old_mass));
    end
end
