function e = energy_diagnostic(X,H,C,fem,p,last)
% energy measurement and step-consistent Rayleigh dissipation.
% F = int e(c) ds + (gam_SL-gam_SG)*(b-a)
%     - 1/2 int eps|grad phi|^2 dOmega + int A*c*phi ds.
% 2D quantities are per unit depth. Initial dissipation is undefined (NaN).
% D uses actual IMEX normal/contact speeds and the concentration residual's
% new C/geometry, lagged potential, face mobility and flux; 
    X=X(:); 
    H=H(:); 
    C=C(:); 
    dx=X(2)-X(1);
    hx=derivative(H,dx); 
    rootg=sqrt(1+hx.^2);
    density=p.gam0+p.kT*(xlogx(p.CS-C)+xlogx(C)-p.CS*log(p.CS));
    surface=trapz(X,density.*rootg);
    wetting=(p.gam_SL-p.gam_SG)*(X(end)-X(1));
    e=struct('time',p.tt,'F',surface+wetting-fem.bulk_field_energy+fem.charge_energy, ...
        'surface',surface,'wetting',wetting,'bulk_field',fem.bulk_field_energy, ...
        'charge',fem.charge_energy,'D_normal',nan,'D_tangent',nan, ...
        'D_diffusion',nan,'D_contact',nan,'D',nan,'dt',0, ...
        'mass',trapz(X,C.*rootg),'volume',trapz(X,H));
    if isempty(last), return; end
    e.dt=last.dt;
    e.D_normal=0.5*p.xi_n*trapz(X,last.Vn.^2.*rootg);
    va=(X(1)-last.oldX(1))/last.dt;
    vb=(X(end)-last.oldX(end))/last.dt;
    e.D_contact=0.5*p.zeta*(va^2+vb^2);
    e.D_tangent=0; e.D_diffusion=0;
    if p.with_surfactant_flag
        assert(all(C>0 & C<p.CS),'Dissipation requires 0<c<CS.');
        gf=0.5*(rootg(1:end-1)+rootg(2:end));
        cf=0.5*(C(1:end-1)+C(2:end));
        mu=p.kT*log(C./(p.CS-C));
        electrograd=diff(mu)/dx+p.AA*diff(last.Phi_old)/dx;
        vt=-cf./(p.xi_tau*gf).*electrograd;
        hf=0.5*(H(1:end-1)+H(2:end));
        mobility=hf.*p.DD/p.kT.*cf.*(p.CS-cf)/p.CS;
        flux=-(hf.*p.DD.*diff(C)/dx+p.AA*mobility.*diff(last.Phi_old)/dx)./gf;
        e.D_tangent=0.5*p.xi_tau*sum(vt.^2.*gf)*dx;
        assert(all(mobility>=0),'Negative diffusion mobility.');
        positive=mobility>0;
        assert(all(flux(~positive)==0),'Nonzero diffusive flux at zero mobility.');
        e.D_diffusion=0.5*sum(flux(positive).^2./mobility(positive).*gf(positive))*dx;
    end
    e.D=e.D_normal+e.D_tangent+e.D_diffusion+e.D_contact;
end

function v=xlogx(x)
    assert(all(x>=0),'Energy density outside Langmuir domain.');
    v=zeros(size(x)); positive=x>0; v(positive)=x(positive).*log(x(positive));
end

function d=derivative(v,dx)
    d=zeros(size(v)); d(2:end-1)=(v(3:end)-v(1:end-2))/(2*dx);
    d(1)=(-1.5*v(1)+2*v(2)-0.5*v(3))/dx;
    d(end)=(1.5*v(end)-2*v(end-1)+0.5*v(end-2))/dx;
end
