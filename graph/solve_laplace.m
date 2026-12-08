%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Body-fitted finite element solver for the electrostatic model
%
% Input:
% X,H,C : surface coordinates, height, and concentration column vectors.
% p     : physical parameters, contacts, domain bounds, and FEM resolution.
% Alternatively, solve_laplace(p) accepts xnodes, layers, Htop, eps_L,
% eps_G, AA, height(x), concentration(x), bottom(x),
% and optional top(x). Requires MATLAB PDE Toolbox R2025a or later.
%
% Output:
% Phi,TM,fem : surface potential, Maxwell stress, and native FEM solution.
% fem       : the sole output for the one-argument form.
%
% Use MATLAB PDE Toolbox to mesh the body-fitted geometry and solve
% the electric potential. Evaluate one-sided gradients and Maxwell stress.
% Transfer interface values to the surface grid in the four-argument form.
%
% div(eps*grad(phi)) = 0 in the liquid and gas.
% phi = bottom(x) at z = 0; 
% phi = top(x) at z = Htop (default zero).
% phi_x = 0 on the side walls.
% [phi] = 0; [eps*partial_n phi] = -AA*c(x) at the interface.
% The jump is gas minus liquid. The normal points from liquid to gas.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [Phi,TM,fem] = solve_laplace(X,H,C,p)

    if nargin == 1
        Phi = solve_potential(X);
        return;
    end

    %% Contact mesh and interface data
    xn=contact_mesh_nodes(p.xa,p.xb,p.X_left,p.X_right,p.fem_n, ...
        p.mesh_grading,~p.homogeneous_ele_flag);
    hp=pchip(X,H); cp=pchip(X,C);
    fp=struct('xnodes',xn,'layers',p.fem_layers,'Htop',p.Htop, ...
        'eps_L',p.eps_L,'eps_G',p.eps_G,'AA',p.AA, ...
        'height',@(x) supported_height(x,hp,p.xa,p.xb), ...
        'concentration',@(x) ppval(cp,x), ...
        'bottom',@(x) p.ubottom*ones(size(x)), ...
        'graded_columns',p.mesh_grading>1,'compute_energy',isfield(p,'energy_diagnostics') && p.energy_diagnostics);
    if ~p.homogeneous_ele_flag, fp.bottom=@(x) smooth_bottom_potential(x,p.voltage_delta,p.ubottom); end
    fem=solve_potential(fp);

    %% Interface potential and Maxwell stress
    tx=[fem.interface_vertices(:,1);fem.interface_xy(:,1)];
    tv=[fem.interface_vertex_trace;fem.trace];
    [tx,order]=sort(tx); 
    tv=tv(order);
    Phi=interp1(tx,tv,X,'linear');
    [sx,order]=sort(fem.interface_xy(:,1)); 
    st=fem.TM(order);
    
    TM=interp1(sx,st,X,'linear','extrap');
    TM([1,end])=TM([2,end-1]);

    assert(all(isfinite([Phi;TM])),'Nonfinite interface transfer.');

    fem.surface_x=X; 
    fem.surface_height=H; 
    fem.surface_concentration=C;
    fem.surface_potential=Phi; 
    fem.surface_TM=TM; 
    fem.time=p.tt;
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Supported interface height
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function h=supported_height(x,pp,a,b)
    h=zeros(size(x)); 
    wet=x>a & x<b;
    h(wet)=max(0,ppval(pp,x(wet)));
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Electric potential and Maxwell stress
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function result = solve_potential(p)

    %% Body-fitted geometry and toolbox mesh
    x=p.xnodes(:); 
    h=p.height(x); 
    h=h(:);
    assert(all(diff(x)>0) && all(h>=0 & h<p.Htop));
    [dl,interface_edges,bottom_edges,top_edges]=geometry_data(x,h,p.Htop);
    model=createpde(1);
    geometryFromEdges(model,@(varargin) geometry_edges(dl,p,varargin{:}));
    hmax=p.Htop/p.layers;
    generateMesh(model,'GeometricOrder','quadratic','Hmax',hmax, ...
        'Hmin',min(min(diff(x)),hmax)/2,'Hgrad',1.25);

    %% Dielectric coefficients and interface charge
    specifyCoefficients(model,'m',0,'d',0,'c',p.eps_L,'a',0,'f',0,'Face',1);
    specifyCoefficients(model,'m',0,'d',0,'c',p.eps_G,'a',0,'f',0,'Face',2);
    applyBoundaryCondition(model,'dirichlet','Edge',bottom_edges, ...
        'u',@(location,state) p.bottom(location.x),'Vectorized','on');
    top=@(x) zeros(size(x));
    if isfield(p,'top'), top=p.top; end
    applyBoundaryCondition(model,'dirichlet','Edge',top_edges, ...
        'u',@(location,state) top(location.x),'Vectorized','on');
    applyBoundaryCondition(model,'neumann','Edge',interface_edges, ...
        'q',0,'g',@(location,state) p.AA*p.concentration(location.x), ...
        'InternalBC',true,'Vectorized','on');

    %% Toolbox potential solve
    solution=solvepde(model);

    phi=solution.NodalSolution;
    matrices=assembleFEMatrices(model,'nullspace');
    reduced=matrices.B'*(phi-matrices.ud);
    residual=norm(matrices.Kc*reduced-matrices.Fc,inf);
    P=model.Mesh.Nodes'; 
    T6=model.Mesh.Elements';
    liquid=false(size(T6,1),1);
    liquid(findElements(model.Mesh,'region','Face',1))=true;
    T=T6(:,1:3); 
    nt=size(T,1);
    all_edges=[T(:,[1 2]);T(:,[2 3]);T(:,[3 1])];
    [edges,~,edge_ids]=unique(sort(all_edges,2),'rows');
    edge_ids=reshape(edge_ids,nt,3);
    midpoint_ids=zeros(size(edges,1),1);
    midpoint_ids(edge_ids(:))=reshape(T6(:,4:6),[],1);
    interface_nodes=findNodes(model.Mesh,'region','Edge',interface_edges);

    on_interface=false(size(P,1),1); 
    on_interface(interface_nodes)=true;
    selected=find(all(on_interface(edges),2));
    interface_xy=P(midpoint_ids(selected),:);
    trace=phi(midpoint_ids(selected));

    %% Phase-specific gradients and Maxwell stress
    ne=numel(selected); dn=zeros(ne,2); ds=dn; min_det=inf;
    locations=[.5 .5 0;0 .5 .5;.5 0 .5];
    for k=1:ne
        ed=selected(k);
        [adj,local_edge]=find(edge_ids==ed);
        assert(numel(adj)==2 && sum(liquid(adj))==1,'Invalid interface adjacency.');
        endpoints=P(edges(ed,:),:);
        tangent=endpoints(2,:)-endpoints(1,:);
        if tangent(1)<0, tangent=-tangent; end
        tangent=tangent/norm(tangent); normal=[-tangent(2),tangent(1)];
        for side=1:2
            e=adj(side); local=local_edge(side);
            [~,D]=shape(locations(local,:)); X=P(T6(e,:),:);
            jac=D*X; min_det=min(min_det,det(jac));
            assert(det(jac)>0,'Inverted toolbox triangle.');
            gradient=jac\(D*phi(T6(e,:)));
            phase=2-liquid(e);
            dn(k,phase)=normal*gradient; ds(k,phase)=tangent*gradient;
        end
    end

    % evaluate Maxwell Stress
    TM=.5*(p.eps_G*(dn(:,2).^2-ds(:,2).^2) ...
        -p.eps_L*(dn(:,1).^2-ds(:,1).^2));
    jump=p.eps_G*dn(:,2)-p.eps_L*dn(:,1);
    charge=p.AA*p.concentration(interface_xy(:,1));

    result=struct('points',P,'triangles',T6,'liquid',liquid,'phi',phi, ...
        'interface_xy',interface_xy,'trace',trace,'dn',dn,'ds',ds, ...
        'TM',TM,'jump_error',jump+charge,'tangent_error',ds(:,2)-ds(:,1), ...
        'residual',residual,'min_det',min_det,'p',p, ...
        'backend','MATLAB PDE Toolbox R2025a or later');

    % Fixed-voltage energy: -1/2 int eps |grad phi|^2 + int A*c*phi ds.
    % The unreduced toolbox stiffness matrix integrates the native P2 field.
    if isfield(p,'compute_energy') && p.compute_energy
        full_matrices=assembleFEMatrices(model);
        result.bulk_field_energy=0.5*(phi'*(full_matrices.K*phi));
        charge_energy=0;
        sq=[(1-sqrt(3/5))/2,0.5,(1+sqrt(3/5))/2];
        wq=[5/18,4/9,5/18];
        for k=1:numel(selected)
            ed=selected(k);
            ids=[edges(ed,:),midpoint_ids(ed)];
            for q=1:3
                u=sq(q);
                N=[(1-u)*(1-2*u),u*(2*u-1),4*u*(1-u)];
                dN=[4*u-3,4*u-1,4-8*u];
                xy=N*P(ids,:); dsdu=norm(dN*P(ids,:));
                charge_energy=charge_energy+wq(q)*dsdu ...
                    *p.AA*p.concentration(xy(1))*(N*phi(ids));
            end
        end
        result.charge_energy=charge_energy;
    end

    vertex_ids=unique(edges(selected,:));
    result.interface_vertices=P(vertex_ids,:);
    result.interface_vertex_trace=phi(vertex_ids);
    assert(all(isfinite(phi)) && all(isfinite(TM)));
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Two-phase geometry edges
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [dl,interface,bottom,top]=geometry_data(x,h,Htop)
    dl=zeros(8,0); bottom=[]; top=[];
    active=h(1:end-1)>0 | h(2:end)>0;
    assert(any(active),'No liquid/gas interface.');
    wet=find(active); a=x(wet(1)); b=x(wet(end)+1);
    breaks=unique([x(1);a;b;x(end);0]);
    breaks=breaks(breaks>=x(1) & breaks<=x(end));
    for i=1:numel(breaks)-1
        mid=(breaks(i)+breaks(i+1))/2;
        phase=2-(mid>a && mid<b);
        dl(:,end+1)=[2;breaks(i);breaks(i+1);0;0;phase;0;0];
        bottom(end+1)=size(dl,2);
    end
    levels=unique([0;h(end);Htop]);
    for i=1:numel(levels)-1
        phase=2-(levels(i+1)<=h(end));
        dl(:,end+1)=[2;x(end);x(end);levels(i);levels(i+1);phase;0;0];
    end
    dl(:,end+1)=[2;x(end);x(1);Htop;Htop;2;0;0]; top=size(dl,2);
    levels=flipud(unique([0;h(1);Htop]));
    for i=1:numel(levels)-1
        phase=2-(levels(i)<=h(1));
        dl(:,end+1)=[2;x(1);x(1);levels(i);levels(i+1);phase;0;0];
    end
    interface=[];
    for i=find(active)'
        dl(:,end+1)=[2;x(i);x(i+1);h(i);h(i+1);2;1;1];
        interface(end+1)=size(dl,2);
    end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Parametric boundary geometry
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [xx,yy]=geometry_edges(dl,p,bs,s)
    if nargin==2
        xx=size(dl,2); return;
    end
    if nargin==3
        xx=[zeros(1,numel(bs));ones(1,numel(bs));dl(6:7,bs)]; return;
    end
    if isscalar(bs), bs=repmat(bs,size(s)); end
    xx=(1-s).*reshape(dl(2,bs),size(s))+s.*reshape(dl(3,bs),size(s));
    yy=(1-s).*reshape(dl(4,bs),size(s))+s.*reshape(dl(5,bs),size(s));
    curved=reshape(dl(8,bs)==1,size(s));
    yy(curved)=p.height(xx(curved));
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Quadratic shape functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [N,D]=shape(l)
    l1=l(1); l2=l(2); l3=l(3);
    N=[l1*(2*l1-1),l2*(2*l2-1),l3*(2*l3-1), ...
        4*l1*l2,4*l2*l3,4*l3*l1];
    D=[-(4*l1-1),4*l2-1,0,4*(l1-l2),4*l3,-4*l3; ...
       -(4*l1-1),0,4*l3-1,-4*l2,4*l2,4*(l1-l3)];
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Contact mesh nodes
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function xn=contact_mesh_nodes(a,b,left,right,n,power,step_voltage)
    assert(a>left && b<right && a<b && power>=1);
    breaks=unique([left,a,(a+b)/2,b,right]);
    if step_voltage && left<0 && right>0, breaks=unique([breaks,0]); end
    if step_voltage && a<0 && b>0
        breaks=unique([left,a,0,b,right]);
    end
    xn=[]; dx=(b-a)/n;
    for k=1:numel(breaks)-1
        lo=breaks(k); hi=breaks(k+1); len=hi-lo;
        at_left=(lo==a || lo==b); at_right=(hi==a || hi==b);
        exponent=1;
        if at_left || at_right, exponent=power; end
        count=max(1,ceil(exponent*len/dx)); u=linspace(0,1,count+1);
        if at_left, v=u.^exponent;
        elseif at_right, v=1-(1-u).^exponent;
        else, v=u; end
        xx=lo+len*v; xx([1,end])=[lo hi];
        xn=[xn,xx(1:end-1)]; %#ok<AGROW>
    end
    xn=[xn,right]; assert(all(diff(xn)>0));
end
