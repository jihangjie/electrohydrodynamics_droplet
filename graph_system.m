%%%%%%%%%%%%%%%%%%%%%%%% 
% Numerical solver for the graph system in the paper
% Energetic variational formulation for 
% electrohydrodynamics of surfactant-laden droplets (2026)
% 
% by Hangjie Ji and Jian-Guo Liu
%
% 2026.6.5
%%%%%%%%%%%%%%%%%%%%%%%%

% geometry parameters
param.N = 200; 
param.Ny = 200; 

param.xa = -0.5;
param.xb = 0.5;
param.L = param.xb - param.xa;
param.dx = param.L/(param.N-1);

% [X_left, X_right] x [0, Htop] is the 2D domain for the Laplace solver
param.Htop = 1; 
param.X_left = -1;
param.X_right = 1;

param.i_plot = 0;

param.tt = 0;
param.dt = 0.001;
Tend = 1;
tnext = 0;
dtnext = 0.01;

flag_plot = 0; % 1 for plotting while simulating

%% system parameters
param.xi_n = 1.0;
param.xi_tau = 1.0; 
param.zeta = 2.0; 
param.gam_SL = 0.1;
param.gam_SG = 0.8;

param.eps_L = 5;
param.eps_G = 1;

param.gam0 = 2.0; %surface tension without surfactant
param.CS = 1.0; % saturated surfactant concentration
param.kT = 1.0; % K*T

param.DD = 0.1;%diffusion coefficient for surfactant diffusion

param.ubottom = 1.0; % imposed substrate potential

X = linspace(param.xa,param.xb,param.N)';

% initial data for surfactant concentration c and height function h

H = -2.0*(X-param.xa).*(X-param.xb);

if(param.with_surfactant_flag == 1)
    C = 0.5 * ones(param.N, 1);
else
    C = zeros(param.N, 1);
end


Hold = H;
Cold = C;

% set VOL constraint
param.VOL = trapz(H)*param.dx;

%% Solve two-phase Laplace equation

% define hvec and cvec, and u_bottom from H, C, Phi; 
Nleft = ceil((param.xa - param.X_left)/param.dx);
Nright = ceil((param.X_right - param.xb)/param.dx);

param.NN = Nleft + param.N + Nright;

hvec = zeros(param.NN,1);
Cvec = zeros(param.NN,1);

hvec(Nleft+1:Nleft+param.N) = H;
Cvec(Nleft+1:Nleft+param.N) = C;

phi_bottom = define_phi_bottom(param);

% Solves laplace equation
[U,x,z,u_interface,TM_entire] = solve_laplace(hvec,Cvec,phi_bottom,param);

save(init_ele_out,'param','U','hvec');

% obtain electric potential and Maxwell tensor at the drop interface
Phi = u_interface(Nleft+1: Nleft+param.N);
TM = TM_entire(Nleft+1: Nleft+param.N);

% update V_tau and V_n;
[Vtau, Vn] = update_V(Hold, H, Cold, Phi, param);
param = output0(H, C, Phi, Vtau, Vn, param);
tnext = tnext + dtnext;

%% start evolution
while (param.tt < Tend)

    xa_old = param.xa;
    xb_old = param.xb;

    % moving grid
    [xa_new, xb_new] = update_ctl(Hold, Cold, param);

    % remap variables to the updated moving grids
    Hnew = interp_movingGrid(xa_new, xb_new, Hold, param);
    Cnew = interp_movingGrid(xa_new, xb_new, Cold, param);

    Hold = Hnew; % update H and C;
    Cold = Cnew;

    % update new grid
    param.xa = xa_new;
    param.xb = xb_new;
    param.dx = (param.xb-param.xa)/(param.N-1);

    X = linspace(param.xa,param.xb,param.N)';
    
    %% Solve two-phase Laplace equation
    
    % define hvec and cvec, and u_bottom from H, C, Phi; 
    
    Nleft = ceil((param.xa - param.X_left)/param.dx);
    Nright = ceil((param.X_right - param.xb)/param.dx);
    
    param.NN = Nleft + param.N + Nright;
        
    hvec = zeros(param.NN,1);
    Cvec = zeros(param.NN,1);
    
    hvec(Nleft+1:Nleft+param.N) = Hold;
    Cvec(Nleft+1:Nleft+param.N) = Cold;
    
    phi_bottom = define_phi_bottom(param);
    
    [U,x,z,u_interface,TM_entire] = solve_laplace(hvec,Cvec,phi_bottom,param);
    
    % obtain electric potential and Maxwell tensor at the drop interface
    Phi = u_interface(Nleft+1: Nleft+param.N);
    TM = TM_entire(Nleft+1: Nleft+param.N);

    % update height h
    [H, lamb] = update_height(Hold, Cold, TM, param);

    % update V_tau and V_n;
    [Vtau, Vn] = update_V(Hold, H, Cold, Phi, param);

    % update surfactant concentration C;
    if (param.with_surfactant_flag == 1)
        C = update_concentration(Hold, H, Cold, Phi, Vn, param);
    else
        C = Cold;
    end


    param.tt = param.tt + param.dt;

    if (param.tt > tnext)
        
        if(flag_plot)

            %% visualization
            figure(100);
            plot(X, H, 'k-', 'linewidth',1);
            hold on;
            xlabel('position x')  % add xlabel here
            ylabel('height h')  % add ylabel here
            xlim([-1,1]);
            ylim([-0.02,0.8]);
            axis equal;
            set(gca,'fontsi',25)   % set the fontsize for the whole plot
            set(gcf,'color','w')   % set background color for the figure
    
    
            figure(2)
            plot(X, C, 'b-','linewidth',1);
            hold on;
            xlabel('position x')  % add xlabel here
            ylabel('concentration C')  % add ylabel here
            xlim([param.X_left,param.X_right]);
            ylim([-0.1,0.8]);
            set(gca,'fontsi',25)   % set the fontsize for the whole plot
            set(gcf,'color','w')   % set background color for the figure
    
    
            figure(3)
            plot(X, Vtau, 'r-','linewidth',1);
            hold on;
            xlabel('position x')  % add xlabel here
            ylabel('Vtau')  % add ylabel here
            xlim([param.X_left,param.X_right]);
            ylim([-1,5]);
            set(gca,'fontsi',25)   % set the fontsize for the whole plot
            set(gcf,'color','w')   % set background color for the figure
    
            figure(4)
            plot(X, Vn, 'r-','linewidth',1);
            hold on;
            xlabel('position x')  % add xlabel here
            ylabel('Vn')  % add ylabel here
            xlim([param.X_left,param.X_right]);
            ylim([-5,5]);
            set(gca,'fontsi',25)   % set the fontsize for the whole plot
            set(gcf,'color','w')   % set background color for the figure
            
    
            %% Plot electric field
    
            x = (0:param.NN-1)*param.dx + param.X_left;
            z = linspace(0,param.Htop,param.Ny);
        
            [XX,ZZ] = meshgrid(x,z);
    
            figure(101);
            contourf(XX,ZZ,U,30,'LineColor','none');
            hold on;
            plot(x,hvec,'k','LineWidth',2);
            colorbar;
            xlabel('x');
            ylabel('z');
            title('electric field \Phi');
            axis equal tight;
        end
    
        % output to data file
        param = output0(H, C, Phi, Vtau, Vn, param);
        tnext = tnext + dtnext;
    end

    output1(H, C, param);

    Hold = H;
    Cold = C;

    save(final_ele_out,'param','U','hvec');

end

% update the contact line locations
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

% interpolate quantity qold from the old grid [xa,xb] to new grid [xa_new, xb_new]
% q_new = q_old + h_x(old)*(x_new - x_old)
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

% update the height function H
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
        rhs(i) = param.xi_n/dt*Hold(i)-gi*TM(i);
    end
    
    H_lamb = A\rhs;
    H = H_lamb(1:N);
    lamb = H_lamb(N+1);

end

% update v_tau and v_n
function [Vtau, Vn] = update_V(Hold, H, Cold, Phi, param)

    Vtau = zeros(param.N,1);
    Vn = zeros(param.N,1);

    N = param.N;

    dx = param.dx;

    % g = sqrt(1+H_x^2)
    gold = compute_g_from_H(Hold, dx);
    g = compute_g_from_H(H, dx);

    for i = 2:param.N-1
        gold_ihalfp = (gold(i)+gold(i+1))/2.0;
        gold_ihalfm = (gold(i)+gold(i-1))/2.0;

        Cold_ihalfp = (Cold(i)+Cold(i+1))/2.0;
        Cold_ihalfm = (Cold(i)+Cold(i-1))/2.0;
    
        Vtau_ihalfp = -Cold_ihalfp/param.xi_tau/gold_ihalfp *...
                ((mu_fun(Cold(i+1),param)-mu_fun(Cold(i),param))/(param.dx) + param.AA*(Phi(i+1)-Phi(i))/(param.dx));
    
        Vtau_ihalfm = -Cold_ihalfm/param.xi_tau/gold_ihalfm *...
                ((mu_fun(Cold(i),param)-mu_fun(Cold(i-1),param))/(param.dx) + param.AA*(Phi(i)-Phi(i-1))/(param.dx));
    
        Vtau(i) = (Vtau_ihalfp+Vtau_ihalfm)/2.0;

        Vn(i) = (H(i)-Hold(i))/param.dt/(g(i));
    end

    % i = 1
    giold = sqrt(1+((-0.5*Hold(3)+2.0*Hold(2)-1.5*Hold(1))/(param.dx))^2);

    Vtau(1) = -Cold(1)/param.xi_tau/giold *...
        ((-0.5*mu_fun(Cold(3),param)+2.0*mu_fun(Cold(2),param)-1.5*mu_fun(Cold(1),param))/(param.dx) ...
        + param.AA*(-0.5*Phi(3)+2.0*Phi(2)-1.5*Phi(1))/(param.dx));
 
    Vn(1) = (H(1)-Hold(1))/param.dt/g(1);

%     i = N;
    giold = sqrt(1+((0.5*Hold(N-2)-2.0*Hold(N-1)+1.5*Hold(N))/(param.dx))^2);
    Vtau(N) = -Cold(N)/param.xi_tau./giold *...
        ((0.5*mu_fun(Cold(N-2),param)-2.0*mu_fun(Cold(N-1),param)+1.5*mu_fun(Cold(N),param))/(param.dx) ...
        + param.AA*(0.5*Phi(N-2)-2.0*Phi(N-1)+1.5*Phi(N))/(param.dx));

    Vn(N) = (H(N)-Hold(N))/param.dt/g(N);


end

% update C using a fully-implicit scheme with Newton's iteration
function C = update_concentration(Hold, H, Cold, Phi, Vn, param)

    N = param.N;
    dx = param.dx;

    maxIter = 20;
    tol = 1e-8;

    gold = compute_g_from_H(Hold, dx);
    g = compute_g_from_H(H, dx);

    % Newton initial guess
    C = Cold;

    for iter = 1:maxIter

        F = residual_concentration(C, Hold, H, Cold, Phi, Vn, param, gold, g);

        if norm(F, inf) < tol
            break;
        end

        Jaco = zeros(N,N);
        epsFD = 1e-7;

        for j = 1:N
            Cp = C;
            hFD = epsFD*max(1.0, abs(C(j)));
            Cp(j) = Cp(j) + hFD;

            Fp = residual_concentration(Cp, Hold, H, Cold, Phi, Vn, param, gold, g);

            Jaco(:,j) = (Fp - F)/hFD;
        end

        dC = -Jaco\F;

        C = C + dC;

        if norm(dC, inf) < tol*max(1.0, norm(C, inf))
            break;
        end
    end

    if iter == maxIter
        warning('Newton iteration did not converge in update_concentration.');
    end
end


function F = residual_concentration(C, Hold, H, Cold, Phi, Vn, param, gold, g)

    N = param.N;
    dx = param.dx;
    dt = param.dt;
    DD = param.DD;

    F = zeros(N,1);

    % PDE centered at xi, i = 2, ... N-1
    for i = 2:N-1

        % ----- implicit J flux -----
        g_ihalfp = 0.5*(g(i)+g(i+1));
        g_ihalfm = 0.5*(g(i)+g(i-1));

        C_ihalfp = 0.5*(C(i)+C(i+1));
        C_ihalfm = 0.5*(C(i)+C(i-1));

        M_ihalfp = M_fun(C_ihalfp,param);
        M_ihalfm = M_fun(C_ihalfm,param);

        J_ihalfp = -1.0/g_ihalfp * ...
            ( DD*(C(i+1)-C(i))/dx ...
            + param.AA*M_ihalfp*(Phi(i+1)-Phi(i))/dx );

        J_ihalfm = -1.0/g_ihalfm * ...
            ( DD*(C(i)-C(i-1))/dx ...
            + param.AA*M_ihalfm*(Phi(i)-Phi(i-1))/dx );

        % ----- implicit Vtau -----
        muA_ihalfp_x = ...
            (mu_fun(C(i+1),param)-mu_fun(C(i),param))/dx ...
            + param.AA*(Phi(i+1)-Phi(i))/dx;

        muA_ihalfm_x = ...
            (mu_fun(C(i),param)-mu_fun(C(i-1),param))/dx ...
            + param.AA*(Phi(i)-Phi(i-1))/dx;

        Vtau_ihalfp = -C_ihalfp/param.xi_tau/g_ihalfp * muA_ihalfp_x;
        Vtau_ihalfm = -C_ihalfm/param.xi_tau/g_ihalfm * muA_ihalfm_x;

        Vn_ihalfp = 0.5*(Vn(i)+Vn(i+1));
        Vn_ihalfm = 0.5*(Vn(i)+Vn(i-1));

        Hx_ihalfp = (H(i+1)-H(i))/dx;
        Hx_ihalfm = (H(i)-H(i-1))/dx;

        U_ihalfp = Vtau_ihalfp - Vn_ihalfp*Hx_ihalfp;
        U_ihalfm = Vtau_ihalfm - Vn_ihalfm*Hx_ihalfm;

        % ----- fully implicit upwind advection -----
        if U_ihalfp >= 0
            Fadv_ihalfp = C(i)*U_ihalfp;
        else
            Fadv_ihalfp = C(i+1)*U_ihalfp;
        end

        if U_ihalfm >= 0
            Fadv_ihalfm = C(i-1)*U_ihalfm;
        else
            Fadv_ihalfm = C(i)*U_ihalfm;
        end

        % PDE:
        % (C*g - Cold*gold)/dt + d_x Fadv + d_x J = 0
        F(i) = (C(i)*g(i) - Cold(i)*gold(i))/dt ...
            + (Fadv_ihalfp - Fadv_ihalfm)/dx ...
            + (J_ihalfp - J_ihalfm)/dx;
    end

    % left boundary: J = 0
    i = 1;

    M_left = M_fun(C(i),param);

    cx_left = (-1.5*C(i) + 2.0*C(i+1) - 0.5*C(i+2))/dx;
    phix_left = (-1.5*Phi(i) + 2.0*Phi(i+1) - 0.5*Phi(i+2))/dx;

    F(i) = DD*cx_left + param.AA*M_left*phix_left;

    % right boundary: J = 0
    i = N;

    M_right = M_fun(C(i),param);

    cx_right = (1.5*C(i) - 2.0*C(i-1) + 0.5*C(i-2))/dx;
    phix_right = (1.5*Phi(i) - 2.0*Phi(i-1) + 0.5*Phi(i-2))/dx;

    F(i) = DD*cx_right + param.AA*M_right*phix_right;
end

%     gam_cc = 2+ log(1-cc); % used in Gao-Liu 2019
function gam_cc = gam_fun(cc, param)

    gam0 = param.gam0;
    CS = param.CS;
    kT = param.kT;

    if(cc > CS-1e-5)
        error("error, cc > CS");
    end

    gam_cc = gam0+CS*kT*log(1-cc/CS);
end


function mu_cc = mu_fun(cc, param)
    CS = param.CS;
    kT = param.kT;

    mu_cc = kT*log(cc/(CS-cc));

end

% mobility function
function MM = M_fun(cc, param)
    DD = param.DD;
    CS = param.CS;
    kT = param.kT;

    MM = DD / kT * cc * (CS-cc)/CS;
end

% compute g = sqrt(1+H_x^2).
function g = compute_g_from_H(H, dx)

    N = length(H);
    g = zeros(N,1);

    for i = 2:N-1
        g(i) = sqrt(1 + ((H(i+1)-H(i-1))/(2.0*dx))^2);
    end

    g(1) = sqrt(1 + ((-1.5*H(1) + 2.0*H(2) - 0.5*H(3))/dx)^2);

    g(N) = sqrt(1 + ((0.5*H(N-2) - 2.0*H(N-1) + 1.5*H(N))/dx)^2);

end

% boundary condition for electrostatic potential phi at z = 0.
function phi_bottom = define_phi_bottom(param)

    if(param.homogeneous_ele_flag == 1)
        % homogeneous BC: phi = ubottom
        phi_bottom = param.ubottom * ones(param.NN,1);

    else
        % Inhomogeneous: right half domain phi = ubottom
        phi_bottom = zeros(param.NN,1);
        x = linspace(param.X_left, param.X_right,param.NN);
        phi_bottom(x > 0) = param.ubottom;
    end
    
end



