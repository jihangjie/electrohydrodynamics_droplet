%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Numerical Solver for the Laplace equations 
% u_xx + u_yy = 0 in both Omega_+ and Omega_-
%
% subject to
%
% Boundary conditions:
% u = u_bottom(x) at z = 0
% u = 0 at z = Htop
% u_x = 0 at x = 0, x = L
%
% Jump condition at the interface z = h(x)
% [u] = 0, [eps*\partial_n u] = A*c(x), 
% where [u] = u|_{Omega+}-u|_{Omega-}

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Sharp-interface solver with polynomial TM reconstruction
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [U,x,z,u_interface,TM] = solve_laplace(hvec,Cvec,ubottom,param)

    %% Grid
    Nx = length(hvec);
    Nz = param.Ny;

    Htop = param.Htop;
    dx = param.dx;

    x = (0:Nx-1)*param.dx + param.X_left;

    z = linspace(0,Htop,Nz);

    dz = z(2)-z(1);

    [X,Z] = meshgrid(x,z);

    hvec = hvec(:)';
    Cvec = Cvec(:)';
    ubottom = ubottom(:)';

    if length(Cvec) ~= Nx
        error('Cvec must have the same length as hvec.');
    end

    if length(ubottom) ~= Nx
        error('ubottom must have the same length as hvec.');
    end

    %% Parameters
    eps_p = param.eps_G;
    eps_m = param.eps_L;
    Aconst = param.AA;

    %% Interface derivative h_x
    hxvec = zeros(size(hvec));
    hxvec(2:end-1) = (hvec(3:end)-hvec(1:end-2))/(2*dx);
    hxvec(1) = (hvec(2)-hvec(1))/dx;
    hxvec(end) = (hvec(end)-hvec(end-1))/dx;

    %% Phase indicator
    Hinterface = repmat(hvec,Nz,1);

    eps_node = eps_m * ones(Nz,Nx);
    eps_node(Z >= Hinterface) = eps_p;

    %% Unknown indexing
    N = Nx*Nz;
    id = @(j,i) (i-1)*Nz + j;

    rows = [];
    cols = [];
    vals = [];
    bvec = zeros(N,1);

    %% Assemble system
    for i = 1:Nx
        for j = 1:Nz

            p = id(j,i);

            if j == 1
                rows(end+1) = p;
                cols(end+1) = p;
                vals(end+1) = 1;
                bvec(p) = ubottom(i);

            elseif j == Nz
                rows(end+1) = p;
                cols(end+1) = p;
                vals(end+1) = 1;
                bvec(p) = 0;

            elseif i == 1
                rows = [rows p p];
                cols = [cols id(j,1) id(j,2)];
                vals = [vals 1 -1];
                bvec(p) = 0;

            elseif i == Nx
                rows = [rows p p];
                cols = [cols id(j,Nx) id(j,Nx-1)];
                vals = [vals 1 -1];
                bvec(p) = 0;

            else
                ex_p = harmonic_avg(eps_node(j,i), eps_node(j,i+1));
                ex_m = harmonic_avg(eps_node(j,i), eps_node(j,i-1));

                ae = ex_p/dx^2;
                aw = ex_m/dx^2;

                [as, rhs_s] = zface_coeff_sharp( ...
                    z(j-1), z(j), hvec(i), hxvec(i), Cvec(i), ...
                    eps_m, eps_p, Aconst, dz, 'lower');

                [an, rhs_n] = zface_coeff_sharp( ...
                    z(j), z(j+1), hvec(i), hxvec(i), Cvec(i), ...
                    eps_m, eps_p, Aconst, dz, 'upper');

                ap = -(ae + aw + an + as);

                rows = [rows p p p p p];
                cols = [cols id(j,i+1) id(j,i-1) id(j+1,i) id(j-1,i) p];
                vals = [vals ae aw an as ap];

                bvec(p) = rhs_n + rhs_s;
            end
        end
    end

    A = sparse(rows,cols,vals,N,N);

    %% Solve
    u_vec = A\bvec;
    U = reshape(u_vec,[Nz,Nx]);

    %% Evaluate u at the interface
    u_interface = zeros(1,Nx);

    for i = 1:Nx

        hi = hvec(i);

        if hi <= 0
            u_interface(i) = U(1,i);
            continue;
        end

        if hi >= Htop
            u_interface(i) = U(end,i);
            continue;
        end

        k = find(z <= hi,1,'last');

        if k >= Nz
            u_interface(i) = U(Nz,i);
            continue;
        end

        zminus = z(k);
        zplus  = z(k+1);

        dm = hi - zminus;
        dp = zplus - hi;

        if dm < 1e-14
            u_interface(i) = U(k,i);
            continue;
        elseif dp < 1e-14
            u_interface(i) = U(k+1,i);
            continue;
        end

        S = Aconst*Cvec(i)*sqrt(1 + hxvec(i)^2);
        D = dm/eps_m + dp/eps_p;

        qminus = (U(k+1,i) - U(k,i) - S*dp/eps_p)/D;

        u_interface(i) = U(k,i) + dm*qminus/eps_m;
    end

%% Maxwell stress using finite differences + smoothing filter
TM_raw = zeros(1,Nx);

for i = 2:Nx-1

    hi = hvec(i);

    if hi <= dz || hi >= Htop-dz
        TM_raw(i) = 0;
        continue;
    end

    k = find(z <= hi,1,'last');

    if k < 2 || k >= Nz-1
        TM_raw(i) = 0;
        continue;
    end

    hx = hxvec(i);

    % Omega_- gradient below interface
    ux_minus = (U(k,i+1) - U(k,i-1))/(2*dx);
    uz_minus = (U(k+1,i) - U(k-1,i))/(2*dz);

    % Omega_+ gradient above interface
    ux_plus = (U(k+1,i+1) - U(k+1,i-1))/(2*dx);
    uz_plus = (U(k+2,i) - U(k,i))/(2*dz);

    % normal from Omega_- to Omega_+
    nvec = [-hx, 1]/sqrt(1 + hx^2);

    dn_minus = ux_minus*nvec(1) + uz_minus*nvec(2);
    dn_plus  = ux_plus*nvec(1)  + uz_plus*nvec(2);

    grad2_minus = ux_minus^2 + uz_minus^2;
    grad2_plus  = ux_plus^2  + uz_plus^2;

    Tplus  = eps_p*dn_plus^2  - 0.5*eps_p*grad2_plus;
    Tminus = eps_m*dn_minus^2 - 0.5*eps_m*grad2_minus;

    TM_raw(i) = Tplus - Tminus;
end

%% Smooth TM only where it is active
TM = TM_raw;

active_TM = (hvec > dz) & (hvec < Htop-dz);

if nnz(active_TM) >= 9
    TM(active_TM) = smoothdata(TM_raw(active_TM),'sgolay',9);
elseif nnz(active_TM) >= 5
    TM(active_TM) = smoothdata(TM_raw(active_TM),'movmean',5);
end

% Keep endpoints clean
TM(1) = TM(2);
TM(Nx) = TM(Nx-1);
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Sharp vertical-face coefficient
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [coef, rhs_corr] = zface_coeff_sharp( ...
    zlo,zhi,h,hx,C,eps_m,eps_p,Aconst,dz,face_type)

    rhs_corr = 0;
    zmid = 0.5*(zlo+zhi);

    if ~(h > zlo && h < zhi)

        if zmid >= h
            eps_face = eps_p;
        else
            eps_face = eps_m;
        end

        coef = eps_face/dz^2;
        return;
    end

    dm = h - zlo;
    dp = zhi - h;

    S = Aconst*C*sqrt(1 + hx^2);
    D = dm/eps_m + dp/eps_p;

    coef = 1/(D*dz);

    if strcmp(face_type,'upper')
        rhs_corr = S*dp/(eps_p*D*dz);
    elseif strcmp(face_type,'lower')
        rhs_corr = S*(1 - dp/(eps_p*D))/dz;
    else
        error('face_type must be upper or lower.');
    end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Harmonic average
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function hmean = harmonic_avg(a,b)
    hmean = 2*a*b/(a+b);
end